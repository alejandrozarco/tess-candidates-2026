"""fit_sectors.py: per-sector transit-shape fits of WASP-167 b (sections 6.13), TOI-2954.01 (6.14) and EPIC 202092782.01 (6.15).
Light curves from MAST in work/chord_fits/lc/<tag>/ (scripts/chord_fits/download_lcs.py).

Products: SPOC 2-min PDCSAP ('spoc'), TESS-SPOC FFI PDCSAP ('tspoc'), QLP FFI SAP_FLUX with own baseline ('qlp').
Variants: native cadence; 'bin10' / 'bin30' = SPOC 2-min binned to 10 / 30 min (blocks of 5 / 15 consecutive cadences,
          all present) and modelled at the binned exposure; 'pwN' = N sinusoids pre-whitened per sector (out-of-transit data);
          'ldA' = alternative limb darkening; 'hwX' = window half-width X d.
Model: batman 2.5.1 quadratic LD, circular orbit, exposure-integrated with MIDPOINT sub-exposures of <= 2 min;
       per-window quadratic baseline (flux = transit x poly) profiled by weighted linear least squares at every call.
       Fit 'kb': per-sector time offset (or per-window offsets, tmode 'window'), k and b free, a/R* fixed at the template.
       Fit 'kba': k, b and a/R* free. Fit 'trap': exposure-integrated trapezoid (depth, T14, T12, offset), model-agnostic T14.
T14 = P/pi * asin( sqrt((1+k)^2 - b^2) / (aR sin i) ), contact 1 to contact 4.
Errors: Jacobian covariance x max(1, sqrt(chi2red)) x beta (time-averaging beta over 10-60 min bins, >= 1);
        jackknife over windows when n_win >= 5; adopted error = max(covariance, jackknife).
usage: python scripts/chord_fits/fit_sectors.py <target> <product> <variant> [<variant> ...]
       -> work/chord_fits/out/<target>_<product>_<variant>.csv  (one row per sector); tables: scripts/chord_fits/make_tables.py
"""
import os, sys, glob, json, time, warnings
import numpy as np
from astropy.io import fits
from astropy.timeseries import LombScargle
from scipy.optimize import least_squares
import batman
warnings.filterwarnings('ignore')

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
LC = os.path.join(ROOT, 'work', 'chord_fits', 'lc')
OUT = os.path.join(ROOT, 'work', 'chord_fits', 'out'); os.makedirs(OUT, exist_ok=True)

TARGETS = {
    # WASP-167 b: Kutluay+2026 ephemeris (T0 BJD 2458117.023535, P 2.0219566280); template of the stargrazers follow-up (sweep C)
    'wasp167': dict(tic=104024556, P=2.0219566280, T0=1117.023535, k=0.09625, aR=4.2059, b=0.745, ld=(0.186, 0.258),
                    ldalt={'ldlane': (0.25, 0.35), 'ldclaret7000': (0.296, 0.228)}, T14=0.1258, hw=0.16, tmode='sector'),
    # TOI-2954.01: geometry-watch refit ephemeris (BTJD), grazing shape (k 0.30-0.33, b 1.01-1.06, aR 7.66)
    'toi2954': dict(tic=464328419, P=4.8401266839908885, T0=2836.6132272384007, k=0.31, aR=7.66, b=1.03, ld=(0.13, 0.27),
                    ldalt={'ldlane': (0.25, 0.35)}, T14=0.1635, hw=0.33, tmode='sector'),
    # EPIC 202092782.01: kt-lane linear ephemeris (BJD_TDB 2456779.4875937076), timing template k 0.1005, aR 21.21, b 0.9596
    'epic202092782': dict(tic=337079474, P=13.347107301558845, T0=-220.5124062924, k=0.1005, aR=21.21, b=0.93, ld=(0.384, 0.211),
                          ldalt={'ldclaret8000': (0.227, 0.247), 'ldlane': (0.25, 0.35)}, T14=0.125, hw=0.30, tmode='window'),
}


def year_of(btjd):
    return 2000.0 + (np.asarray(btjd) + 2457000.0 - 2451544.5) / 365.25


def t14_of(P, k, b, aR):
    b = abs(b); x = (1 + k) ** 2 - b ** 2
    if x <= 0 or aR <= b: return np.nan
    sini = np.sqrt(1 - (b / aR) ** 2)
    return P / np.pi * np.arcsin(min(1.0, np.sqrt(x) / (aR * sini)))


# ------------------------------------------------------------------ data
def load(tag, product):
    d = os.path.join(LC, tag); tic = TARGETS[tag]['tic']
    pat = {'spoc': f'tess*-s*-{tic:016d}-*-s_lc.fits', 'tspoc': f'hlsp_tess-spoc_tess_phot_{tic:016d}-s*_lc.fits',
           'qlp': f'hlsp_qlp_tess_ffi_s*-{tic:016d}_tess_v01_llc.fits'}[product]
    segs = []
    for fn in sorted(glob.glob(os.path.join(d, pat))):
        with fits.open(fn) as h:
            hd0, hd1, D = h[0].header, h[1].header, h[1].data
            sec = int(hd0.get('SECTOR', -1))
            t = np.array(D['TIME'], float); q = np.array(D['QUALITY'], int)
            if product == 'qlp':
                f = np.array(D['SAP_FLUX'], float); e = np.full(len(f), np.nan)   # QLP: constant error from point-to-point scatter (below)
            else:
                f = np.array(D['PDCSAP_FLUX'], float); e = np.array(D['PDCSAP_FLUX_ERR'], float)
            cad = np.array(D['CADENCENO'], int)
            texp = float(hd1.get('TIMEDEL'))
            meta = dict(sector=sec, texp=texp, crowdsap=hd1.get('CROWDSAP'), flfrcsap=hd1.get('FLFRCSAP'), file=os.path.basename(fn))
        good = (q == 0) & np.isfinite(t) & np.isfinite(f) & (f > 0)
        t, f, e, cad = t[good], f[good], e[good], cad[good]
        med = np.nanmedian(f); f = f / med; e = e / med
        if not np.isfinite(e).all() or np.nanmedian(e) <= 0:
            e = np.full_like(f, 1.4826 * np.nanmedian(np.abs(np.diff(f))) / np.sqrt(2))
        segs.append(dict(t=t, f=f, e=e, cad=cad, **meta))
    return segs


def bin_seg(s, n):
    """Bin consecutive cadences into blocks aligned at CADENCENO multiples of n; keep complete blocks only."""
    blk = s['cad'] // n
    out_t, out_f, out_e = [], [], []
    ub, inv, cnt = np.unique(blk, return_inverse=True, return_counts=True)
    for j in np.where(cnt == n)[0]:
        m = inv == j
        out_t.append(s['t'][m].mean()); out_f.append(s['f'][m].mean()); out_e.append(np.sqrt((s['e'][m] ** 2).sum()) / n)
    r = dict(s); r.update(t=np.array(out_t), f=np.array(out_f), e=np.array(out_e), cad=ub[cnt == n], texp=s['texp'] * n)
    return r


def prewhiten(s, cfg, nsin):
    """Fit nsin sinusoids (0.05-6 /d) to out-of-transit flux of the segment (transits masked to 0.8 T14 half-width),
    per-orbit (gap > 1 d) linear trend removed beforehand; divide the model out of all data. Returns segment and list of (f, amp)."""
    t, f = s['t'], s['f'].copy()
    ph = ((t - cfg['T0']) / cfg['P'] + 0.5) % 1 - 0.5
    oot = np.abs(ph * cfg['P']) > 0.8 * cfg['T14']
    # orbit split
    br = np.r_[0, np.where(np.diff(t) > 1.0)[0] + 1, len(t)]
    trend = np.ones_like(f)
    for a, b_ in zip(br[:-1], br[1:]):
        sl = slice(a, b_); m = oot[sl]
        if m.sum() > 10:
            c = np.polyfit(t[sl][m] - t[sl].mean(), f[sl][m], 1); trend[sl] = np.polyval(c, t[sl] - t[sl].mean())
    r = f / trend - 1
    freqs = []
    fgrid = np.linspace(0.05, 6.0, 20000)
    model = np.zeros_like(r)
    for _ in range(nsin):
        p = LombScargle(t[oot], (r - model)[oot]).power(fgrid)
        freqs.append(fgrid[np.argmax(p)])
        X = np.column_stack([np.ones(oot.sum())] + [g(2 * np.pi * fr * t[oot]) for fr in freqs for g in (np.sin, np.cos)])
        c = np.linalg.lstsq(X, r[oot], rcond=None)[0]
        Xa = np.column_stack([np.ones(len(t))] + [g(2 * np.pi * fr * t) for fr in freqs for g in (np.sin, np.cos)])
        model = Xa @ c
    amps = [float(np.hypot(c[1 + 2 * i], c[2 + 2 * i])) for i in range(len(freqs))]
    out = dict(s); out['f'] = f / (trend * (1 + model))
    return out, list(zip([float(x) for x in freqs], amps))


def windows(seg, cfg, hw):
    t = seg['t']; P, T0, T14 = cfg['P'], cfg['T0'], cfg['T14']
    e0, e1 = int(np.floor((t.min() - T0) / P)) - 1, int(np.ceil((t.max() - T0) / P)) + 1
    wins = []
    for ep in range(e0, e1 + 1):
        tc = T0 + ep * P
        sel = np.abs(t - tc) < hw
        if sel.sum() < 8: continue
        tt = t[sel]
        ncad_in = T14 / seg['texp']
        if (np.abs(tt - tc) < T14 / 2).sum() < 0.6 * ncad_in: continue
        if (tt < tc - T14 / 2).sum() < 3 or (tt > tc + T14 / 2).sum() < 3: continue
        # require coverage of both contacts (+- 15 min around ingress and egress)
        if not ((np.abs(tt - (tc - T14 / 2)) < 0.012).any() and (np.abs(tt - (tc + T14 / 2)) < 0.012).any()): continue
        wins.append(dict(ep=ep, tc=tc, t=tt, f=seg['f'][sel], e=seg['e'][sel]))
    return wins


# ------------------------------------------------------------------ models
class Group:
    def __init__(self, wins, cfg, texp):
        self.wins = wins; self.cfg = cfg; self.P = cfg['P']
        self.n = int(np.ceil(texp * 1440 / 2.0)) if texp * 1440 > 2.5 else 1
        self.texp = texp
        self.trel = np.concatenate([w['t'] - w['tc'] for w in wins])
        self.f = np.concatenate([w['f'] for w in wins]); self.e = np.concatenate([w['e'] for w in wins])
        self.idx = np.concatenate([np.full(len(w['t']), j) for j, w in enumerate(wins)])
        self.x = np.concatenate([(w['t'] - w['tc']) / cfg['T14'] for w in wins])
        self.off = ((np.arange(self.n) + 0.5) / self.n - 0.5) * texp if self.n > 1 else np.zeros(1)
        self.p = batman.TransitParams()
        self.p.t0 = 0.; self.p.per = self.P; self.p.rp = cfg['k']; self.p.a = cfg['aR']; self.p.inc = 85.; self.p.ecc = 0.; self.p.w = 90.
        self.p.u = list(cfg['ld']); self.p.limb_dark = 'quadratic'
        self._m = None; self._shift = None

    def tr_batman(self, shifts, k, b, aR, u):
        tt = self.trel - shifts[self.idx]
        if self._m is None or self._shift is None or np.any(self._shift != shifts):
            self._m = batman.TransitModel(self.p, (tt[:, None] + self.off[None, :]).ravel()); self._shift = shifts.copy()
        self.p.rp = k; self.p.a = aR; self.p.inc = float(np.degrees(np.arccos(np.clip(abs(b) / aR, 0, 1)))); self.p.u = list(u)
        lc = self._m.light_curve(self.p)
        return lc.reshape(-1, self.n).mean(1)

    def tr_trap(self, shifts, depth, T14, T12):
        tt = (self.trel - shifts[self.idx])[:, None] + self.off[None, :]
        a = np.abs(tt); T12 = min(max(T12, 1e-4), T14 / 2)
        y = np.where(a >= T14 / 2, 0.0, np.where(a <= T14 / 2 - T12, depth, depth * (T14 / 2 - a) / T12))
        return 1 - y.mean(1)

    def profile(self, tr):
        out = np.empty_like(tr); chi = 0.0
        for j in range(len(self.wins)):
            m = self.idx == j
            X = np.column_stack([tr[m], tr[m] * self.x[m], tr[m] * self.x[m] ** 2]) / self.e[m][:, None]
            c = np.linalg.lstsq(X, self.f[m] / self.e[m], rcond=None)[0]
            out[m] = tr[m] * (c[0] + c[1] * self.x[m] + c[2] * self.x[m] ** 2)
        return out


def fit_group(g, cfg, mode, u, start=None):
    nw = len(g.wins)
    nshift = nw if cfg['tmode'] == 'window' else 1
    def shifts_of(v):
        return v[:nshift] if nshift == nw else np.full(nw, v[0])
    if mode == 'sb':      # k fixed at the template, depth scale s (dilution) and b free: immune to dilution by construction
        x0 = [0.0] * nshift + [1.0, cfg['b']]; lo = [-0.03] * nshift + [0.3, 0.0]; hi = [0.03] * nshift + [2.0, 1.6]
        def resid(v):
            tr = g.tr_batman(shifts_of(v), cfg['k'], v[nshift + 1], cfg['aR'], u)
            return (g.f - g.profile(1 - v[nshift] * (1 - tr))) / g.e
    elif mode in ('kb', 'kba'):
        x0 = [0.0] * nshift + [cfg['k'], cfg['b']] + ([cfg['aR']] if mode == 'kba' else [])
        lo = [-0.03] * nshift + [0.01, 0.0] + ([1.5] if mode == 'kba' else [])
        hi = [0.03] * nshift + [0.6, 1.6] + ([60.] if mode == 'kba' else [])
        def resid(v):
            k, b = v[nshift], v[nshift + 1]; aR = v[nshift + 2] if mode == 'kba' else cfg['aR']
            return (g.f - g.profile(g.tr_batman(shifts_of(v), k, b, aR, u))) / g.e
    else:
        x0 = [0.0] * nshift + [cfg['depth0'], cfg['T14'], cfg['T14'] * 0.2]
        lo = [-0.03] * nshift + [1e-4, 0.3 * cfg['T14'], 2e-3]; hi = [0.03] * nshift + [0.5, 2.0 * cfg['T14'], cfg['T14']]
        def resid(v):
            return (g.f - g.profile(g.tr_trap(shifts_of(v), v[nshift], v[nshift + 1], v[nshift + 2]))) / g.e
    if start is not None: x0 = start
    x0 = np.clip(x0, np.array(lo) + 1e-9, np.array(hi) - 1e-9)
    r = least_squares(resid, x0, bounds=(lo, hi), x_scale='jac', diff_step=1e-4, max_nfev=400)
    if mode in ('kb', 'kba', 'sb'):   # second start from the other side of the b-k valley guards against a local minimum
        x1 = np.array(r.x); x1[nshift + 1] = max(0.0, x1[nshift + 1] - 0.05)
        r2 = least_squares(resid, np.clip(x1, np.array(lo) + 1e-9, np.array(hi) - 1e-9), bounds=(lo, hi), x_scale='jac', diff_step=1e-4, max_nfev=400)
        if r2.cost < r.cost: r = r2
    res = r.fun; chi2 = float(res @ res); dof = max(1, len(res) - len(r.x) - 3 * nw)
    J = r.jac
    try: cov = np.linalg.pinv(J.T @ J)
    except Exception: cov = np.full((len(r.x), len(r.x)), np.nan)
    return r, chi2, dof, cov, nshift


def beta_of(g, res_flux):
    """Time-averaging red-noise factor over 10-60 min bins (Pont+2006 style), >= 1."""
    rat = []
    for j in range(len(g.wins)):
        m = g.idx == j; r = res_flux[m]
        if len(r) < 10: continue
        s1 = np.std(r)
        for L in (10, 20, 30, 45, 60):
            n = int(round(L / 1440 / max(g.texp, 1e-6)))
            if n < 2 or len(r) // n < 3: continue
            M = len(r) // n; rb = r[:M * n].reshape(M, n).mean(1)
            rat.append(np.std(rb) / (s1 / np.sqrt(n) * np.sqrt(M / (M - 1))))
    return float(max(1.0, np.median(rat))) if rat else 1.0


def derived(cfg, mode, v, nshift):
    if mode == 'sb':
        return np.array([t14_of(cfg['P'], cfg['k'], v[nshift + 1], cfg['aR']) * 1440, v[nshift], v[nshift + 1], cfg['aR']])
    if mode in ('kb', 'kba'):
        k, b = v[nshift], v[nshift + 1]; aR = v[nshift + 2] if mode == 'kba' else cfg['aR']
        return np.array([t14_of(cfg['P'], k, b, aR) * 1440, k, b, aR])
    return np.array([v[nshift + 1] * 1440, v[nshift], np.nan, v[nshift + 2] * 1440])


def run(tag, product, variant):
    cfg = dict(TARGETS[tag]); u = cfg['ld']; hw = cfg['hw']; nsin = 0; nb = 1; modes = ['kb', 'sb', 'trap']
    for v in variant.split('+'):
        if v in ('native',): pass
        elif v.startswith('bin'): nb = {'bin10': 5, 'bin30': 15, 'bin200s': None}[v]
        elif v.startswith('pw'): nsin = int(v[2:])
        elif v.startswith('ld'): u = cfg['ldalt'][v]
        elif v.startswith('hw'): hw = float(v[2:])
        elif v == 'kba': modes = ['kba']
        else: raise SystemExit('unknown variant ' + v)
    cfg['depth0'] = cfg['k'] ** 2 if cfg['b'] < 1 - cfg['k'] else 0.5 * cfg['k'] ** 2
    rows = []
    for seg in load(tag, product):
        if nb > 1:
            if seg['texp'] * 1440 > 2.5: continue
            seg = bin_seg(seg, nb)
        pwinfo = None
        if nsin: seg, pwinfo = prewhiten(seg, cfg, nsin)
        wins = windows(seg, cfg, hw)
        if len(wins) == 0: continue
        g = Group(wins, cfg, seg['texp'])
        row = dict(target=tag, product=product, variant=variant, sector=seg['sector'], n_win=len(wins), n_pts=len(g.f),
                   texp_s=round(seg['texp'] * 86400, 1), nsub=g.n, year=float(year_of(np.mean([w['tc'] for w in wins]))),
                   crowdsap=seg['crowdsap'], flfrcsap=seg['flfrcsap'], u1=u[0], u2=u[1], hw=hw,
                   prewhiten=json.dumps(pwinfo) if pwinfo else '')
        for mode in modes:
            r, chi2, dof, cov, nshift = fit_group(g, cfg, mode, u)
            if mode == 'sb':
                model = g.profile(1 - r.x[nshift] * (1 - g.tr_batman(r.x[:nshift] if nshift == len(wins) else np.full(len(wins), r.x[0]), cfg['k'], r.x[nshift + 1], cfg['aR'], u)))
            elif mode in ('kb', 'kba'):
                k, b = r.x[nshift], r.x[nshift + 1]; aR = r.x[nshift + 2] if mode == 'kba' else cfg['aR']
                model = g.profile(g.tr_batman(r.x[:nshift] if nshift == len(wins) else np.full(len(wins), r.x[0]), k, b, aR, u))
            else:
                model = g.profile(g.tr_trap(r.x[:nshift] if nshift == len(wins) else np.full(len(wins), r.x[0]), *r.x[nshift:nshift + 3]))
            beta = beta_of(g, g.f - model)
            infl = max(1.0, np.sqrt(chi2 / dof)) * beta
            # T14 error by numerical propagation
            d0 = derived(cfg, mode, r.x, nshift); Jd = np.zeros((4, len(r.x)))
            for i in range(len(r.x)):
                h = 1e-6 * max(1e-3, abs(r.x[i])); xp = np.array(r.x); xp[i] += h
                Jd[:, i] = (derived(cfg, mode, xp, nshift) - d0) / h
            Cd = Jd @ cov @ Jd.T * infl ** 2
            ed = np.sqrt(np.clip(np.diag(Cd), 0, None))
            jk = np.nan
            if len(wins) >= 5:
                vals = []
                for j in range(len(wins)):
                    gj = Group([w for i, w in enumerate(wins) if i != j], cfg, seg['texp'])
                    st = list(np.delete(r.x[:nshift], j)) + list(r.x[nshift:]) if nshift == len(wins) else list(r.x)
                    rj, *_ , nsj = fit_group(gj, cfg, mode, u, start=st)
                    vals.append(derived(cfg, mode, rj.x, nsj)[0])
                vals = np.array(vals); jk = float(np.sqrt((len(vals) - 1) / len(vals) * ((vals - vals.mean()) ** 2).sum()))
            pre = mode
            row.update({f'{pre}_T14': d0[0], f'{pre}_eT14_cov': ed[0], f'{pre}_eT14_jk': jk, f'{pre}_eT14': float(np.nanmax([ed[0], jk])),
                        f'{pre}_chi2r': chi2 / dof, f'{pre}_beta': beta, f'{pre}_dt_min': float(np.median(r.x[:nshift]) * 1440)})
            if mode == 'sb':
                row.update({f'{pre}_s': d0[1], f'{pre}_es': ed[1], f'{pre}_b': d0[2], f'{pre}_eb': ed[2],
                            f'{pre}_depth_ppm': float(r.x[nshift] * (1 - g.tr_batman(np.zeros(len(wins)), cfg['k'], r.x[nshift + 1], cfg['aR'], u).min()) * 1e6)})
            elif mode in ('kb', 'kba'):
                row.update({f'{pre}_k': d0[1], f'{pre}_ek': ed[1], f'{pre}_b': d0[2], f'{pre}_eb': ed[2], f'{pre}_aR': d0[3], f'{pre}_eaR': ed[3],
                            f'{pre}_depth_ppm': float((1 - g.tr_batman(np.zeros(len(wins)), k, b, aR, u).min()) * 1e6)})
            else:
                row.update({f'{pre}_depth_ppm': d0[1] * 1e6, f'{pre}_edepth_ppm': ed[1] * 1e6, f'{pre}_T12': d0[3], f'{pre}_eT12': ed[3]})
        rows.append(row)
        print(json.dumps({k_: (round(v_, 5) if isinstance(v_, float) else v_) for k_, v_ in row.items() if k_ != 'prewhiten'}), flush=True)
    import csv
    fn = os.path.join(OUT, f'{tag}_{product}_{variant}.csv')
    if rows:
        keys = list(dict.fromkeys(k_ for r_ in rows for k_ in r_))
        with open(fn, 'w', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
    return rows


if __name__ == '__main__':
    tag, product = sys.argv[1], sys.argv[2]
    for variant in sys.argv[3:] or ['native']:
        t0 = time.time(); run(tag, product, variant); print('done', tag, product, variant, round(time.time() - t0, 1), 's', flush=True)
