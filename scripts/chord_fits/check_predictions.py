"""check_predictions.py: recompute the recorded predictions of sections 6.13-6.15 from the per-sector fits and compare them with
the recorded files, which are kept byte for byte (data/predictions_<tic>.json, data/predicted_transits_<tic>.csv; written
2026-11-03 09:22:50-09:24:15 UTC by an earlier copy of this code, whose file text still names the local vetting paths).
Laws: weighted linear fits in decimal year (errors scaled by sqrt(chi2/dof) when > 1, intercept at the weighted mean epoch);
prediction error sqrt(e_int^2 + (dt e_slope)^2). TOI-2954.01: linear eclipse ephemeris refitted to the per-sector kb time offsets.
Prints the largest absolute difference per file; the predicted values are evaluated at the file's 3-decimal
epochs, so differences up to 0.0005 yr times the slope are rounding. Nothing is written.  usage: python scripts/chord_fits/check_predictions.py <tags>"""
import os, sys, json, csv
import numpy as np
from astropy.time import Time

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
SRC = os.path.join(ROOT, 'work', 'chord_fits', 'out')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_sectors import TARGETS                     # template ephemerides
TIC = {'wasp167': 104024556, 'toi2954': 464328419, 'epic202092782': 337079474}
LAWS = {'wasp167': [('spoc', 'native', 'sb', 'T14', 'T14_min'), ('spoc', 'native', 'kb', 'T14', 'T14kb_min'), ('spoc', 'native', 'kb', 'b', 'b'),
                    ('spoc', 'native', 'trap', 'T14', 'T14trap_min')],
        'toi2954': [('spoc', 'native', 'trap', 'depth_ppm', 'depth_trap_ppm'), ('qlp', 'native', 'trap', 'depth_ppm', 'depth_trap_qlp_ppm'),
                    ('spoc', 'native', 'trap', 'T14', 'T14trap_min'), ('spoc', 'native', 'sb', 'T14', 'T14sb_min')],
        'epic202092782': [('tspoc', 'native', 'sb', 'T14', 'T14sb_min'), ('tspoc', 'native', 'kb', 'b', 'b'), ('spoc', 'native', 'sb', 'T14', 'T14sb_spoc2min_min')]}
EXCLUDE = {'toi2954': {'qlp': [99]}}                # QLP sector-99 depth: product outlier (section 6.14)


def v2(tag, product, variant):
    fn = os.path.join(SRC, f'{tag}_{product}_{variant}.csv')
    rows = list(csv.DictReader(open(fn)))
    def num(x):
        try: return float(x)
        except ValueError: return np.nan
    return {k: np.array([num(r[k]) for r in rows]) for k in rows[0]}


def wlin(x, y, e):
    m = np.isfinite(y) & np.isfinite(e) & (e > 0); x, y, e = x[m], y[m], e[m]
    w = 1 / e ** 2; x0 = float(np.sum(w * x) / np.sum(w)); X = np.column_stack([np.ones_like(x), x - x0])
    C = np.linalg.inv(X.T @ (X * w[:, None])); c = C @ (X.T @ (w * y)); chi2 = float(np.sum(w * (y - X @ c) ** 2)); dof = len(x) - 2
    s = max(1.0, np.sqrt(chi2 / dof)) if dof > 0 else 1.0
    cm = float(np.sum(w * y) / np.sum(w)); chi2c = float(np.sum(w * (y - cm) ** 2))
    return dict(x0=x0, a=float(c[0]), ea=float(np.sqrt(C[0, 0]) * s), slope=float(c[1]), eslope=float(np.sqrt(C[1, 1]) * s),
                chi2_lin=chi2, dof=dof, err_scale=float(s), const=cm, econst=float(np.sqrt(1 / np.sum(w)) * max(1.0, np.sqrt(chi2c / (len(x) - 1)))),
                chi2_const=chi2c, n=int(len(x)), years=[float(v) for v in x])


def err_name(est, q):
    return f'{est}_e{q}' if q in ('T14',) else (f'{est}_e{q.split("_")[0]}' + ('_ppm' if q.endswith('_ppm') else ''))


def ephemeris(tag):
    P0, T00 = TARGETS[tag]['P'], TARGETS[tag]['T0']; tt = []
    for D in (v2(tag, 'spoc', 'native'), v2(tag, 'qlp', 'native')):
        for yr, dtm, edt in zip(D['year'], D['kb_dt_min'], D['kb_eT14']):
            t = Time(yr, format='decimalyear').jd - 2457000; n = np.round((t - T00) / P0)
            tt.append((n, T00 + n * P0 + dtm / 1440.0, max(edt, 1.0) / 1440.0))
    n, t, e = (np.array([a[i] for a in tt]) for i in range(3))
    X = np.column_stack([np.ones_like(n), n]); w = 1 / e ** 2; C = np.linalg.inv(X.T @ (X * w[:, None])); c = C @ (X.T @ (w * t))
    r = t - X @ c; chi2 = float(np.sum(w * r ** 2)); s = max(1.0, np.sqrt(chi2 / max(1, len(n) - 2)))
    return dict(T0=float(c[0]), eT0=float(np.sqrt(C[0, 0]) * s), P=float(c[1]), eP=float(np.sqrt(C[1, 1]) * s))


def main():
    if len(sys.argv) < 2:
        sys.exit('usage: check_predictions.py wasp167|toi2954|epic202092782 [...]')
    for tag in sys.argv[1:]:
        tic = TIC[tag]; rec = json.load(open(os.path.join(ROOT, 'data', f'predictions_{tic}.json')))
        dmax = 0.0; excess = 0.0   # excess = difference beyond what the 3-decimal rounding of 'year' in the file allows
        for product, variant, est, q, key in LAWS[tag]:
            d = v2(tag, product, variant); y = d[f'{est}_{q}'].copy(); e = d[err_name(est, q)] if err_name(est, q) in d else d[f'{est}_eT14']
            for sx in EXCLUDE.get(tag, {}).get(product, []): y[d['sector'] == sx] = np.nan
            L = wlin(d['year'], y, e)
            dlaw = max(abs(L[k] - rec['laws'][key][k]) for k in ('x0', 'a', 'ea', 'slope', 'eslope', 'const', 'econst'))
            excess = max(excess, dlaw); dmax = max(dmax, dlaw)
            for r in rec['rows']:
                dt = r['year'] - L['x0']; v = L['a'] + L['slope'] * dt; ev = float(np.hypot(L['ea'], dt * L['eslope']))
                d1 = max(abs(round(v, 5) - r[key]), abs(round(ev, 5) - r['e_' + key])); dmax = max(dmax, d1)
                excess = max(excess, d1 - 0.0005 * abs(L['eslope'] + abs(L['slope'])) - 1e-5)
        eph = ephemeris(tag) if tag == 'toi2954' else dict(T0=TARGETS[tag]['T0'], P=TARGETS[tag]['P'])
        lines = [l for l in open(os.path.join(ROOT, 'data', f'predicted_transits_{tic}.csv')) if not l.startswith('#')]
        tr = list(csv.DictReader(lines)); dtc = max(abs(eph['T0'] + int(r['epoch']) * eph['P'] - float(r['tc_btjd'])) for r in tr) * 1440
        print(f'{tag}: largest difference in laws and predicted values {dmax:.2e} '
              f'({"within" if excess <= 0 else "BEYOND"} the 3-decimal rounding of the epochs in the file); in the {len(tr)} predicted mid-times {dtc:.3f} min '
              f'(file rounding 0.0001 d = 0.144 min)')


if __name__ == '__main__':
    main()
