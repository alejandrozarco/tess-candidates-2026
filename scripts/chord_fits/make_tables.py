"""make_tables.py: tables of sections 6.13-6.15 from the per-sector fits of fit_sectors.py.
  data/sectors_<tic>.csv  all per-sector fits (every product, variant and estimator) of one target
  data/trend_<tic>.csv    weighted linear trends against decimal year (errors scaled by sqrt(chi2/dof) when > 1; intercept at
                          the weighted mean epoch x0), selected subsets, and the significances after the selection (Gaussian
                          tails and the Student-t tail of the impact-parameter screen, data/screen_null_injected_zb.csv)
usage: python scripts/chord_fits/make_tables.py [--from DIR] wasp167|toi2954|epic202092782 ...   (default DIR work/chord_fits/out)"""
import os, sys, glob, csv
import numpy as np
from scipy import stats

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
SRC = os.path.join(ROOT, 'work', 'chord_fits', 'out')
TIC = {'wasp167': 104024556, 'toi2954': 464328419, 'epic202092782': 337079474}
NAME = {'wasp167': 'WASP-167 b', 'toi2954': 'TOI-2954.01', 'epic202092782': 'EPIC 202092782.01'}
# K2 campaign-0 duration of EPIC 202092782.01 from the vetting record (EVEREST light curve, three eclipses, sb-equivalent
# template fit; b = 0.954); not recomputed by a script in this repository.
K2_POINT = dict(year=2014.31, T14=155.3, eT14=0.8)
KRUSE_T14 = (159.42, 3.78)   # Kruse et al. (2019, ApJS 244, 11), EPIC 202092782.01: duration 2.657 (+0.051 -0.063) h; larger side as error


def num(x):
    try: return float(x)
    except (TypeError, ValueError): return np.nan


def read(tag):
    rows = []
    for fn in sorted(glob.glob(os.path.join(SRC, f'{tag}_*.csv'))):
        rows += list(csv.DictReader(open(fn)))
    return rows


def wlin(x, y, e):
    x, y, e = map(np.asarray, (x, y, e)); m = np.isfinite(y) & np.isfinite(e) & (e > 0); x, y, e = x[m], y[m], e[m]
    w = 1 / e ** 2; x0 = float(np.sum(w * x) / np.sum(w)); X = np.column_stack([np.ones_like(x), x - x0])
    C = np.linalg.inv(X.T @ (X * w[:, None])); c = C @ (X.T @ (w * y)); chi2 = float(np.sum(w * (y - X @ c) ** 2)); dof = len(x) - 2
    s = max(1.0, np.sqrt(chi2 / dof)) if dof > 0 else 1.0
    cm = float(np.sum(w * y) / np.sum(w)); chi2c = float(np.sum(w * (y - cm) ** 2))
    return dict(n=int(len(x)), x0=x0, intercept=float(c[0]), e_intercept=float(np.sqrt(C[0, 0]) * s), slope=float(c[1]),
                e_slope=float(np.sqrt(C[1, 1]) * s), z=float(c[1] / (np.sqrt(C[1, 1]) * s)), chi2_lin=chi2, dof=dof, err_scale=float(s),
                chi2_const=chi2c, const=cm)


def tail_models():
    z = np.array([num(r['inj_z_b']) for r in csv.DictReader(l for l in open(os.path.join(ROOT, 'data', 'screen_null_injected_zb.csv')) if not l.startswith('#'))])
    df, _, sc = stats.t.fit(np.concatenate([z, -z]), floc=0)
    sc2 = sc * 2 / stats.t.ppf(1 - 0.0455 / 2, df, 0, sc)
    return df, sc, sc2


def after_selection(zl, ntr, df, sc, sc2):
    sig = lambda p: float(stats.norm.isf(min(p, 1 - 1e-16) / 2)) if p < 1 else 0.0
    out = []
    for f in (lambda x: 2 * stats.norm.sf(abs(x)), lambda x: 2 * stats.t.sf(abs(x), df, 0, sc), lambda x: 2 * stats.t.sf(abs(x), df, 0, sc2)):
        p1 = f(zl); out.append(sig(-np.expm1(ntr * np.log1p(-p1))))
    return out


def main():
    global SRC
    args = sys.argv[1:]
    if args[:1] == ['--from']: SRC = os.path.abspath(args[1]); args = args[2:]
    if not args: raise SystemExit('usage: python scripts/chord_fits/make_tables.py [--from DIR] <target> [<target> ...]  (targets: ' + ' '.join(TIC) + ')')
    df, sc, sc2 = tail_models()
    for tag in args:
        rows = read(tag); tic = TIC[tag]
        keys = list(dict.fromkeys(k for r in rows for k in r))
        with open(os.path.join(ROOT, 'data', f'sectors_{tic}.csv'), 'w', newline='') as fh:
            fh.write(f'# {NAME[tag]} (TIC {tic}): per-sector fits of fit_sectors.py, one row per product/variant/sector. Estimators: kb (k, b free; '
                     'a/R* fixed), sb (k fixed, depth scale s and b free), kba (k, b, a/R* free), trap (trapezoid); T14 and T12 in min, depth in ppm; '
                     'e* = adopted error (max of scaled covariance and jackknife); year = decimal year of the mean window centre; '
                     'dt_min = timing offset. Written by scripts/chord_fits/make_tables.py.\n')
            w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
        out = []
        def add(qty, product, variant, est, excl, yrs, vals, errs, unit, note=''):
            L = wlin(yrs, vals, errs)
            out.append(dict(quantity=qty, product=product, variant=variant, estimator=est, excluded_sectors=excl, unit=unit,
                            **{k: (round(v, 6) if isinstance(v, float) else v) for k, v in L.items()}, note=note))
        groups = {}
        for r in rows: groups.setdefault((r['product'], r['variant']), []).append(r)
        for (product, variant), g in sorted(groups.items()):
            g = sorted(g, key=lambda r: num(r['year']))
            for est in ('kb', 'sb', 'kba', 'trap'):
                if f'{est}_T14' not in g[0] or not g[0][f'{est}_T14']: continue
                ex_sets = [()]
                if tag == 'toi2954' and product == 'qlp': ex_sets.append((99,))
                if tag == 'epic202092782' and product in ('tspoc', 'qlp'): ex_sets.append((6,))
                for ex in ex_sets:
                    gg = [r for r in g if int(r['sector']) not in ex]
                    if len(gg) < 3: continue
                    y = [num(r['year']) for r in gg]; xs = ' '.join(map(str, ex))
                    add(f'T14_{est}', product, variant, est, xs, y, [num(r[f'{est}_T14']) for r in gg], [num(r[f'{est}_eT14']) for r in gg], 'min/yr')
                    if est in ('kb', 'sb', 'kba'):
                        add(f'b_{est}', product, variant, est, xs, y, [num(r[f'{est}_b']) for r in gg], [num(r[f'{est}_eb']) for r in gg], '1/yr')
                    if est == 'sb':
                        add('s_sb', product, variant, est, xs, y, [num(r['sb_s']) for r in gg], [num(r['sb_es']) for r in gg], '1/yr',
                            'depth scale s of the sb fit (dilution and flux-scale check)')
                    if est == 'trap':
                        add('depth_trap', product, variant, est, xs, y, [num(r['trap_depth_ppm']) for r in gg], [num(r['trap_edepth_ppm']) for r in gg], 'ppm/yr')
                        if tag == 'toi2954' and product == 'spoc' and variant == 'native':
                            rat = np.array([num(r['trap_T12']) / num(r['trap_T14']) for r in gg])
                            out.append(dict(quantity='T12_over_T14', product=product, variant=variant, estimator=est, unit='', n=len(gg),
                                            const=round(float(rat.mean()), 4), note='mean T12/T14 of the SPOC trapezoid fits'))
                    if tag == 'epic202092782' and product == 'tspoc' and est == 'sb' and not ex:
                        add('T14_sb_with_K2', product + '+K2', variant, est, '', [K2_POINT['year']] + y, [K2_POINT['T14']] + [num(r['sb_T14']) for r in gg],
                            [K2_POINT['eT14']] + [num(r['sb_eT14']) for r in gg], 'min/yr', 'K2 C0 point 155.3 +- 0.8 min at 2014.31 from the vetting record')
                        add('T14_sb_with_K2_Kruse2019', product + '+K2', variant, est, '', [K2_POINT['year']] + y,
                            [KRUSE_T14[0]] + [num(r['sb_T14']) for r in gg], [KRUSE_T14[1]] + [num(r['sb_eT14']) for r in gg], 'min/yr',
                            'K2 point replaced by the K2 duration of Kruse et al. (2019), 2.657 (+0.051 -0.063) h = 159.4 +- 3.8 min (larger side), own model')
        # significances after the selection
        sel = {'wasp167': [('screen statistic z_b', 7.88, 271), ('SPOC sb duration slope', None, 271), ('SPOC kb impact-parameter slope', None, 271),
                           ('SPOC kb duration slope', None, 271),
                           ('SPOC trapezoid duration slope', None, 271), ('SPOC kba duration slope (a/R* free)', None, 271)],
               'toi2954': [('QLP S9-90 trapezoid depth slope', None, 117), ('SPOC trapezoid depth slope', None, 117), ('QLP sb duration slope', None, 117),
                           ('SPOC sb duration slope', None, 117), ('QLP sb duration slope (all sectors)', None, 117),
                           ('QLP trapezoid duration slope (all sectors)', None, 117)],
               'epic202092782': [('TESS-SPOC sb duration slope', None, 686), ('TESS-SPOC sb duration slope without sector 6', None, 686),
                                 ('TESS-SPOC+K2 sb duration slope', None, 686), ('TESS-SPOC+K2 sb duration slope (K2 value of Kruse et al. 2019)', None, 686),
                                 ('SPOC 2-min sb duration slope', None, 686)]}[tag]
        pick = {'SPOC sb duration slope': ('T14_sb', 'spoc', 'native', ''), 'SPOC kb duration slope': ('T14_kb', 'spoc', 'native', ''),
                'QLP sb duration slope (all sectors)': ('T14_sb', 'qlp', 'native', ''), 'QLP trapezoid duration slope (all sectors)': ('T14_trap', 'qlp', 'native', ''),
                'TESS-SPOC+K2 sb duration slope (K2 value of Kruse et al. 2019)': ('T14_sb_with_K2_Kruse2019', 'tspoc+K2', 'native', ''), 'SPOC kb impact-parameter slope': ('b_kb', 'spoc', 'native', ''),
                'SPOC trapezoid duration slope': ('T14_trap', 'spoc', 'native', ''), 'SPOC kba duration slope (a/R* free)': ('T14_kba', 'spoc', 'kba', ''),
                'QLP S9-90 trapezoid depth slope': ('depth_trap', 'qlp', 'native', '99'), 'SPOC trapezoid depth slope': ('depth_trap', 'spoc', 'native', ''),
                'QLP sb duration slope': ('T14_sb', 'qlp', 'native', '99'),
                'TESS-SPOC sb duration slope': ('T14_sb', 'tspoc', 'native', ''), 'TESS-SPOC sb duration slope without sector 6': ('T14_sb', 'tspoc', 'native', '6'),
                'TESS-SPOC+K2 sb duration slope': ('T14_sb_with_K2', 'tspoc+K2', 'native', ''), 'SPOC 2-min sb duration slope': ('T14_sb', 'spoc', 'native', '')}
        for label, zl, ntr in sel:
            if zl is None:
                q, p, v, ex = pick[label]
                if tag == 'toi2954' and label == 'SPOC sb duration slope': ex = ''
                r = [o for o in out if o['quantity'] == q and o['product'] == p and o['variant'] == v and o.get('excluded_sectors', '') == ex][0]
                zl = abs(r['z'])
            g, t1, t2 = after_selection(zl, ntr, df, sc, sc2)
            out.append(dict(quantity='selection', product='', variant='', estimator=label, unit='sigma', n=ntr, z=round(zl, 3),
                            note=f'after {ntr} independent trials: Gaussian {g:.2f}; Student-t df {df:.2f} scale {sc:.3f}: {t1:.2f}; '
                                 f'same shape with the 2-sigma point at 2 (scale {sc2:.3f}): {t2:.2f}',
                            sigma_gauss=round(g, 2), sigma_t=round(t1, 2), sigma_t_2sig=round(t2, 2)))
        k2 = list(dict.fromkeys(k for o in out for k in o))
        with open(os.path.join(ROOT, 'data', f'trend_{tic}.csv'), 'w', newline='') as fh:
            fh.write(f'# {NAME[tag]} (TIC {tic}): weighted linear trends against decimal year of the per-sector values in data/sectors_{tic}.csv '
                     '(slope per yr, errors scaled by sqrt(chi2/dof) when > 1, intercept at the weighted mean epoch x0, const = weighted mean); '
                     'quantity=selection rows: significance after the stated number of independent trials for Gaussian tails and for the Student-t '
                     'fitted to data/screen_null_injected_zb.csv. Written by scripts/chord_fits/make_tables.py.\n')
            w = csv.DictWriter(fh, fieldnames=k2); w.writeheader(); w.writerows(out)
        print(tag, len(rows), 'sector rows,', len(out), 'trend rows')


if __name__ == '__main__':
    main()
