"""Null tail of the impact-parameter screen and selection-corrected significances.

Input: data/screen_null_injected_zb.csv (z of the 277 injected constant-b copies).
Fits a Gaussian and a Student-t (symmetrised, centre 0) to the null z values and converts
local significances to significances after a number of independent trials: 271 for the objects of the screen
(sections 6.11-6.13); 117 and 686 for the objects of sections 6.14 and 6.15, which were selected by other statistics,
for which this tail is used as a proxy.
"""
import os

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')
z = pd.read_csv(os.path.join(ROOT, 'data', 'screen_null_injected_zb.csv'), comment='#').inj_z_b.to_numpy(float)
NTR = 271

df, _, sc = stats.t.fit(np.concatenate([z, -z]), floc=0)
sc2 = sc * 2 / stats.t.ppf(1 - 0.0455 / 2, df, 0, sc)  # same shape, 95.45 % point at 2
print(f'n = {z.size}, rms = {np.sqrt(np.mean(z**2)):.3f}, |z| >= 3: {(np.abs(z) >= 3).sum()} '
      f'(Gaussian expectation {z.size * 2 * stats.norm.sf(3):.2f}), Student-t df = {df:.1f}, scale = {sc:.3f}')

models = {'Gaussian': lambda x: 2 * stats.norm.sf(abs(x)),
          'Student-t': lambda x: 2 * stats.t.sf(abs(x), df, 0, sc),
          'Student-t, 2-sigma point at 2': lambda x: 2 * stats.t.sf(abs(x), df, 0, sc2)}


def sigma(p):
    return stats.norm.isf(p / 2)


print('object, local z, trials: significance after the trials for ' + ', '.join(models))
# local z of the new objects as in the 'selection' rows of data/trend_<tic>.csv (scripts/chord_fits/make_tables.py)
for obj, zl, ntr in [('TOI-421 c', 4.5, NTR), ('LHS 475 b', 3.7, NTR), ('LHS 475 b', 4.4, NTR),
                     ('WASP-167 b, screen z_b', 7.88, NTR), ('WASP-167 b, SPOC sb duration slope', 8.414, NTR),
                     ('WASP-167 b, SPOC kb impact-parameter slope', 8.564, NTR), ('WASP-167 b, SPOC kb duration slope', 7.151, NTR),
                     ('WASP-167 b, trapezoid', 2.580, NTR),
                     ('TOI-2954.01, QLP depth slope', 11.228, 117), ('TOI-2954.01, SPOC depth slope', 4.306, 117),
                     ('TOI-2954.01, QLP sb duration slope (all sectors)', 3.175, 117),
                     ('TOI-2954.01, QLP trapezoid duration slope (all sectors)', 2.975, 117),
                     ('EPIC 202092782.01, TESS-SPOC duration slope', 3.202, 686),
                     ('EPIC 202092782.01, K2 + TESS-SPOC duration slope', 16.573, 686),
                     ('EPIC 202092782.01, K2 (Kruse et al. 2019) + TESS-SPOC duration slope', 6.506, 686)]:
    out = [sigma(-np.expm1(ntr * np.log1p(-f(zl)))) for f in models.values()]   # 1 - (1 - p)^N without underflow
    print(f'{obj}, {zl}, {ntr}: ' + ', '.join(f'{x:.2f}' for x in out))
