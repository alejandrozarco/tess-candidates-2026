"""Null tail of the impact-parameter screen and selection-corrected significances.

Input: data/screen_null_injected_zb.csv (z of the 277 injected constant-b copies).
Fits a Gaussian and a Student-t (symmetrised, centre 0) to the null z values and converts
local significances to significances after 271 independent trials.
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


print('object, local z: significance after 271 trials for ' + ', '.join(models))
for obj, zl in [('TOI-421 c', 4.5), ('LHS 475 b', 3.7), ('LHS 475 b', 4.4)]:
    out = [sigma(1 - (1 - f(zl)) ** NTR) for f in models.values()]
    print(f'{obj}, {zl}: ' + ', '.join(f'{x:.2f}' for x in out))
