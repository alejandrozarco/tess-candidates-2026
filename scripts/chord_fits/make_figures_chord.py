"""make_figures_chord.py: figures of sections 6.13-6.15 (light and dark SVG, palette of figures/make_figures.py).
Inputs: work/chord_fits/out/*.csv (scripts/chord_fits/fit_sectors.py), data/predictions_<tic>.json (recorded predictions,
drawn as open symbols with the constant alternative as a band). Output: figures/t14_104024556_*.svg,
figures/depth_t14_464328419_*.svg, figures/t14_337079474_*.svg.
usage (repository root): python scripts/chord_fits/make_figures_chord.py [wasp167 toi2954 epic202092782]"""
import os, sys, json
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
SRC = os.path.join(ROOT, 'work', 'chord_fits', 'out'); OUT = os.path.join(ROOT, 'figures')
THEMES = {
    'light': dict(surface='#fcfcfb', ink='#0b0b0b', ink2='#52514e', muted='#898781', grid='#e1e0d9', axis='#c3c2b7',
                  pts='#b9b7ae', mark='#2a78d6', mark2='#d4661f', mark3='#2f9e6a'),
    'dark': dict(surface='#1a1a19', ink='#ffffff', ink2='#c3c2b7', muted='#898781', grid='#2c2c2a', axis='#383835',
                 pts='#5a5953', mark='#3987e5', mark2='#e8813a', mark3='#43b27e'),
}
SAVE = dict(metadata={'Date': None})
K2_T14 = (2014.307, 155.31, 0.76)   # K2 C0 duration of EPIC 202092782.01, same template (vetting record; no script in this repository)


def style(ax, t):
    ax.set_facecolor(t['surface'])
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    for s in ('left', 'bottom'): ax.spines[s].set_color(t['axis'])
    ax.tick_params(colors=t['muted'], labelsize=9, length=0, which='both')
    ax.xaxis.label.set_color(t['ink2']); ax.yaxis.label.set_color(t['ink2'])
    ax.grid(color=t['grid'], linewidth=0.6); ax.set_axisbelow(True)


def title(ax, s, t): ax.set_title(s, color=t['ink'], fontsize=10, loc='left')


def save(fig, t, name):
    os.makedirs(OUT, exist_ok=True)
    fig.savefig(os.path.join(OUT, f'{name}_{t["_n"]}.svg'), facecolor=t['surface'], **SAVE); plt.close(fig)


def v2(tag, product, variant):
    fn = os.path.join(SRC, f'{tag}_{product}_{variant}.csv')
    return pd.read_csv(fn) if os.path.exists(fn) else None


def linfit(x, y, e):
    w = 1 / e ** 2; X = np.column_stack([np.ones_like(x), x - x.mean()])
    C = np.linalg.inv(X.T @ (X * w[:, None])); c = C @ (X.T @ (w * y)); return c, C, x.mean()


def series(ax, t, tag, S, est, key='T14', scale=1.0, exclude=None, line=True):
    for (product, variant, lab, col, mk, off) in S:
        d = v2(tag, product, variant)
        if d is None or f'{est}_{key}' not in d: continue
        ek = f'{est}_e{key}' if f'{est}_e{key}' in d else (f'{est}_e{key.split("_")[0]}_ppm' if key.endswith('_ppm') else f'{est}_eT14')
        y = d[f'{est}_{key}'].values / scale; e = d[ek].values / scale; x = d.year.values
        keep = np.ones(len(d), bool)
        for sx in (exclude or {}).get(product, []): keep &= d.sector.values != sx
        ax.errorbar(x[keep] + off, y[keep], e[keep], fmt=mk, color=t[col], ms=5, lw=1, capsize=2, label=lab)
        if (~keep).any():
            ax.errorbar(x[~keep] + off, y[~keep], e[~keep], fmt=mk, mfc='none', color=t[col], ms=5, lw=1, capsize=2, label=f'{lab}, excluded from the trend')
        if line and keep.sum() >= 3:
            c, C, x0 = linfit(x[keep], y[keep], e[keep]); xx = np.linspace(x.min() - 0.2, x.max() + 0.2, 50)
            ax.plot(xx, c[0] + c[1] * (xx - x0), '-', color=t[col], lw=0.8, alpha=0.7)


def predictions(ax, t, tic, key, scale=1.0, lab='recorded prediction (linear law)'):
    P = json.load(open(os.path.join(ROOT, 'data', f'predictions_{tic}.json'))); R = P['rows']
    yr = np.array([r['year'] for r in R]); v = np.array([r[key] for r in R]) / scale; e = np.array([r['e_' + key] for r in R]) / scale
    c = R[0][key + '_const'] / scale; ec = R[0]['e_' + key + '_const'] / scale
    ax.errorbar(yr, v, e, fmt='o', mfc='none', color=t['ink'], ms=6, lw=1, capsize=2, label=lab)
    x0, x1 = ax.get_xlim()[0], yr.max() + 0.3
    ax.fill_between([x0, x1], c - ec, c + ec, color=t['pts'], alpha=0.35, lw=0, label='constant alternative (weighted mean)')
    ax.set_xlim(x0, x1)


def legend(ax, t, fs=7.5): ax.legend(loc='best', fontsize=fs, frameon=False, labelcolor=t['ink2'])


def fig_wasp167(t):
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.1)); fig.patch.set_facecolor(t['surface'])
    S = [('spoc', 'native', 'SPOC 2-min', 'mark', 'o', 0.0), ('spoc', 'bin30', 'SPOC binned to 30 min', 'mark3', 's', 0.06),
         ('tspoc', 'native', 'TESS-SPOC FFI', 'mark2', 'D', -0.06), ('qlp', 'native', 'QLP FFI', 'muted', '^', 0.12)]
    series(axs[0], t, 'wasp167', S, 'sb'); predictions(axs[0], t, 104024556, 'T14_min')
    axs[0].set_ylabel(r'$T_{14}$ (min), $k$ fixed, depth scale and $b$ free'); axs[0].set_xlabel('year'); style(axs[0], t); legend(axs[0], t, 7)
    title(axs[0], 'WASP-167 b: duration per sector, template fit', t)
    S2 = [('spoc', 'native', 'SPOC 2-min', 'mark', 'o', 0.0), ('tspoc', 'native', 'TESS-SPOC FFI', 'mark2', 'D', -0.06), ('qlp', 'native', 'QLP FFI', 'muted', '^', 0.12)]
    series(axs[1], t, 'wasp167', S2, 'trap'); predictions(axs[1], t, 104024556, 'T14trap_min')
    axs[1].set_ylabel(r'$T_{14}$ (min), trapezoid'); axs[1].set_xlabel('year'); style(axs[1], t); legend(axs[1], t, 7)
    title(axs[1], 'same sectors, trapezoid (no template)', t)
    fig.tight_layout(); save(fig, t, 't14_104024556')


def fig_toi2954(t):
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.1)); fig.patch.set_facecolor(t['surface'])
    S = [('spoc', 'native', 'SPOC 2-min', 'mark', 'o', 0.0), ('qlp', 'native', 'QLP FFI', 'muted', '^', 0.05), ('tspoc', 'native', 'TESS-SPOC FFI', 'mark2', 'D', -0.05)]
    series(axs[0], t, 'toi2954', S, 'trap', key='depth_ppm', scale=1e3, exclude={'qlp': [99]})
    predictions(axs[0], t, 464328419, 'depth_trap_ppm', scale=1e3, lab='recorded prediction, SPOC law (S111-113)')
    axs[0].set_ylabel('eclipse depth, trapezoid (ppt)'); axs[0].set_xlabel('year'); style(axs[0], t); legend(axs[0], t, 6.5)
    title(axs[0], 'TOI-2954.01: depth per sector and product', t)
    series(axs[1], t, 'toi2954', S, 'trap'); predictions(axs[1], t, 464328419, 'T14trap_min', lab='recorded prediction, SPOC law')
    axs[1].set_ylabel(r'$T_{14}$ (min), trapezoid'); axs[1].set_xlabel('year'); style(axs[1], t); legend(axs[1], t, 6.5)
    title(axs[1], 'duration per sector', t)
    fig.tight_layout(); save(fig, t, 'depth_t14_464328419')


def fig_epic(t):
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.1)); fig.patch.set_facecolor(t['surface'])
    S = [('tspoc', 'native', 'TESS-SPOC FFI', 'mark2', 'D', -0.08), ('spoc', 'native', 'SPOC 2-min', 'mark', 'o', 0.0), ('qlp', 'native', 'QLP FFI', 'muted', '^', -0.16)]
    series(axs[0], t, 'epic202092782', S, 'sb')
    axs[0].errorbar([K2_T14[0]], [K2_T14[1]], [K2_T14[2]], fmt='*', color=t['ink'], ms=9, lw=1, capsize=2, label='K2 C0 (vetting record)')
    predictions(axs[0], t, 337079474, 'T14sb_min', lab='recorded prediction, TESS-SPOC law')
    axs[0].set_ylabel(r'$T_{14}$ (min), $k$ fixed, depth scale and $b$ free'); axs[0].set_xlabel('year'); style(axs[0], t); legend(axs[0], t, 6.5)
    title(axs[0], 'EPIC 202092782.01: duration per sector, template fit', t)
    series(axs[1], t, 'epic202092782', S, 'trap')
    axs[1].set_ylabel(r'$T_{14}$ (min), trapezoid'); axs[1].set_xlabel('year'); style(axs[1], t); legend(axs[1], t, 6.5)
    title(axs[1], 'TESS sectors only, trapezoid (no template)', t)
    fig.tight_layout(); save(fig, t, 't14_337079474')


FIG = dict(wasp167=fig_wasp167, toi2954=fig_toi2954, epic202092782=fig_epic)
if __name__ == '__main__':
    for name in sys.argv[1:] or FIG:
        for n, t in THEMES.items():
            t = dict(t); t['_n'] = n; FIG[name](t)
        print('figure', name)
