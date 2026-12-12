#!/usr/bin/env python3
"""Time-mesh refinement of the Te-I chains (A = 131-135) of the MSRR MHA, outside ORIGEN.

Box A (enclosure) is solved exactly; Box B (cell) is fed, as in LeakyBox, with the endpoint (trapezoid) average of
the Box A outflow over each step and solved exactly within the step; the dose integrates the Box B release by
trapezoid on the output grid, as the pipeline does. The reference solves the coupled A+B system continuously on a
fine grid. Half-lives and the initial inventory are ORIGEN's (the MHA F71 position); branching fractions are ENSDF values
typed in here. Rates: PSAR Rev 2 Table 13.1-2 (enclosure Te/I 0.001 %/d, Xe 0.01 %/d; cell 1 %/d); Sb stays in Box A.

At the pipeline's 12 h step the emulation reproduces the ORIGEN per-nuclide doses of `paper_mha_attribution.csv`
within 0.01 % for I-131, Te-132, I-132 and Xe-133 and within 0.3 % for the smaller terms, which checks the
branching data. The per-nuclide 60-day doses at each step go to
`paper_te_i_mesh.csv` in the driver's run directory ("<step> exact-B": the exact Box B on that grid, which isolates
the trapezoid error of the dose integration from the feed-averaging error).

Usage:  python -m leaky_box_origen.paper.te_i_mesh        (about 30 s; reads the F71 with obiwan, runs no ORIGEN)
"""
import sys
import warnings

import numpy as np
import pandas as pd
from scipy.linalg import expm

warnings.filterwarnings('ignore')
from leaky_box_origen.paper import psar_numbers as pn  # noqa: E402

DAY = 86400.0
NUC = ['sb-131', 'te-131m', 'te-131', 'i-131', 'xe-131m',
       'sb-132', 'sb-132m', 'te-132', 'i-132m', 'i-132',
       'te-133m', 'te-133', 'i-133', 'xe-133m', 'xe-133',
       'te-134', 'i-134m', 'i-134',
       'te-135', 'i-135', 'xe-135m', 'xe-135']
# parent -> {daughter: branching fraction} (daughters outside NUC are stable or leave the system)
BR = {'sb-131': {'te-131m': 0.10, 'te-131': 0.90}, 'te-131m': {'te-131': 0.259, 'i-131': 0.741},
      'te-131': {'i-131': 1.0}, 'i-131': {'xe-131m': 0.0109},
      'sb-132': {'te-132': 1.0}, 'sb-132m': {'te-132': 1.0}, 'te-132': {'i-132': 1.0}, 'i-132m': {'i-132': 0.86},
      'te-133m': {'te-133': 0.175, 'i-133': 0.825}, 'te-133': {'i-133': 1.0},
      'i-133': {'xe-133m': 0.029, 'xe-133': 0.971}, 'xe-133m': {'xe-133': 1.0},
      'te-134': {'i-134': 1.0}, 'i-134m': {'i-134': 0.977},
      'te-135': {'i-135': 1.0}, 'i-135': {'xe-135m': 0.154, 'xe-135': 0.846}, 'xe-135m': {'xe-135': 0.994}}
EPS_A = {'te': pn.drv.MHA_OTHER_RATE_S, 'i': pn.drv.MHA_OTHER_RATE_S, 'xe': pn.drv.MHA_NOBLE_RATE_S, 'sb': 0.0}
EPS_B = {'te': pn.drv.MHA_CELL_RATE_S, 'i': pn.drv.MHA_CELL_RATE_S, 'xe': pn.drv.MHA_CELL_RATE_S, 'sb': 0.0}
HORIZON = 60.0 * DAY

atoms, _, lam_all = pn.f71_activity_and_lambda(pn.case_position(pn.MHA['f71_time_s']))
n = len(NUC)
idx = {k: i for i, k in enumerate(NUC)}
lam = np.array([lam_all[k] for k in NUC])
D = -np.diag(lam)
for p, ds in BR.items():
    for d, f in ds.items():
        D[idx[d], idx[p]] += f * lam[idx[p]]
ea = np.array([EPS_A[k.split('-')[0]] for k in NUC])
eb = np.array([EPS_B[k.split('-')[0]] for k in NUC])
MA, MB = D - np.diag(ea), D - np.diag(eb)
N0 = np.array([atoms.get(k, 0.0) for k in NUC])
INH, SUB = pn.DCF_SETS['fgr11_fgr12']


_cache = {}


def ex(m, h, tag):
    key = (tag, round(h, 3))
    if key not in _cache:
        _cache[key] = expm(m * h)
    return _cache[key]


def frame(times, nb):
    """ release rate [Bq/s] of the Box B leak at the output times, in the pipeline's frame layout """
    q = nb * eb * lam
    df = pd.DataFrame(q, columns=NUC)
    df.insert(0, 'time [d]', times / DAY)
    df.insert(0, 'time [s]', times)
    return df


def per_nuclide(df):
    return pd.Series({k: pn.dose_mrem(df[['time [s]', k]], pn.MHA, {k: INH[k]} if k in INH else {},
                                      {k: SUB[k]} if k in SUB else {}) for k in NUC if k in INH or k in SUB})


def grid(dt_d):
    t = [0.0, 0.01] + list(np.arange(0.01 + dt_d, 60.0 - 1e-9, dt_d)) + [60.0]
    return np.array(sorted(set(np.round(t, 9)))) * DAY


def stepped(dt_d):
    """ the pipeline scheme: endpoint-averaged feed into B over each step """
    t = grid(dt_d)
    na, nb = N0.copy(), np.zeros(n)
    out = [nb.copy()]
    aug = np.zeros((n + 1, n + 1))
    for t0, t1 in zip(t, t[1:]):
        h = t1 - t0
        na1 = ex(MA, h, 'A') @ na
        aug[:n, :n] = MB
        aug[:n, n] = ea * 0.5 * (na + na1)
        nb = (expm(aug * h) @ np.append(nb, 1.0))[:n]  # feed differs per step
        na = na1
        out.append(nb.copy())
    return frame(t, np.array(out))


def exact(dt_d):
    """ continuous coupled A+B solution, sampled on a grid of step dt_d (dose by trapezoid on that grid) """
    t = grid(dt_d)
    m = np.zeros((2 * n, 2 * n))
    m[:n, :n], m[n:, n:], m[n:, :n] = MA, MB, np.diag(ea)
    x, out = np.append(N0, np.zeros(n)), [np.zeros(n)]
    for t0, t1 in zip(t, t[1:]):
        x = ex(m, t1 - t0, 'AB') @ x
        out.append(x[n:].copy())
    return frame(t, np.array(out))


def main():
    ref = per_nuclide(exact(0.002))   # 2.9 min grid: converged reference
    rows = {'exact (ref)': ref}
    for dt in (1.0, 0.5, 0.25, 0.125, 1 / 24, 1 / 96):
        label = f'{dt * 24:g} h'
        rows[label] = per_nuclide(stepped(dt))
        rows[f'{label} exact-B'] = per_nuclide(exact(dt))
    tab = pd.DataFrame(rows).fillna(0.0)
    tab.loc['TOTAL A=131-135'] = tab.sum()
    tab.to_csv(f'{pn.RUN_DIR}/paper_te_i_mesh.csv', index_label='nuclide')
    keys = ['i-131', 'te-132', 'i-132', 'i-133', 'xe-133', 'te-131m', 'i-135', 'xe-135', 'te-131', 'i-134',
            'te-133m', 'te-134', 'TOTAL A=131-135']
    pd.set_option('display.width', 250)
    print(tab.loc[keys, ['exact (ref)'] + [c for c in tab.columns if c.endswith(' h')]].to_string(
        float_format=lambda v: f'{v:.4f}'))
    print('\nrelative to exact [%], stepped scheme | exact Box B with trapezoid on the same grid:')
    for c in [c for c in tab.columns if c.endswith(' h')]:
        s = 100 * (tab.loc[keys, c] / tab.loc[keys, 'exact (ref)'] - 1)
        e = 100 * (tab.loc[keys, f'{c} exact-B'] / tab.loc[keys, 'exact (ref)'] - 1)
        print(f'{c:>6s}: ' + '  '.join(f'{k}:{a:+.3f}|{b:+.3f}' for k, a, b in zip(keys, s, e)
                                     if k in ('i-131', 'te-132', 'i-132', 'i-133', 'te-131m', 'TOTAL A=131-135')))
    att = pd.read_csv(f'{pn.RUN_DIR}/paper_mha_attribution.csv', index_col=0)['boxB_fgr11_fgr12']
    print('\npipeline (ORIGEN, 12 h) vs this emulation at 12 h:')
    for k in keys[:-1]:
        print(f'  {k:8s} ORIGEN {att.get(k, float("nan")):9.4f}   emulation {tab.loc[k, "12 h"]:9.4f}')


if __name__ == '__main__':
    sys.exit(main())
