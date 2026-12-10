#!/usr/bin/env python3
"""Scenarios on JP's MATLAB MHA model: his inputs, PSAR Table 13.1-1 enclosure rates, our ORIGEN inventory."""
import json
import os
import math
import sys

import numpy as np
import pandas as pd

S = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, S)
from mha_repro import nuclide_of, parse, solve  # noqa: E402

DATA = '/home/o/git/sample-decay-dose/leaky_box_origen/data/'
SV_TO_MREM = 1e5
V_M3_H = 0.958
CHI_Q = 1 / 115.6
HOUR_S = 3600.0
TIMES_H = np.arange(0, 1441, 10.0)
NOBLE = ('LeakXem', 'LeakXe', 'LeakKrm', 'LeakKr', 'LeakTritium')
OTHER = ('LeakBrm', 'LeakBr', 'LeakRbm', 'LeakRb', 'LeakSr', 'LeakY', 'LeakYm', 'LeakTem', 'LeakTe', 'LeakIm', 'LeakI',
         'LeakCs')
LIBERATED = ('te', 'i', 'xe', 'br', 'kr', 'h')
FIT_A = np.poly1d([-5.365E-19, 2.740E-15, -5.613E-12, 5.877E-09, -3.248E-06, 7.892E-04, 6.647E-03])


def leak_hr(fraction_per_day: float) -> float:
    return -math.log(1 - fraction_per_day) / 24.0


def class_d_inhalation() -> dict[str, float]:
    rows = pd.read_csv(f'{S}/fgr11_table21_rows.csv')
    rows = rows[rows['consistent'] & rows['effective'].notna()]
    out = {}
    for n, g in rows.groupby('nuclide'):
        d = g[g['form'].astype(str).str.strip().str.startswith('D')]
        out[n] = float((d if len(d) else g)['effective'].max())
    return out


def run(comps, outputs, inh, sub_h, noble=None, other=None, inventory=None):
    comps = {k: {**c, 'env': dict(c['env'])} for k, c in comps.items()}
    for c in comps.values():
        for p in NOBLE:
            if noble is not None and p in c['env']:
                c['env'][p] = leak_hr(noble)
        for p in OTHER:
            if other is not None and p in c['env']:
                c['env'][p] = leak_hr(other)
    if inventory is not None:
        for k, c in comps.items():
            name = k.split(':')[1]
            if name.endswith('E'):
                nuc = nuclide_of(c['section'], name)[0]
                if nuc.split('-')[0] in LIBERATED:
                    c['n0'] = inventory.get(nuc, 0.0)
    inv = solve(comps, TIMES_H)
    per, total = {}, np.zeros_like(TIMES_H)
    for section, comp, env in outputs:
        nuc, dvar = nuclide_of(section, comp)
        q = env[dvar] / HOUR_S * env['LeakCell'] / HOUR_S * inv[f'{section}:{comp}']   # Bq/s
        rate = CHI_Q * q * SV_TO_MREM * (inh.get(nuc, 0.0) * V_M3_H + sub_h.get(nuc, 0.0))   # mrem/h
        per[nuc] = np.trapz(rate, TIMES_H)
        total = total + rate
    return float(np.trapz(total, TIMES_H)), total, pd.Series(per).sort_values(ascending=False)


def main():
    comps, outputs = parse(f'{S}/../ReadableMHACalcs.m')
    inh_d = class_d_inhalation()
    inh_max = dict(pd.read_csv(DATA + 'dcf_fgr11_inhalation_worker.csv').values)
    sub11 = {k: v / 24.0 for k, v in pd.read_csv(DATA + 'dcf_fgr11_submersion_worker.csv').values}
    sub12 = {k: v / 24.0 for k, v in pd.read_csv(DATA + 'dcf_fgr12_submersion.csv').values}
    origen = json.load(open(f'{S}/origen_pos2_atoms.json'))
    jp_n0 = {nuclide_of(c['section'], k.split(':')[1])[0]: c['n0'] for k, c in comps.items()
             if k.endswith('E') and c['n0']}
    print('initial atoms, JP script vs ORIGEN F71 position 2 (one year, FLiBe-U):')
    for n, a in sorted(jp_n0.items(), key=lambda kv: -kv[1] * 0):
        o = origen.get(n, 0.0)
        print(f'  {n:8s} JP {a:10.3e}  ORIGEN {o:10.3e}  JP/ORIGEN {a / o if o else float("nan"):7.3f}')
    psar_noble, psar_other = 0.05e-2, 0.005e-2
    cases = [('JP script, class D + FGR-11 sub', {}, inh_d, sub11),
             ('JP script, max class + FGR-11 sub', {}, inh_max, sub11),
             ('JP script, class D + FGR-12 sub', {}, inh_d, sub12),
             ('PSAR Table 13.1-1 enclosure rates', {'noble': psar_noble, 'other': psar_other}, inh_d, sub11),
             ('ORIGEN inventory, JP rates', {'inventory': origen}, inh_d, sub11),
             ('ORIGEN inventory, PSAR rates', {'inventory': origen, 'noble': psar_noble, 'other': psar_other}, inh_d,
              sub11),
             ('ORIGEN inventory, PSAR rates, max class + FGR-12', {'inventory': origen, 'noble': psar_noble,
                                                                   'other': psar_other}, inh_max, sub12)]
    res = {}
    for label, kw, inh, sub in cases:
        d, total, per = run(comps, outputs, inh, sub, **kw)
        res[label] = per
        print(f'{label:50s} {d:8.2f} mrem   peak {total.max():.4f} mrem/h at {TIMES_H[total.argmax()]:.0f} h   '
              f'I-131 {per["i-131"]:.2f}  Te-132 {per["te-132"]:.2f}  H-3 {per["h-3"]:.3f}')
    print(f'fit a over 0-1440 h: {FIT_A.integ()(1440):.2f} mrem; trapezoid of the fit at 10 h: '
          f'{np.trapz(FIT_A(TIMES_H), TIMES_H):.2f}')
    pd.DataFrame(res).fillna(0.0).to_csv(f'{S}/mha_scenarios_per_nuclide.csv')


if __name__ == '__main__':
    main()
