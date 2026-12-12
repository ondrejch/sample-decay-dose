#!/usr/bin/env python3
"""Numbers of the MSRR applications (Part II) of the leaky-box paper, from the existing PSAR runs.

Reads the driver's run directory (`drv.RUN_DIR`, now `run_2026-12-02/`: the EOL and MHA runs of
`msrr_psar_eol/run_psar_eol_leaky_box.py` and the `msrr_psar_eol.f71` inventory) with obiwan; it runs no ORIGEN
case. Sections, each printing what the paper quotes:

  totals          60-day MHA and 90-day EOL doses of the runs, integrated from t = 0
  attribution     per-nuclide 60-day MHA doses of the reactor-cell leak (Box B), with FGR-11 + FGR-12, with
                  FGR-11 alone, and with FGR-11 class D + FGR-11 submersion (the PSAR calculation's choice), and
                  their restriction to the PSAR mass chains
  two-hour        2-hour doses of the 90-day EOL case, integrated over the Box B and Box C sub-run positions
  positions       dose-driver activities at F71 positions 2 (one year) and 6 (five years, both cases) and the
                  share-weighted dose change of a one-year inventory
  enclosure-rate  MHA dose against the enclosure leak rates, from parent-free compartment chains, for the full
                  inventory and the PSAR chains
  psar-inventory  PSAR Rev 2 Table 13.1-3 initial activities against the MHA F71 inventory, and the 12-chain
                  class-D dose scaled nuclide by nuclide to the PSAR inventory
  daughters       bound on the Cs, Rb and Sr daughters that the PSAR chains transport and this model retains
  hand-check      analytic two-compartment I-131 dose, with I-131 bred from Te-131m and the A = 131 precursors
  iodine-vapour   EOL and MHA doses with the ICRP-72 elemental iodine vapour coefficients
  tritium         ORIGEN tritium of the FLiBe-U salt against the PSAR Sec. 11.1.1 production (1.5 Ci per MWd),
                  and its dose in each scenario
  dose-history    cumulative public dose against time, total and the five largest nuclides, for both scenarios
                  (`paper_dose_history_<case>.csv` and `figs/leaky_boxes_dose_history_public.png`)

The numbers also go to `paper_numbers_psar.json` and the attribution to `paper_mha_attribution.csv` in the run
directory.

Usage:  python -m leaky_box_origen.paper.psar_numbers [section ...]      (default: all sections)
"""
import functools
import json
import math
import os
import re
import sys
import warnings

import json5
import numpy as np
import pandas as pd
from scipy.linalg import expm

from leaky_box_origen.LeakyBox import (
    BREATHING_RATE_M3_S, ICRP72_IODINE_VAPOUR_CSV, LEAKY_BOX_DATA_DIR, LEAKY_BOX_ORIGEN_DIR,
    _activity_timeseries_per_nuclide_from_box_json, _element_of, _find_case_f71, _inventory_to_release_rate,
    _load_dcf_csv, _load_dcf_immersion_csv, _out_name, _removal_rate_from_run, _resolve_input_file,
    _step_activity_from_f71, _step_case_dirs, _with_empty_start, chi_q_schedule_rg145_400m, compute_dose_timeseries,
)
from leaky_box_origen.msrr_psar_eol import run_psar_eol_leaky_box as drv
from sample_decay_dose.utils import get_burned_nuclide_atom_dens, get_burned_nuclide_data, get_f71_positions_index

DAY_S = 86400.0
MREM_PER_SV = 1.0e5
RUN_DIR = drv.RUN_DIR
MHA = drv.CASES['mha']
EOL = drv.CASES['eol']
# PSAR Sec. 13.1.1 follows the Te-I-Xe-Cs chains A = 131-135, 137 and the Br-Kr-Rb-Sr chains A = 85, 87-91.
PSAR_CHAINS = frozenset((131, 132, 133, 134, 135, 137, 85, 87, 88, 89, 90, 91))
PSAR_MHA_MREM = drv.MHA_DOSE_MREM
# Short-lived daughters carry the holdup of the parent that regenerates them in each box.
PARENT_OF = {'i-132': 'te-132', 'te-127': 'te-127m', 'te-129': 'te-129m', 'te-131': 'te-131m'}
NOBLE = ('ar', 'kr', 'xe')
# Atomic numbers along the beta-decay chains of the liberated elements.
Z_OF = {'br': 35, 'kr': 36, 'rb': 37, 'sr': 38, 'y': 39, 'sb': 51, 'te': 52, 'i': 53, 'xe': 54, 'cs': 55, 'ba': 56}
SYMBOL_OF = {z: s for s, z in Z_OF.items()}

results: dict = {}
_release_cache: dict = {}


def _dcf(name: str) -> dict[str, float]:
    path = _resolve_input_file(name, LEAKY_BOX_DATA_DIR)
    return _load_dcf_immersion_csv(path) if 'submersion' in name or 'immersion' in name else _load_dcf_csv(path)


INH_FGR11 = _dcf(drv.FGR11_INHAL)
INH_FGR11_CLASS_D = _dcf(drv.FGR11_INHAL_CLASS_D)
SUB_FGR11 = _dcf(drv.FGR11_SUBMERSION)
SUB_FGR12 = _dcf(drv.FGR12_SUBMERSION)
INH_ICRP72 = _dcf(drv.ICRP72_INHAL)
IMM_ICRP72 = _dcf(drv.ICRP72_IMMERSION)
IODINE_VAPOUR = _dcf(ICRP72_IODINE_VAPOUR_CSV)
DCF_SETS = {'fgr11_fgr12': (INH_FGR11, SUB_FGR12), 'fgr11': (INH_FGR11, SUB_FGR11),
            'fgr11_class_d': (INH_FGR11_CLASS_D, SUB_FGR11), 'icrp72': (INH_ICRP72, IMM_ICRP72)}
MHA_TAGS = ('fgr11_fgr12', 'fgr11', 'fgr11_class_d')


def _mass_number(nuclide: str) -> int:
    return int(re.sub(r'\D', '', nuclide.split('-')[1]))


def _nuclide_cols(df: pd.DataFrame) -> list[str]:
    return [c for c in df.columns if c not in ('time [s]', 'time [d]')]


def _chi_q(case: dict):
    return case['chi_q'] if case['chi_q'] is not None else chi_q_schedule_rg145_400m()


def _breathing(case: dict) -> float:
    return case['breathing_m3_s'] if case['breathing_m3_s'] is not None else BREATHING_RATE_M3_S


def release(case: dict, box: str, rate: float | dict | None = None) -> pd.DataFrame:
    """ Whole-inventory release rate [Bq/s] of a box: its own removal rates from the run unless `rate` is given """
    key = (case['out_prefix'], box, tuple(sorted(rate.items())) if isinstance(rate, dict) else rate)
    if key in _release_cache:
        return _release_cache[key].copy()
    case_prefix = {'boxB': 'box_B', 'boxC': 'box_C'}[box]
    box_json = os.path.join(RUN_DIR, _out_name(case['out_prefix'], box, '.json5'))
    act = _with_empty_start(_activity_timeseries_per_nuclide_from_box_json(
        box_json, case_prefix, run_prefix=case['out_prefix']), case_prefix)
    if rate is None:
        rate = _removal_rate_from_run(box_json, case_prefix, case['out_prefix'])
    rel = _inventory_to_release_rate(act, rate, case['released_elements'])
    cols = _nuclide_cols(rel)
    rel[cols] = rel[cols] * drv.SALT_VOLUME_CM3
    _release_cache[key] = rel
    return rel.copy()


def dose_mrem(rel: pd.DataFrame, case: dict, inh: dict, sub: dict, until_s: float | None = None) -> float:
    """ Cumulative dose [mrem] of a release frame at its last row, or at `until_s` (release linear in between) """
    if until_s is not None and until_s not in set(rel['time [s]']):
        t = rel['time [s]'].to_numpy(dtype=float)
        row = {c: float(np.interp(until_s, t, rel[c].to_numpy(dtype=float))) for c in rel.columns}
        rel = pd.concat([rel, pd.DataFrame([row])], ignore_index=True).sort_values('time [s]')
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        out = compute_dose_timeseries(rel, inh, _chi_q(case), _breathing(case), sub, max_missing_dcf_fraction=None)
    if until_s is not None:
        out = out[out['time [s]'] <= until_s]
    return float(out['dose [rem]'].iloc[-1]) * 1000.0


def per_nuclide_mrem(rel: pd.DataFrame, case: dict, inh: dict, sub: dict) -> pd.Series:
    """ Single-nuclide doses [mrem]; the dose is linear in each nuclide's release, so they add to the total """
    doses = {}
    for n in _nuclide_cols(rel):
        if n in inh or n in sub:
            one = rel[['time [s]', n]]
            doses[n] = dose_mrem(one, case, {n: inh[n]} if n in inh else {}, {n: sub[n]} if n in sub else {})
    return pd.Series(doses).sort_values(ascending=False)


@functools.cache
def case_position(f71_time_s: float) -> int:
    """ F71 position whose time is a case's f71_time_s (the MHA and EOL cases both start at the end of year 5) """
    index = get_f71_positions_index(drv.F71_PATH)
    return next(pos for pos, info in index.items() if math.isclose(float(info['time']), f71_time_s, rel_tol=1e-4))


def f71_activity_and_lambda(position: int) -> tuple[dict[str, float], dict[str, float], dict[str, float]]:
    """ Whole-inventory atoms, activities [Bq] and decay constants [1/s] at an F71 position (1 cm^3 normalization) """
    atoms = {n: v * 1.0e24 for n, v in get_burned_nuclide_atom_dens(drv.F71_PATH, position).items()}
    becq = get_burned_nuclide_data(drv.F71_PATH, position, f71units='becq')
    lam = {n: becq[n] / atoms[n] for n in becq if atoms.get(n, 0.0) > 0.0}
    return atoms, becq, lam


def chain_release_fraction(lam: float, eps_a: float, eps_b: float, horizon_s: float) -> float:
    """ Activity released from Box B over the horizon per initial Box A atom [Bq s], two-box parent-free chain """
    m = np.zeros((3, 3))
    m[0, 0] = -(lam + eps_a)
    m[1, 0], m[1, 1] = eps_a, -(lam + eps_b)
    m[2, 1] = eps_b * lam
    return float((expm(m * horizon_s) @ np.array([1.0, 0.0, 0.0]))[2])


def mha_rates(element: str) -> tuple[float, float]:
    """ PSAR Table 13.1-2 enclosure rate of an element and the 1 %/d cell rate [1/s] """
    eps_a = drv.MHA_NOBLE_RATE_S if element in NOBLE else drv.MHA_OTHER_RATE_S
    return eps_a, drv.MHA_CELL_RATE_S


# ------------------------------------------------------------------------------------------------------------------

def section_totals() -> None:
    for name, case, box, tag in (('mha', MHA, 'boxB', 'fgr11_fgr12'), ('mha', MHA, 'boxB', 'fgr11'),
                                 ('eol_boxB', EOL, 'boxB', 'icrp72'), ('eol_boxB', EOL, 'boxB', 'fgr11')):
        rel = release(case, box)
        d = dose_mrem(rel, case, *DCF_SETS[tag])
        results[f'{name}_{tag}_mrem'] = d
        print(f'{name:9s} {tag:12s} {d:12.4f} mrem')
    for tag in ('icrp72', 'fgr11'):
        rel = release(EOL, 'boxC', rate=EOL['box_c_rate_s'])
        d = dose_mrem(rel, EOL, *DCF_SETS[tag])
        results[f'eol_boxC_surrogate_{tag}_mrem'] = d
        print(f'eol_boxC  {tag:12s} {d:12.4f} mrem (surrogate eps_B * A_C), '
              f'{100.0 * d / results[f"eol_boxB_{tag}_mrem"]:.3f} % of Box B')


def section_attribution() -> pd.DataFrame:
    rel = release(MHA, 'boxB')
    table = {f'boxB_{tag}': per_nuclide_mrem(rel, MHA, *DCF_SETS[tag]) for tag in MHA_TAGS}
    df = pd.DataFrame(table).fillna(0.0).sort_values('boxB_fgr11_fgr12', ascending=False)
    df['psar_chain'] = [_mass_number(n) in PSAR_CHAINS for n in df.index]
    df.index.name = 'nuclide'
    df.to_csv(os.path.join(RUN_DIR, 'paper_mha_attribution.csv'))
    print(df.head(12).to_string(float_format=lambda v: f'{v:.4f}'))
    cols = [f'boxB_{tag}' for tag in MHA_TAGS]
    top = df.index[:11]  # the eleven rows of the paper's attribution table
    rows = {'all others': df.loc[~df.index.isin(top), cols].sum(), 'total': df[cols].sum(),
            'PSAR chains': df.loc[df['psar_chain'], cols].sum(), 'outside chains': df.loc[~df['psar_chain'], cols].sum()}
    summary = pd.DataFrame(rows).T
    print(summary.to_string(float_format=lambda v: f'{v:.4f}'))
    te = df.loc[[n for n in df.index if n.startswith('te-')], 'boxB_fgr11_fgr12'].sum()
    total = summary.loc['total', 'boxB_fgr11_fgr12']
    print(f'tellurium in the cell leak: {te:.4f} mrem, {100.0 * te / total:.2f} %')
    results.update({'mha_attribution_totals': summary.to_dict(orient='index'), 'mha_tellurium_mrem': te})
    return df


def section_two_hour() -> None:
    """ D_2h of the 90-day EOL case from the sub-run positions of Box A steps 2 (0 to 0.01 d) and 3 (to 0.51 d) """
    for box, case_prefix in (('boxB', 'box_B'), ('boxC', 'box_C')):
        with open(os.path.join(RUN_DIR, _out_name(EOL['out_prefix'], box, '.json5'))) as f:
            step_end = {int(k): float(v['time']) for k, v in json5.load(f).items()}
        rows: dict[float, dict] = {}
        for step in (2, 3):
            case_dirs = _step_case_dirs(case_prefix, step, EOL['out_prefix'])
            f71 = _find_case_f71(case_dirs, search_roots=[RUN_DIR])
            if f71 is None:
                raise FileNotFoundError(f'No F71 found for {case_prefix} step {step:04d}; searched {case_dirs} '
                                        f'under {RUN_DIR}')
            index = get_f71_positions_index(f71)
            # F71 times count from the start of each sub-run; the box json holds the absolute end time.
            last = max(float(info['time']) for info in index.values())
            for pos, info in index.items():
                rows[step_end[step] - last + float(info['time'])] = _step_activity_from_f71(f71, pos)
        act = pd.DataFrame([{'time [s]': t, 'time [d]': t / DAY_S, **a} for t, a in sorted(rows.items())]).fillna(0.0)
        rate = EOL['box_B_leak_rate']  # eps_B: the Box B leak, and the journal surrogate rate for Box C
        rel = _inventory_to_release_rate(act, rate, EOL['released_elements'])
        cols = _nuclide_cols(rel)
        rel[cols] = rel[cols] * drv.SALT_VOLUME_CM3
        spacing = np.diff(rel['time [s]'].to_numpy())
        for tag in ('icrp72', 'fgr11'):
            d2h = dose_mrem(rel, EOL, *DCF_SETS[tag], until_s=7200.0) / 1000.0
            results[f'eol_{box}_{tag}_D2h_rem'] = d2h
            print(f'{box} {tag:6s} D_2h = {d2h:.3e} rem (sub-run spacing {spacing.min():.0f} to {spacing.max():.0f} s)')


def section_positions(attribution: pd.DataFrame) -> None:
    _, a2, _ = f71_activity_and_lambda(2)
    _, a6, _ = f71_activity_and_lambda(6)
    for n in ('i-131', 'i-133', 'xe-133', 'te-132', 'te-129m', 'te-127m', 'kr-85', 'i-129', 'cs-137', 'h-3'):
        print(f'{n:8s} position 6 / position 2 = {a6[n] / a2[n]:.4f}')
    shares = attribution['boxB_fgr11_fgr12']

    def weighted(doses: pd.Series, num: dict, den: dict) -> float:
        # First-order change: each nuclide's dose scales with its own source activity (daughters with the parent).
        ratio = {n: num[PARENT_OF.get(n, n)] / den[PARENT_OF.get(n, n)] for n in doses.index
                 if PARENT_OF.get(n, n) in num and PARENT_OF.get(n, n) in den}
        return 100.0 * sum(doses[n] * (r - 1.0) for n, r in ratio.items()) / doses.sum()

    # Both cases start from position 6 (five years at 1 MWth); position 2 is the one-year inventory.
    mha = weighted(shares, a2, a6)
    rel = release(EOL, 'boxB')
    eol = weighted(per_nuclide_mrem(rel, EOL, *DCF_SETS['icrp72']), a2, a6)
    results.update({'mha_dose_change_pos2_over_pos6_pct': mha, 'eol_dose_change_pos2_over_pos6_pct': eol})
    print(f'dose with position 2 (one year) instead of 6 (five years): MHA {mha:+.2f} %, EOL {eol:+.2f} %')


def section_enclosure_rate(attribution: pd.DataFrame) -> None:
    """ MHA dose when both PSAR Table 13.1-2 enclosure rates are scaled by one factor, the cell staying at 1 %/d """
    _, _, lam = f71_activity_and_lambda(case_position(MHA['f71_time_s']))
    horizon = MHA['decay_days'] * DAY_S

    def nuclide_lambda(n: str) -> float:
        return lam.get(PARENT_OF.get(n, n), lam.get(n, 0.0))

    def estimate(scale: float, chains_only: bool = False, tag: str = 'fgr11_fgr12') -> float:
        # Each contributor runs as a parent-free two-box chain with its own half-life (short-lived daughters with
        # their parent), scaled to its ORIGEN cell-leak dose at the Table 13.1-2 rates.
        doses = attribution[f'boxB_{tag}']
        doses = doses[doses > 1e-6 * doses.sum()]
        total = 0.0
        for n, d in doses.items():
            if chains_only and _mass_number(n) not in PSAR_CHAINS:
                continue
            eps_a, eps_b = mha_rates(_element_of(PARENT_OF.get(n, n)))
            lam_n = nuclide_lambda(n)
            total += d * (chain_release_fraction(lam_n, scale * eps_a, eps_b, horizon)
                          / chain_release_fraction(lam_n, eps_a, eps_b, horizon))
        return total

    run = attribution['boxB_fgr11_fgr12'].sum()
    print(f'estimate at the Table 13.1-2 rates: {estimate(1.0):.3f} mrem (run: {run:.3f} mrem)')
    for scale in (0.2, 0.5, 2.0, 5.0):
        full, chains = estimate(scale), estimate(scale, True)
        results[f'mha_enclosure_rates_x{scale:g}_mrem'] = full
        print(f'  enclosure rates x {scale:4.2f}: {full:7.2f} mrem (full), {chains:7.2f} mrem (chains)')


# PSAR Rev 2 (July 2024) Table 13.1-3, initial activity released to the enclosure [Bq]. Nuclides the table lists
# with 0 Bq (the Cs, Rb, Sr and Y chain members) are left out.
PSAR_TABLE_13_1_3_BQ = {
    'h-3': 3.92e13, 'te-131': 1.59e15, 'te-131m': 2.62e14, 'i-131': 1.77e15, 'xe-131m': 1.93e13,
    'te-132': 2.64e15, 'i-132': 2.66e15, 'i-132m': 7.44e12, 'te-133': 2.06e15, 'te-133m': 2.30e15,
    'i-133': 4.10e15, 'i-133m': 2.91e14, 'xe-133': 3.98e15, 'xe-133m': 1.18e14, 'te-134': 4.24e15,
    'i-134': 4.78e15, 'i-134m': 2.30e14, 'te-135': 2.03e15, 'i-135': 3.86e15, 'xe-135': 3.83e15,
    'xe-135m': 7.34e14, 'te-137': 2.50e14, 'i-137': 1.87e15, 'xe-137': 3.75e15, 'br-85': 7.83e14,
    'kr-85': 4.70e13, 'kr-85m': 7.86e14, 'br-88': 1.05e15, 'kr-88': 2.13e15, 'br-89': 6.57e14,
    'kr-89': 2.71e15, 'br-90': 3.36e14, 'kr-90': 2.81e15, 'br-91': 1.35e14, 'kr-91': 2.01e15,
}


# The calculation behind the published 48.66 mrem (J. Bekker's MATLAB script, lbox_JP/): its initial H-3 in atoms,
# and the 60-day dose its 10 h dose rates integrate to with its own inputs, FGR-11 class D inhalation and FGR-11
# submersion (lbox_JP/repro/mha_scenarios.py).
PSAR_SCRIPT_H3_ATOMS = 5.00e22
PSAR_SCRIPT_SAMPLED_MREM = 48.10


def section_psar_inventory(attribution: pd.DataFrame) -> None:
    """ PSAR Table 13.1-3 against the MHA F71 activities, and the 12-chain dose on the PSAR inventory """
    _, becq, lam = f71_activity_and_lambda(case_position(MHA['f71_time_s']))
    ratio = {n: bq / becq[n] for n, bq in PSAR_TABLE_13_1_3_BQ.items() if becq.get(n)}
    chain_ratios = sorted(r for n, r in ratio.items() if n != 'h-3')
    print('PSAR Table 13.1-3 / MHA F71 activity:')
    for n, r in sorted(ratio.items(), key=lambda kv: kv[1]):
        print(f'  {n:8s} {r:6.3f}')
    # The dose of a short-lived daughter follows its parent's inventory, the rest follows the nuclide's own.
    fallback = float(np.median(chain_ratios))
    doses = attribution['boxB_fgr11_class_d']
    chains = doses[[_mass_number(n) in PSAR_CHAINS for n in doses.index]]
    scaled = sum(d * ratio.get(PARENT_OF.get(n, n), ratio.get(n, fallback)) for n, d in chains.items())
    results.update({'psar_inventory_ratio_min': chain_ratios[0], 'psar_inventory_ratio_max': chain_ratios[-1],
                    'psar_inventory_ratio_i131': ratio['i-131'], 'psar_inventory_ratio_kr85': ratio['kr-85'],
                    'psar_inventory_ratio_h3': ratio['h-3'], 'mha_chains_class_d_mrem': chains.sum(),
                    'mha_chains_class_d_psar_inventory_mrem': scaled})
    print(f'chain nuclides: {chain_ratios[0]:.3f} to {chain_ratios[-1]:.3f}; Kr-85 '
          f'{ratio["kr-85"]:.2f}; H-3 {ratio["h-3"]:.2f}')
    print(f'12-chain dose, FGR-11 class D + FGR-11 submersion: {chains.sum():.3f} mrem; on the PSAR inventory '
          f'{scaled:.3f} mrem ({scaled / PSAR_MHA_MREM:.4f} of the published {PSAR_MHA_MREM} mrem)')
    # The published calculation releases H-3 at the noble-gas enclosure rate from its own initial H-3. Its H-3 term
    # replaces ours (the Table 13.1-2 "all other nuclides" rate, scaled to Table 13.1-3) in the scaled 12-chain dose.
    lam_h3 = lam['h-3']
    horizon = MHA['decay_days'] * DAY_S
    noble_over_other = (chain_release_fraction(lam_h3, drv.MHA_NOBLE_RATE_S, drv.MHA_CELL_RATE_S, horizon)
                        / chain_release_fraction(lam_h3, drv.MHA_OTHER_RATE_S, drv.MHA_CELL_RATE_S, horizon))
    h3_ours = float(doses['h-3'])
    h3_script_bq = PSAR_SCRIPT_H3_ATOMS * lam_h3
    h3_script = h3_ours * noble_over_other * h3_script_bq / becq['h-3']
    scaled_h3 = scaled - h3_ours * ratio['h-3'] + h3_script
    results.update({'mha_h3_noble_rate_mrem': h3_ours * noble_over_other, 'psar_script_h3_bq': h3_script_bq,
                    'psar_script_h3_over_table': h3_script_bq / PSAR_TABLE_13_1_3_BQ['h-3'],
                    'psar_script_h3_mrem': h3_script, 'mha_chains_class_d_psar_inventory_h3_mrem': scaled_h3})
    print(f'H-3 at the noble-gas rate: {h3_ours * noble_over_other:.4f} mrem (ours, x {noble_over_other:.2f}); the '
          f'published calculation starts from {h3_script_bq:.3e} Bq ({h3_script_bq / PSAR_TABLE_13_1_3_BQ["h-3"]:.2f}'
          f' x Table 13.1-3) and gives {h3_script:.4f} mrem; with it the scaled 12-chain dose is {scaled_h3:.3f} mrem '
          f'({scaled_h3 / PSAR_MHA_MREM:.4f} of {PSAR_MHA_MREM}, {scaled_h3 / PSAR_SCRIPT_SAMPLED_MREM:.4f} of the '
          f'{PSAR_SCRIPT_SAMPLED_MREM} mrem its sampled dose rates integrate to)')


def section_daughters() -> None:
    """ Estimate of the Cs/Rb/Sr daughters of the liberated inventory that PSAR Eq. 13.1-2 would transport """
    atoms, _, lam = f71_activity_and_lambda(case_position(MHA['f71_time_s']))
    liberated = ('te', 'i', 'xe', 'br', 'kr')
    daughters: dict[str, float] = {}
    for n, count in atoms.items():
        ele = _element_of(n)
        a = _mass_number(n)
        if ele not in liberated or a not in PSAR_CHAINS:
            continue
        z = Z_OF[ele]
        current = f'{ele}-{a}'  # an isomer enters its chain through the ground state of its element
        while current in lam and lam[current] > 0.0 and z + 1 in SYMBOL_OF:
            z += 1
            current = f'{SYMBOL_OF[z]}-{a}'
            if SYMBOL_OF[z] in ('cs', 'rb', 'sr') and current in lam:
                daughters[current] = daughters.get(current, 0.0) + count
    chi_q, v = _chi_q(MHA), _breathing(MHA)
    horizon = MHA['decay_days'] * DAY_S
    total = 0.0
    for d, n0 in sorted(daughters.items(), key=lambda kv: -kv[1]):
        # Born at t = 0 in the enclosure and leaked at the PSAR rate of "all other nuclides".
        released_bq = n0 * chain_release_fraction(lam[d], drv.MHA_OTHER_RATE_S, drv.MHA_CELL_RATE_S, horizon)
        mrem = chi_q * (v * INH_FGR11.get(d, 0.0) + SUB_FGR12.get(d, 0.0) / DAY_S) * released_bq * MREM_PER_SV
        total += mrem
        if mrem > 1e-6:
            print(f'  {d:7s} {n0:.3e} atoms at T0 -> {mrem:.2e} mrem')
    results['daughter_estimate_mrem'] = total
    print(f'Cs/Rb/Sr daughters of the liberated inventory, placed in the enclosure at t = 0: {total:.4f} mrem')


def section_hand_check() -> None:
    """ I-131 through enclosure and cell: initial I-131 plus I-131 bred from Te-131m and the A = 131 chain """
    atoms, becq, lam = f71_activity_and_lambda(case_position(MHA['f71_time_s']))
    eps_a, eps_b = mha_rates('i')  # Te and I share the "other" enclosure rate
    lam_i, lam_te = lam['i-131'], lam['te-131m']
    # Sb-131, Sn-131 and Te-131 decay to I-131 within an hour; they enter as I-131 at t = 0.
    fast = sum(atoms.get(n, 0.0) for n in ('in-131', 'sn-131', 'sb-131', 'te-131'))
    horizon = MHA['decay_days'] * DAY_S
    # States: Te-131m in A, B; I-131 in A, B; released I-131 activity [Bq s].
    m = np.zeros((5, 5))
    for l_, off in ((lam_te, 0), (lam_i, 2)):
        m[off, off] = -(l_ + eps_a)
        m[off + 1, off], m[off + 1, off + 1] = eps_a, -(l_ + eps_b)
    for box in range(2):
        m[2 + box, box] += lam_te  # Te-131m -> I-131 in the same box (beta and IT through Te-131)
    m[4, 3] = eps_b * lam_i

    def released(n_te: float, n_i: float) -> float:
        return float((expm(m * horizon) @ np.array([n_te, 0, n_i, 0, 0.0]))[4])

    factor = _chi_q(MHA) * _breathing(MHA) * INH_FGR11['i-131'] * MREM_PER_SV
    direct = released(0.0, atoms['i-131'])
    bred = released(atoms['te-131m'], fast)
    frac = direct / becq['i-131']
    results.update({'i131_release_fraction': frac, 'i131_direct_mrem': factor * direct,
                    'i131_bred_mrem': factor * bred, 'te131m_half_life_h': math.log(2) / lam_te / 3600.0})
    print(f'I-131 A0 = {becq["i-131"]:.4e} Bq, released fraction {frac:.4e} -> {factor * direct:.3f} mrem; bred from '
          f'Te-131m ({math.log(2) / lam_te / 3600.0:.2f} h) and the fast A = 131 precursors: {factor * bred:.3f} mrem; '
          f'sum {factor * (direct + bred):.3f} mrem')


def section_iodine_vapour() -> None:
    for name, case, box, tag in (('eol_boxB', EOL, 'boxB', 'icrp72'), ('mha', MHA, 'boxB', 'fgr11_fgr12')):
        inh, sub = DCF_SETS[tag]
        vapour = {**inh, **IODINE_VAPOUR}
        rel = release(case, box)
        base, vap = dose_mrem(rel, case, inh, sub), dose_mrem(rel, case, vapour, sub)
        results.update({f'{name}_{tag}_iodine_vapour_mrem': vap})
        print(f'{name} {tag}: {base:.3f} mrem particulate iodine, {vap:.3f} mrem elemental iodine vapour '
              f'(x {vap / base:.3f})')


# PSAR Sec. 11.1.1: the FLiBe salts produce about 1.5 Ci of tritium per MWd at 1 MWth, almost all from lithium.
PSAR_TRITIUM_CI_PER_MWD = 1.5
CI_BQ = 3.7e10


def section_tritium() -> None:
    """ Tritium of the FLiBe-U run against the PSAR production rate, and its dose in each scenario.

    The deck carries the full 67LiF-28BeF2-5UF4 salt, so the F71 H-3 holds the lithium and beryllium activation as
    well as ternary fission. PSAR Sec. 11.1.1 gives about 1.5 Ci per MWd; production at that constant rate, with
    decay, is the PSAR inventory at each F71 position. The H-3 dose comes from the run; the PSAR inventory gives the
    same dose scaled by the inventory ratio, since the release fraction depends on the nuclide alone.
    """
    _, _, lam = f71_activity_and_lambda(case_position(MHA['f71_time_s']))
    lam_y = lam['h-3'] * 365.25 * DAY_S
    for name, case, box, tag in (('mha', MHA, 'boxB', 'fgr11_fgr12'), ('eol', EOL, 'boxB', 'icrp72')):
        years = case['f71_time_s'] / (365.25 * DAY_S)
        _, becq, _ = f71_activity_and_lambda(case_position(case['f71_time_s']))
        psar_bq = PSAR_TRITIUM_CI_PER_MWD * 365.25 * years * CI_BQ * (1.0 - math.exp(-lam_y * years)) / (lam_y * years)
        rel = release(case, box)
        inh, sub = DCF_SETS[tag]
        h3 = dose_mrem(rel[['time [s]', 'h-3']], case, {'h-3': inh['h-3']}, {})
        total = dose_mrem(rel, case, inh, sub)
        results.update({f'{name}_tritium_inventory_ci': becq['h-3'] / CI_BQ,
                        f'{name}_tritium_psar_inventory_ci': psar_bq / CI_BQ,
                        f'{name}_tritium_dose_mrem': h3,
                        f'{name}_tritium_dose_at_psar_inventory_mrem': h3 * psar_bq / becq['h-3']})
        print(f'{name}: ORIGEN H-3 {becq["h-3"] / CI_BQ:.0f} Ci ({becq["h-3"] / psar_bq:.2f} x the PSAR '
              f'{psar_bq / CI_BQ:.0f} Ci) gives {h3:.4f} mrem, {100.0 * h3 / total:.3f} % of {total:.2f} mrem; '
              f'the PSAR inventory would give {h3 * psar_bq / becq["h-3"]:.4f} mrem')


# The public-dose scenarios of the paper: the 90-day baseline leak scored with the ICRP-72 public set at 400 m, and
# the PSAR MHA reactor-cell leak scored with FGR-11 + FGR-12 at the 100 m site boundary.
DOSE_HISTORY_CASES = (('eol', EOL, 'boxB', 'icrp72', '90-day baseline leak, Box B release\nICRP 72 public, 400 m'),
                      ('mha', MHA, 'boxB', 'fgr11_fgr12', '60-day PSAR MHA, reactor-cell leak\nFGR 11 + FGR 12, 100 m'))
FIG_DIR = LEAKY_BOX_ORIGEN_DIR / 'journal_paper' / 'figs'
# One colour per nuclide across both panels (reference categorical order), so a nuclide keeps its colour.
NUCLIDE_COLOURS = {'i-131': '#2a78d6', 'te-129m': '#eb6834', 'te-127m': '#1baf7a', 'te-132': '#eda100',
                   'i-133': '#e87ba4', 'xe-133': '#008300', 'i-132': '#6250d6', 'i-135': '#e34948'}
LINE_STYLES = ('-', '--', '-.', ':', (0, (5, 1, 1, 1)))


def _label(nuclide: str) -> str:
    element, mass = nuclide.split('-')
    return f'{element.capitalize()}-{mass}'


def section_dose_history() -> None:
    """ Cumulative dose [mrem] against time for the total and the five largest contributors of each scenario """
    histories = {}
    for name, case, box, tag, _ in DOSE_HISTORY_CASES:
        inh, sub = DCF_SETS[tag]
        rel = release(case, box)
        final = per_nuclide_mrem(rel, case, inh, sub)
        top = list(final.index[:5])
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            total = compute_dose_timeseries(rel, inh, _chi_q(case), _breathing(case), sub, max_missing_dcf_fraction=None)
        history = pd.DataFrame({'time [d]': total['time [d]'], 'total [mrem]': total['dose [rem]'] * 1000.0})
        for n in top:
            one = compute_dose_timeseries(rel[['time [s]', n]], {n: inh[n]} if n in inh else {}, _chi_q(case),
                                          _breathing(case), {n: sub[n]} if n in sub else {},
                                          max_missing_dcf_fraction=None)
            history[f'{n} [mrem]'] = one['dose [rem]'].to_numpy() * 1000.0
        history.to_csv(os.path.join(RUN_DIR, f'paper_dose_history_{name}.csv'), index=False)
        histories[name] = (history, top)
        results[f'{name}_dose_history_final_mrem'] = {'total': float(history['total [mrem]'].iloc[-1]),
                                                      **{n: float(final[n]) for n in top}}
        print(f'{name}: total {history["total [mrem]"].iloc[-1]:.4f} mrem; top 5: '
              + ', '.join(f'{n} {final[n]:.4f}' for n in top))
    fig_dir = FIG_DIR if FIG_DIR.parent.is_dir() else RUN_DIR
    print(f'figure: {plot_dose_history(histories, str(fig_dir))}')


def plot_dose_history(histories: dict, fig_dir: str) -> str:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    ink, muted = '#0b0b0b', '#52514e'
    fig, axes = plt.subplots(1, 2, figsize=(11, 5.2))
    for ax, (name, _, _, _, title) in zip(axes, DOSE_HISTORY_CASES):
        history, top = histories[name]
        t = history['time [d]']
        ax.plot(t, history['total [mrem]'], color=ink, linewidth=2.6, label='total')
        for n, style in zip(top, LINE_STYLES):
            ax.plot(t, history[f'{n} [mrem]'], color=NUCLIDE_COLOURS.get(n, muted), linewidth=2.0, linestyle=style,
                    label=_label(n))
        final = history['total [mrem]'].iloc[-1]
        ax.annotate(f'{final:.2f} mrem', xy=(t.iloc[-1], final), xytext=(-4, 6), textcoords='offset points',
                    ha='right', va='bottom', color=ink, fontsize=9)
        ax.set_yscale('log')
        ax.set_ylim(1e-3, final * 3.0)
        ax.set_xlim(0.0, t.iloc[-1])
        ax.set_xlabel('time after the start of the release [days]', color=muted)
        ax.set_title(title, fontsize=10, color=ink)
        ax.grid(True, which='major', linestyle=':', color='#d6d5d0', linewidth=0.8)
        for spine in ('top', 'right'):
            ax.spines[spine].set_visible(False)
        ax.tick_params(colors=muted)
        ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.16), ncol=3, fontsize=8.5, frameon=False,
                  handlelength=3.0)
    axes[0].set_ylabel('cumulative effective dose [mrem]', color=muted)
    fig.tight_layout()
    os.makedirs(fig_dir, exist_ok=True)
    out = os.path.join(fig_dir, 'leaky_boxes_dose_history_public.png')
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


SECTIONS = ('totals', 'attribution', 'two-hour', 'positions', 'enclosure-rate', 'psar-inventory', 'daughters',
            'hand-check', 'iodine-vapour', 'tritium', 'dose-history')


def main(argv: list[str]) -> int:
    chosen = argv or list(SECTIONS)
    unknown = [s for s in chosen if s not in SECTIONS]
    if unknown:
        print(f'unknown section(s) {unknown}; choose from {SECTIONS}')
        return 2
    attribution = None
    for s in chosen:
        if s in ('positions', 'enclosure-rate', 'psar-inventory') and attribution is None:
            # These weight by the per-nuclide cell-leak doses; computing them here keeps them from the current run.
            print('=== attribution (needed by positions, enclosure-rate and psar-inventory)', flush=True)
            attribution = section_attribution()
        print(f'=== {s}', flush=True)
        if s == 'totals':
            section_totals()
        elif s == 'attribution':
            attribution = section_attribution()
        elif s == 'two-hour':
            section_two_hour()
        elif s == 'positions':
            section_positions(attribution)
        elif s == 'enclosure-rate':
            section_enclosure_rate(attribution)
        elif s == 'psar-inventory':
            section_psar_inventory(attribution)
        elif s == 'daughters':
            section_daughters()
        elif s == 'hand-check':
            section_hand_check()
        elif s == 'iodine-vapour':
            section_iodine_vapour()
        elif s == 'tritium':
            section_tritium()
        elif s == 'dose-history':
            section_dose_history()
    out = os.path.join(RUN_DIR, 'paper_numbers_psar.json')
    previous = {}
    if set(chosen) != set(SECTIONS) and os.path.isfile(out):  # a full run drops keys no section emits any more
        with open(out) as f:
            previous = json.load(f)
    with open(out, 'w') as f:
        json.dump({**previous, **results}, f, indent=2, default=float)
    print(f'numbers: {out}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main(sys.argv[1:]))
