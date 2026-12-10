#!/usr/bin/env python3
"""Reproduce the PSAR MHA dose from JP Bekker's MATLAB script (ReadableMHACalcs.m).

The script is parsed, not transcribed: every compartment ODE, initial value, leak and decay constant comes
from the .m file. Each mass-chain section becomes a linear system dN/dt = A N solved by matrix exponential
at the script's 10-hour output times. The cell inventories the script exports are turned into a release
rate with the cell leak (the systems pit holds nothing up), then into a dose rate with chi/Q, the ICRP-23
breathing volume and FGR-11 coefficients.
"""
import math
import re
import sys

import numpy as np
import pandas as pd
import sympy as sp
from scipy.linalg import expm

HOUR_S = 3600.0


def parse(path: str):
    env: dict = {'DecayConstantHr': lambda hl: math.log(2) / (hl / 3600.0),
                 'LeakConstant': lambda amount, hrs: -math.log(1 - amount) / hrs, 'log': math.log}
    builtins = set(env)
    section = 'pre'
    sym_rhs: dict[str, str] = {}
    cond_val = None
    comps: dict[str, dict] = {}       # key section:name -> {rhs, n0, section}
    out_vars: dict[str, str] = {}     # matlab var -> compartment name (within section)
    outputs: list[tuple[str, str, dict]] = []  # (section, compartment, env snapshot)
    for raw in open(path, encoding='utf-8', errors='replace'):
        line = raw.rstrip('\r\n')
        m = re.match(r'^\s*%\s*(\d{2,3})\b', line)
        if m:
            section = m.group(1)
            continue
        if re.match(r'^\s*%\s*Tritium', line):
            section = 'tritium'
            continue
        line = line.split('%')[0].strip()
        if not line or line.startswith('syms') or line.startswith('times') or line.startswith('out =') \
                or line.startswith('out = times') or line.startswith('DecayConstantHr =') \
                or line.startswith('LeakConstant ='):
            continue
        if line.startswith('writematrix'):
            continue
        if line.startswith('clearvars'):
            keep = set(line.replace(';', '').split()[2:]) | builtins
            for k in list(env):
                if k not in keep:
                    del env[k]
            continue
        m = re.match(r'^(\w+)\s*=\s*diff\(N,t\)\s*==\s*(.+?);?$', line)
        if m:
            sym_rhs[m.group(1)] = m.group(2)
            continue
        m = re.match(r'^cond\s*=\s*N\(0\)\s*==\s*(.+?);?$', line)
        if m:
            cond_val = float(eval(m.group(1), {}, env))
            continue
        m = re.match(r'^(N_\w+)\(t\)\s*=\s*dsolve\((\w+),cond\);?$', line)
        if m:
            comps[f'{section}:{m.group(1)}'] = {'rhs': sym_rhs[m.group(2)], 'n0': cond_val, 'section': section,
                                                'env': dict(env)}
            continue
        m = re.match(r'^(\w+)\s*=\s*(N_\w+)\(times\);?$', line)
        if m:
            out_vars[m.group(1)] = m.group(2)
            continue
        m = re.match(r'^(out\w*)\s*=\s*\[(.+)\];?$', line)
        if m:
            if m.group(1) == 'out':
                continue
            for v in m.group(2).split(';'):
                outputs.append((section, out_vars[v.strip()], dict(env)))
            out_vars = {}
            continue
        m = re.match(r'^(out\w*)\s*=\s*(\w+);?$', line)  # outTri = Trix
        if m and m.group(2) in out_vars:
            outputs.append((section, out_vars[m.group(2)], dict(env)))
            continue
        if re.match(r'^(out\w*)\s*=\s*double', line):
            continue
        m = re.match(r'^(\w+)\s*=\s*(.+?);?$', line)
        if m:
            env[m.group(1)] = float(eval(m.group(2), {}, env))
            continue
        raise ValueError(f'unparsed line: {raw!r}')
    return comps, outputs


ELEMENT = {'Te': 'te', 'I': 'i', 'Xe': 'xe', 'Kr': 'kr', 'Br': 'br', 'Rb': 'rb', 'Sr': 'sr', 'Y': 'y', 'Cs': 'cs'}


def nuclide_of(section: str, comp: str) -> tuple[str, str]:
    """ (nuclide name, decay-constant variable) of a compartment such as N_TemC in section 131 """
    if section == 'tritium':
        return 'h-3', 'DecayTritium'
    m = re.match(r'^N_(Te|Xe|Kr|Br|Rb|Sr|Cs|I|Y)(m?)([ECR])$', comp)
    el, meta, _ = m.groups()
    return f'{ELEMENT[el]}-{section}{meta}', f'Decay{el}{meta}'


def solve(comps: dict, times_h: np.ndarray) -> dict[str, np.ndarray]:
    """ Compartment inventories [atoms] at times_h, per section """
    result = {}
    for section in dict.fromkeys(c['section'] for c in comps.values()):
        keys = [k for k, c in comps.items() if c['section'] == section]
        names = [k.split(':')[1] for k in keys]
        syms = {n: sp.Symbol(n) for n in names}
        a = np.zeros((len(keys), len(keys)))
        for i, k in enumerate(keys):
            c = comps[k]
            local = {**{p: sp.Float(v) for p, v in c['env'].items() if isinstance(v, float)}, **syms,
                     'N': syms[names[i]]}
            expr = sp.expand(sp.sympify(c['rhs'], locals=local))
            for j, n in enumerate(names):
                a[i, j] = float(expr.coeff(syms[n]))
            assert expr.free_symbols <= set(syms.values()), (k, expr.free_symbols)
        n0 = np.array([comps[k]['n0'] for k in keys])
        x = np.array([expm(a * t) @ n0 for t in times_h])
        for j, n in enumerate(names):
            result[f'{section}:{n}'] = x[:, j]
    return result


def main(argv):
    path = argv[0]
    comps, outputs = parse(path)
    times_h = np.arange(0, 1441, 10.0)
    inv = solve(comps, times_h)
    cell = {}
    lam_s = {}
    for section, comp, env in outputs:
        nuc, dvar = nuclide_of(section, comp)
        cell[nuc] = inv[f'{section}:{comp}']
        lam_s[nuc] = env[dvar] / HOUR_S
    leak_cell_s = comps[next(iter(comps))]['env']['LeakCell'] / HOUR_S
    df = pd.DataFrame(cell, index=times_h)
    df.index.name = 't [h]'
    df.to_csv(argv[1] if len(argv) > 1 else 'jp_cell_atoms.csv')
    initial = {nuclide_of(c['section'], k.split(':')[1])[0]: c['n0'] for k, c in comps.items()
               if k.endswith('E') and c['n0']}
    print(f'{len(comps)} compartments, {len(outputs)} exported cell inventories; LeakCell = {leak_cell_s * 86400:.4%}/d')
    return df, lam_s, leak_cell_s, initial


if __name__ == '__main__':
    main(sys.argv[1:])
