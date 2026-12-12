# MSRR PSAR Rev 2 — EOL isotopics (ORIGEN bounding case)

ORIGEN-AR burn that computes the end-of-life fuel isotopics for the MSRR
(1 MWth molten-salt research reactor) from the bounding assumptions in the
MSRR Preliminary Safety Analysis Report (PSAR), Rev 2 (July 2024). This is the source-term input
(Box A inventory) for the MSRR PSAR test case of the leaky-box paper.

Full distilled notes (inputs, derivation, caveats, integration): `.kb/msrr-psar-eol-origen.md`.

## Bounding case

- All fission and activation products retained, **including gases** (Kr, Xe, H-3, He):
  off-gas system not in operation → no `removal` block in the deck.
- **No UF4 addition** over the lifetime (PSAR 5-year bounding simulation).
- Constant 1 MWth, continuous critical operation.

## Inputs (all from `SMD-MSRR-dev/ACU_PSAR_REV_2.txt`; Rev 2 gives the same fuel basis)

| Quantity | Value | PSAR source |
|---|---|---|
| Fuel salt | 67LiF-28BeF2-5UF4 (mole %) | §1.2.3.2, §4.2.1.1 |
| U-235 enrichment | 19.75 % | §1.2.3.2, §4.1 |
| Li-7 enrichment | 99.99 % | §1.2.3.2 |
| UF4 mass | < 500 kg (nominal 500) | §1.2.3.2 |
| Total salt | ~1600 kg / ~550 L | §1.2.3.2, §4.2.1.1 |
| Power | 1 MWth (max licensed) | Table 4.1-1 |
| Burnup basis | **5 MW-years** continuous, off-gas off | §4.5.2.1, §4.5.2.3 |
| Neutron spectrum | thermal (graphite) | Table 4.1-1 |

Derived: 500 kg UF4 @ 19.75% = 1595 mol U = **378.8 kg U**
(U-235 = 74 050 g, U-238 = 304 700 g). 5 MW·y at 1 MWth = 1826 MWd,
so burnup ≈ **4.8 MWd/kgU** and total fissions ≈ 4.9e24.

## Burnup note (correction of the SMD-MSRR-dev HANDOFF)

The original handoff derived "5000 MWd → 13.2 MWd/kgU". That treated 5 EFPY
as 5000 MWd; 1 EFPY = 365.25 MWd, so 5 EFPY at 1 MWth is **1826 MWd →
4.8 MWd/kgU** (the PSAR's literal "5 MW-years"). The deck
(`power=[5r1.0]`, 5 annual steps) is the literal PSAR case; only the
documented derived quantities were corrected.

## Library

`t100.f33` (named in the original handoff) is not present in this SCALE 6.3.3
install. We use `pwr.rev04.orglib`, the only prebuilt thermal f33
(`$SCALE_DATA/origen_library/`), as the closest self-contained surrogate for
the thermal MSRR spectrum. See `.kb/scale-env.md`.

## Run

```bash
SCALE_BIN=/opt/scale6.3.3/bin   # already exported in this environment
$SCALE_BIN/scalerte msrr_psar_eol.inp     # from a run/scratch dir
```

Read `msrr_psar_eol.out` (per-step nuclide tables) and `msrr_psar_eol.f71`
(one case, 6 positions: initial + 5 year-ends; EOL = last position,
t = 1.57788e8 s).

## Run result (2026-12-02, full FLiBe-U salt)

The deck carries the whole 67LiF-28BeF2-5UF4 fuel salt with uranium fixed at 378.75 kg: 31,900 mol of
salt, Li-7 at 99.99 at%, 1475.85 kg in all (the PSAR's "~1600 kg" is not reproduced by its own 5 mol%
UF4 and 500 kg UF4). `run_2026-12-02/msrr_psar_eol/` ran clean. EOL (position 6) inventory, 1354
nuclides, total 1475.85 kg (mass conserved vs BOC):

| Quantity | Value |
|---|---|
| Total fissions | 4.893e24 (= 1815 MWd @ 200 MeV/f; 0.1 % below the UF4-only run, captures in the carrier take part of the 1 MW) |
| U-235 burned | 2288 g (74050 → 71762 g) |
| Pu total | 2215 g (239: 2183, 240: 28.4, 241: 3.4, 242: 0.02) |
| Am-241 | 0.214 g |
| Cm | ~1 mg (242 dominant) |
| Kr-85 | 1.64 g |
| Xe-134 / 136 | 85.3 / 71.8 g |
| H-3 | 0.346 g = 3329 Ci (Li and Be activation plus fission; 754 Ci at 1 y) |
| Cs-137 / Sr-90 / Tc-99 / I-129 | 65 / 39 / 49 / 6.0 g |

Tritium is 1.4 times the PSAR Sec. 11.1.1 production of 1.5 Ci/MWd (533 Ci at 1 y, 2388 Ci at 5 y); the
Li-6 and Be-9 cross sections are collapsed with the PWR library spectrum. The other activation products
(N-16, F-20, Li-8, He-6, O-19) have half-lives of seconds and vanish once the flux stops.

The UF4-only deck of 2026-10-22 (`run_2026-10-22/`) gave 1309 nuclides in 378.75 kg, 4.898e24 fissions
and 2.2 mg of fission H-3; its leaky-box results are kept there for comparison.

## Deck notes (SCALE 6.3.3 ORIGEN-AR)

- `lib{ file="${DATA}/origen_library/pwr.rev04.orglib" }`: bare library names
  are not searched; `${DATA}` expands to the SCALE data dir.
- `cutoffs[...]` sits at the `print` level, **not** inside `nuc{}`; with
  `rel_cutoff=no` and `cutoffs[GRAMS=0.0 CURIES=0.0]` every nuclide prints.
- `scalerte` exits 0 even on module failure — grep the `.out` for
  `***Error` / "completion code".

## Leaky-box test case (paper)

The EOL F71 (case 1, position 6, t = 1.57788e8 s) is the Box A inventory for
the 90-day leaky-box simulation driven by `run_psar_eol_leaky_box.py`:

```bash
python3 leaky_box_origen/msrr_psar_eol/run_psar_eol_leaky_box.py all eol    # sim + dose + report
python3 leaky_box_origen/msrr_psar_eol/run_psar_eol_leaky_box.py all mha    # PSAR MHA reproduction
```

The driver takes `[phase] [case]`: phase `sim | dose | report | all`, case `eol | mha`
(default `all eol`). `mha` carries out the PSAR §13.1.1 Maximum Hypothetical Accident
methodology instead: the inventory after five years at 1 MWth (the EOL f71 position), the enclosure → cell → systems pit chain as Boxes
A → B → C with per-element rates (Box A 0.01 %/day noble gases and 0.001 %/day the others, Te
included; Box B 1 %/day for all; Box C a collector), the cell leak as the release, 60-day horizon,
FGR-11 inhalation and FGR-12 air-submersion coefficients at the PSAR's constant χ/Q = 1/115.6 s/m³
(100 m, class F, 1 m/s) and the ICRP-23 0.958 m³/h breathing rate. `report` prints the Box B
horizon dose with the per-nuclide attribution and writes the dose-rate figure. Its artifacts use
the prefix `f71_psar_mha_60d` in the same run directory. The numbers the paper quotes from these
runs come from `leaky_box_origen/paper/psar_numbers.py`.

Artifacts land in `run_2026-12-02/` under prefix `f71_psar_eol_90d` (the UF4-only run of 2026-10-22 is in
`run_2026-10-22/`).

**Volume rescaling.** ORIGEN-AR built this F71 from a mass-only input
(`mat units=GRAMS`, no volume), so the total inventory is normalized into an
implicit 1 cm³. The real salt is 550 L, so the driver rescales Box A atom
densities by 1/5.5e5 and sets `volume = 5.5e5 cm³`, `density = 2.68 g/cm³` (1475.85 kg in 550 L).
The whole-inventory dose then comes from `activity_scale = 5.5e5` (salt
volume) in `compute_dose_from_box`. Without this rescale the derived Box A
volume would be ~1 cm³ and the dose wrong by ~5 orders of magnitude.

**Leak parameters (journal method).** Box A leak 1 %/day, Box B leak
0.1 %/day, Box C no removal. Leaked elements: H, He, O, N, I, Br, Ar, Kr, Xe.

**PSAR Ch. 13 consistency.** These are the journal's standard rates, *not*
the MHA rates of PSAR §13.1.1 (Rev 2 Table 13.1-2): enclosure 0.01 %/day
(noble gases) / 0.001 %/day (other nuclides), cell 1 %/day (all gases). Box A
(1 %/day) matches the cell rate; Box B (0.1 %/day) is 10× the enclosure
noble-gas rate and 100× the non-noble rate. The `mha` case below carries out
the PSAR methodology itself, with Te added to the released set and the systems
pit as the collector. MHA
reference dose: 48.66 mrem at 100 m over 60 d (FGR-11,
χ/Q = 1/115.6 s/m³). See `.kb/msrr-psar-eol-origen.md` for the full check.

### MHA result (2026-12-11 rerun at the PSAR Rev 2 rates, five-year inventory)

`mha` follows the compartment chain of PSAR §13.1.1: the reactor enclosure leaks into the reactor cell
and the cell into the systems pit. The pit holds nothing up. PSAR Eq. 13.1-3 writes the release from the
pit inventory with a rate `L_pit` it never quantifies, and the calculation behind §13.1.1 counts the pit
inventory as released (J. Bekker, 2026-12-09), so the release rate is the cell leak. Box A is the
enclosure (Ar/Kr/Xe at 0.01 %/day, H/He/O/N/I/Br/**Te** at 0.001 %/day; Rev 2 Table 13.1-2 and the Ch. 6
design leak rate of 0.01 %/day at +2 psig), Box B the cell (all ten elements at 1 %/day) and Box C the pit,
run as a collector. The source term is the inventory after five years at 1 MWth, the same f71 position as the EOL
case and the 5 MW-year maximum cumulative run of PSAR Ch. 4. Table 13.1-2's "1 MW-year" is read as operation at
1 MWth: the Table 13.1-3 inventory carries the Kr-85 of a five-year history. The horizon is 60 days. The dose
step uses FGR-11 inhalation and FGR-12 submersion, χ/Q = 1/115.6 s/m³ as a constant, and the ICRP-23 breathing
rate of 0.958 m³/h.

60-day dose at 100 m from the cell leak: **29.96 mrem** (29.9623), with FGR-11 inhalation and FGR-12
air-submersion coefficients (29.48 mrem with FGR-11 submersion, the PSAR script's choice). I-131 carries
76.1 %, Te-129m 10.7 %, Te-132 5.5 %, Te-127m 4.7 %, I-132 1.1 % and carrier-bred H-3 0.24 % (0.073 mrem);
submersion gives 2.3 % of the dose. The 12 PSAR mass chains carry 25.13 mrem. The one-year inventory
(f71 position 2) gives 29.00 mrem. The release fraction without a dose coefficient peaks at 7.32 % at
0.01 d (Xe-137, Kr-89) and is 0.03 % by 0.51 d.

The PSAR publishes 48.66 mrem from its own calculation: a MATLAB solution for mass chains 131-135, 137
and 85, 87-91, FGR-11 class D inhalation and FGR-11 submersion, the dose rate integrated over 60 days.
Scored that way (`psar_numbers.py attribution`, class-D column), our 12-chain dose is 24.47 mrem, half the
published value. The difference is the initial inventory: Rev 2 Table 13.1-3 lists activities 1.83-2.06 times
the five-year F71 activities for the chain nuclides other than I-132m (I-131 1.94, Kr-85 1.98), and scaling the
12-chain dose nuclide by nuclide to it gives 47.42 mrem, 97 % of the published value
(`psar_numbers.py psar-inventory`). The published calculation also releases H-3 at the noble-gas enclosure rate
from 8.91e13 Bq (2.27 x Table 13.1-3), an H-3 term of 0.52 mrem; with it in place of ours the scaled dose is
47.92 mrem, 98.5 % of 48.66 and 99.6 % of the 48.10 mrem its sampled dose rates integrate to. The PSAR text names
FGR-11 and FGR-12 and integrates a fitted curve; the conventions above are those of the script. No model
parameter is tuned toward the published value.

### Result (2026-12-02, FLiBe-U salt)

90-day cumulative dose at 400 m (RG 1.145, 22.2 m³/d), with the ICRP-72 public and FGR-11 worker coefficients:

| Box / basis | ICRP-72 (max F/M/S) | FGR-11 (worker) |
|---|---|---|
| Box B (physical release) | **8.13e-4 Sv (0.81 mSv)** | **9.74e-4 Sv (0.97 mSv)** |
| Box C (surrogate) | 7.15e-6 Sv | 8.56e-6 Sv |

Inhalation dominates (>99.9 %). The surrogate integrates to eps_B / lambda of the
Box B release (1.16 % for I-131) under a constant chi/Q; the RG 1.145 schedule
weights the first days, when Box C has filled less, which gives 0.88 % here. The
environmental release is the Box B leak.

Dominant contributors (ICRP-72, Box B, per-nuclide attribution):
**I-131 = 98.0 %** (short-lived, from the in-operation EOL inventory), I-133
1.4 %, H-3 0.4 % (0.33 mrem, bred in the carrier), Xe-133 0.1 %, the rest negligible. The UF4-only
run gave 81.09 mrem; the 0.24 mrem rise is the carrier tritium. I-129, Kr-85, and the Xe immersions
are small individually but set the long-time tail.

**DCF coverage note.** ICRP-72 and FGR-11 both leave 5.35 % of the Box B
release without a dose coefficient (xe-137, kr-89, br-85, i-136, xe-139; all
half-lives < 10 min), marginally above the 5 % fail-closed default, so the
driver passes `max_missing_dcf_fraction=None` (warn-only). The Box C surrogate
leaves 2.13 % uncovered. The short-lived missing nuclides' 90-day dose contribution is
negligible.

## Caveats (state with any result)

- Thermal-spectrum library data (fission yields, effective xs): order-of-
  magnitude table, not a qualification/acceptance value.
- Carrier-salt activation (Li, Be, F) is in the run; no corrosion products, impurities, or structural
  activation.
- No UF4 addition — bounding case; real EOL inventory is lower in fissile.
- EOL fuel composition per the PSAR is officially deferred to the Operating
  License Application (PSAR §4.2.1.1). This run is an estimate.

## References

- `SMD-MSRR-dev/ACU_PSAR_REV_2.txt` — PSAR Rev 2 (July 2024).
- `SMD-MSRR-dev/00runs/origen-msrr-eol/HANDOFF.md` — original spec.
- SCALE 6.3.3 manual, ORIGEN module §5.1.5.
- KB note: `smd-msrr-dev/acu-psar-rev-0-no-eol-isotopics` (Basic Memory).
