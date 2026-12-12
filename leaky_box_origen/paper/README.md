# Paper support scripts

These scripts regenerate the numbers and figures that the leaky-box journal paper quotes. The paper source
(`../journal_paper/`) is a separate Overleaf clone that this repository ignores. Both scripts write into the run
directories they read, which git also ignores.

| Script | Reads | Produces | Paper items |
|---|---|---|---|
| `xe_convergence.py [run\|analyse\|all]` | `run_2026-10-23/leaky_boxes_xe13*_spd*.json` | `convergence.csv`, `conservation.csv`, `figs/leaky_boxes_xe135_convergence.png` | Xe-135 step sweep, Xe-136 conservation and its trapezoid excess (Section 5, Appendix A) |
| `te_i_mesh.py` | `msrr_psar_eol.f71` MHA position, `paper_mha_attribution.csv` | `paper_te_i_mesh.csv` | Te-I time-mesh refinement of the MHA (A = 131-135 chains, 24 h to 15 min against a continuous solution) |
| `psar_numbers.py [section ...]` | the driver's run directory, `run_2026-12-02/` (EOL and MHA runs, `msrr_psar_eol.f71`) | `paper_numbers_psar.json`, `paper_mha_attribution.csv`, dose-history CSVs and figure | Part II numbers listed below |

- `xe_convergence.py run` repeats the ORIGEN runs (SCALE, about an hour). It sizes Box A from the driver's
  `msrr_psar_eol.f71`, so the driver's sim phase runs first. The default `analyse` phase works from the JSON
  snapshots the runs leave, so it needs no SCALE.
- `psar_numbers.py` runs no ORIGEN case; it reads the F71 files of the runs with `obiwan` (a few minutes). Sections:
  - `totals`: the MHA and EOL doses, integrated from t = 0.
  - `attribution`: per-nuclide MHA doses of the reactor-cell leak (Box B) for FGR-11 + FGR-12, for FGR-11 alone, and
    for FGR-11 class D inhalation with FGR-11 submersion (the coefficients of the PSAR calculation), and the
    restriction to the 12 PSAR mass chains. The systems pit holds nothing up, so the cell leak is the release.
  - `two-hour`: the 2-hour EOL doses, integrated over the internal positions of the Box B and Box C sub-runs. F71
    times count from the start of each sub-run, so the script anchors them to the end time in the box json.
  - `positions`: dose-driver activities at F71 positions 2 and 6 and the share-weighted dose change. This section
    `enclosure-rate` and `psar-inventory` weight by the per-nuclide cell-leak doses, so `attribution` runs first if
    it was not requested.
  - `enclosure-rate`: the MHA dose when both PSAR Rev 2 Table 13.1-2 enclosure leak rates are scaled by one factor,
    for the full inventory and the PSAR chains. Each contributor runs as a parent-free two-box chain with its own
    half-life (short-lived daughters with their parent), scaled to its ORIGEN cell-leak dose.
  - `psar-inventory`: the PSAR Rev 2 Table 13.1-3 initial activities (typed into the script) against the F71
    MHA activities, and the 12-chain class-D dose scaled nuclide by nuclide to the PSAR inventory.
  - `daughters`: an upper estimate of the Cs, Rb and Sr daughters of the liberated inventory that PSAR Eq. 13.1-2
    transports and this model keeps in the salt.
  - `hand-check`: the analytic two-box I-131 dose, with I-131 bred from Te-131m and the fast A = 131 precursors.
  - `iodine-vapour`: EOL and MHA doses with the ICRP-72 Table A.3 elemental iodine vapour coefficients.
  - `tritium`: the ORIGEN tritium of the FLiBe-U salt (lithium and beryllium activation plus fission) against the
    PSAR Sec. 11.1.1 production of 1.5 Ci per MWd, and its dose in each scenario.
  - `dose-history`: cumulative public dose against time, total and the five largest nuclides, for the 90-day
    baseline leak (ICRP-72, 400 m) and the MHA (FGR-11 + FGR-12, 100 m). It writes
    `paper_dose_history_eol.csv`, `paper_dose_history_mha.csv` and `figs/leaky_boxes_dose_history_public.png`.
- `te_i_mesh.py` repeats the pipeline's step scheme outside ORIGEN for the Te-I-Xe chains A = 131-135: exact Box A,
  endpoint-averaged feed into Box B, trapezoidal dose. Half-lives and inventory come from the F71; the branching
  fractions are typed in from ENSDF, and the 12 h result matching the ORIGEN attribution (within 0.01 % for the
  leading nuclides, 0.3 % for the small terms) checks them.
