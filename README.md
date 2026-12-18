# Frequency–timing ambiguity in sequential EIT: code and locked results

MATLAB code and locked result files for the article *Frequency–Timing Ambiguity and Conditional Reconstruction of Periodic Components in Sequential Electrical Impedance Tomography*.

In sequential EIT, measurement `m` of frame `n` is acquired at `t = nT + tau_m`. A periodic component at signed frequency `s` enters the data as `D(s) J X`, with `D(s) = diag(exp(i 2 pi s tau))`. The scripts test when components above half the frame rate can be separated from such data, and when their frequencies and the acquisition schedule cannot be identified.

## Requirements

- MATLAB (results were produced with R2026b). No toolboxes, no `parfor`.
- EIDORS v3.12-ng (https://eidors3d.sourceforge.net). Place it beside this folder as `../eidors-v3.12-ng/`, or set `cfg.eidors_startup` in `kt_config.m` to the path of its `startup.m`.

## Data (not included)

The records are public in the EIDORS contributed-data repository (https://eidors3d.sourceforge.net/data_contrib.shtml, sections *Animal Data* and *Human Data*) and are not redistributed here. Cite the source publication of every record you use. Place the files as follows:

| Folder under `Data/` | Files | Record | Source publication |
|---|---|---|---|
| `chb_hfov_porcine/` | `CHB_pig06-55.get` | HFOV pig, 44 frames/s, 104 of 208 measurements stored | Wolf et al., *Pediatr. Crit. Care Med.* 11:610, 2010 |
| `pig_2003/` | `p1130107.get`, `p1130122.get` | newborn piglet after lavage and after surfactant | Frerichs et al., *Intensive Care Med.* 29:2312, 2003 |
| `if-neonate-ventilated/` | `nm18.get` | ventilated infant | Heinrich et al., *Intensive Care Med.* 32:1392, 2006 |
| `Pig_torso/` | `g08-c003.get` ... `g10-c029.get` | two newborn piglets, stepwise vital-capacity manoeuvre | Dargaville et al., *Intensive Care Med.* 36:1953, 2010 |

All records are Goe-MF II raw files (`.get`) read by `eidors/kt_read_goe_raw.m`. Thorax contours come from the EIDORS `shape_library`.

## Layout

```
kt_config.m, kt_addpaths.m   configuration and paths
run_*.m                      one script per analysis (table below)
core/                        sequential measurement model and solvers (no EIDORS calls)
eidors/                      forward models, phantoms, sequential simulation, record reader
exp/                         experiment helpers, estimators (HR, STR, KT), unit tests used as gates
log/                         run folders, console capture, hashing
locked_results/              result files used in the article (see below)
MANIFEST_sha256.csv          SHA-256 of every file in this repository
```

Scripts write to `runs/` (created on first use, ignored by git) and record the SHA-256 of their code dependencies, inputs and outputs in a `console.txt` beside the outputs.

## Analyses

Run from this folder in the order below. Later scripts check the SHA-256 of their inputs in `runs/` and stop if an input differs.

| Script | Analysis | Locked outputs |
|---|---|---|
| `run_G0.m` | Retrospective records: frequency provenance, physical duty bound, frame-timing correction with nominal timing | `G0_V0.csv` ... `G0_V5.csv`, `G0_manifest.csv`; slot- and component-level summaries of these in `G0_postrun/G0_slots.csv`, `G0_postrun/G0_components.csv` |
| `run_C5.m` | Retrospective frequency × noise-weight factorial: F0 oracle, F1 full-rate frequencies with reduced-rate weights (primary), F3 proposed frequencies | `C5_F0.csv`, `C5_F1.csv`, `C5_F3.csv`, `C5_refhash.csv`, `C5_manifest.csv`; component- and slot-level summaries in `G0_postrun/C5/C5_components_17x6.csv` and `G0_postrun/C5/C5_slots_34x6.csv` |
| `run_G1_gate.m` | Gates: STR and STR-H against the frequency-domain estimator; mirror and same-sign families | `G1_gate_A0.csv`, `G1_gate_T.csv` |
| `run_G1_A.m` | Linear simulations on the 16-electrode Jacobian: isolated aliased harmonic, exact collision, cardiac-line collision, collision detuning | `G1_A_rows.csv`, `G1_A_cells.csv` |
| `run_G1_B.m` | Nonlinear simulations with analytical truth: mesh, shape and electrode-position mismatch | `G1_B_lines.csv`, `G1_B_supp_targets_wide.csv` |
| `run_G1_B_refcheck.m` | Linear-reference gap of the nonlinear simulations | `G1_B_refcheck_20261211_202249/refcheck.csv` |
| `run_G1_T3T4.m` | Two periodic families with a common unknown schedule; independent constraints | `G1_T3_hyp.csv`, `G1_T3_fixed.csv`, `G1_T4_T12_constraints.csv` |
| `run_G1_T3R.m` | Same hypotheses with continuous duty refinement | `G1_T3R_20261211_213544/` |
| `run_G1_T5.m` | HFOV record: branch profiles over duty, physical and extended timing domains | `G1_T5_20261212_124256/` |
| `run_G1_recip_diag.m` | Reciprocal-pair determinant and conditioning, collision-operator rank, half versus full storage | `G1_recip_diag_20261212_125723/` |
| `run_G1_recip_export.m` | Native-row mapping and singular values of the HFOV record | `G1_recip_export_20261212_130945/` |
| `run_G1_SI.m` | Exploratory: T3c hypotheses and HFOV branches under shared real-image constraints C1-C3 (run once with `RUN_SI = {'T3'}; T3_CASES = {'T3c'}` and once with `RUN_SI = {'HFOV'}`) | `G1_SI_20261217_122707/` (T3c), `G1_SI_20261217_122639/` (HFOV) |

To run one script without rerunning the scripts before it, copy the inputs it checks from `locked_results/` into `runs/`:

- `run_G1_A`, `run_G1_B`, `run_G1_T3T4`: `G1_gate_A0.csv`, `G1_gate_T.csv`
- `run_G1_B_refcheck`: also `G1_B_lines.csv` and the folder `G1_B_snapshot_20261210_123616/` (code snapshot of the original nonlinear run, used to confirm that the dependencies are unchanged)
- `run_G1_T3R`: also `G1_T3_hyp.csv`
- `run_G1_T5`: `C5_F0.csv`, `C5_refhash.csv`
- `run_G1_SI`: the inputs of `run_G1_T3R` and `run_G1_T5`, plus `G1_T3R_20261211_213544/hyp.csv` and `G1_T5_20261212_124256/profile_grid.csv` in the same folders under `runs/`

## Checking results

`MANIFEST_sha256.csv` lists the SHA-256 of every file here. A rerun reproduces the locked files when the same MATLAB and EIDORS versions are used; the hashes printed in each `console.txt` can be compared with the manifest.

## License

MIT (see `LICENSE`). The EIT records keep the terms set by their contributors.
