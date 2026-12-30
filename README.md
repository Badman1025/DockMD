<div align="center">
<img src="DockMD_logo.png" alt="DockMD logo" width="250"/>
</div>

**DockMD**

A Python pipeline that chains molecular docking and GROMACS molecular dynamics
into one driver: docking, system preparation, equilibration, production MD,
analysis and reporting.

## Project Layout

```
DockMD/
├── pipeline.py          Main entry point (all steps are run from here)
├── config.py            Single configuration source: parameters + tool paths
├── utils.py             Cross-platform command execution + state.json handoff
├── ai/
│   ├── report_data.py   Deterministic statistics + single-file HTML report
│   └── interpret.py     Optional LLM interpretation with numeric verification
├── steps/
│   ├── s0_info.py       Structure + ligand-size inspection (chains, BOX_SIZE)
│   ├── s1_docking.py    AutoDock Vina docking (PyMOL, Open Babel, Vina)
│   ├── s2_prep.py       MD system preparation (PDBFixer, pdb2gmx, acpype)
│   ├── s3_equil.py      Ion addition + EM + NVT + NPT equilibration
│   ├── s4_production.py Production MD run (md.mdp)
│   └── s5_analysis.py   Analysis and plotting (QC / RMSD / Rg / RMSF / H-bonds / FEL)
├── mdp/                 GROMACS mdp templates (ions, em, nvt, npt, md)
├── 1.Raw_data/          ALL input files go here (protein PDB, ligand SDFs)
└── 2.Result/            ALL outputs go here (docking, MD setup, plots, state.json)
```

Steps are chained through `2.Result/state.json` (docking directory, MD working
directory, protein/ligand names). A step whose output already exists is skipped
(see Resume Behavior).

## Installation

Two environment files are shipped; pick the one matching your machine (both
pin the full environment — Python, GROMACS, AutoDock Vina, PyMOL, Open Babel,
OpenMM/PDBFixer, acpype and plotting packages — so nothing else needs to be
installed manually):

```
# CPU / default (GROMACS is the OpenCL build)
conda env create -f environment.yml
conda activate DockMD

# NVIDIA GPU (GROMACS is the CUDA build; ~2-4 GB extra for the CUDA runtime)
conda env create -f environment_GPU.yml
conda activate DockMD-GPU
```

The two files differ only in the environment name and the GROMACS package
(`gromacs=2025.4` vs `gromacs=2025.4=nompi_cuda_*` + `cuda-version=12.9`), so
the two environments can coexist and neither replaces the other. With the GPU
environment, `mdrun` uses the GPU automatically — no code or `config.py`
change. The OpenCL build in `environment.yml` cannot run on NVIDIA Volta or
newer GPUs (`status: incompatible` in `md.log`, falling back to CPU), so use
`environment_GPU.yml` on an NVIDIA machine. Both files target **Linux / WSL2**
(Linux-specific conda packages).

To add CUDA support to an existing `DockMD` environment instead of recreating
it: `conda install -c conda-forge "gromacs=2025.4=nompi_cuda_*"`. To roll back:
`conda install -c conda-forge "gromacs=2025.4=nompi_h26635d9_100"`.

On native Windows (no conda GROMACS), create your own conda environment, install
the tools separately and point to them via `config.py` -> `TOOLS` (put `gmx.exe`
on PATH or give its absolute path). WSL2 is recommended for long MD.

## Input Files

Protein structures are obtained from the [RCSB PDB](https://www.rcsb.org/) or the [AlphaFold DB](https://alphafold.ebi.ac.uk/).

Place in `1.Raw_data/`:

- a protein PDB; set its name in `PROTEIN_PDB`
- one or more ligand `*.sdf`; the file name without extension is the ligand
  name and must match `LIGAND_NAME` in `config.py` for the MD steps
- `PROTEIN_CHAINS` lists single-character PDB chain IDs: `"A"` = monomer,
  `"AB"` = chains A + B (not a chain named "AB"), and so on

## Configuration

In `config.py`:

- `PROTEIN_PDB`, `PROTEIN_NAME`, `LIGAND_NAME`
- `PROTEIN_CHAINS` — receptor chains to keep; the MD working directory is named
  `<PROTEIN>_<CHAINS>_<LIGAND>`
- docking: `BOX_SIZE`, `EXHAUSTIVENESS`, `VINA_SEED`, `VINA_CPU`,
  `FIXED_CENTER` (a `(x, y, z)` tuple overrides auto pocket detection)
- `TOOLS`: executable paths when a tool is not on PATH

## Usage

Run from `DockMD/`. Standard order — inspect each step before the next:

```
python pipeline.py info        inspect structure + ligand sizes; suggest PROTEIN_CHAINS / BOX_SIZE
python pipeline.py docking     step 1: dock every *.sdf (Vina)
python pipeline.py prep        step 2: solvated complex + topology
python pipeline.py equil       step 3: ions + EM + NVT + NPT
python pipeline.py md          step 4: production MD (default 100 ns)
python pipeline.py analysis    step 5a: NPT-level analysis (run after equil)
python pipeline.py mdanalysis  step 5b: MD-level analysis (run after md)
python pipeline.py report      HTML report from analysis outputs
```

Other commands: `all` runs steps 1-3 (never production MD); `status` prints
progress from `state.json`. Options (`-h` on each command for details):
`md --ns 200`, `analysis --group all|qc|dynamics|fel2d|fel3d`,
`mdanalysis --group all|dynamics|fel2d|fel3d` (no `qc`),
`report --level all|npt|md --ai` (default `all`).

`--ns` sets the production length by rewriting `nsteps` in the working copy of
`md.mdp` (100 ns = 50,000,000 steps at dt 0.002 ps); the template is never
modified. If a run was interrupted (no `md.gro`, `md.cpt` present), re-running
resumes automatically via `mdrun -cpi md.cpt`. To extend a **completed** run,
delete `md.gro` (keep `md.cpt` and the rest of `md.*`) and run with a larger
`--ns`; deleting all `md.*` removes the checkpoint and starts from scratch.

## Chain and Ligand-Size Inspection

Before docking, set `PROTEIN_PDB` / `LIGAND_NAME` in `config.py`, run
`python pipeline.py info` (or `info --pdb <other.pdb>` to inspect a candidate
structure without touching `config.py`), then copy the suggested
`PROTEIN_CHAINS` and `BOX_SIZE` back into `config.py`. `FIXED_CENTER` stays in
`config.py`: unset lets docking auto-detect the pocket centre (cocrystal HETATM
centroid, else whole-protein centroid); set it manually for a known site.

The report is numbered `[0]`-`[6]`: PDB structure sections `[0]`-`[3]`, a
separator line, then the SDF section `[4]` and the summary `[5]`-`[6]`:

- **PDB `[0]`-`[3]`**: structure summary, per-chain inventory (also saved to
  `2.Result/<structure>_chain_inventory.csv`), chain interfaces, disulfides
  (`intra`/`INTER`, plus unpaired cysteines).
- **SDF `[4]`**: per-ligand heavy-atom count, molecular diameter, and a size class —
  `standard` up to 20 A, `large` up to 28 A, `outlier` above 28 A (marked `*`);
  then a class summary, the median diameter, and a suggested `BOX_SIZE` =
  largest diameter + 8 A rounded up to an even number (floor 16 A). If
  `standard` and `large`/`outlier` ligands coexist, a second value shows the
  `BOX_SIZE` if the `large`/`outlier` were omitted — a reference only: nothing
  is ranked, selected or dropped, and `docking` still screens every `*.sdf`.
- **Summary `[5]`-`[6]`**: ready-to-paste `PROTEIN_CHAINS` (from structure) and
  `BOX_SIZE` (from ligand sizes), with a note when they differ from `config.py`,
  followed by warnings (peptide-like chains, disulfide-linked chains, blank
  chain IDs, non-standard residues, unpaired cysteines, unreadable SDFs).

Chain rules (structure-based, ligand-independent): keep every full-length
polymer chain; a short chain (<= 30 residues and < 30% of the longest chain) is
treated as a peptide ligand and omitted unless disulfide-linked to a kept
chain; for split or symmetric assemblies all full-length chains are kept.
`info` never touches `state.json` and writes only the CSV above.

After docking, ligands are ranked by Vina mode-1 affinity (lower is better) in
the console, with the top ligand and its `_docked.pdb` highlighted; the full
table is in the run's `scores.csv`.

## Outputs

All outputs live under `2.Result/`:

| Step       | Location (under `2.Result/`)      | Key outputs                                        |
| ---------- | --------------------------------- | -------------------------------------------------- |
| docking    | `Docking_Results/<timestamp>/`    | `scores.csv`, `*_docked.pdb`, `*_receptor.pdb`     |
| prep       | `MD_Setup/<PROT>_<CHAINS>_<LIG>/` | `topol.top`, `complex_solv.gro`, `final_check.pdb` |
| equil      | `MD_Setup/<PROT>_<CHAINS>_<LIG>/` | `em.*`, `nvt.*`, `npt.*`                           |
| md         | `MD_Setup/<PROT>_<CHAINS>_<LIG>/` | `md.xtc`, `md.gro`, `md.edr`                       |
| analysis   | `Analysis/<PROT>_<CHAINS>_<LIG>/` | files 01-06 below (NPT level)                      |
| mdanalysis | `Analysis/<PROT>_<CHAINS>_<LIG>/` | files 07-11 below (MD level)                       |

`analysis` (after `equil`, from `npt.tpr`/`npt.xtc`) is a quick stability check
on the 1 ns equilibration trajectory; `mdanalysis` (after `md`, from
`md.tpr`/`md.xtc`) is the formal analysis of the production run. Intermediates
(`*.xvg`, `<level>_center.xtc`, `index_<level>.ndx`) stay in the MD working
directory.

| File                            | Group    | Level | Content                                  |
| ------------------------------- | -------- | ----- | ---------------------------------------- |
| `01_Equilibration_QC.png`       | qc       | npt   | 2x2 EM/NVT/NPT energy, pressure, density |
| `02_Dynamics_Analysis.pdf`      | dynamics | npt   | RMSD, Rg, RMSF, protein-ligand H-bonds   |
| `03_FEL_Plot.png`               | fel2d    | npt   | 2D free energy landscape (standard)      |
| `04_FEL_Plot_Advanced.png`      | fel2d    | npt   | 2D FEL, Gaussian-smoothed                |
| `05_FEL_3D_Advanced.png`        | fel3d    | npt   | 3D free energy surface (static)          |
| `06_FEL_3D_Interactive.html`    | fel3d    | npt   | 3D interactive surface (Plotly)          |
| `07_md_Dynamics_Analysis.pdf`   | dynamics | md    | RMSD, Rg, RMSF, H-bonds on md.xtc        |
| `08_md_FEL_Plot.png`            | fel2d    | md    | 2D free energy landscape (standard)      |
| `09_md_FEL_Plot_Advanced.png`   | fel2d    | md    | 2D FEL, Gaussian-smoothed                |
| `10_md_FEL_3D_Advanced.png`     | fel3d    | md    | 3D free energy surface (static)          |
| `11_md_FEL_3D_Interactive.html` | fel3d    | md    | 3D interactive surface (Plotly)          |

`report` additionally writes `12_AI_Report_Data.json` (deterministic
statistics) and `13_AI_Report.html` into the same analysis folder, from
existing xvg data only (no GROMACS rerun).

## Report

`ai/report_data.py` computes deterministic statistics from the xvg files: RMSD
trend class, Rg change, top flexible residues, H-bond occupancy, FEL basins and
QC summaries (targets parsed from `mdout.mdp`, falling back to 300 K / 1.0 bar
when that file is absent; short tracks flagged rather than given a verdict).
`13_AI_Report.html` is a single-file English report with stat cards, inline
SVG charts, FEL media links per level, and the auto-generated interpretation.

`report --ai` appends an LLM interpretation (`ai/interpret.py`). Provider,
model and key are configured in `config.py`: `LLM_BASE_URL`, `LLM_MODEL`,
`LLM_API_KEY_ENV` (the NAME of the env var holding the key, never written to
disk):

```
export DASHSCOPE_API_KEY=sk-...
python pipeline.py report --ai
```

The model receives the JSON statistics (no images); every number it writes is
verified against the JSON, and unverifiable sentences are dropped. Missing key,
network errors or rejections degrade to the deterministic report — the run
never fails because of the AI layer. All interpretation text is descriptive and
requires human review; the report never edits mdp parameters.

## Running in the Background

Production MD takes hours to days. On Linux/WSL2:

```
cd DockMD && conda activate DockMD     # or: conda activate DockMD-GPU (NVIDIA GPU)
nohup nice -n 19 taskset -c 0-7 python -u pipeline.py md > md_pipeline.log 2>&1 &
tail -f md_pipeline.log
```

`-u` keeps the log unbuffered. If interrupted, re-run the same command: it
resumes from `md.cpt` via `mdrun -cpi md.cpt`; only a completed run
(`md.gro` exists) skips itself. Stop with `pkill -f "gmx mdrun"` and
`pkill -f "pipeline.py md"`. Native Windows has no `nohup`; use WSL2.

## CPU / Thread Usage

Two controls matter mainly on shared servers:

- **`VINA_CPU`** (in `config.py`) affects **docking only** — it is Vina's `cpu`
  field; `0` means auto-detect all cores (not "no CPU", not single-thread).
  Parallelism is bounded by `EXHAUSTIVENESS` (default 8), so on many-core machines
  `VINA_CPU = 8` and `0` are nearly equivalent. It is never passed to GROMACS:
  every `mdrun` step uses GROMACS's own all-core default — ideal on a dedicated
  machine, but it can monopolise a shared one.
- **`taskset -c 0-7 python pipeline.py equil`** (or `md`) pins the command and
  all child processes, `mdrun` included, to cores 0-7. Core ids start at 0;
  check the total with `nproc`.
- **`nice -n 19 taskset -c 0-7 python pipeline.py md`** adds the lowest
  scheduling priority: uses the 8 cores when idle, yields under contention.
- On a dedicated machine, drop both prefixes and use every core.
- With the `DockMD-GPU` environment (CUDA build), `taskset` / `nice` still
  apply to CPU threads only; GPU selection is separate (`CUDA_VISIBLE_DEVICES`,
  on by default via GROMACS auto mode).

## Resume Behavior

- `equil`: skips ion addition if `complex_ions.gro` exists. To redo it, delete
  `complex_ions.gro` and `ions.tpr`, then rerun `prep` (rebuilds `topol.top`)
  and `equil`.
- `md`: skips if `md.gro` exists; with `md.cpt` present it resumes with
  `mdrun -cpi md.cpt`.
- `prep`: reads the docking directory from `state.json`; if absent, falls back
  to the newest directory under `Docking_Results/`.

## Platform Notes

- Identical code on Windows and Linux; external commands are launched as
  argument lists, never through a shell.
- Linux/WSL2 is recommended for long MD (native Windows GROMACS has weaker GPU
  and MPI support). The project and `state.json` can be copied between
  machines; adjust `TOOLS` paths and the `md_dir` path inside `state.json`.
  `analysis`, `mdanalysis` and `report` all locate the MD working directory via
  `state.json` (`report` also reads its `*.xvg` files), so copy these alongside
  `npt.*` / `md.*` when plotting on another machine.
