<div align="center">
<img src="DockMD_logo.png" alt="DockMD logo" width="250"/>
</div>

**DockMD**

A cross-platform (Windows / Linux) pipeline that chains molecular docking and  
GROMACS molecular dynamics into one driver: docking, system preparation,  
equilibration, production MD, and analysis/plotting.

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
│   ├── s0_info.py       Structure inspection: chains and functional-chain suggestion
│   ├── s1_docking.py    AutoDock Vina docking (PyMOL, Open Babel, Vina)
│   ├── s2_prep.py       MD system preparation (PDBFixer, pdb2gmx, acpype)
│   ├── s3_equil.py      Ion addition + EM + NVT + NPT equilibration
│   ├── s4_production.py Production MD run (md.mdp)
│   └── s5_analysis.py   Analysis and plotting (QC / RMSD / Rg / RMSF / H-bonds / FEL)
├── mdp/                 GROMACS mdp templates (ions, em, nvt, npt, md)
├── 1.Raw_data/          ALL input files go here (protein PDB, ligand SDFs)
└── 2.Result/            ALL outputs go here (docking, MD setup, plots, state.json)
```

Steps are chained through `2.Result/state.json`, which records the docking  
result directory, the MD working directory, and the protein/ligand names. Each  
step is resumable: if its output files already exist, that step is skipped.

## Installation

Create the conda environment (name: `DockMD`):

```
conda env create -f environment.yml
conda activate DockMD
```

`environment.yml` installs everything from conda (conda-forge + bioconda  
channels): Python 3.10, numpy, scipy, matplotlib, plotly, pymol-open-source,  
openbabel, openmm + pdbfixer (used by prep), gromacs, `autodock-vina`  
(AutoDock Vina 1.1.2, provides the `vina` command; a standalone binary also  
works, see the platform notes below), plus the pip packages `kaleido`  
(fel3d plotting) and `acpype`.

Verify the toolchain after installation:

```
pymol -cq -d "print('pymol ok')"
obabel -V
vina --version
acpype --version
gmx --version
python -c "import numpy, scipy, matplotlib, plotly, openmm, pdbfixer; print('python deps ok')"
```

Platform notes for the environment:

- `gromacs` from conda-forge is available on Linux and macOS. On native  
  Windows it is not provided; either install GROMACS from the official  
  installer and put `gmx.exe` on PATH, or run the whole pipeline inside WSL2  
  (recommended for MD). A step-by-step Windows installation guide:  
  <https://structbiotools.com/how-to-install-gromacs/#windows>.  
  If tools are installed outside conda, set their  
  absolute paths in `config.py` -> `TOOLS`.
- If `autodock-vina` cannot be resolved on your platform, download the  
  standalone AutoDock Vina binary and point `TOOLS["vina"]` at it.
- On a cluster, it is also common to keep this conda env for docking/analysis  
  and load GROMACS via the cluster module system (`module load gromacs`),  
  adjusting `TOOLS["gmx"]` accordingly.

## Prerequisites

External tools must be available (on PATH, or set as absolute paths in  
`config.py` -> `TOOLS`). Installing the conda environment from  
`environment.yml` (see Installation) provides all of them except a native  
Windows GROMACS:

| Tool   | Used by    | Purpose                       |
| ------ | ---------- | ----------------------------- |
| pymol  | s1_docking | Extract the configured chains from the PDB    |
| obabel | s1, s2     | PDB/PDBQT/MOL2 conversion     |
| vina   | s1_docking | Molecular docking             |
| acpype | s2_prep    | GAFF2 ligand parameterization |
| gmx    | s2-s5      | GROMACS                       |

## Input Files

Place these in the `1.Raw_data/` directory before running step 1:

- A protein PDB file; set its name in `PROTEIN_PDB` in `config.py`
- One or more ligand files `*.sdf`; the ligand name is the file name without  
  the extension and must match `LIGAND_NAME` in `config.py` for the MD steps
- The chain IDs set in `PROTEIN_CHAINS` must exist in the PDB; PDB chain IDs  
  are single characters, so `"AB"` means chains A and B (not a chain named  
  "AB")

## Configuration

Edit `config.py`:

- `PROTEIN_PDB`, `PROTEIN_NAME`, `LIGAND_NAME`
- `PROTEIN_CHAINS`: chain IDs of the receptor to keep, written as one string  
  of single-character PDB chain IDs. `"A"` = monomer, `"AB"` = heterodimer  
  (chains A + B), `"ABC"` = trimer, and so on. Docking extracts only these  
  chains; prep builds the topology with one `Protein_chain_X` entry per chain  
  (generated automatically by pdb2gmx); the MD working directory is named  
  `<PROTEIN>_<CHAINS>_<LIGAND>` so different stoichiometries never mix
- Docking parameters: `BOX_SIZE`, `EXHAUSTIVENESS`, `VINA_SEED`, `VINA_CPU`,  
  `FIXED_CENTER` (set a `(x, y, z)` tuple to override pocket auto-detection)
- `TOOLS`: per-platform executable paths; if a tool is not on PATH, write its  
  absolute path (e.g. `r"C:\gromacs\bin\gmx.exe"`)

## Usage

Run all commands from the `DockMD/` directory.

```
python pipeline.py info             Inspect chains + ligand sizes; suggest chains/BOX_SIZE
python pipeline.py docking          Step 1: docking
python pipeline.py prep             Step 2: MD system preparation
python pipeline.py equil            Step 3: ions + EM + NVT + NPT
python pipeline.py md               Step 4: production MD (default 100 ns)
python pipeline.py md --ns 200      Step 4 with a 200 ns production run
python pipeline.py md --ns 300      Step 4 with a 300 ns production run
python pipeline.py analysis         Step 5a: NPT-level analysis (run after equil)
python pipeline.py mdanalysis       Step 5b: production-level analysis (run after md)
python pipeline.py analysis --group qc         Equilibration QC energy plots
python pipeline.py analysis --group dynamics   RMSD / Rg / RMSF / H-bonds
python pipeline.py analysis --group fel2d      PCA + 2D free energy landscape
python pipeline.py analysis --group fel3d      3D free energy landscape
python pipeline.py mdanalysis --group dynamics RMSD / Rg / RMSF / H-bonds (md.xtc)
python pipeline.py mdanalysis --group fel2d    PCA + 2D FEL (md.xtc)
python pipeline.py mdanalysis --group fel3d    3D FEL (md.xtc)
python pipeline.py all              Steps 1-3 in sequence (does NOT auto-run md)
python pipeline.py status           Show current progress from state.json
python pipeline.py report           Build 12/13 report files from existing xvg data
python pipeline.py report --level md   Report only the production level
python pipeline.py report --ai      Append the LLM interpretation section
```

Recommended order: run the steps one at a time and inspect the outputs before  
continuing. `all` stops after equilibration on purpose, since production MD  
takes hours to days.

`--ns` sets the production length in ns (default 100). It updates `nsteps` in  
the working copy of `md.mdp` using the `dt` from the template — 100 ns means  
50,000,000 steps at `dt = 0.002` ps, 200 ns means 100,000,000, and so on. The  
template `mdp/md.mdp` is never modified, and other mdp parameters are left  
untouched. If `md.gro` already exists, the step is skipped; delete the `md.*`  
files before rerunning at a different length, or keep `md.cpt` to extend the  
same run with a larger `--ns`.

## Chain Inspection

Protein structures were obtained from the [RCSB PDB](https://www.rcsb.org/) or the [AlphaFold DB](https://alphafold.ebi.ac.uk/).

Before docking there are two values to fill in `config.py`: `PROTEIN_CHAINS`  
(which chains form the receptor) and `BOX_SIZE` (how big the search box is).  
`pipeline.py info` answers both from the raw inputs — the chain IDs from the  
protein structure, the box edge from the ligand files — with no prior knowledge  
of the system. It does **not** select a ligand: it only measures ligand sizes to  
size the box, and `docking` still screens every `*.sdf` in `1.Raw_data`. The  
best-scoring ligand is reported **after** docking (see below), since it cannot  
be known beforehand which one will win.

Standard workflow — first point `config.py` at the new files, then run:

```
python pipeline.py info
```

Copy the suggested `PROTEIN_CHAINS` and `BOX_SIZE` back into `config.py` before  
running `docking`. `FIXED_CENTER` stays in `config.py`: leave it unset to let  
docking auto-detect the pocket centre (cocrystal HETATM centroid, or whole-protein  
centroid for blind docking), or set it manually to a known binding site.

To inspect a candidate structure without touching `config.py`:

```
python pipeline.py info --pdb 2.Raw_data/other-protein.pdb
```

The report is split by a separator line into a **PDB section** and an **SDF  
section**, printed in this order:

1. structure summary (atom count, chain IDs, HETATM groups, hydrogens present);
2. per-chain inventory (residue count, heavy atoms, residue numbering range with  
   insertion codes, one-letter sequence), also written to  
   `2.Result/<structure>_chain_inventory.csv` with columns  
   `chain, residues, heavy_atoms, hydrogens, first_residue, last_residue,  
   sequence`;
3. pairwise chain interfaces with the minimum inter-chain distance;
4. disulfides, marked `intra` or `INTER`, plus the count of unpaired cysteines;
5. — separator — a per-ligand table from `1.Raw_data/*.sdf` (heavy-atom count and  
   molecular diameter, the largest heavy-atom-to-heavy-atom distance), followed  
   by a suggested `BOX_SIZE` = largest diameter + 8 A margin, rounded up to an  
   even number (floor 16 A). This sizes the box only; it never ranks or selects  
   a ligand;
6. ready-to-paste `PROTEIN_CHAINS` (from the structure alone) and `BOX_SIZE`  
   (from the SDF diameters), with notes when either differs from `config.py`;
7. warnings covering disulfide-linked chains that cannot be dropped, peptide-like  
   chains omitted from the receptor, blank chain IDs, non-standard residues, and  
   unreadable SDF records.

Chain-selection rules (structure-based, ligand-independent): keep all full-length  
polymer chains; keep a short chain only if it is disulfide-linked to a kept chain  
(otherwise it is a peptide ligand/modifier and is omitted); for split or symmetric  
assemblies all full-length chains are kept so a copy hosting an independent site  
is not silently dropped. `info` does not touch `state.json`; its only output file  
is the chain-inventory CSV above.

After `docking`, the ligands are ranked by Vina mode-1 affinity (lower is better)  
in the console output, with the top-scoring ligand and its `_docked.pdb` pose  
highlighted. The full per-ligand table is saved in the run's `scores.csv`.

## Outputs

All outputs live under `2.Result/`.

| Step       | Location (under `2.Result/`)      | Key outputs                                        |
| ---------- | --------------------------------- | -------------------------------------------------- |
| docking    | `Docking_Results/<timestamp>/`    | `scores.csv`, `*_docked.pdb`, `*_receptor.pdb`     |
| prep       | `MD_Setup/<PROT>_<CHAINS>_<LIG>/` | `topol.top`, `complex_solv.gro`, `final_check.pdb` |
| equil      | `MD_Setup/<PROT>_<CHAINS>_<LIG>/` | `em.*`, `nvt.*`, `npt.*`                           |
| md         | `MD_Setup/<PROT>_<CHAINS>_<LIG>/` | `md.xtc`, `md.gro`, `md.edr`                       |
| analysis   | `Analysis/<PROT>_<CHAINS>_<LIG>/` | files 01-06 in the table below (npt level)         |
| mdanalysis | `Analysis/<PROT>_<CHAINS>_<LIG>/` | files 07-11 in the table below (md level)          |

Analysis is split into two levels, run in this order:

1. `analysis` (NPT level) - available right after `equil`; uses `npt.tpr` /  
   `npt.xtc`. This is a stability quick-check on the 1 ns equilibration  
   trajectory, not a production result.
2. `mdanalysis` (MD level) - available after `md`; uses `md.tpr` / `md.xtc`.  
   This is the formal analysis of the full production trajectory.

All figures are collected in one folder per system (`cfg.ANALYSIS_DIR`,  
default `2.Result/Analysis/`) and distinguished by file name: files 01-06  
belong to the NPT level, files 07-11 (with `md` in the name) belong to the  
production level:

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

Intermediate data (`*.xvg`, `<level>_center.xtc`, `index_<level>.ndx`) stays  
in the MD working directory; intermediate file names carry the level prefix  
so the two analysis levels never overwrite each other.

`python pipeline.py report` additionally writes two files into the same  
analysis folder (from existing xvg data only, no GROMACS re-run):

| File                     | Content                                             |
| ------------------------ | --------------------------------------------------- |
| `12_AI_Report_Data.json` | Deterministic statistics (RMSD/Rg/RMSF/H-bonds/FEL) |
| `13_AI_Report.html`      | English HTML report (inline SVG charts; header logo |
|                          | video embedded as base64; FEL media linked)         |

## Report Layer

`ai/report_data.py` parses the xvg files produced by `analysis`/`mdanalysis`  
and computes deterministic statistics: RMSD trend classification (plateau /  
slow drift / evident drift at 0.05 / 0.2 A per ns thresholds), Rg change,  
top flexible residues, H-bond occupancy, FEL basin count below 2 kJ/mol,  
and equilibration QC summaries.

```
python pipeline.py report
python pipeline.py report --ai   # optional LLM interpretation section
```

- `13_AI_Report.html` is a single-file English HTML report (light theme,  
  print-friendly, professional MD terminology) with stat cards, inline SVG  
  charts redrawn from the same xvg data, the outputs checklist, an  
  auto-generated interpretation section, and an optional AI section.
- FEL media are referenced as relative links per level when present: the  
  advanced 2D landscape PNG (04 / 09) and the interactive 3D FEL (06 / 11).  
  The report stays at ~6 MB because nothing beyond the logo video is  
  embedded; the links resolve as long as the report file is kept in the  
  analysis output directory.
- The interpretation section is written by the deterministic script at  
  report time (RMSD trend verdict, Rg stability, RMSF hotspots with a  
  rebuilt-loop caveat, H-bond occupancy classes, FEL basin summary, QC  
  pass/fail against the mdp target temperature). No AI image reading or  
  manual backfill is involved; the HTML is complete when generated.
- System-aware wording: QC targets (`ref_t`/`ref_p`) are parsed from  
  `mdout.mdp` instead of assuming 300 K; trajectories shorter than 10 ns  
  get a short-track disclaimer instead of a trend verdict; FEL results  
  below 5000 frames are marked as non-quantitative.
- Time axes are unit-aware: xvg headers declaring "Time (ps)" are converted  
  to ns in charts and statistics, so pre-fix files (gyrate without `-tu ns`)  
  and post-fix files are both handled correctly.
- `--ai` appends an LLM interpretation section (`ai/interpret.py`, stdlib  
  only). Provider, model and key are configured in `config.py`:

  ```python
  LLM_BASE_URL    = "https://api.siliconflow.cn/v1"
  LLM_MODEL       = "Qwen/Qwen2.5-7B-Instruct"
  LLM_API_KEY_ENV = "DASHSCOPE_API_KEY"
  ```

  `LLM_API_KEY_ENV` is the NAME of the environment variable holding the  
  API key; set it before generating the report:

  ```
  export DASHSCOPE_API_KEY=sk-...
  python pipeline.py report --ai
  ```

  The key is never written to any file in the repository. Any OpenAI-  
  compatible endpoint works — to switch providers, edit these three  
  lines only.  
  The model ID must match the provider's exact callable ID (e.g. the  
  marketplace ID `Qwen/Qwen2.5-7B-Instruct` on SiliconFlow). The model  
  receives the JSON statistics (not images), must cite only numbers  
  present in the JSON, and every number it writes is programmatically  
  verified against the JSON — sentences with unverifiable numbers are  
  dropped. Failure modes (missing key, network error, all-sentences-  
  rejected) degrade silently to the deterministic report; the run never  
  fails because of the AI layer.
- All interpretation text (deterministic and AI-assisted) is descriptive and  
  requires human review before use in formal materials. The report layer  
  never touches the physics core: no mdp editing, no parameter changes.

## Running in the Background

Production MD (step 4) takes hours to days. Run it detached with `nohup`  
from a Linux/WSL2 terminal:

```
cd DockMD
conda activate DockMD
nohup python -u pipeline.py md > md_pipeline.log 2>&1 &
tail -f md_pipeline.log
```

- `-u` disables Python output buffering so the log file updates in real time;
- the pipeline can be started from any directory, but keep `md_pipeline.log`  
  where you like; `Ctrl+C` / closing the terminal will NOT kill the job once  
  started with `nohup ... &`;
- check GROMACS progress in the run log:  
  `tail -f 2.Result/MD_Setup/<PROT>_<CHAINS>_<LIG>/md.log`  
  (look for the step counter and "Performance" lines);
- stop a running job: `pkill -f "gmx mdrun"` then `pkill -f "pipeline.py md"`.

If the job is interrupted, simply re-run `python pipeline.py md`: it detects  
`md.cpt` and resumes from the last checkpoint with `mdrun -cpi md.cpt`  
(no restart from scratch). Only after the run completes (`md.gro` exists)  
does the step skip itself.

On native Windows there is no `nohup`; use WSL2 for long MD runs, or run the  
command in a terminal session you keep open.

## CPU / Thread Usage

Two mechanisms control how much CPU the workflow uses; both matter mainly on
shared servers.

`VINA_CPU` in `config.py` affects **docking only**. It is written into Vina's
`cpu` field, where `0` means "auto-detect and use all available cores" — not
"no CPU" and not "one core". Docking is short-lived, so this rarely needs
changing. Vina's parallelism is bounded by `EXHAUSTIVENESS` (8 by default):
with 8 independent searches, cores beyond 8 bring little speedup, so
`VINA_CPU = 8` and `VINA_CPU = 0` are nearly equivalent on many-core machines.
This value is never passed to GROMACS: all `mdrun` steps (EM/NVT/NPT/MD) use
GROMACS's own default of auto-detecting every core, which is ideal on a
dedicated machine but can monopolise a shared one.

For a shared server, limit a run from the command line without editing any
file. Pin the process — and every child process, including `mdrun` — to 8
cores with `taskset`:

```
taskset -c 0-7 python pipeline.py equil
taskset -c 0-7 python pipeline.py md
```

`taskset -c 0-7` restricts the command to logical cores 0-7 (core numbers start
at 0; check the total with `nproc` and keep the range within it). GROMACS then
sees only those cores and starts that many threads automatically. The prefix
works on any pipeline command, so apply the same one to `equil` and `md`.

To also avoid hogging the machine, lower the scheduling priority with `nice`:

```
nice -n 19 taskset -c 0-7 python pipeline.py equil
nice -n 19 taskset -c 0-7 python pipeline.py md
```

`nice -n 19` does not cap the core count; it sets the lowest priority, so the
job still uses all 8 assigned cores when the machine is idle but yields to
other users when the CPU is contended. Combine with `nohup` for a detached,
limited run:

```
nohup nice -n 19 taskset -c 0-7 python -u pipeline.py md > md_pipeline.log 2>&1 &
```

On a dedicated machine, drop the `nice`/`taskset` prefixes entirely and let
each step use every core for maximum speed.

## Resume Behavior

- `equil`: skips ion addition if `complex_ions.gro` exists (delete it, plus  
  `ions.tpr`, and restore `topol.top` to redo).

- `md`: skips if `md.gro` exists (delete the `md.*` files to rerun).
- `prep`: reads the docking directory from `state.json`; if absent it falls  
  back to the newest directory under `Docking_Results/`.

## Platform Notes

- The code is identical on Windows and Linux; all external commands are  
  launched as argument lists without a shell.
- For long MD runs (NVT/NPT/production), Linux or WSL2 is recommended:  
  native GROMACS on Windows has weaker GPU and MPI support. The same code and  
  `state.json` can be copied between machines; just adjust `TOOLS` paths.
- `analysis` (NPT level) only needs `npt.tpr` / `npt.xtc` from equilibration,  
  and `mdanalysis` (MD level) only needs `md.tpr` / `md.xtc` from the  
  production run, so plotting can be done on a different machine than the MD  
  run.
