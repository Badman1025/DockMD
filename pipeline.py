import argparse
import json

import utils


def cmd_status(_args):
    state = utils.load_state()
    if not state:
        print("state.json does not exist. No steps have been run yet.")
        return
    print(json.dumps(state, ensure_ascii=False, indent=2))


EPILOG = """Typical workflow (run one step at a time, inspect outputs before continuing):
  1. python pipeline.py info                  # fill PROTEIN_CHAINS / BOX_SIZE in config.py
  2. python pipeline.py docking               # screen all *.sdf -> scores.csv, top-scoring ligand
  3. python pipeline.py prep                  # build solvated protein-ligand complex
  4. python pipeline.py equil                 # EM + NVT + NPT equilibration
  5. python pipeline.py md                    # production MD, default 100 ns
  6. python pipeline.py analysis              # NPT-level analysis
  7. python pipeline.py mdanalysis            # production-level analysis
  8. python pipeline.py report --ai           # HTML report (+ optional LLM interpretation)
     python pipeline.py status                # check progress at any time

Notes:
  - 'all' runs steps 2-4 only; production MD is run separately (hours to days).
  - Run 'python pipeline.py <command> -h' for command-specific options
    (e.g. --ns, --group, --level)."""


def main():
    parser = argparse.ArgumentParser(
        description="DockMD: docking -> MD -> analysis pipeline for protein-ligand systems.",
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True,
                                metavar="{info,docking,prep,equil,md,all,analysis,"
                                        "mdanalysis,report,status}")

    p_info = sub.add_parser("info",
                            help="inspect protein chains + ligand sizes; suggest PROTEIN_CHAINS/BOX_SIZE")
    p_info.add_argument("--pdb", default=None,
                        help="protein PDB (default: config PROTEIN_PDB)")
    p_info.set_defaults(func="info")

    sub.add_parser("docking",
                   help="step 1: dock all *.sdf with Vina -> scores.csv, *_docked.pdb"
                   ).set_defaults(func="docking")
    sub.add_parser("prep",
                   help="step 2: build solvated complex (topology, box, ions)"
                   ).set_defaults(func="prep")
    sub.add_parser("equil",
                   help="step 3: EM + NVT + NPT equilibration"
                   ).set_defaults(func="equil")

    p_md = sub.add_parser("md",
                          help="step 4: production MD (default 100 ns; --ns to change)")
    p_md.add_argument("--ns", type=float, default=100.0,
                      help="production length in ns (default: 100)")
    p_md.set_defaults(func="md")

    p_all = sub.add_parser("all",
                           help="run docking -> prep -> equil in one go (does NOT auto-run md)")
    p_all.set_defaults(func="all")

    p_ana = sub.add_parser("analysis",
                           help="step 5a: NPT-level analysis (run after equil)")
    p_ana.add_argument("--group", default="all",
                       choices=["all", "qc", "dynamics", "fel2d", "fel3d"],
                       help="analysis group: all/qc/dynamics/fel2d/fel3d (default: all)")
    p_ana.set_defaults(func="analysis")

    p_mda = sub.add_parser("mdanalysis",
                           help="step 5b: production-level analysis (run after md)")
    p_mda.add_argument("--group", default="all",
                       choices=["all", "dynamics", "fel2d", "fel3d"],
                       help="analysis group: all/dynamics/fel2d/fel3d (default: all)")
    p_mda.set_defaults(func="mdanalysis")

    sub.add_parser("status", help="show current progress from state.json").set_defaults(func="status")

    p_rep = sub.add_parser("report",
                           help="build report data + self-contained HTML report from analysis outputs")
    p_rep.add_argument("--level", default="all", choices=["all", "npt", "md"],
                       help="report level: all/npt/md (default: all)")
    p_rep.add_argument("--ai", action="store_true",
                       help="append LLM interpretation section (needs API key env)")
    p_rep.set_defaults(func="report")

    args = parser.parse_args()

    if args.func == "status":
        cmd_status(args)
        return

    if args.func == "info":
        from steps import s0_info
        s0_info.main(pdb_path=args.pdb)
        return

    if args.func == "docking":
        from steps import s1_docking
        s1_docking.main()
    elif args.func == "prep":
        from steps import s2_prep
        s2_prep.main()
    elif args.func == "equil":
        from steps import s3_equil
        s3_equil.main()
    elif args.func == "md":
        from steps import s4_production
        s4_production.main(ns=args.ns)
    elif args.func == "analysis":
        from steps import s5_analysis
        s5_analysis.main(group=args.group, level="npt")
    elif args.func == "mdanalysis":
        from steps import s5_analysis
        s5_analysis.main(group=args.group, level="md")
    elif args.func == "report":
        from ai import report_data
        report_data.main(level=args.level, use_ai=args.ai)
    elif args.func == "all":
        from steps import s1_docking, s2_prep, s3_equil
        s1_docking.main()
        s2_prep.main()
        s3_equil.main()
        print("\n[all] docking -> prep -> equil finished.")
        print("      production MD takes a long time; run it manually when ready: python pipeline.py md")

    if args.func not in ("status", "report"):
        print("\n[OK] Current step finished. Check progress: python pipeline.py status")


if __name__ == "__main__":
    main()
