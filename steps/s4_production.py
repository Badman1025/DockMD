import os
import re
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from utils import PROJECT_DIR, run, load_state, get_path
import config as cfg

GMX = cfg.TOOLS["gmx"]


def read_mdp(md_dir):
    path = os.path.join(md_dir, "md.mdp")
    if not os.path.isfile(path):
        return None
    with open(path) as f:
        return f.read()


def nsteps_for_ns(ns, dt):
    if ns <= 0:
        sys.exit("!! --ns must be positive (e.g. --ns 200 or --ns 300)")
    return int(round(ns * 1000.0 / dt))


def configure_length(md_dir, ns):
    src_mdp = os.path.join(PROJECT_DIR, "mdp", "md.mdp")
    text = read_mdp(md_dir)
    if text is None:
        shutil.copy(src_mdp, os.path.join(md_dir, "md.mdp"))
        text = read_mdp(md_dir)
        print("[*] Copied md.mdp to working directory")

    m_dt = re.search(r"^dt\s*=\s*([0-9.eE+-]+)", text, re.M)
    dt = float(m_dt.group(1)) if m_dt else 0.002
    target = nsteps_for_ns(ns, dt)
    m_steps = re.search(r"^nsteps\s*=\s*(\d+)", text, re.M)
    if not m_steps:
        sys.exit("!! md.mdp has no nsteps entry; cannot set production length")
    current = int(m_steps.group(1))
    if current == target:
        print(f"[*] md.mdp already requests {ns:g} ns (nsteps = {target})")
        return False

    text = text[:m_steps.start(1)] + str(target) + text[m_steps.end(1):]
    with open(os.path.join(md_dir, "md.mdp"), "w") as f:
        f.write(text)
    print(f"[*] Production length: {ns:g} ns -> nsteps = {target} "
          f"(dt = {dt} ps)")
    return True


def main(ns=100.0):
    md_dir = get_path(load_state(), "md_dir", what="MD working directory")
    if not os.path.isdir(md_dir):
        sys.exit(f"!! Working directory not found: {md_dir}")

    changed = configure_length(md_dir, ns)

    md_gro = os.path.join(md_dir, "md.gro")
    if os.path.exists(md_gro):
        print(f"\n[skip] {md_gro} already exists, skipping production MD.")
        if changed:
            print("       md.mdp length was updated, but the finished trajectory "
                  "is unchanged; delete the md.* files to rerun at the new length.")
        else:
            print("       To rerun, delete the md.* files first.")
        return

    print("\n[1/2] grompp: generating production run input ...")
    run([GMX, "grompp", "-f", "md.mdp", "-c", "npt.gro", "-t", "npt.cpt",
         "-p", "topol.top", "-o", "md.tpr", "-maxwarn", "1"], cwd=md_dir)

    mdrun_cmd = [GMX, "mdrun", "-v", "-deffnm", "md"]
    md_cpt = os.path.join(md_dir, "md.cpt")
    if os.path.exists(md_cpt):
        print("[*] Found md.cpt checkpoint, resuming production MD ...")
        if changed:
            print("       nsteps changed; -cpi resumes from the checkpoint "
                  "and mdrun stops at the updated step count.")
        mdrun_cmd += ["-cpi", "md.cpt"]

    print("\n[2/2] mdrun: production MD (may take a long time)...")
    run(mdrun_cmd, cwd=md_dir)

    print("\n================ Production MD finished! ================")
    print(f"Trajectory: {os.path.join(md_dir, 'md.xtc')}")
    print("Next step: python pipeline.py analysis")
    print("Note: equilibration analyses use npt.xtc (see analysis --group dynamics/qc); "
          "for production trajectory analysis replace npt with md in the corresponding gmx commands.")


if __name__ == "__main__":
    main()
