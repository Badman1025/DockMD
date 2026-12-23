import csv
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import config as cfg
from utils import PROJECT_DIR

WATER_RESNAMES = frozenset({"HOH", "WAT", "DOD", "H2O", "SOL", "TIP", "TIP3"})
TWO_LETTER_ELEMENTS = frozenset({
    "LI", "NA", "MG", "AL", "SI", "CL", "CA", "MN", "FE", "CO", "NI",
    "CU", "ZN", "SE", "BR", "CD", "HG", "CS", "BA", "PT", "AU", "AG"})
AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "SEC": "U", "PYL": "O",
}
INTERFACE_CUTOFF = 4.5
INTERFACE_SEARCH = 8.0
DISULFIDE_CUTOFF = 2.5
PEPTIDE_MAX_RES = 30
PEPTIDE_RATIO = 0.30
BOX_MARGIN = 8.0   # extra box edge over the largest ligand diameter (A)
BOX_MIN = 16       # lower bound for the suggested box edge (A)
LIGAND_STANDARD_MAX = 20.0  # diameter (A) at/below which a ligand is a standard small molecule
LIGAND_LARGE_MAX = 28.0     # diameter (A) at/below which a ligand is large (macrocycle/peptide-like)


def _element_from_pdb_name(name, is_het):
    letters = ""
    for ch in name:
        if ch.isalpha():
            letters += ch
        elif letters:
            break
    if not letters:
        return "X"
    if is_het and len(letters) >= 2 and letters[:2].upper() in TWO_LETTER_ELEMENTS:
        return letters[:2].upper()
    return letters[0].upper()


def read_pdb(path):
    atoms = []
    residues = []
    seen_res = set()
    skipped = 0
    seen_model = False
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            rec = line[:6].strip()
            if rec == "MODEL":
                if seen_model:
                    break
                seen_model = True
                continue
            if rec == "ENDMDL" and seen_model:
                break
            if rec not in ("ATOM", "HETATM"):
                continue
            if len(line) > 80 and line[16] not in (" ", "A"):
                skipped += 1
                continue
            is_het = rec == "HETATM"
            name = line[12:16].strip()
            element = line[76:78].strip().upper() if len(line) > 78 else ""
            if not element:
                element = _element_from_pdb_name(name, is_het)
            chain = line[21] if len(line) > 21 else ""
            chain = chain if chain.strip() else ""
            icode = line[26].strip() if len(line) > 26 else ""
            resseq = line[22:26].strip()
            atoms.append({
                "het": is_het,
                "name": name,
                "resname": line[17:20].strip().upper(),
                "chain": chain,
                "resseq": resseq,
                "icode": icode,
                "element": element,
                "xyz": (float(line[30:38]), float(line[38:46]), float(line[46:54])),
            })
            if not is_het:
                key = (chain, resseq, icode)
                if key not in seen_res:
                    seen_res.add(key)
                    residues.append(key)
    return atoms, skipped, residues


class Grid:
    def __init__(self, points, cell):
        self.cell = cell
        self.points = points
        self.buckets = {}
        for idx, p in enumerate(points):
            self.buckets.setdefault(self._key(p), []).append(idx)

    def _key(self, p):
        c = self.cell
        return (int(math.floor(p[0] / c)), int(math.floor(p[1] / c)), int(math.floor(p[2] / c)))

    def near(self, p, radius):
        c = self.cell
        span = int(math.ceil(radius / c))
        kx, ky, kz = self._key(p)
        r2 = radius * radius
        out = []
        for dx in range(-span, span + 1):
            for dy in range(-span, span + 1):
                for dz in range(-span, span + 1):
                    for idx in self.buckets.get((kx + dx, ky + dy, kz + dz), ()):
                        q = self.points[idx]
                        d2 = (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 + (p[2] - q[2]) ** 2
                        if d2 <= r2:
                            out.append((idx, math.sqrt(d2)))
        return out


def chain_inventory(atoms, residues):
    order = []
    stats = {}
    for a in atoms:
        if a["het"]:
            continue
        rec = stats.get(a["chain"])
        if rec is None:
            rec = {"atoms": 0, "heavy": 0, "h": 0, "res": []}
            stats[a["chain"]] = rec
            order.append(a["chain"])
        rec["atoms"] += 1
        if a["element"] == "H":
            rec["h"] += 1
        else:
            rec["heavy"] += 1
    for chain, resseq, icode in residues:
        if chain in stats:
            stats[chain]["res"].append(resseq + icode)
    for chain in order:
        rec = stats[chain]
        rec["n_res"] = len(rec["res"])
        rec["range"] = f"{rec['res'][0]}-{rec['res'][-1]}" if rec["res"] else "n/a"
    return order, stats


def residue_sequence(atoms, chain):
    seq = []
    seen = set()
    for a in atoms:
        if a["het"] or a["chain"] != chain:
            continue
        key = (a["resseq"], a["icode"])
        if key in seen:
            continue
        seen.add(key)
        seq.append(AA3_TO_1.get(a["resname"], "X"))
    return "".join(seq)


def write_inventory_csv(out_path, order, inventory, atoms):
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["chain", "residues", "heavy_atoms", "hydrogens",
                    "first_residue", "last_residue", "sequence"])
        for chain in order:
            rec = inventory[chain]
            seq = residue_sequence(atoms, chain)
            first = rec["res"][0] if rec["res"] else ""
            last = rec["res"][-1] if rec["res"] else ""
            w.writerow([chain or "-", rec["n_res"], rec["heavy"], rec["h"],
                        first, last, seq])
    return out_path


def het_groups(atoms):
    groups = {}
    for a in atoms:
        if not a["het"]:
            continue
        groups.setdefault((a["chain"], a["resname"], a["resseq"]), []).append(a)
    return groups


def heavy_by_chain(atoms):
    out = {}
    for a in atoms:
        if a["het"] or a["element"] == "H":
            continue
        out.setdefault(a["chain"], []).append(a)
    return out


def disulfides(atoms):
    sg = [a for a in atoms if a["element"] == "S" and a["name"].upper() == "SG"]
    bonds = []
    used = set()
    for i in range(len(sg)):
        for j in range(i + 1, len(sg)):
            if i in used or j in used:
                continue
            d = math.dist(sg[i]["xyz"], sg[j]["xyz"])
            if d <= DISULFIDE_CUTOFF:
                bonds.append((sg[i], sg[j], d))
                used.add(i)
                used.add(j)
    free = [a for i, a in enumerate(sg) if i not in used]
    return bonds, free


def chain_interfaces(chain_atoms, order):
    pairs = []
    for i in range(len(order)):
        for j in range(i + 1, len(order)):
            ca = chain_atoms.get(order[i], [])
            cb = chain_atoms.get(order[j], [])
            if not ca or not cb:
                continue
            grid = Grid([a["xyz"] for a in cb], INTERFACE_SEARCH)
            best = float("inf")
            n_close = 0
            for a in ca:
                for _idx, d in grid.near(a["xyz"], INTERFACE_SEARCH):
                    if d < best:
                        best = d
                    if d <= INTERFACE_CUTOFF:
                        n_close += 1
            if best <= INTERFACE_SEARCH:
                pairs.append((order[i], order[j], best, n_close))
    pairs.sort(key=lambda t: t[2])
    return pairs


def resolve_protein(pdb_path):
    raw_dir = os.path.join(PROJECT_DIR, cfg.RAW_DATA_DIR)
    path = pdb_path or os.path.join(raw_dir, cfg.PROTEIN_PDB)
    if not os.path.isfile(path):
        listing = ""
        if os.path.isdir(raw_dir):
            names = sorted(n for n in os.listdir(raw_dir) if n.lower().endswith((".pdb", ".ent")))
            listing = "\n   Available in {}: {}".format(cfg.RAW_DATA_DIR, ", ".join(names) or "none")
        sys.exit(f"!! Protein file not found: {path}{listing}")
    return path


def read_sdf_heavy_atoms(path):
    """Return heavy-atom coordinates (A) from the first V2000 record of an SDF.

    Skips hydrogens and returns [] on unreadable/non-V2000 input. Only the
    first record is used (one ligand per SDF is the pipeline convention).
    """
    coords = []
    n_atoms = None
    with open(path, encoding="utf-8", errors="replace") as f:
        lines = f.read().splitlines()
    for idx, line in enumerate(lines[:4]):
        if idx == 3 and "V2000" in line:
            try:
                n_atoms = int(line[0:3])
            except ValueError:
                return []
    if not n_atoms or n_atoms <= 0:
        return []
    atom_lines = lines[4:4 + n_atoms]
    for line in atom_lines:
        if len(line) < 34:
            continue
        element = line[31:34].strip().upper()
        if element == "H":
            continue
        try:
            coords.append((float(line[0:10]), float(line[10:20]),
                           float(line[20:30])))
        except ValueError:
            continue
    return coords


def ligand_sizes(raw_dir):
    """Scan *.sdf and return rows of (name, n_heavy, diameter, note)."""
    sdf_files = sorted(f for f in os.listdir(raw_dir)
                       if f.lower().endswith(".sdf")) if os.path.isdir(raw_dir) else []
    rows = []
    for f in sdf_files:
        path = os.path.join(raw_dir, f)
        xyz = read_sdf_heavy_atoms(path)
        name = os.path.splitext(f)[0]
        if len(xyz) < 2:
            rows.append((name, len(xyz), 0.0, "unreadable or too few atoms"))
            continue
        diameter = max(math.dist(xyz[i], xyz[j])
                       for i in range(len(xyz)) for j in range(i + 1, len(xyz)))
        rows.append((name, len(xyz), diameter, ""))
    return rows


def classify_ligand(diameter):
    """Bucket a ligand by its heavy-atom diameter (A).

    Size-only and system-independent: 'standard' up to LIGAND_STANDARD_MAX,
    'large' up to LIGAND_LARGE_MAX, 'outlier' beyond. Informational only -
    it never selects, ranks or drops a ligand.
    """
    if diameter <= LIGAND_STANDARD_MAX:
        return "standard"
    if diameter <= LIGAND_LARGE_MAX:
        return "large"
    return "outlier"


def suggest_functional_chains(order, inventory, bonds):
    """Recommend the functional polymer-chain set from structure alone.

    Signals (ligand-independent):
      1. short peptide chains are candidate ligands/inhibitors, not receptor;
      2. inter-chain disulfides force both partners to be kept together;
      3. a short peptide that is disulfide-linked to a kept chain is retained
         (removing it would leave a free cysteine);
      4. inter-chain interfaces are NOT used to decide membership, because a
         peptide ligand also contacts the receptor - using interfaces would
         wrongly absorb it into the receptor set;
      5. if every chain is short, keep the largest and warn.
    Returns (keep_list, notes).
    """
    notes = []
    if not order:
        return [], notes
    max_res = max(inventory[c]["n_res"] for c in order)
    short = {c for c in order
             if inventory[c]["n_res"] <= PEPTIDE_MAX_RES
             and inventory[c]["n_res"] < PEPTIDE_RATIO * max_res}

    parent = {c: c for c in order}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for a, b, _d in bonds:
        ca, cb = a["chain"], b["chain"]
        if ca != cb and ca in parent and cb in parent:
            union(ca, cb)

    comps = {}
    for c in order:
        comps.setdefault(find(c), []).append(c)
    keep = set()
    for _root, members in comps.items():
        if any(c not in short for c in members):
            keep.update(members)
            for c in members:
                if c in short:
                    partners = [m for m in members if m != c]
                    notes.append(f"short chain {c or '-'} is disulfide-linked to "
                                 + "+".join(p or "-" for p in partners)
                                 + ": kept to avoid a free cysteine")

    if not keep:
        largest = max(order, key=lambda c: inventory[c]["n_res"])
        keep.add(largest)
        notes.append("all polymer chains are short; kept the largest as receptor, "
                     "check manually")

    for c in order:
        if c in short and c not in keep:
            notes.append(f"short chain {c or '-'} ({inventory[c]['n_res']} residues) "
                         "is peptide-like and omitted from the receptor chain set")

    dropped = [c for c in order if c not in keep]
    if dropped:
        biggest_kept = max((inventory[c]["n_res"] for c in keep), default=0)
        full = [c for c in dropped
                if inventory.get(c, {}).get("n_res", 0) >= PEPTIDE_MAX_RES
                and (PEPTIDE_RATIO * biggest_kept <=
                     inventory.get(c, {}).get("n_res", 0) < biggest_kept)]
        if full:
            notes.append("omitted chain(s) " + "+".join(c or "-" for c in full)
                         + " are similar in length to the receptor: they may be "
                         "homologous copies hosting an independent binding site")

    keep_list = [c for c in order if c in keep]
    return keep_list, notes


def main(pdb_path=None):
    protein_path = resolve_protein(pdb_path)
    configured_path = os.path.join(PROJECT_DIR, cfg.RAW_DATA_DIR, cfg.PROTEIN_PDB)
    is_configured = os.path.abspath(protein_path) == os.path.abspath(configured_path)
    atoms, skipped_altloc, residues = read_pdb(protein_path)
    if not atoms:
        sys.exit(f"!! No ATOM/HETATM records found in {protein_path}")

    order, inventory = chain_inventory(atoms, residues)
    groups = het_groups(atoms)
    chain_atoms = heavy_by_chain(atoms)
    warnings = []

    print(f"\n[0] Structure: {os.path.basename(protein_path)}")
    n_nonwater = sum(1 for k in groups if k[1] not in WATER_RESNAMES)
    print(f"    atoms {len(atoms)} | polymer chains {len(order)} "
          f"({' '.join(c or '-' for c in order)}) | HETATM groups {len(groups)} "
          f"({n_nonwater} non-water)")
    h_total = sum(1 for a in atoms if a["element"] == "H")
    if h_total:
        print(f"    hydrogens present: {h_total} (pdb2gmx -ignh rebuilds them)")
    if skipped_altloc:
        print(f"    alternate locations skipped: {skipped_altloc}")

    print("\n[1] Chain inventory")
    print("    chain  residues  heavy  range      sequence")
    for chain in order:
        rec = inventory[chain]
        seq = residue_sequence(atoms, chain)
        if len(seq) > 46:
            seq = seq[:43] + "..."
        print(f"    {chain or '-':<6} {rec['n_res']:>8} {rec['heavy']:>6}  "
              f"{rec['range']:<9}  {seq}")

    stem = os.path.splitext(os.path.basename(protein_path))[0]
    csv_path = os.path.join(PROJECT_DIR, cfg.RESULT_DIR,
                            f"{stem}_chain_inventory.csv")
    write_inventory_csv(csv_path, order, inventory, atoms)
    print(f"    saved: {os.path.relpath(csv_path, PROJECT_DIR)}")

    print(f"\n[2] Chain interfaces (heavy-atom cutoff {INTERFACE_CUTOFF:.1f} A)")
    if len(order) < 2:
        print("    single polymer chain, no interface")
    else:
        pairs = chain_interfaces(chain_atoms, order)
        if not pairs:
            print(f"    no chain pair closer than {INTERFACE_SEARCH:.1f} A")
        for a, b, d, n_close in pairs[:10]:
            print(f"    {a or '-'}-{b or '-'}: min {d:.2f} A, {n_close} atom pairs within cutoff")

    bonds, free_sg = disulfides([a for a in atoms if not a["het"]])
    print(f"\n[3] Disulfides (SG-SG cutoff {DISULFIDE_CUTOFF:.1f} A)")
    if not bonds:
        print("    none detected")
    for a, b, d in bonds:
        kind = "intra" if a["chain"] == b["chain"] else "INTER"
        print(f"    {kind:<5} {a['chain'] or '-'}{a['resseq']} - "
              f"{b['chain'] or '-'}{b['resseq']}  ({d:.2f} A)")
    if free_sg:
        print(f"    cysteines without SG partner: {len(free_sg)}")

    print("\n" + "=" * 74)
    print("  SDF ligand inspection (box-size guidance only; no ligand is selected)")
    print("=" * 74)
    raw_dir = os.path.join(PROJECT_DIR, cfg.RAW_DATA_DIR)
    lig_rows = ligand_sizes(raw_dir)
    error_notes = []
    if not lig_rows:
        print(f"\n[4] Ligand sizes: no *.sdf found in {cfg.RAW_DATA_DIR}")
        suggested_box = None
    else:
        print("\n[4] Ligand sizes (from *.sdf)")
        print("    ligand                 heavy  diameter (A)  class")
        valid = []
        for name, n_heavy, dia, note in lig_rows:
            if note:
                print(f"    {name:<22} {n_heavy:>5}  {'n/a':>10}  -")
                error_notes.append(f"{name}: {note}")
                continue
            cls = classify_ligand(dia)
            flag = " *" if cls == "outlier" else ""
            print(f"    {name:<22} {n_heavy:>5}  {dia:>10.1f}  {cls}{flag}")
            valid.append((dia, cls))
        if valid:
            diameters = sorted(d for d, _ in valid)
            n = len(diameters)
            median = (diameters[n // 2] if n % 2
                      else (diameters[n // 2 - 1] + diameters[n // 2]) / 2.0)
            counts = {k: sum(1 for _, c in valid if c == k)
                      for k in ("standard", "large", "outlier")}
            print("    class summary: " + " | ".join(
                f"{k} {counts[k]}" for k in ("standard", "large", "outlier")))
            print(f"    median diameter: {median:.1f} A"
                  + (f" (largest is {diameters[-1] / median:.1f}x the median)"
                     if median > 0 else ""))
            diameter = diameters[-1]
            suggested_box = max(BOX_MIN, int(math.ceil((diameter + BOX_MARGIN) / 2.0) * 2))
            print(f"    largest diameter: {diameter:.1f} A")
            print(f"    suggested BOX_SIZE = {suggested_box} A "
                  f"(largest diameter + {BOX_MARGIN:.0f} A margin, rounded up, all ligands)")
            std = [d for d, c in valid if c == "standard"]
            if std and len(std) < len(valid):
                std_box = max(BOX_MIN, int(math.ceil((max(std) + BOX_MARGIN) / 2.0) * 2))
                print(f"    if large/outlier omitted ({len(std)} ligands): "
                      f"BOX_SIZE = {std_box} A")
            print(f"    * = outlier (> {LIGAND_LARGE_MAX:.0f} A); class is informational "
                  "only, no ligand is selected or dropped.")
        else:
            suggested_box = None
            print("    no readable ligand; BOX_SIZE must be set manually")

    print("\n[5] Suggested config")
    keep_list, chain_notes = suggest_functional_chains(order, inventory, bonds)
    warnings.extend(chain_notes)
    suggested = "".join(keep_list)
    if suggested:
        print(f'    PROTEIN_CHAINS  = "{suggested}"')
        if is_configured and suggested != cfg.PROTEIN_CHAINS:
            print(f'    note: config.py currently has "{cfg.PROTEIN_CHAINS}"')
    if suggested_box is not None:
        print(f"    BOX_SIZE        = {suggested_box}")
        if is_configured and suggested_box != cfg.BOX_SIZE:
            print(f"    note: config.py currently has BOX_SIZE = {cfg.BOX_SIZE}")
    print("    FIXED_CENTER is set in config.py; with FIXED_CENTER")
    print("    unset, docking auto-detects the pocket centre from the cocrystal")
    print("    HETATM group (or falls back to the whole-protein centroid).")
    print("    The chains above are derived from the structure alone; the sizes")
    print(f"    only size the box - docking screens every *.sdf in {cfg.RAW_DATA_DIR}.")
    warnings.extend(error_notes)

    if any(not c for c in order):
        warnings.append("structure contains blank chain IDs: assign chain identifiers "
                        "before using PROTEIN_CHAINS")

    nonstandard = sorted({a["resname"] for a in atoms
                          if not a["het"] and a["resname"] not in AA3_TO_1})
    if nonstandard:
        warnings.append("non-standard residues present: " + ", ".join(nonstandard)
                        + " (may need custom parameters in pdb2gmx)")

    if free_sg and bonds:
        warnings.append(f"{len(free_sg)} cysteine(s) without an SG partner: "
                        f"pdb2gmx may need explicit SS bonds or protonation")

    print("\n[6] Warnings")
    if not warnings:
        print("    none")
    for w in warnings:
        print(f"    - {w}")

    print("\n[OK] Inspection finished (chain inventory saved as CSV in "
          f"{cfg.RESULT_DIR}). Update PROTEIN_CHAINS / BOX_SIZE in config.py, "
          "then run: python pipeline.py docking")
