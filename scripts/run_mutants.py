#!/usr/bin/env python3
"""
Pure-Python/NumPy mutant builder + GROMACS (amber99sb-ildn) parameterization
+ custom physics-based interface energy pipeline (no biobb_structure_checking needed).
"""
import csv
import os
import subprocess
import sys
import numpy as np

MUTANTS = [
    ("R337P", "A", 337, "PRO"),
    ("R385W", "A", 385, "TRP"),
    ("D390N", "A", 390, "ASN"),
    ("R359H", "A", 359, "HIS"),
    ("N566K", "A", 566, "LYS"),
]
PAIRS = ["A-C", "B-D", "A-B", "C-D", "A-D", "B-C"]

ATOM_ORDER = {
    "PRO": ["N", "CA", "C", "O", "CB", "CG", "CD"],
    "ASN": ["N", "CA", "C", "O", "CB", "CG", "OD1", "ND2"],
    "HIS": ["N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"],
    "TRP": ["N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"],
    "LYS": ["N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"],
}


def parse_pdb_atoms(path):
    atoms = []
    with open(path) as f:
        for line in f:
            if line.startswith("ATOM  "):
                atoms.append({
                    "aname": line[12:16].strip(),
                    "resname": line[17:20].strip(),
                    "chain": line[21].strip(),
                    "resseq": int(line[22:26]),
                    "xyz": np.array([
                        float(line[30:38]),
                        float(line[38:46]),
                        float(line[46:54]),
                    ], dtype=np.float64),
                })
    return atoms


def kabsch_transform(P, Q):
    cP = P.mean(axis=0)
    cQ = Q.mean(axis=0)
    P0 = P - cP
    Q0 = Q - cQ
    U, _, Vt = np.linalg.svd(P0.T @ Q0)
    d = np.linalg.det(Vt.T @ U.T)
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    t = cQ - cP @ R.T
    return R, t


def rodrigues(axis, angle_rad):
    axis = axis / np.linalg.norm(axis)
    K = np.array([
        [0.0, -axis[2], axis[1]],
        [axis[2], 0.0, -axis[0]],
        [-axis[1], axis[0], 0.0],
    ])
    return np.eye(3) + np.sin(angle_rad) * K + (1.0 - np.cos(angle_rad)) * (K @ K)


def dihedral(p0, p1, p2, p3):
    b0 = -(p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return np.arctan2(np.dot(np.cross(b1, v), w), np.dot(v, w))


def rotate_atoms(coords, anchor1, anchor2, moving_names, delta_rad):
    out = {k: v.copy() for k, v in coords.items()}
    R = rodrigues(out[anchor2] - out[anchor1], delta_rad)
    origin = out[anchor2]
    for nm in moving_names:
        out[nm] = (out[nm] - origin) @ R.T + origin
    return out


def clash_score(sc_coords, env_xyz):
    pts = np.array(list(sc_coords.values()))
    diff = pts[:, None, :] - env_xyz[None, :, :]
    d = np.sqrt(np.maximum(np.sum(diff * diff, axis=2), 1e-6))
    mask = d < 3.2
    if not np.any(mask):
        return 0.0
    return float(np.sum(((3.2 / d[mask]) ** 6 - 1.0) ** 2))


def build_sidechain_coords(atoms, target_chain, target_resseq, target_resname):
    by_res = {}
    for a in atoms:
        by_res.setdefault((a["chain"], a["resseq"]), []).append(a)

    tgt_list = by_res[(target_chain, target_resseq)]
    tgt_map = {a["aname"]: a["xyz"].copy() for a in tgt_list}

    if tgt_list[0]["resname"] == "ASP" and target_resname == "ASN":
        out = {k: tgt_map[k].copy() for k in ("N", "CA", "C", "O", "CB", "CG", "OD1")}
        out["ND2"] = tgt_map["OD2"].copy()
        return out

    tmpl = None
    for alist in by_res.values():
        if alist[0]["resname"] == target_resname:
            names = {a["aname"] for a in alist}
            if set(ATOM_ORDER[target_resname]).issubset(names):
                tmpl = {a["aname"]: a["xyz"].copy() for a in alist}
                break
    if tmpl is None:
        raise RuntimeError(f"Template residue {target_resname} not found in PDB")

    env = []
    for a in atoms:
        if a["chain"] == target_chain and a["resseq"] == target_resseq:
            continue
        if a["chain"] == target_chain and a["resseq"] == target_resseq - 1 and a["aname"] == "C":
            continue
        if a["chain"] == target_chain and a["resseq"] == target_resseq + 1 and a["aname"] == "N":
            continue
        env.append(a["xyz"])
    env_xyz = np.array(env, dtype=np.float64)

    P = np.array([tmpl["N"], tmpl["CA"], tmpl["C"]])
    Q = np.array([tgt_map["N"], tgt_map["CA"], tgt_map["C"]])
    R, t = kabsch_transform(P, Q)
    aligned = {k: v @ R.T + t for k, v in tmpl.items()}
    for bb in ("N", "CA", "C", "O"):
        aligned[bb] = tgt_map[bb].copy()

    if target_resname == "PRO":
        return aligned

    nat_chi1 = None
    if "CB" in tgt_map and "CG" in tgt_map:
        nat_chi1 = np.degrees(dihedral(tgt_map["N"], tgt_map["CA"], tgt_map["CB"], tgt_map["CG"]))

    sc_names = [k for k in ATOM_ORDER[target_resname] if k not in ("N", "CA", "C", "O", "CB")]
    best_score = 1e18
    best_coords = aligned

    chi1_list = ([nat_chi1] if nat_chi1 is not None else []) + [-60.0, 60.0, 180.0]

    if target_resname == "HIS":
        chi2_atoms = ["ND1", "CD2", "CE1", "NE2"]
        for c1 in chi1_list:
            cur_c1 = np.degrees(dihedral(aligned["N"], aligned["CA"], aligned["CB"], aligned["CG"]))
            cand1 = rotate_atoms(aligned, "CA", "CB", sc_names, np.radians(c1 - cur_c1))
            for c2 in np.linspace(-180.0, 165.0, 24):
                cur_c2 = np.degrees(dihedral(cand1["CA"], cand1["CB"], cand1["CG"], cand1["ND1"]))
                cand2 = rotate_atoms(cand1, "CB", "CG", chi2_atoms, np.radians(c2 - cur_c2))
                sc = clash_score({k: cand2[k] for k in sc_names}, env_xyz)
                if sc < best_score:
                    best_score, best_coords = sc, cand2

    elif target_resname == "TRP":
        chi2_atoms = ["CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"]
        for c1 in chi1_list:
            cur_c1 = np.degrees(dihedral(aligned["N"], aligned["CA"], aligned["CB"], aligned["CG"]))
            cand1 = rotate_atoms(aligned, "CA", "CB", sc_names, np.radians(c1 - cur_c1))
            for c2 in np.linspace(-180.0, 150.0, 12):
                cur_c2 = np.degrees(dihedral(cand1["CA"], cand1["CB"], cand1["CG"], cand1["CD1"]))
                cand2 = rotate_atoms(cand1, "CB", "CG", chi2_atoms, np.radians(c2 - cur_c2))
                sc = clash_score({k: cand2[k] for k in sc_names}, env_xyz)
                if sc < best_score:
                    best_score, best_coords = sc, cand2

    elif target_resname == "LYS":
        for c1 in chi1_list:
            cur_c1 = np.degrees(dihedral(aligned["N"], aligned["CA"], aligned["CB"], aligned["CG"]))
            cand1 = rotate_atoms(aligned, "CA", "CB", sc_names, np.radians(c1 - cur_c1))
            for c2 in (-60.0, 60.0, 180.0):
                cur_c2 = np.degrees(dihedral(cand1["CA"], cand1["CB"], cand1["CG"], cand1["CD"]))
                cand2 = rotate_atoms(cand1, "CB", "CG", ["CD", "CE", "NZ"], np.radians(c2 - cur_c2))
                for c3 in (-60.0, 60.0, 180.0):
                    cur_c3 = np.degrees(dihedral(cand2["CB"], cand2["CG"], cand2["CD"], cand2["CE"]))
                    cand3 = rotate_atoms(cand2, "CG", "CD", ["CE", "NZ"], np.radians(c3 - cur_c3))
                    for c4 in (-60.0, 60.0, 180.0):
                        cur_c4 = np.degrees(dihedral(cand3["CG"], cand3["CD"], cand3["CE"], cand3["NZ"]))
                        cand4 = rotate_atoms(cand3, "CD", "CE", ["NZ"], np.radians(c4 - cur_c4))
                        sc = clash_score({k: cand4[k] for k in sc_names}, env_xyz)
                        if sc < best_score:
                            best_score, best_coords = sc, cand4

    return best_coords


def format_pdb_atom(serial, aname, resname, chain, resseq, xyz):
    aname_fmt = f" {aname:<3s}" if len(aname) < 4 else f"{aname:<4s}"
    elem = aname[0]
    return (
        f"ATOM  {serial:5d} {aname_fmt} {resname:>3s} {chain:1s}{resseq:4d}    "
        f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00 30.00          {elem:>2s}  \n"
    )


def write_mutant_pdb(base_pdb, out_corr_pdb, target_chain, target_resseq, target_resname):
    atoms = parse_pdb_atoms(base_pdb)
    new_coords = build_sidechain_coords(atoms, target_chain, target_resseq, target_resname)
    written_mut = False
    serial = 1
    with open(base_pdb) as fin, open(out_corr_pdb, "w") as fout:
        for line in fin:
            if line.startswith("ATOM  "):
                ch = line[21].strip()
                rseq = int(line[22:26])
                if ch == target_chain and rseq == target_resseq:
                    if not written_mut:
                        for aname in ATOM_ORDER[target_resname]:
                            fout.write(format_pdb_atom(
                                serial, aname, target_resname, target_chain, target_resseq, new_coords[aname]
                            ))
                            serial += 1
                        written_mut = True
                    continue
                line = line.replace("CA  ACE", "CH3 ACE").replace("CA  NME", "CH3 NME")
                fout.write(f"ATOM  {serial:5d}{line[11:]}")
                serial += 1
            elif line.startswith(("TER", "END")):
                fout.write(line)
    if not written_mut:
        raise RuntimeError(f"Target residue {target_chain}:{target_resseq} not found in {base_pdb}")


def prepare_amber_files(mut_dir, name, prep_script):
    gro_path = os.path.join(mut_dir, f"{name}.gro")
    top_path = os.path.join(mut_dir, "p2g.top")
    corr_pdb = os.path.join(mut_dir, f"{name}_corr.pdb")

    res = subprocess.run(
        [
            "gmx", "-nobackup", "-nocopyright", "pdb2gmx",
            "-f", os.path.basename(corr_pdb),
            "-o", os.path.basename(gro_path),
            "-p", os.path.basename(top_path),
            "-water", "spce",
            "-ff", "amber99sb-ildn",
            "-ignh",
        ],
        cwd=mut_dir,
        capture_output=True,
        text=True,
    )
    if res.returncode != 0:
        raise RuntimeError(f"pdb2gmx failed for {name}:\n{res.stderr}")

    empty_mdp = os.path.join(mut_dir, "empty.mdp")
    with open(empty_mdp, "w") as fh:
        fh.write("integrator = md\nnsteps = 0\n")

    expanded_top = os.path.join(mut_dir, f"{name}_expanded.top")
    tpr_path = os.path.join(mut_dir, f"{name}.tpr")
    prefix = os.path.join(mut_dir, f"{name}_amberff")

    candidates = []
    grompp_res = subprocess.run(
        [
            "gmx", "-nobackup", "-nocopyright", "grompp",
            "-f", "empty.mdp",
            "-c", os.path.basename(gro_path),
            "-p", "p2g.top",
            "-pp", os.path.basename(expanded_top),
            "-o", os.path.basename(tpr_path),
            "-maxwarn", "20",
        ],
        cwd=mut_dir,
        capture_output=True,
        text=True,
    )
    if grompp_res.returncode == 0 and os.path.exists(expanded_top):
        candidates.append(("grompp -pp", expanded_top))

    dump_p = os.path.join(mut_dir, f"{name}_dump_p.txt")
    dp = subprocess.run(
        ["gmx", "-nobackup", "-nocopyright", "dump", "-p", "p2g.top"],
        cwd=mut_dir,
        capture_output=True,
        text=True,
    )
    if dp.returncode == 0 and dp.stdout:
        with open(dump_p, "w") as fh:
            fh.write(dp.stdout)
        candidates.append(("gmx dump -p", dump_p))

    if os.path.exists(tpr_path):
        dump_s = os.path.join(mut_dir, f"{name}_dump_s.txt")
        ds = subprocess.run(
            ["gmx", "-nobackup", "-nocopyright", "dump", "-s", os.path.basename(tpr_path)],
            cwd=mut_dir,
            capture_output=True,
            text=True,
        )
        if ds.returncode == 0 and ds.stdout:
            with open(dump_s, "w") as fh:
                fh.write(ds.stdout)
            candidates.append(("gmx dump -s", dump_s))

    last_err = ""
    for method_name, topo_file in candidates:
        pr = subprocess.run(
            [sys.executable, prep_script, "--output_prefix", prefix, topo_file, gro_path],
            capture_output=True,
            text=True,
        )
        if pr.returncode == 0 and os.path.exists(prefix + ".pdbqt") and os.path.exists(prefix + ".vdwprm"):
            print(f"  [OK] prepare_files_from_gromacs.py succeeded using {method_name}")
            return prefix + ".pdbqt", prefix + ".vdwprm"
        last_err += f"\n--- {method_name} ---\n{pr.stdout}\n{pr.stderr}"

    raise RuntimeError(f"prepare_files_from_gromacs.py failed for {name}:{last_err}")


def read_energy_csv(path):
    rows = {}
    with open(path) as fh:
        for r in csv.DictReader(fh):
            rows[r["Interface"]] = {
                "E_vdw": float(r["E_vdw"]),
                "E_elec": float(r["E_elec"]),
                "dG_solv": float(r["dG_solv"]),
                "dG_total": float(r["dG_total"]),
                "min_r": float(r["min_r"]),
            }
    return rows


def main():
    root = os.path.abspath(".")
    base_pdb = os.path.join(root, "foldx_2vgb", "2vgb_fixed.pdb")
    prep_script = os.path.join(root, "prepare_files_from_gromacs.py")
    calc_script = os.path.join(root, "calc_interfaces.py")
    naccess_bin = os.path.join(root, "NACCESS", "naccess")
    native_csv = os.path.join(root, "energy_Native.csv")

    if not os.path.exists(native_csv):
        raise SystemExit("Missing energy_Native.csv. Run calc_interfaces.py on Native first.")

    os.makedirs(os.path.join(root, "mutants_custom"), exist_ok=True)
    all_results = {"Native": read_energy_csv(native_csv)}

    for name, ch, rseq, rnew in MUTANTS:
        print(f"\n================ {name} ({ch}:{rseq} -> {rnew}) ================")
        mut_dir = os.path.join(root, "mutants_custom", name)
        os.makedirs(mut_dir, exist_ok=True)

        corr_pdb = os.path.join(mut_dir, f"{name}_corr.pdb")
        out_csv = os.path.join(root, "mutants_custom", f"energy_{name}.csv")

        print(f"  1. Building mutant PDB in pure Python/NumPy...")
        write_mutant_pdb(base_pdb, corr_pdb, ch, rseq, rnew)

        print(f"  2. Parameterizing with GROMACS amber99sb-ildn...")
        pdbqt, vdwprm = prepare_amber_files(mut_dir, name, prep_script)

        print(f"  3. Computing 6 interface energies...")
        subprocess.run(
            [
                sys.executable, calc_script,
                "--pdbqt", pdbqt,
                "--vdwprm", vdwprm,
                "--naccess", naccess_bin,
                "--label", name,
                "--out_csv", out_csv,
            ],
            check=True,
        )
        all_results[name] = read_energy_csv(out_csv)

    labels = ["Native"] + [m[0] for m in MUTANTS]
    print("\n\n================ SUMMARY: CUSTOM METHOD dG_total (kcal/mol) ================")
    print(f"{'Interface':<10}" + "".join(f"{lab:>12}" for lab in labels))
    with open("taula_metode_propi_6x6.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Interface"] + labels)
        for pair in PAIRS:
            vals = [all_results[lab][pair]["dG_total"] for lab in labels]
            print(f"{pair:<10}" + "".join(f"{v:12.2f}" for v in vals))
            w.writerow([pair] + [f"{v:.2f}" for v in vals])

    print("\n================ SUMMARY: RELATIVE dE = Mutant - Native (kcal/mol) ================")
    mut_labels = [m[0] for m in MUTANTS]
    print(f"{'Interface':<10}" + "".join(f"{lab:>12}" for lab in mut_labels))
    with open("taula_metode_propi_dE.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Interface"] + mut_labels)
        for pair in PAIRS:
            nat = all_results["Native"][pair]["dG_total"]
            diffs = [all_results[lab][pair]["dG_total"] - nat for lab in mut_labels]
            print(f"{pair:<10}" + "".join(f"{d:+12.2f}" for d in diffs))
            w.writerow([pair] + [f"{d:+.2f}" for d in diffs])

    print("\nSaved: taula_metode_propi_6x6.csv and taula_metode_propi_dE.csv")


if __name__ == "__main__":
    main()
