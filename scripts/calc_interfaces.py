#!/usr/bin/env python3
"""
Inter-subunit interaction energy analysis using the course physics-based method:
  - Van der Waals: 12-6 Lennard-Jones with Good-Hope geometric combining rules
  - Electrostatics: Coulomb with Mehler-Solmajer distance-dependent dielectric
  - Solvation: surface-area model using NACCESS (dG_solv = sum(fsrf_i * ASA_i))
"""
import argparse
import csv
import os
import subprocess
import tempfile
import numpy as np

PAIRS = [("A", "C"), ("B", "D"), ("A", "B"), ("C", "D"), ("A", "D"), ("B", "C")]
BB_ALA = {
    "N", "H", "H1", "H2", "H3", "CA", "HA", "HA1", "HA2",
    "C", "O", "OXT", "CB", "HB", "HB1", "HB2", "HB3"
}
HYDROPHOBIC_RES = {"ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "PRO"}
CHARGED_POS = {"ARG", "LYS", "HIP", "HISH"}
CHARGED_NEG = {"ASP", "GLU"}


def load_vdwprm(path):
    params = {}
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            p = line.split()
            params[p[0]] = (float(p[1]), float(p[2]), float(p[4]))
    return params


def load_pdbqt(path, vdw_params):
    chains = {}
    with open(path) as fh:
        for line in fh:
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            ch = line[21].strip()
            rname = line[17:20].strip()
            rseq = int(line[22:26])
            aname = line[12:16].strip()
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            tail = line[66:].split()
            q = float(tail[0])
            atype = tail[1]
            eps, sigma, fsrf = vdw_params[atype]
            A_i = 2.0 * np.sqrt(eps) * (sigma ** 6)
            C_i = 2.0 * np.sqrt(eps) * (sigma ** 3)
            c = chains.setdefault(ch, {
                "xyz": [], "q": [], "A": [], "C": [], "fsrf": [],
                "resseq": [], "resname": [], "aname": [], "atype": [],
                "heavy": [], "keys": [], "pdb_lines": []
            })
            c["xyz"].append((x, y, z))
            c["q"].append(q)
            c["A"].append(A_i)
            c["C"].append(C_i)
            c["fsrf"].append(fsrf)
            c["resseq"].append(rseq)
            c["resname"].append(rname)
            c["aname"].append(aname)
            c["atype"].append(atype)
            c["heavy"].append(not atype.startswith("H"))
            c["keys"].append((ch, rseq, aname))
            c["pdb_lines"].append(f"{line[:54]}  1.00  0.00          \n")
    for c in chains.values():
        for k in ("xyz", "q", "A", "C", "fsrf"):
            c[k] = np.array(c[k], dtype=np.float64)
        c["resseq"] = np.array(c["resseq"], dtype=np.int32)
        c["heavy"] = np.array(c["heavy"], dtype=bool)
    return chains


def run_naccess_asa(pdb_lines, naccess_bin):
    naccess_abs = os.path.abspath(naccess_bin)
    with tempfile.TemporaryDirectory() as tmpdir:
        with open(os.path.join(tmpdir, "struct.pdb"), "w") as out:
            out.writelines(pdb_lines)
        res = subprocess.run(
            [naccess_abs, "struct.pdb"],
            cwd=tmpdir,
            capture_output=True,
            text=True,
        )
        asa_path = os.path.join(tmpdir, "struct.asa")
        if res.returncode != 0 or not os.path.exists(asa_path):
            raise RuntimeError(f"NACCESS error:\n{res.stdout}\n{res.stderr}")
        asa_map = {}
        with open(asa_path) as fh:
            for line in fh:
                if line.startswith(("ATOM  ", "HETATM")):
                    key = (line[21].strip(), int(line[22:26]), line[12:16].strip())
                    asa_map[key] = float(line[54:62])
    return asa_map


def solv_from_asa(c, asa_map):
    return float(sum(fsrf * asa_map.get(k, 0.0) for k, fsrf in zip(c["keys"], c["fsrf"])))


def pairwise_vdw_elec(c1, c2, chunk=500, per_atom=False):
    xyz1, q1, A1, C1 = c1["xyz"], c1["q"], c1["A"], c1["C"]
    xyz2, q2, A2, C2 = c2["xyz"], c2["q"], c2["A"], c2["C"]
    n1 = len(xyz1)
    ev_arr = np.zeros(n1, dtype=np.float64) if per_atom else None
    ee_arr = np.zeros(n1, dtype=np.float64) if per_atom else None
    ev_tot, ee_tot, min_r, min_pair = 0.0, 0.0, 1e9, None
    for i0 in range(0, n1, chunk):
        i1 = min(i0 + chunk, n1)
        diff = xyz1[i0:i1, None, :] - xyz2[None, :, :]
        r2 = np.sum(diff * diff, axis=2)
        loc_min = float(np.sqrt(np.min(r2)))
        if loc_min < min_r:
            min_r = loc_min
            li, lj = divmod(int(np.argmin(r2)), r2.shape[1])
            gi = i0 + li
            min_pair = (
                f"{c1['resname'][gi]}{c1['resseq'][gi]}.{c1['aname'][gi]}",
                f"{c2['resname'][lj]}{c2['resseq'][lj]}.{c2['aname'][lj]}",
            )
        r2s = np.maximum(r2, 1e-12)
        r = np.sqrt(r2s)
        r6 = r2s * r2s * r2s
        r12 = r6 * r6
        vdw_m = (A1[i0:i1, None] * A2[None, :]) / r12 - (C1[i0:i1, None] * C2[None, :]) / r6
        eps_r = 86.9525 / (1.0 + 7.7839 * np.exp(-0.3153 * r)) - 8.5525
        elec_m = 332.16 * (q1[i0:i1, None] * q2[None, :]) / (eps_r * r)
        if per_atom:
            ev_arr[i0:i1] = np.sum(vdw_m, axis=1)
            ee_arr[i0:i1] = np.sum(elec_m, axis=1)
        ev_tot += float(np.sum(vdw_m))
        ee_tot += float(np.sum(elec_m))
    return ev_tot, ee_tot, min_r, min_pair, ev_arr, ee_arr


def detail_ac_analysis(chains, asa_mono, asa_ac, out_prefix):
    cA, cC = chains["A"], chains["C"]
    ev_tot, ee_tot, _, _, vdw_A, elec_A = pairwise_vdw_elec(cA, cC, per_atom=True)
    xyzA_h, xyzC_h = cA["xyz"][cA["heavy"]], cC["xyz"][cC["heavy"]]
    resA_h, resC_h = cA["resseq"][cA["heavy"]], cC["resseq"][cC["heavy"]]
    dmat_h = np.sqrt(np.sum((xyzA_h[:, None, :] - xyzC_h[None, :, :]) ** 2, axis=2))

    res_atoms_A = {}
    for idx, rnum in enumerate(cA["resseq"]):
        res_atoms_A.setdefault(int(rnum), []).append(idx)
    res_name_A = {int(r): n for r, n in zip(cA["resseq"], cA["resname"])}
    dG_solv_A = np.array([
        f * (asa_ac.get(k, 0.0) - asa_mono["A"].get(k, 0.0))
        for k, f in zip(cA["keys"], cA["fsrf"])
    ])

    print("\n=== DISTANCE-BASED INTERFACE CUTOFFS (A-C, heavy atoms) ===")
    print(f"{'Cutoff(A)':>9} {'Res_A':>6} {'Res_C':>6} {'Total':>6} {'E_int(vdW+el)':>14} {'%vdW+el':>8}")
    rA_5, rC_5 = None, None
    for cut in [3.5, 4.0, 4.5, 5.0, 5.5, 6.0]:
        m = dmat_h <= cut
        rA_if = sorted(set(int(x) for x in resA_h[np.any(m, axis=1)]))
        rC_if = sorted(set(int(x) for x in resC_h[np.any(m, axis=0)]))
        if cut == 5.0:
            rA_5, rC_5 = rA_if, rC_if
        idxA = np.isin(cA["resseq"], rA_if)
        e_sub = float(np.sum(vdw_A[idxA]) + np.sum(elec_A[idxA]))
        pct = 100.0 * e_sub / (ev_tot + ee_tot) if (ev_tot + ee_tot) else 0.0
        print(f"{cut:9.1f} {len(rA_if):6d} {len(rC_if):6d} {len(rA_if)+len(rC_if):6d} {e_sub:14.2f} {pct:7.1f}%")

    with open(f"{out_prefix}_interface_res_AC_5A.txt", "w") as fh:
        res_name_C = {int(r): n for r, n in zip(cC["resseq"], cC["resname"])}
        fh.write("Chain A (5.0 A): " + " ".join(f"{res_name_A[r]}{r}" for r in rA_5) + "\n")
        fh.write("Chain C (5.0 A): " + " ".join(f"{res_name_C[r]}{r}" for r in rC_5) + "\n")

    rows = []
    for rnum in rA_5:
        rname, idxs = res_name_A[rnum], res_atoms_A[rnum]
        vr = float(np.sum(vdw_A[idxs]))
        er = float(np.sum(elec_A[idxs]))
        sr = float(np.sum(dG_solv_A[idxs]))
        if rname in ("ALA", "GLY", "ACE", "NME"):
            ddg_ala = 0.0
        else:
            sc = [i for i in idxs if cA["aname"][i] not in BB_ALA]
            ddg_ala = -float(np.sum(vdw_A[sc]) + np.sum(elec_A[sc]) + np.sum(dG_solv_A[sc]))
        rows.append({
            "resseq": rnum, "resname": rname,
            "E_vdw": round(vr, 3), "E_elec": round(er, 3),
            "dG_solv_A": round(sr, 3), "dG_direct": round(vr + er + sr, 3),
            "ddG_Ala_custom": round(ddg_ala, 3),
        })

    with open(f"{out_prefix}_AC_per_residue.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    print("\n=== TOP 15 CHAIN-A DIRECT ENERGY (A-C) ===")
    for r in sorted(rows, key=lambda x: x["dG_direct"])[:15]:
        print(f"{r['resname']:3s} A{r['resseq']:3d} | vdW={r['E_vdw']:7.2f} elec={r['E_elec']:7.2f} solvA={r['dG_solv_A']:7.2f} | dir={r['dG_direct']:7.2f} | Ala={r['ddG_Ala_custom']:+7.2f}")

    print("\n=== TOP 15 CHAIN-A CUSTOM ALA-SCAN (ddG > 0 = hotspot) ===")
    for r in sorted(rows, key=lambda x: -x["ddG_Ala_custom"])[:15]:
        print(f"{r['resname']:3s} A{r['resseq']:3d} | Ala={r['ddG_Ala_custom']:+7.2f} | dir={r['dG_direct']:7.2f} (vdW={r['E_vdw']:7.2f}, elec={r['E_elec']:7.2f}, solvA={r['dG_solv_A']:7.2f})")

    idxA_h, idxC_h = np.where(cA["heavy"])[0], np.where(cC["heavy"])[0]
    sb, hb, hyd = [], [], {}
    for ai, ci in zip(*np.where(dmat_h <= 4.5)):
        ga, gc, dist = idxA_h[ai], idxC_h[ci], float(dmat_h[ai, ci])
        rA, nA, aA, tA = int(cA["resseq"][ga]), cA["resname"][ga], cA["aname"][ga], cA["atype"][ga][0]
        rC, nC, aC, tC = int(cC["resseq"][gc]), cC["resname"][gc], cC["aname"][gc], cC["atype"][gc][0]
        if dist <= 4.0 and ((nA in CHARGED_POS and nC in CHARGED_NEG) or (nA in CHARGED_NEG and nC in CHARGED_POS)):
            if tA in ("N", "O") and tC in ("N", "O") and aA not in ("N", "O") and aC not in ("N", "O"):
                sb.append((dist, f"{nA} A{rA}.{aA} -- {nC} C{rC}.{aC}"))
        if dist <= 3.3 and tA in ("N", "O") and tC in ("N", "O"):
            hb.append((dist, f"{nA} A{rA}.{aA} -- {nC} C{rC}.{aC}"))
        if dist <= 4.0 and tA == "C" and tC == "C" and nA in HYDROPHOBIC_RES and nC in HYDROPHOBIC_RES:
            k = (f"{nA} A{rA}", f"{nC} C{rC}")
            if k not in hyd or dist < hyd[k]:
                hyd[k] = dist

    print("\n=== SPECIFIC INTERACTIONS ACROSS A-C ===")
    print("Salt bridges (<= 4.0 A):")
    for d, s in sorted(sb)[:12]:
        print(f"  {d:.2f} A : {s}")
    print("Shortest polar / H-bond candidates (N/O..N/O <= 3.3 A, top 12):")
    for d, s in sorted(hb)[:12]:
        print(f"  {d:.2f} A : {s}")
    print("Closest hydrophobic residue pairs (C..C <= 4.0 A, top 12):")
    for (p1, p2), d in sorted(hyd.items(), key=lambda x: x[1])[:12]:
        print(f"  {d:.2f} A : {p1} -- {p2}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--pdbqt", required=True)
    p.add_argument("--vdwprm", required=True)
    p.add_argument("--naccess", default="./NACCESS/naccess")
    p.add_argument("--label", default="Native")
    p.add_argument("--out_csv", default=None)
    p.add_argument("--detail_ac", action="store_true")
    args = p.parse_args()

    chains = load_pdbqt(args.pdbqt, load_vdwprm(args.vdwprm))
    asa_mono = {ch: run_naccess_asa(chains[ch]["pdb_lines"], args.naccess) for ch in ["A", "B", "C", "D"]}
    solv_mono = {ch: solv_from_asa(chains[ch], asa_mono[ch]) for ch in ["A", "B", "C", "D"]}

    rows, asa_ac = [], None
    print(f"\n=== INTERACTION ENERGIES: {args.label} (kcal/mol) ===")
    print(f"{'Interface':<10} {'E_vdw':>10} {'E_elec':>10} {'dG_solv':>10} {'dG_total':>11} {'min_r(A)':>9}  Closest_pair")
    for c1, c2 in PAIRS:
        ev, ee, mr, mp, _, _ = pairwise_vdw_elec(chains[c1], chains[c2])
        asa_ab = run_naccess_asa(chains[c1]["pdb_lines"] + chains[c2]["pdb_lines"], args.naccess)
        if c1 == "A" and c2 == "C":
            asa_ac = asa_ab
        dgs = solv_from_asa(chains[c1], asa_ab) + solv_from_asa(chains[c2], asa_ab) - solv_mono[c1] - solv_mono[c2]
        rows.append({
            "Structure": args.label, "Interface": f"{c1}-{c2}",
            "E_vdw": round(ev, 2), "E_elec": round(ee, 2),
            "dG_solv": round(dgs, 2), "dG_total": round(ev + ee + dgs, 2),
            "min_r": round(mr, 3),
        })
        print(f"{c1}-{c2:<8} {ev:10.2f} {ee:10.2f} {dgs:10.2f} {ev+ee+dgs:11.2f} {mr:9.3f}  {mp[0]} -- {mp[1]}")
    if args.out_csv:
        with open(args.out_csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
    if args.detail_ac:
        detail_ac_analysis(chains, asa_mono, asa_ac, args.label)


if __name__ == "__main__":
    main()
