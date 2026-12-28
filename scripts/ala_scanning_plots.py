#!/usr/bin/env python3
"""
Analysis of a FoldX alanine scan across a protein-protein interface.

The interaction contribution of each residue is computed as

    ddG_int = ddG_complex - ddG_chain

from the Average_*.fxout files produced by BuildModel on the complex and
on the isolated chain. Writes a table and two figures.

Example:
    python3 ala_scanning_plots.py --complex Average_AC.fxout \
        --chain run_A/Average_Aonly.fxout --mutants individual_list.txt \
        --outdir results --label A-C
"""
import argparse
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Columns of Average_*.fxout, after the Pdb name field
COLS = ["SD", "total", "bb_hbond", "sc_hbond", "vdw", "elec",
        "solv_polar", "solv_hydrophobic"]

# Residue classes, used to colour the hotspots
HYDROPHOBIC = set("AVLIMFWPCG")
CHARGED = set("DEKR")
POLAR = set("STNQYH")


def read_average(path):
    """Read an Average_*.fxout file into {mutation_index: {column: value}}."""
    rows = {}
    with open(path) as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < len(COLS) + 1 or "_" not in fields[0]:
                continue
            try:
                idx = int(fields[0].rsplit("_", 1)[1])
            except ValueError:
                continue
            rows[idx] = {c: float(v) for c, v in zip(COLS, fields[1:])}
    if not rows:
        raise SystemExit(f"Could not read any data row from {path}")
    return rows


def read_mutants(path):
    """Read individual_list.txt and return the list of mutated residues."""
    muts = []
    with open(path) as fh:
        for line in fh:
            line = line.strip().rstrip(";")
            if line:
                muts.append(line[:-1])  # drop the target residue (always A)
    return muts


def classify(resname):
    """Classify a residue by the chemical nature of its side chain."""
    aa = resname[0].upper()
    if aa in CHARGED:
        return "charged"
    if aa in POLAR:
        return "polar"
    if aa in HYDROPHOBIC:
        return "hydrophobic"
    return "other"


def main():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--complex", required=True,
                   help="Average_*.fxout for the complex")
    p.add_argument("--chain", required=True,
                   help="Average_*.fxout for the isolated chain")
    p.add_argument("--mutants", required=True,
                   help="individual_list.txt used for BuildModel")
    p.add_argument("--outdir", default=".", help="output directory")
    p.add_argument("--label", default="interface",
                   help="interface name, used in titles and file names")
    p.add_argument("--cutoff", type=float, default=1.0,
                   help="ddG threshold for calling a residue a hotspot (kcal/mol)")
    p.add_argument("--top", type=int, default=15,
                   help="number of residues in the energy decomposition plot")
    args = p.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    cplx = read_average(args.complex)
    chain = read_average(args.chain)
    muts = read_mutants(args.mutants)

    if not (len(cplx) == len(chain) == len(muts)):
        raise SystemExit(
            f"Row counts differ: complex={len(cplx)} "
            f"chain={len(chain)} mutations={len(muts)}")

    data = []
    for i, resname in enumerate(muts, start=1):
        c, a = cplx[i], chain[i]
        data.append({
            "residue": resname,
            "class": classify(resname),
            "ddG_int": c["total"] - a["total"],
            "sd": (c["SD"] ** 2 + a["SD"] ** 2) ** 0.5,
            "ddG_complex": c["total"],
            "ddG_chain": a["total"],
            "vdw": c["vdw"] - a["vdw"],
            "elec": c["elec"] - a["elec"],
            "hbond_sc": c["sc_hbond"] - a["sc_hbond"],
            "hbond_bb": c["bb_hbond"] - a["bb_hbond"],
            "solv_polar": c["solv_polar"] - a["solv_polar"],
            "solv_hydrophobic": c["solv_hydrophobic"] - a["solv_hydrophobic"],
        })

    data.sort(key=lambda r: -r["ddG_int"])

    csv_path = os.path.join(args.outdir, f"ddG_interface_{args.label}.csv")
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(data[0]))
        w.writeheader()
        w.writerows(data)

    hotspots = [r for r in data if r["ddG_int"] >= args.cutoff]
    print(f"Residues analysed        : {len(data)}")
    print(f"Hotspots (>= {args.cutoff} kcal/mol) : {len(hotspots)}")
    print(f"Sum of ddG_int           : {sum(r['ddG_int'] for r in data):.2f} kcal/mol")
    print(f"Table written to         : {csv_path}")

    colors = {"hydrophobic": "#4C72B0", "charged": "#C44E52",
              "polar": "#55A868", "other": "#8C8C8C"}

    # ---- Figure 1: per-residue ddG, sorted ----
    fig, ax = plt.subplots(figsize=(13, 5))
    xs = range(len(data))
    ax.bar(xs, [r["ddG_int"] for r in data],
           yerr=[r["sd"] for r in data], capsize=2,
           color=[colors[r["class"]] for r in data],
           edgecolor="black", linewidth=0.4)
    ax.axhline(0, color="black", linewidth=0.8)
    ax.axhline(args.cutoff, color="black", linestyle="--", linewidth=0.8)
    ax.text(len(data) - 0.5, args.cutoff, f" cutoff {args.cutoff}",
            va="bottom", ha="right", fontsize=8)
    ax.set_xticks(list(xs))
    ax.set_xticklabels([r["residue"] for r in data], rotation=90, fontsize=7)
    ax.set_ylabel(r"$\Delta\Delta G_{interaction}$ (kcal/mol)")
    ax.set_title(f"Alanine scan of interface {args.label}: "
                 f"{len(hotspots)} of {len(data)} residues above "
                 f"{args.cutoff} kcal/mol")
    handles = [plt.Rectangle((0, 0), 1, 1, color=c, ec="black", lw=0.4)
               for c in colors.values()]
    ax.legend(handles, colors.keys(), frameon=False, fontsize=8)
    fig.tight_layout()
    f1 = os.path.join(args.outdir, f"ala_scanning_{args.label}.png")
    fig.savefig(f1, dpi=200)
    plt.close(fig)

    # ---- Figure 2: energy decomposition of the top residues ----
    top = data[:args.top]
    comps = [("vdw", "van der Waals", "#4C72B0"),
             ("elec", "electrostatics", "#C44E52"),
             ("hbond_sc", "side-chain H-bond", "#55A868"),
             ("solv_hydrophobic", "hydrophobic solvation", "#DD8452"),
             ("solv_polar", "polar solvation", "#8172B3")]
    fig, ax = plt.subplots(figsize=(11, 5))
    xs = range(len(top))
    pos = [0.0] * len(top)
    neg = [0.0] * len(top)
    for key, lab, col in comps:
        vals = [r[key] for r in top]
        base = [pos[i] if v >= 0 else neg[i] for i, v in enumerate(vals)]
        ax.bar(xs, vals, bottom=base, color=col, label=lab,
               edgecolor="black", linewidth=0.3)
        for i, v in enumerate(vals):
            if v >= 0:
                pos[i] += v
            else:
                neg[i] += v
    ax.plot(xs, [r["ddG_int"] for r in top], "ko-", markersize=4,
            linewidth=1, label=r"total $\Delta\Delta G$")
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_xticks(list(xs))
    ax.set_xticklabels([r["residue"] for r in top], rotation=45, ha="right")
    ax.set_ylabel("contribution (kcal/mol)")
    ax.set_title(f"Energy decomposition of the {len(top)} most relevant residues "
                 f"({args.label})")
    ax.legend(frameon=False, fontsize=8, ncol=2)
    fig.tight_layout()
    f2 = os.path.join(args.outdir, f"components_{args.label}.png")
    fig.savefig(f2, dpi=200)
    plt.close(fig)

    print(f"Figures written to       : {f1}\n                           {f2}")


if __name__ == "__main__":
    main()