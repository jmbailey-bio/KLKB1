"""Render four print figures directly from the exported study tables."""
from io import BytesIO
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
from rdkit import Chem
from rdkit.Chem import Draw, rdCoordGen, rdDepictor

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "figures"
TEAL = "#087c73"
RUST = "#ae582e"
GRAY = "#52606c"
INK = "#233642"
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 12,
    "axes.titleweight": "bold",
    "axes.titlelocation": "left",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": "#acb6bd",
    "axes.labelcolor": INK,
    "text.color": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "axes.axisbelow": True,
    "legend.frameon": False,
})


def read(name):
    return pd.read_csv(ROOT / name)


def caption(fig, title, note, name):
    fig.suptitle(title, x=0.02, y=0.985, ha="left", fontsize=14, fontweight="bold", color="#16343a")
    fig.text(0.5, 0.012, note, ha="center", va="bottom", color=GRAY, fontsize=8.5, linespacing=1.35)
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / name, dpi=300, facecolor="white")
    plt.close(fig)


def genomics():
    d = read("geo_klkb1_audit_results.csv")
    g = d.query("panel").sort_values("difference")
    other = d.query("not panel")
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.4, 5.0), gridspec_kw={"width_ratios": [1.15, 1]})
    fig.subplots_adjust(left=0.12, right=0.98, top=0.80, bottom=0.25, wspace=0.32)
    a.axvline(0, lw=0.9, color=GRAY)
    a.errorbar(
        g.difference, range(len(g)),
        xerr=[g.difference - g.ci_low, g.ci_high - g.difference],
        fmt="o", color=TEAL, capsize=3, lw=1.4, ms=6,
    )
    a.set_yticks(range(len(g)), g.probe.str.replace("hsa-", "", regex=False))
    a.set_xlim(-1.0, 1.0)
    a.set_xticks([-1.0, -0.5, 0.0, 0.5, 1.0])
    a.set_xlabel("HAE − control, mean log₂(count + 1)")
    a.set_title("A.  Endothelial candidate panel", pad=10)
    a.grid(axis="x", alpha=0.15)
    b.scatter(other.difference, -np.log10(other.welch_p), s=12, color="#b7c3cb", alpha=0.85, edgecolors="none", label=f"Other {len(other)} human probes")
    b.scatter(g.difference, -np.log10(g.welch_p), s=28, color=TEAL, zorder=3, label=f"Nominated {len(g)}-probe panel")
    b.set_xlim(-1.0, 1.5)
    b.set_xticks([-1.0, -0.5, 0.0, 0.5, 1.0, 1.5])
    b.set_ylim(0, 4)
    b.set_yticks([0, 1, 2, 3, 4])
    b.set_xlabel("Mean difference")
    b.set_ylabel("−log₁₀ Welch P")
    b.set_title("B.  All human probes", pad=10)
    b.grid(axis="both", alpha=0.12)
    b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.19), ncol=2, fontsize=8.5, handletextpad=0.4, columnspacing=1.0)
    caption(
        fig,
        "Plasma exosome miRNA abundance",
        f"Panel A shows pointwise 95% Welch intervals. In B, two teal pairs overlap (miR-126-3p/miR-21-5p; miR-210-3p/miR-92a-3p).",
        "figure1_exosomes.png",
    )


def safety():
    f = read("faers_klkb1_results.csv")
    d = f.query('section=="Coverage"').sort_values("a_total")
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.4, 5.0), gridspec_kw={"width_ratios": [1.05, 1]})
    fig.subplots_adjust(left=0.16, right=0.98, top=0.80, bottom=0.24, wspace=0.16)
    y = np.arange(len(d))
    a.barh(y, d.a_total, color="#d5e0e2", height=0.72, label="Full union", zorder=1)
    a.barh(y, d.a_events, color=TEAL, height=0.72, label="Generic field", zorder=2)
    a.set_yticks(y, d.arm_a)
    a.set_xlabel("Report IDs per arm")
    a.set_xlim(0, 1000)
    a.set_xticks([0, 200, 400, 600, 800, 1000])
    for i, n in enumerate(d.a_total):
        a.text(n + 12, i, f"{int(n)}", va="center", fontsize=8.5, color=INK)
    a.set_title("A.  Ascertainment", pad=10)
    a.legend(loc="upper center", bbox_to_anchor=(0.48, -0.18), ncol=2, fontsize=9, handlelength=1.2)
    for offset, ep, color in [(-0.18, "under 6", RUST), (0.18, "under 18", TEAL)]:
        t = f.query('section=="Metadata" and endpoint==@ep').set_index("arm_a").loc[d.arm_a]
        b.barh(y + offset, t.a_pct, height=0.30, color=color, label=ep, zorder=2)
        for i, v in enumerate(t.a_pct):
            b.text(v + 0.15, i + offset, "0%" if v == 0 else f"{v:.1f}%", va="center", fontsize=8, color=INK)
    b.set_title("B.  Pediatric age in reports", pad=10)
    b.set_yticks(y, [])
    b.set_xlim(0, 10)
    b.set_xticks([0, 2, 4, 6, 8, 10])
    b.set_xlabel("Percent of all reports in each arm")
    b.legend(loc="upper center", bbox_to_anchor=(0.50, -0.18), ncol=2, fontsize=9)
    caption(
        fig,
        "Drug ascertainment and reported pediatric ages",
        "Receipt year 2026. Missing ages remain in the denominators. The under-6 threshold is nested inside under 18.",
        "figure2_faers.png",
    )


def structures():
    d = read("klkb1_pdb_sasa_summary.csv")
    t = d[d.release.str.startswith("2026")].sort_values(["target", "resolution_A"])
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.4, 4.9), gridspec_kw={"width_ratios": [1, 1.2]})
    fig.subplots_adjust(left=0.10, right=0.98, top=0.80, bottom=0.26, wspace=0.28)
    y = np.arange(len(t))
    colors = np.where(t.target == "P03952", TEAL, RUST)
    a.barh(y, t.burial_pct, color=colors, height=0.62)
    a.set_yticks(y, t.pdb)
    a.invert_yaxis()
    for i, v in enumerate(t.burial_pct):
        a.text(v + 1.2, i, f"{v:.1f}%", va="center", fontsize=8)
    a.set_xlim(0, 100)
    a.set_xticks([0, 20, 40, 60, 80, 100])
    a.set_xlabel("Ligand SASA buried (%)")
    a.set_title("A.  New assemblies", pad=10)
    n = t[t.target == "P03952"].sort_values("resolution_A")
    groups = [
        ("S1", ["S1_area"], TEAL),
        ("S4", ["S4_area"], "#7eb8b0"),
        ("Triad", ["triad_area"], "#314359"),
        ("Primed", [x for x in n.columns if "prime" in x], "#c4846a"),
        ("Other", ["other_area"], "#d9d3c5"),
    ]
    x = np.arange(len(n))
    base = np.zeros(len(n))
    for label, cols, color in groups:
        vals = n[cols].fillna(0).sum(axis=1).to_numpy()
        b.bar(x, vals, bottom=base, label=label, color=color, width=0.72)
        base += vals
    for i, v in enumerate(base):
        b.text(i, v + 12, f"{v:.0f}", ha="center", fontsize=8.5)
    b.set_ylim(0, 600)
    b.set_yticks([0, 150, 300, 450, 600])
    b.set_xticks(x, n.pdb)
    b.set_ylabel("Occluded ligand area (Å²)")
    b.set_title("B.  Kallikrein pocket attribution", pad=10)
    b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=5, fontsize=8.5, columnspacing=0.9, handlelength=1.1)
    caption(
        fig,
        "Ligand burial in the 2026 kallikrein and B2 receptor structures",
        "Teal identifies KLKB1 and rust B2R in A. Primed bins in B use a transferred substrate-side reference.",
        "figure3_pockets.png",
    )


def _draw(ax, smiles, ref, title):
    mol = Chem.MolFromSmiles(smiles)
    rdCoordGen.AddCoords(mol)
    extras = []
    if ref is not None:
        match = mol.GetSubstructMatch(ref)
        core = set(match)
        extras = [i for i in range(mol.GetNumAtoms()) if i not in core]
    drawer = Draw.rdMolDraw2D.MolDraw2DCairo(680, 560)
    opt = drawer.drawOptions()
    opt.padding = 0.10
    opt.additionalAtomLabelPadding = 0.18
    opt.bondLineWidth = 2.0
    opt.minFontSize = 18
    opt.maxFontSize = 26
    colors = {i: (0.78, 0.92, 0.90) for i in extras}
    if extras:
        Draw.PrepareAndDrawMolecule(drawer, mol, highlightAtoms=extras, highlightAtomColors=colors)
    else:
        Draw.PrepareAndDrawMolecule(drawer, mol)
    drawer.FinishDrawing()
    ax.imshow(Image.open(BytesIO(drawer.GetDrawingText())))
    ax.set_axis_off()
    ax.set_title(title, loc="center", fontsize=10, fontweight="bold", pad=4, color=INK)


def chemistry():
    d = read("klkb1_inhibitor_candidates.csv")
    sim = d.query('category=="Computational analog"')
    parent = d[d.pdb.eq(sim.pdb.iloc[0]) & d.category.eq("Deposited ligand")].iloc[0]
    fig = plt.figure(figsize=(11.4, 7.1))
    outer = fig.add_gridspec(2, 1, left=0.07, right=0.98, top=0.86, bottom=0.08, hspace=0.46, height_ratios=[0.88, 1.38])
    top_gs = outer[0].subgridspec(1, 2, wspace=0.28)
    bot_gs = outer[1].subgridspec(1, 3, wspace=0.10)
    sub = pd.concat([d[d.compound.eq("berotralstat")], parent.to_frame().T, sim], ignore_index=True)
    x = np.arange(len(sub))
    labels = ["Bero", parent.compound, *[s.replace("KLKB1-", "") for s in sim.compound]]
    for idx, key, title, ylim, yticks, ylab in [
        (0, "cLogP", "A.  Calculated lipophilicity", (2, 6), [2, 3, 4, 5, 6], "cLogP"),
        (1, "TPSA", "B.  Polar surface area", (80, 180), [80, 100, 120, 140, 160, 180], "TPSA (Å²)"),
    ]:
        a = fig.add_subplot(top_gs[0, idx])
        v = sub[key].astype(float).to_numpy()
        a.scatter([x[0]], [v[0]], color=RUST, s=46, zorder=3, label="Berotralstat")
        a.scatter([x[1]], [v[1]], color=GRAY, s=46, zorder=3, label=f"{parent.compound} ({parent.pdb})")
        a.scatter(x[2:], v[2:], color=TEAL, s=46, zorder=3, label="KLKB1-OPT-1–6")
        a.set_xticks(x, labels, fontsize=8)
        a.set_xlim(-0.6, len(sub) - 0.4)
        a.set_ylim(*ylim)
        a.set_yticks(yticks)
        a.set_ylabel(ylab)
        a.set_title(title, pad=8)
        a.grid(axis="y", alpha=0.18)
        if idx == 0:
            a.legend(loc="upper center", bbox_to_anchor=(1.14, -0.22), ncol=3, fontsize=8.8, handletextpad=0.4, columnspacing=1.5)
    ref = Chem.MolFromSmiles(parent.smiles)
    rdCoordGen.AddCoords(ref)
    picks = [parent, sim.iloc[0], sim.loc[sim.cLogP.idxmin()]]
    for j, r in enumerate(picks):
        ax = fig.add_subplot(bot_gs[0, j])
        prefix = "C.  " if j == 0 else ""
        _draw(ax, r.smiles, None if j == 0 else ref, prefix + r.compound)
    caption(
        fig,
        "Single-site substitutions on the deposited scaffold",
        f"Bero = berotralstat. {parent.compound} is the {parent.pdb} ligand. Teal shading in C marks atoms added at C2 across the six computational analogs.",
        "figure4_chemistry.png",
    )


if __name__ == "__main__":
    genomics()
    safety()
    structures()
    chemistry()
