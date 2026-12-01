from pathlib import Path
import argparse
import hashlib
import json
import subprocess
import sys
import traceback

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

from Bio import Phylo
from PIL import Image

ROOT = Path(__file__).resolve().parents[2]
TABLES = ROOT / "tables"

P06 = Path.home() / "LAB_FM_PIPELINE_P06_v001"
P07 = Path.home() / "LAB_FM_PIPELINE_P07_PREPARATION_v001"

OUT = ROOT / "figures/P09_AUTOMATED_FIGURE_PIPELINE_v003"

DIRS = [
    "pdf", "svg", "tiff", "preview",
    "data", "captions", "qc", "renders"
]

for name in DIRS:
    (OUT / name).mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8,
    "axes.titlesize": 9,
    "axes.labelsize": 8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "figure.facecolor": "white",
    "savefig.facecolor": "white"
})

BLUE = "#0072B2"
ORANGE = "#E69F00"
GREEN = "#009E73"
RED = "#D55E00"
PURPLE = "#CC79A7"
GREY = "#999999"
LIGHT = "#DDDDDD"

INPUTS = set()

def sha(p):
    return hashlib.sha256(
        Path(p).read_bytes()
    ).hexdigest()

def table(name):
    p = TABLES / name
    INPUTS.add(p)
    return pd.read_csv(p, sep="\t")

def mm(w, h):
    return w / 25.4, h / 25.4

def panel(ax, letter):
    ax.text(
        -0.08, 1.05, letter,
        transform=ax.transAxes,
        fontsize=12,
        fontweight="bold",
        va="bottom"
    )

def save(fig, n, caption):

    name = f"Fig_{n:02d}"

    for ext, folder, dpi in [
        ("pdf", "pdf", 600),
        ("svg", "svg", 600),
        ("tiff", "tiff", 600),
        ("png", "preview", 160)
    ]:

        options = {}

        if ext == "tiff":
            options["pil_kwargs"] = {
                "compression": "tiff_lzw"
            }

        fig.savefig(
            OUT / folder / f"{name}.{ext}",
            dpi=dpi,
            **options
        )

    (OUT / "captions" / f"{name}.txt").write_text(
        caption + "\n",
        encoding="utf-8"
    )

    plt.close(fig)

    print(f"PASS: {name}", flush=True)

def export_data(df, name):
    df.to_csv(
        OUT / "data" / f"{name}.tsv",
        sep="\t",
        index=False
    )

# ========================================
# INPUT INTEGRITY
# ========================================

def preflight():

    manifest = (
        ROOT / "figures/qc/"
        "SHA256SUMS_FIGURE_INPUTS.txt"
    )

    subprocess.run(
        ["sha256sum", "-c", str(manifest)],
        cwd=ROOT,
        check=True
    )

    models = table(
        "IJM_STRUCTURAL_MODEL_CONFIDENCE.tsv"
    )

    assert len(models) == 10

    for _, r in models.iterrows():

        p = P07 / r.PDB_path

        assert p.is_file(), str(p)

        assert sha(p) == r.PDB_SHA256, str(p)

        INPUTS.add(p)

    trees = sorted(
        P06.glob(
            "results/families/*/*.treefile"
        )
    )

    assert len(trees) == 9

    INPUTS.update(trees)

    for pdb in [
        "1E58", "1POW", "1TRE",
        "2NPX", "3EY9", "6TQH"
    ]:

        p = P07 / "structures/PDB" / f"{pdb}.cif"

        assert p.is_file(), str(p)

        INPUTS.add(p)

    subprocess.run(
        ["pymol", "-cq", "-d", "quit"],
        check=True
    )

    print("PASS: preflight", flush=True)

# ========================================
# FIGURE 1 – WORKFLOW
# ========================================

def figure1():

    fig, ax = plt.subplots(
        figsize=mm(175, 220)
    )

    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis("off")

    steps = [
        (
            "Input dataset",
            "507 assemblies | 411 L. plantarum | 28 markers | 31 entries"
        ),
        (
            "P01–P04: Annotation and sequence inventory",
            "Separate gene-symbol and EC rules | BLASTP | Pfam | CDS QC"
        ),
        (
            "P05.1–P05.2: Reference calibration",
            "Target and differential references • frozen criteria"
        ),
        (
            "P05.3: Proteome-wide reassessment",
            "1,558,611 loci | 310,651 unique AA sequences | E3–E5"
        ),
        (
            "P05.4: Targeted genomic validation",
            "TBLASTN • reading frames • CDS and ORF boundaries"
        ),
        (
            "P06: Evolutionary assessment",
            "Sequence diversity • copy number • ML phylogenies"
        ),
        (
            "P07: Structural and mechanistic assessment",
            "AlphaFold • global and local geometry • PAE"
        ),
        (
            "P08: Evidence integration",
            "Annotation ≠ family membership ≠ biochemical function"
        )
    ]

    ys = np.linspace(9.3, 0.7, len(steps))

    for i, ((title, subtitle), y) in enumerate(
        zip(steps, ys)
    ):

        ax.add_patch(Rectangle(
            (0.55, y - 0.42),
            8.9, 0.84,
            facecolor="#EDF5F8",
            edgecolor=BLUE,
            linewidth=0.9
        ))

        ax.text(
            5, y + 0.13, title,
            ha="center", va="center",
            fontweight="bold", fontsize=9
        )

        ax.text(
            5, y - 0.17, subtitle,
            ha="center", va="center",
            fontsize=7.2
        )

        if i < len(steps) - 1:

            ax.annotate(
                "",
                xy=(5, ys[i+1]+0.43),
                xytext=(5, y-0.43),
                arrowprops={
                    "arrowstyle": "->",
                    "color": BLUE
                }
            )

    fig.subplots_adjust(
        left=0.02, right=0.98,
        top=0.98, bottom=0.02
    )

    save(
        fig, 1,
        "Fig. 1. Evidence-stratified analytical workflow "
        "for fermentation-associated protein repertoires."
    )

# ========================================
# FIGURE 2 – ANNOTATION DISCORDANCE
# ========================================

def figure2():

    d = table(
        "IJM_ALL28_ANNOTATION_SYNTHESIS.tsv"
    )

    assert len(d) == 28

    y = np.arange(len(d))

    fig, axs = plt.subplots(
        1, 3,
        figsize=mm(175, 210),
        sharey=True,
        layout="constrained"
    )

    cols = [
        "gene_only_loci",
        "EC_only_loci",
        "gene_plus_EC_loci"
    ]

    assert (
        d[cols].sum(axis=1) == d.original_loci
    ).all()

    left = np.zeros(len(d))

    for col, label, color in zip(
        cols,
        ["Gene only", "EC only", "Both"],
        [BLUE, ORANGE, GREEN]
    ):

        v = 100*d[col]/d.original_loci

        axs[0].barh(
            y, v, left=left,
            color=color,
            label=label
        )

        left += v.to_numpy()

    axs[0].set_yticks(y, d.marker)
    for label in axs[0].get_yticklabels():
        label.set_fontstyle("italic")
    axs[0].invert_yaxis()
    axs[0].set_xlim(0, 100)
    axs[0].set_xlabel("Original associations (%)")
    axs[0].legend(
        fontsize=6,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01)
    )

    axs[1].barh(
        y,
        d.original_E3_pct,
        color=GREEN
    )

    axs[1].set_xlim(0, 100)
    axs[1].set_xlabel("Original E3 support (%)")

    axs[2].barh(
        y,
        d.additional_E3_loci,
        color=PURPLE
    )

    axs[2].set_xlabel("Additional E3 associations")

    for ax, letter in zip(axs, "ABC"):
        panel(ax, letter)

    export_data(d, "Fig02_annotation")

    save(
        fig, 2,
        "Fig. 2. Annotation-based marker inventories "
        "and family-level reassessment. "
        "(A) Composition of original marker–locus "
        "associations by annotation rule. "
        "(B) Percentage of original associations "
        "receiving E3 support. "
        "(C) Additional E3-supported associations. "
        "E3 is family-level support, not verified activity."
    )

# ========================================
# FIGURE 3 – PROTEIN REPERTOIRE
# ========================================

def figure3():

    d = table("IJM_ALL28_MASTER_TABLE.tsv")

    assert len(d) == 28

    y = np.arange(len(d))

    fig, axs = plt.subplots(
        1, 3,
        figsize=mm(175, 210),
        sharey=True,
        layout="constrained"
    )

    axs[0].barh(
        y-0.18,
        d.diversity_all_unique_AA,
        height=0.34,
        color=BLUE,
        label="All assemblies"
    )

    axs[0].barh(
        y+0.18,
        d.diversity_lp_unique_AA,
        height=0.34,
        color=GREEN,
        label="L. plantarum"
    )

    axs[0].set_yticks(y, d.gene_symbol)
    for label in axs[0].get_yticklabels():
        label.set_fontstyle("italic")
    axs[0].invert_yaxis()
    axs[0].set_xlabel("Distinct AA sequences")
    axs[0].legend(fontsize=6)

    axs[1].barh(
        y,
        100*d.diversity_lp_multicopy_assemblies/411,
        color=ORANGE
    )

    axs[1].set_xlim(0, 100)
    axs[1].set_xlabel("L. plantarum multicopy (%)")
    axs[1].set_title("411 assemblies")

    axs[2].barh(
        y,
        d.diversity_lp_max_copies,
        color=PURPLE
    )

    axs[2].set_xlabel("Maximum supported copies")
    axs[2].set_title("L. plantarum")
    axs[2].set_xlim(0, 10)

    pox_idx = np.flatnonzero(
        d.gene_symbol.eq("pox")
    )[0]

    axs[2].text(
        d.diversity_lp_max_copies.iloc[pox_idx]+0.15,
        pox_idx,
        str(d.diversity_lp_max_copies.iloc[pox_idx]),
        va="center",
        fontsize=7
    )

    fba_idx = np.flatnonzero(
        d.gene_symbol.eq("fba")
    )[0]

    axs[2].text(
        0.15, fba_idx,
        "Uncertain",
        va="center", fontsize=6,
        color="#777777"
    )

    for ax, letter in zip(axs, "ABC"):
        panel(ax, letter)

    export_data(
        d[[
            "marker_id", "gene_symbol",
            "diversity_all_unique_AA",
            "diversity_lp_unique_AA",
            "diversity_lp_multicopy_assemblies",
            "diversity_lp_max_copies"
        ]],
        "Fig03_diversity"
    )

    save(
        fig, 3,
        "Fig. 3. Diversity of E3-supported protein "
        "repertoires. (A) Distinct full-length amino "
        "acid sequences. (B) Percentage of all 411 "
        "L. plantarum assemblies with multiple "
        "supported loci. (C) Maximum supported "
        "copy number within L. plantarum. "
        "Zero supported loci do not establish absence."
    )

# ========================================
# FIGURE 4 – PHYLOGENETIC COEXISTENCE
# ========================================


def draw_qualified_tree(ax, tree, group):

    base = (
        Path.home()
        / "LAB_FM_PIPELINE_P06_INTERPRETATION_v001"
    )

    membership_path = (
        base / "TREE_SPLIT_MEMBERSHIP.tsv"
    )

    splits_path = base / "FOCUS_SPLITS.tsv"

    refs_path = base / "REFERENCE_PLACEMENT.tsv"

    INPUTS.update([
        membership_path, splits_path, refs_path
    ])

    membership = pd.read_csv(
        membership_path, sep="\t"
    )

    splits = pd.read_csv(
        splits_path, sep="\t"
    )

    refs = pd.read_csv(
        refs_path, sep="\t"
    )

    edge = {
        "dPGM": "dPGM.034",
        "Npr_like": "Npr_like.115"
    }[group]

    a = set(
        membership.loc[
            membership.side.eq(edge+"A"),
            "tree_tip"
        ]
    )

    b = set(
        membership.loc[
            membership.side.eq(edge+"B"),
            "tree_tip"
        ]
    )

    tips = {
        c.name for c in tree.get_terminals()
    }

    assert a and b
    assert a.isdisjoint(b)
    assert a | b == tips

    for c in tree.find_clades():

        names = {
            t.name for t in c.get_terminals()
        }

        if names <= a:
            c.color = BLUE

        elif names <= b:
            c.color = ORANGE

        else:
            c.color = "#555555"

        c.width = 0.65

    selected = splits[
        splits.edge.eq(edge)
    ]

    assert len(selected) == 2
    assert selected.strong.eq(1).all()

    ref_subset = refs[
        refs.group.eq(group)
    ].copy()

    ref_subset = ref_subset[
        ref_subset.ML_tip.isin(tips)
    ]

    ref_labels = {}

    for _, row in ref_subset.iterrows():

        label = str(row.frozen_ref).split("__")[-1]

        if (
            "experimental" in str(row.evidence)
            or label in ["Q88YY8", "Q88T35"]
        ):

            previous = ref_labels.get(
                row.ML_tip, []
            )

            previous.append(label)

            ref_labels[row.ML_tip] = previous

    Phylo.draw(
        tree,
        axes=ax,
        do_show=False,
        label_func=lambda c: None,
        show_confidence=False
    )

    depths = tree.depths()

    positions = {
        tip.name: i+1
        for i, tip in enumerate(
            tree.get_terminals()
        )
    }

    for tip in tree.get_terminals():

        if tip.name in ref_labels:

            ax.scatter(
                depths[tip],
                positions[tip.name],
                marker="D",
                s=14,
                color="black",
                zorder=5
            )

    r = selected.iloc[0]

    display_name = group.replace("_", "-")

    ax.set_title(
        f"{display_name}: {len(tips)} tips"
        + chr(10)
        + f"Split {edge.split('.')[-1]} | "
        + f"SH-aLRT {r.SH_aLRT:g} / "
        + f"UFBoot {r.UFBoot:g}",
        fontsize=7
    )


    from matplotlib.lines import Line2D

    legend_items = [
        Line2D(
            [0], [0], color=BLUE,
            label="Side A"
        ),
        Line2D(
            [0], [0], color=ORANGE,
            label="Side B"
        ),
        Line2D(
            [0], [0], marker="D",
            color="black",
            linestyle="None",
            markersize=3,
            label="Selected reference"
        )
    ]

    if group == "Npr_like":

        map_path = (
            OUT / "data"
            / "NPR_ML_TIP_CYSTEINE_STATES.tsv"
        )

        INPUTS.add(map_path)

        mapping = pd.read_csv(
            map_path, sep=chr(9)
        )

        assert set(mapping.ML_tip) == tips

        cf = set(
            mapping.loc[
                mapping.state.eq("cysteine_free"),
                "ML_tip"
            ]
        )

        assert len(cf) == 61
        assert cf <= b

        for tip in tree.get_terminals():

            if tip.name in cf:

                ax.scatter(
                    depths[tip],
                    positions[tip.name],
                    marker="o",
                    s=5,
                    color="#D55E00",
                    edgecolors="none",
                    zorder=4
                )

        legend_items.append(
            Line2D(
                [0], [0], marker="o",
                color="#D55E00",
                linestyle="None",
                markersize=3,
                label="Cys-free candidate"
            )
        )

    ax.legend(
        handles=legend_items,
        fontsize=5.5,
        loc="lower right",
        frameon=True
    )

    report = ref_subset.copy()

    report["displayed_reference"] = (
        report.ML_tip.isin(ref_labels)
    )

    report["split_side"] = (
        report.ML_tip.map(
            lambda t: "A" if t in a else "B"
        )
    )

    export_data(
        report,
        "Fig04_"+group+"_reference_mapping"
    )

    export_data(
        selected,
        "Fig04_"+group+"_split_support"
    )


def figure4():

    d = table("IJM_FOCUS_COEXISTENCE.tsv")

    s = table("IJM_SELECTED_PHYLOGENETIC_SPLITS.tsv")

    labels = {
        "dPGM": "dPGM",
        "Nox_like": "Nox-like",
        "Pox_PF02776": "Pox",
        "Npr_like": "Npr-like",
        "ADH_zinc_MDR": "ADH"
    }

    fig, axs = plt.subplots(
        2, 2,
        figsize=mm(175, 180),
        layout="constrained"
    )

    for ax, group, letter in [
        (axs[0,0], "dPGM", "A"),
        (axs[0,1], "Npr_like", "B")
    ]:

        p = (
            P06 / "results/families"
            / group / "p06_ml.treefile"
        )

        INPUTS.add(p)

        tree = Phylo.read(p, "newick")

        draw_qualified_tree(ax, tree, group)

        ax.set_ylabel("")
        ax.set_yticks([])
        ax.set_xlabel("Substitutions per site")
        panel(ax, letter)

    y = np.arange(len(d))

    axs[1,0].barh(
        y,
        d.LP_coexistence_pct,
        color=GREEN
    )

    axs[1,0].set_yticks(
        y, [labels[g] for g in d.group]
    )

    axs[1,0].invert_yaxis()
    axs[1,0].set_xlim(0, 110)

    for i, r in d.iterrows():

        axs[1,0].text(
            r.LP_coexistence_pct+1,
            i,
            str(r.LP_coexisting_assemblies),
            va="center", fontsize=7
        )

    axs[1,0].set_xlabel(
        "L. plantarum coexistence (%)"
    )

    panel(axs[1,0], "C")

    ax = axs[1,1]

    for i, r in d.iterrows():

        sides = s[s.edge.eq(r.edge)]

        assert len(sides) == 2

        a, b = sides.sort_values("side").iloc[
            [0,1]
        ].to_dict("records")

        ax.barh(
            i-0.17, a["loci"],
            height=0.32, color=BLUE
        )

        ax.barh(
            i+0.17, b["loci"],
            height=0.32, color=ORANGE
        )

    ax.set_yticks(
        y, [labels[g] for g in d.group]
    )

    ax.invert_yaxis()
    ax.set_xlabel("Supported loci on split sides")

    ax.legend(
        handles=[
            Rectangle((0,0),1,1,color=BLUE,label="Side A"),
            Rectangle((0,0),1,1,color=ORANGE,label="Side B")
        ],
        fontsize=6
    )

    panel(ax, "D")

    export_data(d, "Fig04_coexistence")

    export_data(
        s[s.edge.isin(d.edge)],
        "Fig04_selected_splits"
    )

    save(
        fig, 4,
        "Fig. 4. Evolutionary diversity and coexistence "
        "of divergent homologues. (A–B) ML topologies "
        "of dPGM and Npr-like proteins, displayed "
        "with selected split sides coloured blue and orange. "
        "Black diamonds identify qualified reference tips; "
        "their identifiers are given in the source tables. "
        "The display root has no ancestral interpretation. "
        "(C) Coexistence of loci on opposite sides "
        "of selected strongly supported splits within "
        "L. plantarum. (D) Locus counts on the two "
        "sides of each selected split. Side labels "
        "are arbitrary and do not establish duplication history."
    )

# ========================================
# PYMOL RENDERING
# ========================================

def model_row(candidate):

    d = table(
        "IJM_STRUCTURAL_MODEL_CONFIDENCE.tsv"
    )

    hit = d[d.candidate_id.eq(candidate)]

    assert len(hit) == 1

    return hit.iloc[0]

def render_model(
    path, name, color="marine",
    selection="all", residue=None
):

    path = Path(path).resolve()

    INPUTS.add(path)

    png = OUT / "renders" / f"{name}.png"
    pml = OUT / "renders" / f"{name}.pml"

    commands = [
        "reinitialize",
        f'load "{path}", protein',
        f"remove not ({selection})",
        "hide everything",
        "show cartoon, protein",
        f"color {color}, protein",
        "bg_color white",
        "set ray_opaque_background, on",
        "set orthoscopic, on",
        "set antialias, 2",
        "set ray_shadows, off"
    ]

    if name.startswith("ADHE_"):

        domain_table = table(
            "IJM_S_T06_ADHE_DOMAINS.tsv"
        )

        candidate = {
            "ADHE_FULL": "P07_ADHE_WCFS1",
            "ADHE_SHORT": "P07_ADHE_LABG0064"
        }[name]

        domains = domain_table[
            domain_table.candidate.eq(candidate)
        ]

        assert len(domains) == 3

        commands += [
            "set_color pf_blue, [0.0,0.447,0.698]",
            "set_color pf_orange, [0.902,0.624,0.0]",
            "set_color pf_green, [0.0,0.620,0.451]",
            "color gray70, protein"
        ]

        domain_colors = {
            "PF00171": "pf_blue",
            "PF00465": "pf_orange",
            "PF25137": "pf_green"
        }

        for _, row in domains.iterrows():

            pf = row.accession.split(".")[0]

            commands.append(
                f"color {domain_colors[pf]}, "
                f"protein and resi "
                f"{int(row.ali_start)}-"
                f"{int(row.ali_end)}"
            )

    if residue is not None:

        commands += [
            f"select site, protein and resi {residue}",
            "show sticks, site",
            "color orange, site"
        ]

    commands += [
        "orient protein",
        "zoom protein, 3",
        "ray 2200, 1800",
        f'png {png}, dpi=300',
        "quit"
    ]

    pml.write_text("\n".join(commands)+"\n")

    log = OUT / "qc" / f"{name}_pymol.log"

    with log.open("w") as f:

        subprocess.run(
            ["pymol", "-cq", str(pml)],
            stdout=f,
            stderr=subprocess.STDOUT,
            check=True
        )

    assert png.is_file(), str(log)

    return png

def image_panel(ax, path, title):

    with Image.open(path) as image:

        rgb = np.asarray(
            image.convert("RGB")
        )

    occupied = np.any(rgb < 245, axis=2)

    yy, xx = np.where(occupied)

    assert len(xx) > 0, path

    margin = 30

    crop = rgb[
        max(0, yy.min()-margin):
        min(rgb.shape[0], yy.max()+margin+1),
        max(0, xx.min()-margin):
        min(rgb.shape[1], xx.max()+margin+1)
    ]

    ax.imshow(crop)
    ax.set_title(title, fontsize=8)
    ax.axis("off")

# ========================================
# FIGURE 5 – NPR
# ========================================

def figure5():

    tax = table(
        "IJM_S_S_NPR_TAXONOMIC_DISTRIBUTION.tsv"
    )

    win = table(
        "IJM_S_T04_NPR_WINDOW_SENSITIVITY.tsv"
    )

    npr = table(
        "IJM_S_T05_NPR_DISCORDANCE.tsv"
    )

    assert tax.loci.sum() == 421
    assert tax.assemblies.sum() == 420

    fig, axs = plt.subplots(
        2, 3,
        figsize=mm(175, 170),
        layout="constrained"
    )

    ref = OUT / "overlays/NPR_GLOBAL_OVERLAY.png"

    pa = OUT / "overlays/NPR_CYS_LOCAL_OVERLAY.png"

    pb = OUT / "overlays/NPR_CYS_FREE_LOCAL_OVERLAY.png"

    for path in [ref, pa, pb]:

        assert path.is_file()

        INPUTS.add(path)

    for ax, p, title, letter in zip(
        axs[0],
        [ref, pa, pb],
        [
            "Global superposition",
            "Cys-containing region",
            "Cys-free region"
        ],
        "ABC"
    ):

        image_panel(ax,p,title)
        panel(ax,letter)

    ax = axs[1,0]

    ax.bar(
        ["Cys present", "Cys-free"],
        [78,61],
        color=[BLUE,ORANGE]
    )

    ax.tick_params(
        axis="x", labelrotation=25
    )

    ax.set_ylabel("Distinct AA sequences")

    for i, n in enumerate([78, 61]):
        ax.text(
            i, n+2, str(n),
            ha="center", fontsize=8
        )

    ax.set_ylim(0, 90)
    panel(ax,"D")

    ax = axs[1,1]

    for i, (name, g) in enumerate(
        win.groupby("candidate")
    ):

        g = g.sort_values("window_radius")

        label = {
            "NPR_A_C42": "A: Cys",
            "NPR_B_C42": "B: Cys",
            "NPR_B_UNRESOLVED42": "Cys-free"
        }.get(name, name)

        ax.plot(
            g.window_radius,
            g.local_fit_RMSD_A,
            marker="o",
            label=label
        )

        for _, r in g.iterrows():

            ax.annotate(
                f'{int(r.mapped_CA)}/{int(r.requested_CA)}',
                (r.window_radius, r.local_fit_RMSD_A),
                xytext=(1, 5 if i != 1 else -9),
                textcoords="offset points",
                fontsize=5
            )

    ax.set_xlabel("Window radius")
    ax.set_ylabel("Local CA RMSD (Å)")
    ax.legend(fontsize=5)
    panel(ax,"E")

    ax = axs[1,2]

    tax = tax.sort_values("loci")

    ax.barh(
        tax.Species_current.str.replace(
            "Lactiplantibacillus ", "L. ",
            regex=False
        ),
        tax.loci,
        color=ORANGE
    )

    ax.set_xlabel("Cysteine-free loci")
    panel(ax,"F")

    export_data(tax,"Fig05_taxonomy")
    export_data(win,"Fig05_local_windows")
    export_data(npr,"Fig05_NPR_metrics")

    save(
        fig,5,
        "Fig. 5. Mechanistic discordance of cysteine-free "
        "Npr-like proteins. (A) Global least-squares "
        "superposition of the experimental 2NPX reference "
        "(grey) and the cysteine-free representative "
        "(orange), using 432 TM-align-mapped C-alpha pairs. "
        "(B-C) Corresponding reference catalytic regions "
        "after global fitting of the cysteine-containing "
        "(blue) and cysteine-free (orange) representatives. "
        "The modified reference catalytic cysteine OCS42 "
        "is shown in red. "
        "(D) Distribution of distinct protein sequences "
        "by cysteine content. "
        "(E) Local-fit RMSD and mapped/requested C-alpha "
        "counts across window sizes. "
        "Unequal alignment coverage limits direct RMSD "
        "comparison. "
        "(F) Taxonomic distribution of cysteine-free loci. "
        "The structural images illustrate the global fit, "
        "whereas panel E reports independently fitted "
        "local windows."
    )


# ========================================
# FIGURE 6 – LOCAL FUNCTIONAL GEOMETRY
# ========================================

def figure6():

    d = table(
        "IJM_LOCAL_STRUCTURAL_COMPARISON.tsv"
    )

    d = d[
        d.family.isin(["dPGM","Pox","TPI"])
    ].copy()

    d["site"] = (
        d.reference_AA.astype(str)
        + d.pdb_author_residue.astype(str)
    )

    fig, axs = plt.subplots(
        3,1,
        figsize=mm(175, 165),
        layout="constrained"
    )

    for ax, family, letter in zip(
        axs,
        ["dPGM","Pox","TPI"],
        "ABC"
    ):

        g = d[d.family.eq(family)].copy()

        assert len(g) > 0

        y = np.arange(len(g))

        labels = (
            g.candidate.astype(str)
            + " | " + g.site
        )

        ax.barh(
            y-0.18,
            g.local_fit_RMSD_A,
            height=0.32,
            color=GREEN,
            label="Local fit"
        )

        ax.barh(
            y+0.18,
            g.global_fit_local_RMSD_A,
            height=0.32,
            color=BLUE,
            label="After global fit"
        )

        ax.set_yticks(y, labels, fontsize=7)
        ax.invert_yaxis()
        ax.set_title(family)
        ax.set_xlabel("Local Cα RMSD (Å)")
        ax.set_xlim(
            0,
            1.08 * d[
                [
                    "local_fit_RMSD_A",
                    "global_fit_local_RMSD_A"
                ]
            ].max().max()
        )
        ax.legend(fontsize=6)

        panel(ax,letter)

    export_data(d,"Fig06_functional_geometry")

    save(
        fig,6,
        "Fig. 6. Quantitative conservation of selected "
        "functional regions in dPGM, Pox and TPI. "
        "Local backbone RMSD values after independent "
        "local fitting are compared with local RMSD "
        "following global CA superposition. "
        "Residue labels refer to experimental PDB "
        "author numbering."
    )

# ========================================
# FIGURE 7 – ADHE
# ========================================

def load_pae(candidate):

    r = model_row(candidate)

    p = P07/r.PDB_path

    score = p.with_name(
        p.name.replace(
            "_unrelaxed_", "_scores_"
        ).replace(".pdb", ".json")
    )

    assert score.is_file(), str(score)

    INPUTS.add(score)

    data = json.loads(score.read_text())

    pae = np.asarray(data["pae"],dtype=float)

    assert pae.shape == (
        int(r.length),int(r.length)
    )

    assert np.isfinite(pae).all()

    return pae

def figure7():

    d = table("IJM_S_T06_ADHE_DOMAINS.tsv")

    summary = table(
        "IJM_S_T07_ADHE_PAE_SUMMARY.tsv"
    )

    candidates = [
        "P07_ADHE_WCFS1",
        "P07_ADHE_LABG0064"
    ]

    colors = {
        "PF00171": BLUE,
        "PF00465": ORANGE,
        "PF25137": GREEN
    }

    fig, axs = plt.subplots(
        4,2,
        figsize=mm(175, 230),
        layout="constrained"
    )

    ax = axs[0,0]

    for i,c in enumerate(candidates):

        g = d[d.candidate.eq(c)]

        length = int(g.protein_length.iloc[0])

        ax.plot(
            [1,length],[i,i],
            color=GREY,linewidth=3
        )

        for _,r in g.iterrows():

            pf = r.accession.split(".")[0]

            ax.barh(
                i,
                r.ali_end-r.ali_start+1,
                left=r.ali_start,
                height=0.35,
                color=colors[pf]
            )

    ax.set_yticks(
        [0,1],["Full","Short"]
    )

    ax.invert_yaxis()
    ax.set_xlabel("Protein sequence position")

    ax.legend(
        handles=[
            Rectangle(
                (0,0),1,1,
                color=color,label=pf
            )
            for pf,color in colors.items()
        ],
        fontsize=6
    )

    panel(ax,"A")

    ax = axs[0,1]

    profiles = list(colors)

    for i,c in enumerate(candidates):

        g = d[d.candidate.eq(c)].copy()

        g["pf"] = g.accession.str.split(".").str[0]

        v = 100*g.set_index("pf").loc[
            profiles,"model_coverage"
        ]

        ax.bar(
            np.arange(3)+(i-0.5)*0.34,
            v,
            width=0.32,
            color=[BLUE,ORANGE][i],
            label=["Full","Short"][i]
        )

    ax.set_xticks(
        range(3),profiles,
        rotation=20
    )

    ax.set_ylabel("Pfam model coverage (%)")
    ax.set_ylim(0,110)
    ax.legend(fontsize=6)
    panel(ax,"B")

    for i,c in enumerate(candidates):

        r = model_row(c)

        png = (
            OUT / "overlays" /
            [
                "ADHE_FULL_COMMON_VIEW.png",
                "ADHE_SHORT_COMMON_VIEW.png"
            ][i]
        )

        assert png.is_file()

        INPUTS.add(png)

        axs[1,i].imshow(plt.imread(png))
        axs[1,i].axis("off")

        axs[1,i].set_title(
            f'{["Full","Short"][i]} AdhE: '
            f'{int(r.length)} aa'
        )

        panel(axs[1,i],"CD"[i])

    for i,c in enumerate(candidates):

        ax = axs[2,i]

        pae = load_pae(c)

        im = ax.imshow(
            pae,
            cmap="viridis_r",
            vmin=0,vmax=30,
            origin="upper",
            extent=[
                0.5, pae.shape[1]+0.5,
                pae.shape[0]+0.5, 0.5
            ],
            interpolation="nearest"
        )

        ax.set_title(
            ["Full: rank-1 PAE",
             "Short: rank-1 PAE"][i]
        )

        ax.set_xlabel("Residue position")
        ax.set_ylabel("Residue position")

        domains = d[d.candidate.eq(c)]

        for _, domain in domains.iterrows():

            for boundary in [
                domain.ali_start,
                domain.ali_end
            ]:

                ax.axvline(
                    boundary,
                    color="white",
                    linewidth=0.45,
                    alpha=0.75
                )

                ax.axhline(
                    boundary,
                    color="white",
                    linewidth=0.45,
                    alpha=0.75
                )

        panel(ax,"EF"[i])

    fig.colorbar(
        im, ax=list(axs[2]),
        shrink=0.7,
        label="PAE (Å)"
    )


    comparisons = [
        ("PF00171_shared", "PF00465"),
        ("PF00171_shared", "PF25137"),
        ("PF00465", "PF00171_shared"),
        ("PF25137", "PF00171_shared")
    ]

    labels = [
        "ALDH → ADH-N",
        "ALDH → ADH-C",
        "ADH-N → ALDH",
        "ADH-C → ALDH"
    ]

    for j, ax in enumerate(axs[3]):

        selected = comparisons[j*2:j*2+2]

        for k, (a,b) in enumerate(selected):

            for i,c in enumerate(candidates):

                hit = summary[
                    summary.candidate.eq(c)
                    & summary.region_a.eq(a)
                    & summary.region_b.eq(b)
                ]

                assert len(hit) == 1

                r = hit.iloc[0]

                assert int(r.models) == 5

                med = r.median_of_model_medians

                errors = [
                    [med-r.min_model_median],
                    [r.max_model_median-med]
                ]

                ax.errorbar(
                    med,
                    k+(i-0.5)*0.30,
                    xerr=errors,
                    fmt="o",
                    color=[BLUE, RED][i],
                    capsize=3,
                    label=[
                        "Full", "Short"
                    ][i] if k == 0 else None
                )

        ax.set_yticks(
            [0,1],
            labels[j*2:j*2+2],
            fontsize=7
        )

        ax.set_xlim(0,25)
        ax.invert_yaxis()
        ax.set_xlabel("PAE (Å)")
        ax.legend(fontsize=6)

        panel(ax, "GH"[j])


    export_data(d,"Fig07_domains")
    export_data(summary,"Fig07_PAE_five_models")

    save(
        fig, 7,
        "Fig. 7. Domain-profile completeness and "
        "predicted structural organization of full "
        "and shortened AdhE proteins. "
        "(A) Pfam alignment intervals. "
        "(B) Pfam model coverage. "
        "(C-D) Predicted monomers in a common "
        "coordinate frame, using least-squares "
        "superposition of 679 identical mapped "
        "C-alpha positions. "
        "(E-F) Rank-1 PAE matrices on a common "
        "colour scale, with Pfam alignment boundaries. "
        "(G-H) Median and minimum-maximum range "
        "of model-specific PAE medians across "
        "five models per protein. "
        "ALDH refers to the shared PF00171 region. "
        "The ranges are not confidence intervals. "
        "PAE represents predicted positional "
        "uncertainty, not molecular dynamics."
    )


# ========================================
# OUTPUT MANIFEST AND VERIFICATION
# ========================================

def write_manifest():

    paths = sorted(
        p for p in OUT.rglob("*")
        if p.is_file()
        and p.name != "SHA256SUMS.txt"
    )

    (OUT/"SHA256SUMS.txt").write_text(
        "".join(
            f"{sha(p)}  {p.relative_to(OUT)}\n"
            for p in paths
        )
    )

def verify():

    subprocess.run(
        ["sha256sum","-c","SHA256SUMS.txt"],
        cwd=OUT,
        check=True
    )

    rows = []

    for n in range(1,8):

        name = f"Fig_{n:02d}"

        for ext,folder in [
            ("pdf","pdf"),
            ("svg","svg"),
            ("tiff","tiff"),
            ("png","preview")
        ]:

            p = OUT/folder/f"{name}.{ext}"

            assert p.is_file()
            assert p.stat().st_size > 0

            if ext == "tiff":

                with Image.open(p) as im:

                    dpi = im.info.get("dpi")

                    assert dpi is not None

                    assert all(
                        abs(v-600)<1 for v in dpi
                    )

                    rows.append({
                        "figure":name,
                        "width_px":im.width,
                        "height_px":im.height,
                        "dpi_x":dpi[0],
                        "dpi_y":dpi[1],
                        "status":"PASS"
                    })

        assert (
            OUT/"captions"/f"{name}.txt"
        ).is_file()

    print(pd.DataFrame(rows).to_string(index=False))

    print("\nPASS: seven figures, 28 graphics files")
    print("Visual QC remains required.")

# ========================================
# CENTRAL CONTROLLER
# ========================================

if __name__ == "__main__":

    parser = argparse.ArgumentParser()

    mode = parser.add_mutually_exclusive_group(
        required=True
    )

    mode.add_argument("--preflight",action="store_true")
    mode.add_argument("--all",action="store_true")
    mode.add_argument("--verify",action="store_true")

    args = parser.parse_args()

    if args.verify:

        verify()

    elif args.preflight:

        preflight()

    else:

        preflight()

        results = []

        for n,func in enumerate([
            figure1,figure2,figure3,figure4,
            figure5,figure6,figure7
        ],start=1):

            try:

                func()

                results.append({
                    "figure":n,
                    "status":"PASS",
                    "error":""
                })

            except Exception as e:

                traceback.print_exc()

                results.append({
                    "figure":n,
                    "status":"FAIL",
                    "error":repr(e)
                })

        pd.DataFrame(results).to_csv(
            OUT/"qc/FIGURE_GENERATION_STATUS.tsv",
            sep="\t",index=False
        )

        pd.DataFrame([
            {
                "path":str(p),
                "sha256":sha(p)
            }
            for p in sorted(INPUTS)
        ]).to_csv(
            OUT/"qc/SOURCE_MANIFEST.tsv",
            sep="\t",index=False
        )

        write_manifest()

        print(
            pd.DataFrame(results).to_string(
                index=False
            )
        )

        if any(
            r["status"]!="PASS" for r in results
        ):
            sys.exit(1)

        verify()
