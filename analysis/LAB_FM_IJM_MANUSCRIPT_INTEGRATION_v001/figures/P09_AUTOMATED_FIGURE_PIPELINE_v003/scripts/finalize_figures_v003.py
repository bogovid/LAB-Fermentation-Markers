from pathlib import Path
import shutil
import sys
import hashlib

import pandas as pd

ROOT = Path.cwd()
SCRIPTS = ROOT / "figures/scripts"

OLD = (
    ROOT / "figures"
    / "P09_AUTOMATED_FIGURE_PIPELINE_v002b"
)

NEW = (
    ROOT / "figures"
    / "P09_AUTOMATED_FIGURE_PIPELINE_v003"
)

NEW.mkdir(parents=True, exist_ok=True)

# Preserve all existing Npr mapping files.
# Transfer verified outputs from v002b.

for folder in [
    "pdf", "svg", "tiff", "preview",
    "captions", "data", "overlays", "qc"
]:

    shutil.copytree(
        OLD / folder,
        NEW / folder,
        dirs_exist_ok=True
    )

mapping = (
    NEW / "data/NPR_ML_TIP_CYSTEINE_STATES.tsv"
)

assert mapping.is_file()

m = pd.read_csv(mapping, sep="\t")

assert len(m) == 140
assert m.ML_tip.is_unique

cf = m[m.state.eq("cysteine_free")]

assert len(cf) == 61
assert cf.split_side.eq("B").all()
assert not m.state.eq("mixed").any()

# Derive final generator from v002b.

src = SCRIPTS / "build_all_figures_v002b.py"
dst = SCRIPTS / "build_all_figures_v003.py"

text = src.read_text()

text = text.replace(
    "P09_AUTOMATED_FIGURE_PIPELINE_v002b",
    "P09_AUTOMATED_FIGURE_PIPELINE_v003"
)

# Correct title formatting reliably.

start = text.index(
    '    ax.set_title(',
    text.index('def draw_qualified_tree')
)

end = text.index("\n    )", start) + len("\n    )")

text = text[:start] + '''    display_name = group.replace("_", "-")

    ax.set_title(
        f"{display_name}: {len(tips)} tips"
        + chr(10)
        + f"Split {edge.split('.')[-1]} | "
        + f"SH-aLRT {r.SH_aLRT:g} / "
        + f"UFBoot {r.UFBoot:g}",
        fontsize=7
    )''' + text[end:]

# Add exact cysteine-free tip markers.

anchor = '    report = ref_subset.copy()'

assert anchor in text

addition = '''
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

'''

text = text.replace(
    anchor,
    addition + anchor,
    1
)

compile(text, str(dst), "exec")
dst.write_text(text)

sys.path.insert(0, str(SCRIPTS))

import build_all_figures_v003 as b

b.preflight()
b.figure4()

# Extend Figure 4 caption.

caption = NEW / "captions/Fig_04.txt"

caption.write_text(
    caption.read_text().strip()
    + " Red circles indicate ML tips representing "
    "cysteine-free genomic candidate sequences. "
    "All 61 such sequences map to distinct tips "
    "on side B of split Npr_like.115."
    + "\n"
)

# Preserve the source manifest and add new inputs.

manifest = NEW / "qc/SOURCE_MANIFEST.tsv"

old_sources = pd.read_csv(manifest, sep="\t")

old_sources["path"] = (
    old_sources["path"]
    .str.replace(
        str(OLD), str(NEW), regex=False
    )
)

new_sources = pd.DataFrame([
    {
        "path": str(p),
        "sha256": hashlib.sha256(
            Path(p).read_bytes()
        ).hexdigest()
    }
    for p in sorted(b.INPUTS)
])

sources = pd.concat(
    [old_sources, new_sources],
    ignore_index=True
)

assert (
    sources.groupby("path")
    .sha256.nunique().max() == 1
)

sources = sources.drop_duplicates("path")

for _, row in sources.iterrows():

    path = Path(row.path)

    assert path.is_file(), path

    assert hashlib.sha256(
        path.read_bytes()
    ).hexdigest() == row.sha256, path

sources.to_csv(
    manifest, sep="\t", index=False
)

# Preserve relevant generators in the package.

repro = NEW / "scripts"
repro.mkdir(exist_ok=True)

for name in [
    "build_all_figures_v003.py",
    "map_npr_cysteine_tips.py",
    "prepare_structural_overlays_v002b.py",
    "render_overlays_v002b.py",
    "finalize_figures_v003.py"
]:

    shutil.copy2(
        SCRIPTS / name,
        repro / name
    )

b.write_manifest()
b.verify()

print("\nPASS: final graphics package v003")
