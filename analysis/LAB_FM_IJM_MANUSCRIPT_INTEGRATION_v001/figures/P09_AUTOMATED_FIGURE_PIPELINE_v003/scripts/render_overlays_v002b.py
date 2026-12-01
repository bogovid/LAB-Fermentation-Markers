from pathlib import Path
import json
import csv

from pymol import cmd

ROOT = Path.cwd()

OUT = (
    ROOT / "figures"
    / "P09_AUTOMATED_FIGURE_PIPELINE_v002b"
    / "overlays"
)

mapping = json.loads(
    (OUT / "NPR_LOCAL_MAPPING.json").read_text()
)

def setup():

    cmd.reinitialize()
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("orthoscopic", 1)
    cmd.set("antialias", 2)
    cmd.set("ray_shadows", 0)

    cmd.set_color(
        "ref_gray", [0.65,0.65,0.65]
    )

    cmd.set_color(
        "candidate_blue", [0,0.447,0.698]
    )

    cmd.set_color(
        "candidate_orange", [0.902,0.624,0]
    )

    cmd.set_color(
        "domain_green", [0,0.620,0.451]
    )

def render(name):

    cmd.ray(2400,2000)

    path = OUT / f"{name}.png"

    cmd.png(str(path), dpi=600)

    assert path.is_file()

def load_npr(label):

    cmd.load(
        str(OUT/"NPR_REFERENCE.pdb"),
        "ref"
    )

    cmd.load(
        str(OUT/f"{label}_ALIGNED.pdb"),
        "candidate"
    )

    cmd.hide("everything")
    cmd.color("ref_gray", "ref")

    cmd.color(
        "candidate_blue"
        if label == "NPR_CYS"
        else "candidate_orange",
        "candidate"
    )

# A: global structural superposition.

setup()

load_npr("NPR_CYS_FREE")

cmd.show("cartoon", "ref or candidate")

cmd.show("sticks", "ref and resi 42")

cmd.color("red", "ref and resi 42")

cmd.orient("ref")
cmd.zoom("ref or candidate", 3)

render("NPR_GLOBAL_OVERLAY")

# B and C: corresponding catalytic region
# after the global fit.

for label in [
    "NPR_CYS",
    "NPR_CYS_FREE"
]:

    setup()

    load_npr(label)

    positions = "+".join(
        str(r["candidate_position"])
        for r in mapping[label]
    )

    cmd.select(
        "ref_window",
        "ref and resi 37-47"
    )

    cmd.select(
        "candidate_window",
        f"candidate and resi {positions}"
    )

    cmd.show("cartoon", "ref_window")
    cmd.show("cartoon", "candidate_window")

    cmd.show("sticks", "ref and resi 42")
    cmd.color("red", "ref and resi 42")

    if label == "NPR_CYS":

        site = next(
            r["candidate_position"]
            for r in mapping[label]
            if r["reference_position"] == 42
        )

        cmd.show(
            "sticks",
            f"candidate and resi {site}"
        )

    cmd.orient("ref_window")
    cmd.zoom("ref_window", 5)

    render(f"{label}_LOCAL_OVERLAY")

# Full and short AdhE models:
# identical camera and coordinate frame.

setup()

cmd.load(
    str(OUT/"ADHE_FULL_ALIGNED.pdb"),
    "full"
)

cmd.load(
    str(OUT/"ADHE_SHORT_ALIGNED.pdb"),
    "short"
)

cmd.hide("everything")

domain_file = (
    ROOT / "tables"
    / "IJM_S_T06_ADHE_DOMAINS.tsv"
)

with domain_file.open() as f:

    domains = list(
        csv.DictReader(f, delimiter="\t")
    )

colors = {
    "PF00171": "candidate_blue",
    "PF00465": "candidate_orange",
    "PF25137": "domain_green"
}

for name,cid in [
    ("full","P07_ADHE_WCFS1"),
    ("short","P07_ADHE_LABG0064")
]:

    cmd.color("ref_gray", name)

    rows = [
        r for r in domains
        if r["candidate"] == cid
    ]

    assert len(rows) == 3

    for r in rows:

        pf = r["accession"].split(".")[0]

        cmd.color(
            colors[pf],
            f'{name} and resi '
            f'{int(float(r["ali_start"]))}-'
            f'{int(float(r["ali_end"]))}'
        )

cmd.orient("full")
cmd.zoom("full or short", 3)

view = cmd.get_view()

for name in ["full","short"]:

    cmd.hide("everything")

    cmd.show("cartoon", name)

    cmd.set_view(view)

    render(f"ADHE_{name.upper()}_COMMON_VIEW")

print("PASS: five molecular visualizations")

cmd.quit()
