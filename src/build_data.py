from argparse import ArgumentParser
from base64 import b64encode
import json
from math import cos, radians, sin
from pathlib import Path

from electron_flow import add_electron_flow
from glycolysis_energy import add_conditions
from glycolysis_scenes import additional_scenes
from molecule_layout import route_phosphate_oxygens, standardize_molecules
from pathway_overview import handoffs, overview_data
from reaction_art import (
    ALIGNMENT, BOND, DIAGONAL, HANDOFF, SEPARATION, Scene,
    aspartate_art, backbone_art, fructose, glyph, nucleotide, nucleotide_art, nucleotide_notation,
    phosphate, phosphate_notation,
)


ROOT = Path(__file__).resolve().parent
THERMO = "https://chem301r6.athabascau.ca/unit06.htm"
KINASE = "https://www.ebi.ac.uk/thornton-srv/m-csa/entry/365/"
PGK = "https://www.ebi.ac.uk/thornton-srv/m-csa/entry/40/"
GAPDH = "https://openstax.org/books/organic-chemistry/pages/29-5-catabolism-of-carbohydrates-glycolysis"
ATP = "https://www.ncbi.nlm.nih.gov/books/NBK26904/"
def glycerate(scene, x, y, aldehyde=False, addition=False, acyl=False):
    atoms = {
        "c1": ("C", 0, 0, 5), "carbonyl": ("O", 0, -BOND, 3),
        "c2": ("C", -DIAGONAL, BOND / 2, 4), "oh2": ("O", -DIAGONAL, 1.5 * BOND, 6),
        "c3": ("C", -2 * DIAGONAL, 0, 3), "o3": ("O", -3 * DIAGONAL, BOND / 2, 1),
    }
    bonds = [
        ("c1", "carbonyl", 1 if addition else 2), ("c1", "c2"),
        ("c2", "oh2"), ("c2", "c3"), ("c3", "o3"),
    ]
    if not aldehyde:
        atoms["o1"] = ("O", DIAGONAL, BOND / 2, 4)
        bonds.append(("c1", "o1", 1 if acyl else 1.5))
        if not acyl:
            bonds[0] = ("c1", "carbonyl", 1.5)
    scene.group("s", x, y, atoms, bonds)
    phosphate(scene, "p3", x - 3 * DIAGONAL - BOND, y + BOND / 2, orientation=-1)
    scene.bond("so3", "p3P")


def nicotinamide(scene, x, y, reduced):
    atoms = {
        "c4": ("C", 0, 0, 5), "c3": ("C", BOND / 2, -DIAGONAL, 5),
        "c2": ("C", 1.5 * BOND, -DIAGONAL, 3), "n1": ("N", 2 * BOND, 0, 3),
        "c6": ("C", 1.5 * BOND, DIAGONAL, 2), "c5": ("C", BOND / 2, DIAGONAL, 3),
        "am": ("C", 0, -2 * DIAGONAL, 4), "o": ("O", -BOND, -2 * DIAGONAL, 1),
        "n": ("N", BOND / 2, -3 * DIAGONAL, 4), "rib": ("C", 3 * BOND, 0, 3),
    }
    bonds = [
        ("c4", "c3"), ("c3", "c2", 2), ("c2", "n1"), ("n1", "c6", 1 if reduced else 2),
        ("c6", "c5", 2 if reduced else 1), ("c5", "c4", 1 if reduced else 2),
        ("c3", "am"), ("am", "o", 2), ("am", "n"), ("n1", "rib"),
    ]
    scene.group("n", x, y, atoms, bonds)


def transfer_frames(pfk):
    # The molecules hold their lanes before and after the energy-coupling interval.
    # Only the approach to the transfer and the separation of its products move them sideways.
    if pfk:
        rows = [
            (0, 203, 348, 1, 0, "Reactants", "The teal hydrogen belongs to the C1 hydroxyl. The terminal phosphoryl group starts on ATP."),
            (ALIGNMENT, 203, 348, 1, 0, "Align the reactants", "PFK aligns the reacting oxygen and the terminal group of ATP. Catalytic aspartate accepts the hydroxyl proton during the handoff."),
            (HANDOFF, 235, 299, .5, .5, "Phosphoryl transfer", "The phosphoryl group switches to the sugar oxygen. The dashed contacts depict a schematic handoff."),
            (SEPARATION, 161, 348, 0, 1, "Products form", "The transferred phosphoryl group is attached to C1. The proton is shown leaving the catalytic site."),
            (1, 161, 348, 0, 1, "Products", "Fructose 1,6-bisphosphate and ADP separate. The H⁺ marker represents the proton released to the surrounding solution."),
        ]
    else:
        rows = [
            (0, 171, 348, 0, 1, "Reactants", "The transferable phosphoryl group starts on 1,3-bisphosphoglycerate. ADP is the acceptor. Mg²⁺ supports the transfer and is omitted from the drawing."),
            (ALIGNMENT, 171, 348, 0, 1, "Align the reactants", "PGK brings an oxygen on ADP’s terminal phosphate into line with the donor phosphorus."),
            (HANDOFF, 211, 304, .5, .5, "Phosphoryl transfer", "The phosphoryl group switches to an oxygen on ADP. The dashed contacts depict a schematic handoff."),
            (SEPARATION, 163, 348, 1, 0, "Products form", "The phosphoryl group is now on ATP. PGK transfers it directly, with no net proton released."),
            (1, 163, 348, 1, 0, "Products", "The donor has become 3-phosphoglycerate and the acceptor has become ATP."),
        ]
    result = []
    for t, sx, nx, nt_bond, sugar_bond, title, note in rows:
        scene = Scene()
        if pfk:
            fructose(scene, sx, 0)
        else:
            glycerate(scene, sx, 0, acyl=sugar_bond > 0)
        nucleotide(scene, nx, 0)
        sugar_oxygen_x = sx if pfk else sx + DIAGONAL
        sugar_oxygen_y = 0 if pfk else BOND / 2
        px = nx - BOND if nt_bond == 1 else sugar_oxygen_x + BOND if sugar_bond == 1 else (nx + sugar_oxygen_x) / 2
        phosphate(scene, "move", px, sugar_oxygen_y * sugar_bond, rotation=sugar_bond)
        if nt_bond:
            scene.bond("ntbridge", "moveP", nt_bond)
        if sugar_bond:
            scene.bond("so1", "moveP", sugar_bond)
        if pfk:
            ax, ay = 218, -118
            scene.group("base", ax, ay, {
                "o": ("O", -DIAGONAL, BOND / 2, 2),
                "o2": ("O", DIAGONAL, BOND / 2, 1),
                "cg": ("C", 0, 0, 2),
                "cb": ("C", 0, -BOND, 3),
            }, [("o", "cg", 1 if t == HANDOFF else 1.5), ("o2", "cg", 2 if t == HANDOFF else 1.5), ("cg", "cb")])
            if t >= SEPARATION:
                # Pivot away from the rising product after transfer, keeping the tether in place.
                angle = radians(-68)
                pivot_y = ay - BOND
                for atom in ("basecg", "baseo", "baseo2"):
                    _, x, y, _ = scene.atoms[atom]
                    dx, dy = x - ax, y - pivot_y
                    scene.atoms[atom][1:3] = (ax + cos(angle) * dx - sin(angle) * dy,
                                             pivot_y + sin(angle) * dx + cos(angle) * dy)
            if t <= ALIGNMENT:
                scene.atoms["proton"] = ["H", sx + 3, -18, 5]
                scene.bond("so1", "proton")
            elif t == HANDOFF:
                scene.atoms["proton"] = ["H", ax - DIAGONAL + 4, ay + 30, 5]
                scene.bond("baseo", "proton")
            else:
                scene.atoms["proton"] = ["H", ax - 63 if t < 1 else ax - 89, ay + 4 if t < 1 else ay - 17, 5]
            if t >= SEPARATION:
                scene.labels.append([ax - 63 if t < 1 else ax - 89, ay - 11 if t < 1 else ay - 32,
                                     "H⁺ to solution", "@protein"])
        left = ("F6P" if t < HANDOFF else "F1,6BP" if t > HANDOFF else "F6P → F1,6BP") if pfk else (
            "1,3-BPG" if t < HANDOFF else "3-PG" if t > HANDOFF else "1,3-BPG → 3-PG")
        right = ("ATP" if t < HANDOFF else "ADP" if t > HANDOFF else "ATP → ADP") if pfk else (
            "ADP" if t < HANDOFF else "ATP" if t > HANDOFF else "ADP → ATP")
        scene.labels.append([sx - 67, 66 if pfk else 60, left, "sugar"])
        scene.labels.append([nx + 130, 75, right, "nucleotide"])
        frame = scene.frame(t, title, note)
        if pfk and t == HANDOFF:
            frame["arcs"] = {"proton": [sx + 3, ay + 49]}
        if pfk and t == SEPARATION:
            frame["arcs"] = {"proton": [ax - 45, ay + 40]}
            frame["arcs"].update({atom: scene.atoms[atom][1:3] for atom in ("basecg", "baseo", "baseo2")})
        result.append(frame)
    return result


def gap_frames():
    rows = [
        (0, 175, 373, 255, 11, 548, -14, "Reactants", "G3P is oxidized while NAD⁺ is reduced. Inorganic phosphate is incorporated into the product."),
        (.27, 209, 340, 229, 0, 483, -13, "Cysteine adds", "Sulfur bonds to C1 of G3P. The C=O π pair moves onto oxygen, and a catalytic histidine relays a proton to give the hemithioacetal’s OH."),
        (.53, 227, 293, 247, 0, 438, -13, "NADH and thioester form", "The pair makes a new C–H bond at C4 of NAD⁺. The ring becomes NADH, and C=O reforms on the substrate to make a thioester."),
        (.76, 218, 322, 238, 18, 262, 41, "Phosphate attacks", "An oxygen of inorganic phosphate attacks the thioester carbonyl. The separate H⁺ shows net proton release through the buffer."),
        (1, 182, 376, 273, -14, 182 + DIAGONAL + BOND, 12, "Products", "C=O reforms as the C–S bond breaks. 1,3-BPG and NADH leave, and cysteine is regenerated."),
    ]
    result = []
    for index, (t, sx, nx, cx, cy, px, py, title, note) in enumerate(rows):
        scene = Scene()
        # The incoming phosphate oxygen is kept under the same atom ID at both endpoints.
        glycerate(scene, sx, 0, aldehyde=True, addition=index in {1, 3})
        if index == 1:
            for atom in ("sc2", "soh2"):
                scene.atoms[atom][2] -= 2
        nicotinamide(scene, nx, 0, reduced=index >= 2)
        phosphate(scene, "pi", px, py, fourth=True)
        if index >= 3:
            scene.bond("sc1", "pid")
        scene.group("cy", 0, 0, {
            "S": ("S", cx, cy, 1),
            "cb": ("C", (cx + 246) / 2 + 9, (cy - 51) / 2, 4),
            "ca": ("C", 246, -51, 2),
        }, [("S", "cb"), ("cb", "ca")])
        if index in {1, 2, 3}:
            scene.bond("sc1", "cyS")
        hx, hy = [(sx + 18, 2), (sx + 7, 24)][index] if index < 2 else (nx - 24, 8)
        scene.atoms["hydride"] = ["H", hx, hy, 9]
        scene.bond("sc1" if index < 2 else "nc4", "hydride")
        scene.atoms["relayH"] = ["H", sx - 15, -36, 9] if index == 1 else ["H", 179, -65, 9]
        if index == 1:
            scene.bond("scarbonyl", "relayH")
        release_x, release_y = [(px - BOND - 12, py + 9), (px - BOND - 12, py + 9),
                                (px - BOND - 12, py + 9), (342, 126), (370, 122)][index]
        scene.atoms["releasedH"] = ["H", release_x, release_y, 9]
        if index < 3:
            scene.bond("pid", "releasedH")
        labels = ["G3P", "Hemithioacetal", "Thioester", "Tetrahedral adduct", "1,3-BPG"]
        scene.labels.append([sx - 37, 70, labels[index], "substrate"])
        scene.labels.append([nx + 45, 70, "NAD⁺" if index < 2 else "NADH", "carrier"])
        if index < 3:
            scene.label(px, py + 38, "Pᵢ")
        else:
            scene.label(release_x, release_y + 22, "H⁺ to solution")
        frame = scene.frame(t, title, note)
        if index != 1:
            frame["hiddenAtoms"] = ["relayH"]
        if index == 1:
            frame["arcs"] = {"relayH": [163, -46]}
        if index == 2:
            frame["arcs"] = {"hydride": [264, 56, 265, 29]}
        # Carry the incoming phosphate around the NADH fragment and then below cysteine.
        if index in {3, 4}:
            curve_x, curve_y = (0, 116) if index == 3 else (-38, 51)
            before = result[-1]["atoms"]
            frame["arcs"] = {
                id: [(before[id][1] + atom[1]) / 2 + curve_x, (before[id][2] + atom[2]) / 2 + curve_y]
                for id, atom in scene.atoms.items() if id.startswith("pi")
            }
            if index == 3:
                frame["arcs"]["releasedH"] = [397, 106]
            else:
                frame["arcs"]["releasedH"] = [348, 136, 368, 132]
        result.append(frame)
    # A playable midpoint lets the learner inspect the moving hydrogen and its pair.
    before, after = result[1:3]
    positions = {key: [atom[0], *[(a + b) / 2 for a, b in zip(atom[1:], after["atoms"][key][1:])]]
                 for key, atom in before["atoms"].items()}
    positions["hydride"] = ["H", 250, 56, 9]
    positions["relayH"] = after["atoms"]["relayH"]
    bonds = [bond for bond in before["bonds"] if not {"hydride", "relayH"}.intersection(bond[:2])]
    result.insert(2, {"t": .40, "title": "Hydride in transit",
                      "note": "The OH returns its proton to the enzyme. The C–H bond gives both electrons to the traveling hydrogen, a hydride (H⁻) headed to C4 of NAD⁺.",
                      "atoms": positions, "bonds": bonds, "labels": before["labels"], "hiddenAtoms": ["relayH"],
                      "arcs": {"hydride": [228, 50, 236, 56], "relayH": [163, -46]}})
    return result


RAW_STEPS = [
    ("HK", "Hexokinase", "Glucose + ATP → Glucose 6-phosphate + ADP + H⁺", -16.7, "ATP phosphorylates glucose at C6."),
    ("PGI", "Phosphoglucose isomerase", "Glucose 6-phosphate ⇌ Fructose 6-phosphate", 1.67, "An aldose is rearranged into a ketose."),
    ("PFK", "Phosphofructokinase", "Fructose 6-phosphate + ATP → Fructose 1,6-bisphosphate + ADP + H⁺", -14.2, "ATP donates a phosphoryl group to the sugar’s C1 oxygen."),
    ("ALDO", "Aldolase", "Fructose 1,6-bisphosphate ⇌ DHAP + G3P", 23.9, "The six-carbon sugar splits into two different three-carbon phosphates."),
    ("TPI", "Triose phosphate isomerase", "DHAP ⇌ Glyceraldehyde 3-phosphate", 7.56, "DHAP interconverts with G3P. Two G3P molecules per glucose can now enter the payoff phase."),
    ("GAPDH", "Glyceraldehyde 3-phosphate dehydrogenase", "G3P + Pᵢ + NAD⁺ ⇌ 1,3-BPG + NADH + H⁺", 6.3, "Substrate oxidation is coupled to NAD⁺ reduction and incorporation of inorganic phosphate."),
    ("PGK", "Phosphoglycerate kinase", "1,3-BPG + ADP ⇌ 3-Phosphoglycerate + ATP", -18.9, "Phosphoryl transfer to ADP produces the first ATP of the payoff phase."),
    ("PGM", "Phosphoglycerate mutase", "3-Phosphoglycerate ⇌ 2-Phosphoglycerate", 4.4, "The cofactor-dependent enzyme swaps phosphoryl groups through 2,3-BPG. The animation follows His8, which carries the phosphate. In the reference active site, Glu86 relays protons, and Arg59 and His181 stabilize reactive states."),
    ("ENO", "Enolase", "2-Phosphoglycerate ⇌ Phosphoenolpyruvate + H₂O", 1.8, "Dehydration forms phosphoenolpyruvate."),
    ("PK", "Pyruvate kinase", "Phosphoenolpyruvate + ADP + H⁺ → Pyruvate + ATP", -31.7, "Phosphoryl transfer generates ATP and the carbon skeleton becomes pyruvate."),
]

# Unitless paths along the playback coordinate. Peaks separate mechanistic
# states, and the horizontal locations follow the illustrated events.
MECHANISM_PROFILES = {
    "hk": [[0, 0], [.28, .14], [.53, .80], [.78, .16], [1, 0]],
    "pgi": [[0, 0], [.15, .55], [.22, .18], [.36, .75], [.49, .26], [.64, .68],
            [.76, .19], [.85, .57], [1, 0]],
    "pfk": [[0, 0], [.28, .14], [.53, .81], [.78, .17], [1, 0]],
    "aldo": [[0, 0], [.13, .53], [.18, .19], [.30, .83], [.38, .24], [.49, .78],
             [.58, .23], [.71, .71], [.79, .29], [.89, .57], [1, 0]],
    "tpi": [[0, 0], [.34, .81], [.52, .22], [.66, .68], [.76, .14], [1, 0]],
    "gapdh": [[0, 0], [.16, .64], [.27, .22], [.42, .82], [.53, .23],
              [.67, .69], [.76, .33], [.89, .62], [1, 0]],
    "pgk": [[0, 0], [.28, .12], [.53, .81], [.78, .14], [1, 0]],
    "pgm": [[0, 0], [.25, .79], [.49, .22], [.74, .75], [1, 0]],
    "eno": [[0, 0], [.17, .76], [.26, .22], [.42, .60], [.52, .28],
            [.68, .73], [.77, .16], [1, 0]],
    "pk": [[0, 0], [.28, .13], [.53, .80], [.69, .23], [.745, .62], [.78, .14], [1, 0]],
}


def detailed(record, frames, focus, source, terms=None):
    record.update(
        frames=frames,
        focus=focus,
        sources=[["Pathway and standard free energies", THERMO], ["Mechanism", source]],
        profile={
            "catalyzed": MECHANISM_PROFILES[record["id"]],
            "comparison": [[0, 0], [.53, 1], [1, 0]],
        },
    )
    if terms:
        record["terms"] = terms
        record["sources"].append(["ATP hydrolysis reference", ATP])


def transfer_notation(step, sugar_prefix):
    for frame in step["frames"]:
        labels, orders = nucleotide_notation(frame)
        for prefix in (sugar_prefix, "move"):
            phosphate_notation(prefix, labels, orders)
        bonds = {frozenset((a, b)): order for a, b, order in frame["bonds"]}
        if sugar_prefix == "p6":
            labels.update({"so2": "OH", "so3": "OH", "so4": "OH"})
            orders.extend([["basecg", "baseo", 1], ["basecg", "baseo2", 2]])
            if frozenset(("proton", "baseo")) not in bonds:
                labels["baseo"] = "O⁻"
            if frame["t"] >= SEPARATION:
                labels["proton"] = "H⁺"
        else:
            labels["soh2"] = "OH"
            if frozenset(("so1", "moveP")) not in bonds:
                labels["so1"] = "O⁻"
                orders.extend([["sc1", "scarbonyl", 2], ["sc1", "so1", 1]])
        frame["notation"] = {"labels": labels, "orders": orders}


def gap_notation(step):
    for frame in step["frames"]:
        t = frame["t"]
        labels = {"soh2": "OH", "nn": "NH₂", "nrib": "R"}
        orders = []
        for prefix in ("p3", "pi"):
            phosphate_notation(prefix, labels, orders)
        if t >= .76:
            labels["releasedH"] = "H⁺"
        if t in {.40, .76}:
            labels["scarbonyl"] = "O⁻"
        if t < .53:
            labels["nn1"] = "N⁺"
        if t in {0, 1}:
            labels["cyS"] = "S⁻"
        frame["notation"] = {"labels": labels, "orders": orders}


def transfer_visuals(step, pfk):
    atoms = step["frames"][0]["atoms"]
    sugar = [atom for atom in atoms if atom.startswith("s")]
    fixed_prefix = "p6" if pfk else "p3"
    fixed_phosphate = [atom for atom in atoms if atom.startswith(fixed_prefix)]
    sugar_center = ["sc2", "sc3", "sc4", "sc5", "so5"] if pfk else ["sc1", "sc2", "sc3"]
    transfer = [atom for atom in atoms if atom.startswith("move")]
    shared = [glyph(transfer, ["moveP"], "circle", "P", "P", 10.5, "Transferring phosphoryl group")]
    if pfk:
        shared.extend([
            aspartate_art(atoms),
            glyph(["proton"], ["proton"], "circle", "H", "H", 6.7, "Transferring proton"),
        ])
    if pfk:
        sugar_ports = {"so6": 4, "so1": 1}
        sugar_shape = glyph(sugar, sugar_center, "pentagon", "O", "F", 26, "Fructose ring", ports=sugar_ports)
    else:
        trace = ["sc1", "sc2", "sc3", "so1", "so3", "scarbonyl", "soh2"]
        sugar_shape = backbone_art(sugar, trace, "Glycerate backbone")
    fixed = glyph(fixed_phosphate, [fixed_prefix + "P"], "circle", "P", "P", 10.5, "Phosphate on the sugar")
    return {"shapes": [sugar_shape, *nucleotide_art(atoms), fixed, *shared]}


def gap_visuals(step):
    atoms = step["frames"][0]["atoms"]
    backbone = [atom for atom in atoms if atom.startswith("s")]
    fixed_phosphate = [atom for atom in atoms if atom.startswith("p3")]
    phosphate = [atom for atom in atoms if atom.startswith("pi")]
    nicotinamide = [atom for atom in atoms if atom.startswith("n")]
    cysteine = [atom for atom in atoms if atom.startswith("cy")]
    shared = [
        glyph(fixed_phosphate, ["p3P"], "circle", "P", "P", 10.5, "Phosphate on the triose"),
        glyph(phosphate, ["piP"], "circle", "P", "P", 10.5, "Inorganic phosphate"),
        backbone_art(cysteine, ["cyca", "cycb", "cyS"], "Catalytic cysteine", "C", width=3.6),
        glyph(["hydride"], ["hydride"], "circle", "H", "H", 6.7, "Transferring hydride"),
        glyph(["relayH"], ["relayH"], "circle", "H", "H", 5.2, "Hydrogen relayed by catalytic histidine"),
        glyph(["releasedH"], ["releasedH"], "circle", "H", ["H" if frame["t"] < .76 else "H⁺"
            for frame in step["frames"]], 5.2, "Proton released to solution"),
    ]
    labels = ["NAD⁺" if frame["t"] < .53 else "NADH" for frame in step["frames"]]
    trace = ["sc1", "sc2", "sc3", "scarbonyl", "so3", "soh2"]
    return {
        "shapes": [
            backbone_art(backbone, trace, "Triose backbone"),
            glyph(nicotinamide, ["nc3", "nc6"], "hexagon", "N", labels, 28, ports={"nc4": 3}),
            *shared,
        ],
    }


def atom_names(step):
    """Assign conventional locants to the mapped atoms, independent of how they are drawn."""
    names = {}
    atoms = step["frames"][0]["atoms"]
    for n in range(1, 7):
        if f"sc{n}" in atoms:
            names[f"sc{n}"] = f"Carbon {n}"
        if f"so{n}" in atoms:
            names[f"so{n}"] = f"Oxygen at C{n}"
    if step["id"] == "pgi":
        names["so5"] = "O5 · ring-forming oxygen on C5"
    if step["id"] == "aldo":
        for n in range(1, 7):
            product, locant = ("DHAP", 4 - n) if n <= 3 else ("G3P", n - 3)
            first_product_frame = 6 if n <= 3 else 4
            names[f"sc{n}"] = [
                f"Carbon {n} · fructose" if i < first_product_frame else f"Carbon {locant} · {product} (from C{n})"
                for i in range(len(step["frames"]))
            ]
            names[f"so{n}"] = [
                "Oxygen in water" if n == 2 and i in {3, 4}
                else f"Oxygen at C{n} · fructose" if i < first_product_frame
                else f"Oxygen at C{locant} · {product}"
                for i in range(len(step["frames"]))
            ]
    if "ntc1" in atoms:
        for n in range(1, 6):
            names[f"ntc{n}"] = f"Carbon {n}′ · ribose"
        for n in (2, 3, 4, 5):
            names[f"nto{n}"] = f"Oxygen {n}′ · ribose"
        for key, n in (("c2a", 2), ("c4a", 4), ("c5a", 5), ("c6", 6), ("c8", 8)):
            names[f"nt{key}"] = f"Carbon {n} · adenine"
        for n in (1, 3, 7, 9):
            names[f"ntn{n}"] = f"Nitrogen {n} · adenine"
        names.update(ntn6="Nitrogen 6 · adenine amino group", ntpa="Phosphorus · α phosphate",
                     ntpb="Phosphorus · β phosphate")
    if "nc4" in atoms:
        names["nn1"] = "Nitrogen 1 · nicotinamide"
        for n in range(2, 7):
            names[f"nc{n}"] = f"Carbon {n} · nicotinamide"
    descriptions = {
        "soh2": "Oxygen at C2", "scarbonyl": "Oxygen at C1",
        "sa": "Carboxylate oxygen at C1", "su": "Carboxylate oxygen at C1",
        "waterO": "Oxygen of the leaving hydroxyl and water", "waterH": "Hydrogen retained in water",
        "waterH1": "Hydrogen in the aldolase water relay", "waterH2": "Hydrogen in the aldolase water relay",
        "hydride": "Hydrogen transferred as hydride", "acidH": "Hydrogen supplied by the proton relay",
        "releasedH": "Hydrogen in net proton release to the buffer",
        "relayH": "Hydrogen relayed by catalytic histidine",
        "hydroxylH": "Hydrogen relayed from O1 to O2",
        "nrib": "Rest of NAD⁺ / NADH · riboses, diphosphate and adenine",
        "carbonH": "Hydrogen abstracted from C2", "lysn": "Nitrogen ζ · lysine",
        "hisne": "Nitrogen ε2 · histidine", "hisnd": "Nitrogen δ1 · histidine",
        "loanP": "Phosphorus · phosphate donated by histidine", "returnP": "Phosphorus · original C3 phosphate",
        "p1P": "Phosphorus · C1 phosphate", "p2P": "Phosphorus · C2 phosphate",
        "p3P": "Phosphorus · C3 phosphate", "p6P": "Phosphorus · C6 phosphate",
    }
    names.update({atom: name for atom, name in descriptions.items() if atom in atoms})
    if "proton" in atoms:
        names["proton"] = {
            "hk": "Proton from the C6 hydroxyl", "pgi": "Proton exchanged with glutamate",
            "pfk": "Proton from the C1 hydroxyl", "tpi": "Proton exchanged with glutamate",
            "pk": "Solvent-derived proton added at C3",
        }[step["id"]]
    if "moveP" in atoms:
        names["moveP"] = [
            "Phosphorus · γ phosphate of ATP"
            if any({a, b} == {"ntbridge", "moveP"} and order >= .9 for a, b, order in frame["bonds"])
            else "Phosphorus · transferred phosphoryl group"
            for frame in step["frames"]
        ]
    return names


steps = [
    dict(id=tag.lower(), short=tag, enzyme=enzyme, equation=eq, delta=delta, summary=summary)
    for tag, enzyme, eq, delta, summary in RAW_STEPS
]
for step, product in zip(steps, [
    "G6P", "F6P", "F1,6BP", "DHAP + G3P", "2 × G3P",
    "1,3-BPG", "3-PG", "2-PG", "PEP", "Pyruvate",
]):
    step["product"] = product
detailed(steps[2], transfer_frames(True), "moveP", KINASE, [
    ["ATP hydrolysis", -30.5], ["F6P phosphorylation by Pᵢ", 16.3],
])
steps[2]["coupling"] = {
    "groups": [
        {"id": "nucleotide", "prefixes": ["nt"], "term": 0, "label": "ATP → ADP"},
        {"id": "sugar", "prefixes": ["s", "p6"], "term": 1, "label": "F6P → F1,6BP"},
    ],
    "transfer": {"prefix": "move", "from": "nucleotide", "to": "sugar", "start": ALIGNMENT, "end": SEPARATION},
    "followers": [{"id": "proton", "group": "sugar", "start": ALIGNMENT, "end": HANDOFF, "toProtein": True}],
    "start": ALIGNMENT, "end": SEPARATION,
}
steps[2]["protein"] = {"prefix": "base", "anchor": "basecb", "label": "Asp"}
detailed(steps[5], gap_frames(), "hydride", GAPDH)
steps[5]["protein"] = {"prefix": "cy", "anchor": "cyca", "label": "Cys", "rightSpan": 77}
steps[5]["contextFragments"] = ["nrib"]
steps[5]["coupling"] = {
    "groups": [
        {"id": "substrate", "prefixes": ["s", "p3", "cy", "relayH"], "term": 0, "label": "G3P → 1,3-BPG"},
        {"id": "carrier", "prefixes": ["n"], "term": 1, "label": "NAD⁺ → NADH"},
    ],
    "transfer": {"prefix": "hydride", "from": "substrate", "to": "carrier", "start": .29, "end": .50},
    "followers": [{"id": id, "group": "substrate", "start": .53, "end": .76, "joins": True}
                  for id in steps[5]["frames"][0]["atoms"] if id.startswith("pi")],
    "start": .05, "contact": [.27, .53], "end": .83,
    "illustration": {
        "rise": "carrier", "amount": 24,
        "reason": "Separate redox half-reaction energies depend on the reference couple. This view uses the net ΔG for the paired reaction.",
    },
}
detailed(steps[6], transfer_frames(False), "moveP", PGK, [
    ["1,3-BPG hydrolysis", -49.4], ["ATP formation from ADP + Pᵢ", 30.5],
])
steps[6]["coupling"] = {
    "groups": [
        {"id": "sugar", "prefixes": ["s", "p3"], "term": 0, "label": "1,3-BPG → 3-PG"},
        {"id": "nucleotide", "prefixes": ["nt"], "term": 1, "label": "ADP → ATP"},
    ],
    "transfer": {"prefix": "move", "from": "sugar", "to": "nucleotide", "start": ALIGNMENT, "end": SEPARATION},
    "start": ALIGNMENT, "end": SEPARATION,
}
transfer_notation(steps[2], "p6")
transfer_notation(steps[6], "p3")
gap_notation(steps[5])
steps[2]["visuals"] = transfer_visuals(steps[2], True)
steps[5]["visuals"] = gap_visuals(steps[5])
steps[6]["visuals"] = transfer_visuals(steps[6], False)

additional = additional_scenes()
for step in steps:
    if step["id"] in additional:
        frames, focus, source, metadata = additional[step["id"]]
        detailed(step, frames, focus, source, metadata.get("terms"))
        step.update(metadata)
    step["atomNames"] = atom_names(step)
    add_electron_flow(step)
    add_conditions(step)
    if step["id"] in {"pgi", "aldo", "pgm", "eno"}:
        step["energyTrackY"] = {"pgi": 13, "aldo": 42, "pgm": 54, "eno": 37}[step["id"]]


moves = handoffs(steps)
standardize_molecules(steps, moves)
# Use the standardized positions so the arcs match the final phosphate poses.
mutase_reactants, donation, intermediate, recovery, mutase_products = steps[7]["frames"]
route_phosphate_oxygens(mutase_reactants, donation, "loan")
route_phosphate_oxygens(donation, intermediate, "loan")
route_phosphate_oxygens(intermediate, recovery, "return")
route_phosphate_oxygens(recovery, mutase_products, "return")

data = {
    "version": 1,
    "title": "Glycolysis",
    "subtitle": "Glucose to pyruvate",
    "defaultStep": steps[0]["id"],
    "phaseBreak": 5,
    "sources": [["Pathway and standard free energies", THERMO]],
    "steps": steps,
    "overview": overview_data(steps, moves),
}

# Verify the illustrated atom identities and bond endpoints across every frame.
for step in steps:
    assert step["frames"][0]["t"] == 0 and step["frames"][-1]["t"] == 1
    atom_types = {k: v[0] for k, v in step["frames"][0]["atoms"].items()}
    for frame in step["frames"]:
        assert {k: v[0] for k, v in frame["atoms"].items()} == atom_types
        assert all(a in atom_types and b in atom_types for a, b, _ in frame["bonds"])
    if "terms" in step:
        assert abs(sum(term[1] for term in step["terms"]) - step["delta"]) < 0.01
    for visuals in [step["visuals"], *(frame["visuals"] for frame in step["frames"] if "visuals" in frame)]:
        for glyphs in visuals.values():
            assigned = [atom for glyph in glyphs for atom in glyph["members"]]
            assert sorted(assigned) == sorted(atom_types)

template = (ROOT / "prototype.html").read_text(encoding="utf-8")
renderers = (ROOT / "molecule_renderers.js").read_text(encoding="utf-8")
overview_script = (ROOT / "pathway_overview.js").read_text(encoding="utf-8")
overview_style = (ROOT / "pathway_overview.css").read_text(encoding="utf-8")
cascade_scene = (ROOT / "cascade_scene.js").read_text(encoding="utf-8")
electron_flow = (ROOT / "electron_flow.js").read_text(encoding="utf-8")
paper = b64encode((ROOT / "assets" / "ivory-paper.webp").read_bytes()).decode("ascii")
inlined = json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("<", "\\u003c")
explorer = template.replace("<!-- DATA -->", inlined).replace("/* MOLECULE RENDERERS */", renderers)
explorer = explorer.replace("/* OVERVIEW SCRIPT */", overview_script).replace("/* OVERVIEW STYLE */", overview_style)
explorer = explorer.replace("/* CASCADE SCENE */", cascade_scene)
explorer = explorer.replace("/* ELECTRON FLOW */", electron_flow)
explorer = explorer.replace("/* QUICK CONTROLS */", (ROOT / "quick_controls.js").read_text(encoding="utf-8"))
explorer = explorer.replace("/* REACTIVITY */", (ROOT / "reactivity.js").read_text(encoding="utf-8"))
explorer = explorer.replace("/* IVORY PAPER */", f'url("data:image/webp;base64,{paper}")')
parser = ArgumentParser(description="Build the self-contained PaperLab site.")
parser.add_argument("--preview", type=Path, help="Also write a copy at this local preview path.")
args = parser.parse_args()
(ROOT.parent / "index.html").write_text(explorer, encoding="utf-8")
if args.preview:
    args.preview.write_text(explorer, encoding="utf-8")
