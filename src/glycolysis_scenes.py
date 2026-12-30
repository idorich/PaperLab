"""Mapped, schematic keyframes for seven glycolysis reactions."""

from math import copysign, cos, radians, sin

from reaction_art import (
    ALIGNMENT, BOND, DIAGONAL, HANDOFF, SEPARATION, Scene,
    amine_hydrogen_positions, aspartate_art, backbone_art, fructose, glyph, nucleotide, nucleotide_art, nucleotide_notation,
    phosphate, phosphate_notation,
)


MCSA = "https://www.ebi.ac.uk/thornton-srv/m-csa/entry/"


def put(scene, atom, element, x, y):
    scene.atoms[atom] = [element, x, y, 0]


def position(scene, atom):
    return scene.atoms[atom][1:3]


def snapshot(scene, t, title, note, labels=None, phosphates=(), nucleotide_present=False):
    frame = scene.frame(t, title, note)
    text, orders = nucleotide_notation(frame) if nucleotide_present else ({}, [])
    text.update(labels or {})
    for prefix in phosphates:
        phosphate_notation(prefix, text, orders)
    frame["notation"] = {"labels": text, "orders": orders}
    return frame


def members(atoms, prefix):
    return [atom for atom in atoms if atom.startswith(prefix)]


def phosphate_art(atoms, prefix, name):
    return glyph(members(atoms, prefix), [prefix + "P"], "circle", "P", "P", 10.5, name)


def hydrogen_art(atom, name, labels="H", size=6.7):
    return glyph([atom], [atom], "circle", "H", labels, size, name)


def glucose(scene, x, y):
    # The C6 hydroxyl oxygen is the anchor and faces the incoming donor.
    d = DIAGONAL
    scene.group("s", x - 2 * BOND, y + 2 * d, {
        "c1": ("C", -24, 0, 2), "c2": ("C", -12, d, 3), "c3": ("C", 12, d, 4),
        "c4": ("C", 24, 0, 2), "c5": ("C", 12, -d, 3), "o5": ("O", -12, -d, 4),
        "o1": ("O", -48, 0, 3),
        "o2": ("O", -12 - BOND * cos(radians(20)), d + BOND * sin(radians(20)), 1),
        "o3": ("O", 24, 2 * d, 1),
        "o4": ("O", 48, 0, 2), "c6": ("C", 24, -2 * d, 3), "o6": ("O", 48, -2 * d, 4),
    }, [
        ("c1", "c2"), ("c2", "c3"), ("c3", "c4"), ("c4", "c5"), ("c5", "o5"), ("o5", "c1"),
        ("c1", "o1"), ("c2", "o2"), ("c3", "o3"), ("c4", "o4"), ("c5", "c6"), ("c6", "o6"),
    ])


def attached_phosphate(scene, prefix, oxygen, direction=1):
    x, y = position(scene, oxygen)
    phosphate(scene, prefix, x + direction * BOND, y, orientation=direction)
    scene.bond(oxygen, prefix + "P")


def carboxyl_notation(frame, prefix="s"):
    frame["notation"]["labels"][prefix + "u"] = "O⁻"
    frame["notation"]["orders"].extend([[prefix + "c1", prefix + "a", 2], [prefix + "c1", prefix + "u", 1]])


def pyruvate_backbone(scene, x, y, stage):
    """Three-carbon carboxylate. Anchor at O2 on the right."""
    d = DIAGONAL
    scene.group("s", x, y, {
        "o2": ("O", 0, 0, 4), "c2": ("C", -d, 12, 2), "c1": ("C", -2 * d, 0, 3),
        "a": ("O", -2 * d, -24, 4), "u": ("O", -3 * d, 12, 3),
        "c3": ("C", -d, 36, 1),
    }, [
        ("c1", "a", 1.5), ("c1", "u", 1.5), ("c1", "c2"),
        ("c2", "o2", 2 if stage == "keto" else 1),
        ("c2", "c3", 2 if stage in {"pep", "enolate"} else 1),
    ])


def kinase_scene(hexokinase):
    if hexokinase:
        rows = [
            (0, 197, 348, 0, "Reactants", "Glucose carries a hydroxyl at C6. ATP carries the three phosphoryl groups."),
            (ALIGNMENT, 197, 348, 0, "Align C6 with ATP", "The enzyme positions glucose’s C6 oxygen toward the gamma phosphorus of ATP."),
            (HANDOFF, 232, 300, .5, "Phosphoryl transfer", "Catalytic aspartate accepts the C6 hydroxyl proton as the oxygen attacks the gamma phosphorus."),
            (SEPARATION, 197, 348, 1, "Glucose 6-phosphate forms", "The C6 oxygen now links glucose to the transferred phosphoryl group."),
            (1, 197, 348, 1, "Products", "Glucose 6-phosphate and ADP separate. H⁺ marks exchange with the surrounding solution."),
        ]
        substrate_labels = ["Glucose", "Glucose", "Glucose → G6P", "G6P", "G6P"]
        nt_labels = ["ATP", "ATP", "ATP → ADP", "ADP", "ADP"]
        oxygen, donor, acceptor = "so6", "nucleotide", "sugar"
        terms = [["ATP hydrolysis", -30.5], ["Glucose phosphorylation by Pᵢ", 13.8]]
        focus, source = "moveP", MCSA + "651/"
    else:
        rows = [
            (0, 197, 348, 1, "Reactants", "Phosphoenolpyruvate carries the transferable phosphoryl group. ADP is the acceptor."),
            (ALIGNMENT, 197, 348, 1, "Align PEP with ADP", "An oxygen on ADP’s terminal phosphate faces the phosphorus of PEP."),
            (HANDOFF, 234, 300, .5, "Phosphoryl transfer", "The phosphoryl group switches from PEP to ADP. The dashed contacts show the handoff."),
            (.69, 209, 326, 0, "ATP and enolate", "ATP has formed. The carbon skeleton is still in the enolate form, shown with the charge on oxygen."),
            (SEPARATION, 197, 348, 0, "Pyruvate forms", "A solvent-derived proton adds at C3 and the carbonyl forms at C2."),
            (1, 197, 348, 0, "Products", "Pyruvate and ATP separate. The net reaction includes proton uptake from solution."),
        ]
        substrate_labels = ["PEP", "PEP", "PEP", "Enolate", "Pyruvate", "Pyruvate"]
        nt_labels = ["ADP", "ADP", "ADP → ATP", "ATP", "ATP", "ATP"]
        oxygen, donor, acceptor = "so2", "sugar", "nucleotide"
        terms = [["PEP hydrolysis", -62.2], ["ATP formation from ADP + Pᵢ", 30.5]]
        focus, source = "moveP", MCSA + "326/"

    frames = []
    for (t, sx, nx, sugar_bond, title, note), left, right in zip(rows, substrate_labels, nt_labels):
        scene = Scene()
        if hexokinase:
            glucose(scene, sx, 0)
        else:
            stage = "pep" if t <= HANDOFF else "enolate" if t < SEPARATION else "keto"
            pyruvate_backbone(scene, sx, 0, stage)
        nucleotide(scene, nx, 0)
        px = sx + BOND if sugar_bond == 1 else nx - BOND if sugar_bond == 0 else (sx + nx) / 2
        phosphate(scene, "move", px, 0, rotation=sugar_bond)
        if sugar_bond:
            scene.bond(oxygen, "moveP", sugar_bond)
        if sugar_bond < 1:
            scene.bond("ntbridge", "moveP", 1 - sugar_bond)
        labels = {}
        if hexokinase:
            labels.update({atom: "OH" for atom in ("so1", "so2", "so3", "so4")})
            scene.group("base", 229, -102, {
                "cb": ("C", 0, -24, 3), "cg": ("C", 0, 0, 3),
                "o": ("O", -DIAGONAL, 12, 3), "o2": ("O", DIAGONAL, 12, 3),
            }, [("cb", "cg"), ("cg", "o", 1 if t == HANDOFF else 1.5), ("cg", "o2", 2 if t == HANDOFF else 1.5)])
            if t < HANDOFF:
                put(scene, "proton", "H", sx + 2, -17)
                scene.bond(oxygen, "proton")
            elif t == HANDOFF:
                put(scene, "proton", "H", 229 - DIAGONAL + 5, -74)
                scene.bond("baseo", "proton")
            else:
                put(scene, "proton", "H", 161 if t < 1 else 140, -94)
                labels["proton"] = "H⁺"
            if t != HANDOFF:
                labels["baseo"] = "O⁻"
        else:
            if t >= SEPARATION:
                x, y = position(scene, "sc3")
                put(scene, "proton", "H", x + 14, y + 10)
                scene.bond("sc3", "proton")
            else:
                put(scene, "proton", "H", 98, 58)
                labels["proton"] = "H⁺"
            if stage == "enolate":
                labels["so2"] = "O⁻"
        scene.labels.append([sx - 48 if hexokinase else sx - 26, 112 if hexokinase else 70, left, "sugar"])
        scene.labels.append([nx + 130, 75, right, "nucleotide"])
        frame = snapshot(scene, t, title, note, labels, ("move",), nucleotide_present=True)
        if hexokinase:
            frame["notation"]["orders"].extend([["basecg", "baseo", 1], ["basecg", "baseo2", 2]])
            if t == HANDOFF:
                frame["arcs"] = {"proton": [sx - 6, -68]}
        else:
            carboxyl_notation(frame)
            if t == SEPARATION:
                frame["arcs"] = {"proton": [193, 110]}
        frames.append(frame)

    atoms = frames[0]["atoms"]
    sugar = members(atoms, "s")
    proton_labels = ["H", "H", "H", "H⁺", "H⁺"] if hexokinase else ["H⁺", "H⁺", "H⁺", "H⁺", "H", "H"]
    shapes = [*nucleotide_art(atoms), phosphate_art(atoms, "move", "Transferring phosphoryl group"),
              hydrogen_art("proton", "Transferring proton", proton_labels)]

    coupling = {
        "groups": [
            {"id": "sugar", "prefixes": ["s"], "term": int(hexokinase),
             "label": "Glucose → G6P" if hexokinase else "PEP → Pyruvate"},
            {"id": "nucleotide", "prefixes": ["nt"], "term": int(not hexokinase),
             "label": "ATP → ADP" if hexokinase else "ADP → ATP"},
        ],
        "transfer": {"prefix": "move", "from": donor, "to": acceptor,
                     "start": ALIGNMENT, "end": SEPARATION if hexokinase else .69},
        "start": ALIGNMENT, "end": SEPARATION,
        "followers": [{"id": "proton", "group": "sugar",
                       "start": ALIGNMENT if hexokinase else .60,
                       "end": HANDOFF if hexokinase else .72,
                       "toProtein": hexokinase, "joins": not hexokinase}],
    }
    if hexokinase:
        center = ["sc1", "sc2", "sc3", "sc4", "sc5", "so5"]
        substrate = glyph(sugar, center, "hexagon", "O", "G", 25, "Glucose ring", ports={"so6": 0})
        shapes.append(aspartate_art(atoms))
    else:
        chain = ["sc1", "sc2", "sc3", "sa", "so2", "su"]
        substrate = backbone_art(sugar, chain, "Phosphoenolpyruvate and pyruvate")
    metadata = {"visuals": {"shapes": [substrate, *shapes]}, "terms": terms, "coupling": coupling}
    if hexokinase:
        metadata["protein"] = {"prefix": "base", "anchor": "basecb", "label": "Asp"}
    return frames, focus, source, metadata


def open_hexose(scene, xs, ys, carbonyl, enediol=False, detached_o2=False):
    # End substituents fan away from the carbon chain. In the enediolate,
    # O1 and O2 lie on the same side of C1=C2, each in an open trigonal projection.
    direction = 1 if xs[0] < xs[-1] else -1
    for i, (x, y) in enumerate(zip(xs, ys), start=1):
        put(scene, f"sc{i}", "C", x, y)
        dx, dy = {
            1: (-direction * DIAGONAL, -BOND / 2 if enediol else copysign(BOND / 2, ys[1] - ys[0])),
            6: (direction * DIAGONAL, copysign(BOND / 2, ys[-2] - ys[-1])),
        }.get(i, (0, -BOND if i % 2 == 0 else BOND))
        if not (i == 2 and detached_o2):
            put(scene, f"so{i}", "O", x + dx, y + dy)
            scene.bond(f"sc{i}", f"so{i}", 2 if i == carbonyl else 1)
        if i > 1:
            scene.bond(f"sc{i - 1}", f"sc{i}", 2 if i == 2 and enediol else 1)


def glutamate_tip(scene, x, y, protonated, acceptor="o"):
    left, right = (1, 2) if acceptor == "o" else (2, 1)
    scene.group("glu", x, y, {
        "o": ("O", -DIAGONAL, 12, 3), "o2": ("O", DIAGONAL, 12, 3),
        "cd": ("C", 0, 0, 3), "cg": ("C", 0, -24, 3), "cb": ("C", -DIAGONAL, -36, 3),
    }, [
        ("o", "cd", left if protonated else 1.5), ("o2", "cd", right if protonated else 1.5),
        ("cd", "cg"), ("cg", "cb"),
    ])


def glutamate_art(atoms):
    return backbone_art(members(atoms, "glu"), ["glucb", "glucg", "glucd", "gluo", "gluo2"],
                        "Catalytic glutamate", "C", width=3.5)


def isomerase_scene():
    rows = [
        (0, "Reactants", "Glucose 6-phosphate starts as a six-membered ring.", "G6P", "glucose"),
        (.09, "Glucose ring in detail", "O5 is part of the closed ring and links C5 to C1.", "G6P", "glucose"),
        (.22, "Glucose ring opens", "The C1–O5 bond opens and C1 becomes an aldehyde. The catalytic histidine that assists ring opening is omitted from this schematic.", "Open G6P", "aldehyde"),
        (.49, "Cis-enediolate forms", "Glutamate takes the highlighted proton from C2. O1 and O2 lie on the same side of the temporary C1=C2 bond.", "Cis-enediolate", "enediolate"),
        (.76, "Carbonyl moves to C2", "Glutamate returns a proton at C1. C2 now carries the carbonyl.", "Open F6P", "ketone"),
        (.91, "Fructose ring closes", "O5 bonds to C2, making the five-membered fructose 6-phosphate ring.", "F6P", "fructose"),
        (1, "Products", "Fructose 6-phosphate has a closed five-membered ring.", "F6P", "fructose"),
    ]
    phosphate_x = 414
    chain_x = [phosphate_x - BOND - (6 - i) * DIAGONAL for i in range(6)]
    chain_y = [0, -BOND / 2] * 3
    proton_sites = {
        "glucose": ("sc2", 3, 18), "aldehyde": ("sc2", 0, 18),
        "enediolate": ("gluo2", 7, 15), "ketone": ("sc1", -3, 18), "fructose": ("sc1", 5, 17),
    }
    hydroxyls = {
        "glucose": [1, 2, 3, 4], "aldehyde": [2, 3, 4, 5], "enediolate": [2, 3, 4, 5],
        "ketone": [1, 3, 4, 5], "fructose": [1, 2, 3, 4],
    }
    frames = []
    for t, title, note, tag, form in rows:
        scene = Scene()
        if form == "glucose":
            glucose(scene, phosphate_x - BOND, 0)
            attached_phosphate(scene, "p6", "so6")
        elif form == "fructose":
            # Reflect the existing fructose projection to keep C6 phosphate on this side.
            fructose(scene, 0, 0)
            px, py = position(scene, "p6P")
            for atom in scene.atoms.values():
                atom[1] = phosphate_x + px - atom[1]
                atom[2] -= py
        else:
            carbonyl = {"aldehyde": 1, "ketone": 2}.get(form)
            open_hexose(scene, chain_x, chain_y, carbonyl, enediol=form == "enediolate")
            attached_phosphate(scene, "p6", "so6")
        glutamate_tip(scene, 257, -82, form == "enediolate", "o2")
        site, dx, dy = proton_sites[form]
        hx, hy = position(scene, site)
        put(scene, "proton", "H", hx + dx, hy + dy)
        scene.bond(site, "proton")
        scene.label(317, 103, tag)
        labels = {f"so{n}": "OH" for n in hydroxyls[form]}
        if form == "enediolate":
            labels["so1"] = "O⁻"
        else:
            labels["gluo2"] = "O⁻"
        frame = snapshot(scene, t, title, note, labels, ("p6",))
        frame["notation"]["orders"].extend([["glucd", "gluo", 2], ["glucd", "gluo2", 1]])
        if form == "aldehyde":
            # Unroll the carbon chain around its phosphate end while keeping its links near their held lengths.
            frame["arcs"] = {
                "sc1": [283, 46, 250, 22], "sc2": [306, 60, 277, 21], "sc3": [330, 65, 300, 29],
                "sc4": [345, 46, 318, 14], "sc5": [351, 15, 349, 8],
                "so1": [224, -3], "so2": [226, 17], "so3": [336, 54],
                "so4": [328, -30], "so5": [265, -2], "proton": [302, 55],
            }
        elif form == "enediolate":
            frame["arcs"] = {"proton": [325, -30]}
        elif form == "ketone":
            frame["arcs"] = {"proton": [201, -60, 194, 38]}
        elif t == .91:
            frame["arcs"] = {
                "sc1": [201, 46], "sc3": [306, 29], "sc4": [264, -29], "sc5": [336, -71],
                "so1": [181, 45], "so2": [278, -7], "so4": [312, -52], "so5": [276, -68],
                "proton": [201, 63],
            }
        frames.append(frame)

    atoms = frames[0]["atoms"]
    trace = [*(f"sc{i}" for i in range(1, 7)), *(f"so{i}" for i in range(1, 7))]
    phosphate = phosphate_art(atoms, "p6", "Phosphate retained on C6")
    backbone = backbone_art(trace, trace, "Sugar carbon backbone")
    hidden = ["proton"]
    # The filled face recedes while its ring atoms are still in the closed geometry.
    backbone["collapsedRings"] = [
        {"frame": 0, "atoms": ["sc1", "sc2", "sc3", "sc4", "sc5", "so5"], "label": "G",
         "ports": {"so6": "sc5"}, "hide": hidden},
        {"frame": len(frames) - 1, "atoms": ["sc2", "sc3", "sc4", "sc5", "so5"], "label": "F",
         "ports": {"so6": "sc5"}, "hide": hidden},
    ]
    shapes = [backbone, phosphate,
              hydrogen_art("proton", "Proton exchanged with glutamate", size=4), glutamate_art(atoms)]
    return frames, "sc2", MCSA + "842/", {
        "visuals": {"shapes": shapes}, "protein": {"prefix": "glu", "anchor": "glucb", "label": "Glu"},
    }


def lysine_tip(scene, x, y):
    scene.group("lys", x, y, {
        "n": ("N", 0, 0, 3), "ce": ("C", -12, -DIAGONAL, 2),
        "cd": ("C", 0, -2 * DIAGONAL, 3), "cg": ("C", -12, -3 * DIAGONAL, 2),
        "cb": ("C", 0, -4 * DIAGONAL, 3),
    }, [("n", "ce"), ("ce", "cd"), ("cd", "cg"), ("cg", "cb")])


def lysine_art(atoms):
    chain = ["lyscb", "lyscg", "lyscd", "lysce", "lysn"]
    return backbone_art(members(atoms, "lys"), chain, "Catalytic lysine", "C", width=4.1)


def aldolase_scene():
    rows = [
        (0, "Reactant", "Fructose 1,6-bisphosphate has one phosphate at each end.", "F1,6BP", ""),
        (.18, "Ring opens", "The C2–O5 bond opens and exposes the C2 carbonyl.", "Open F1,6BP", ""),
        (.38, "Lysine forms a Schiff base", "Lysine binds C2 through a covalent iminium linkage and the carbonyl oxygen leaves as water. The highlighted hydrogens account for water formation across the condensed proton-relay stages.", "Schiff base", ""),
        (.58, "C3–C4 bond cleaves", "The C4–C6 fragment becomes glyceraldehyde 3-phosphate. The C1–C3 fragment remains attached to lysine as an enamine.", "Bound triose", "G3P"),
        (.79, "Schiff base hydrolyzes", "Water adds to the reprotonated iminium. The animation reuses one water oxygen to account for atoms across these stages.", "Bound triose", "G3P"),
        (.88, "DHAP is released", "Dihydroxyacetone phosphate is released from lysine. Each product retains the phosphate from its end of the starting sugar.", "DHAP", "G3P"),
    ]
    frames = []
    for i, (t, title, note, right, left) in enumerate(rows):
        scene = Scene()
        nx, ny = (330, 20) if i == 4 else (348, [-43, -24, 12, 12, 12, -18][i])
        lysine_tip(scene, nx, ny)
        labels = {}
        if i == 0:
            fructose(scene, 392, 20)
            attached_phosphate(scene, "p1", "so1")
            labels.update({f"so{n}": "OH" for n in [2, 3, 4]})
        else:
            xs = [348 + (2 - n) * DIAGONAL for n in range(1, 7)]
            ys = [48, 36, 48, 36, 48, 36]
            if i >= 3:
                xs[3:] = [x - (min(i, 4) - 1) * 18 for x in xs[3:]]
            if i == 5:
                xs[:3] = [x + 23 for x in xs[:3]]
            if i == 4:
                xs[0], xs[2], ys[0], ys[1], ys[2] = 366, 330, 52, 36, 52
            open_hexose(scene, xs, ys, 2 if i in {1, 5} else None, detached_o2=i in {2, 3, 4})
            if i >= 3:
                scene.bonds.remove(["sc3", "sc4", 1])
                scene.bonds.remove(["sc4", "so4", 1])
                scene.bond("sc4", "so4", 2)
            if i in {2, 3}:
                put(scene, "so2", "O", 427 if i == 2 else 445, 4)
            if i == 4:
                put(scene, "so2", "O", 366, 20)
                scene.bond("sc2", "so2")
            if i in {2, 3, 4}:
                scene.bond("lysn", "sc2", 2 if i == 2 else 1)
                labels["lysn"] = "NH" if i == 3 else "NH⁺"
            if i == 3:
                scene.bonds.remove(["sc2", "sc3", 1])
                scene.bond("sc2", "sc3", 2)
            attached_phosphate(scene, "p6", "so6", -1)
            attached_phosphate(scene, "p1", "so1")
            labels.update({"so3": "OH", "so5": "OH"})
            if i <= 2:
                labels["so4"] = "OH"
        ox, oy = position(scene, "so2")
        if i in {2, 3}:
            hydrogen_positions = [(ox + 13, oy - 10, "so2"), (ox - 13, oy - 10, "so2")]
        elif i == 4:
            hydrogen_positions = [(ox + 15, oy - 8, "so2"), (nx - 15, ny + 8, "lysn")]
        else:
            hydrogen_positions = [(hx, hy, "lysn") for hx, hy in amine_hydrogen_positions(scene, "lysn", "lysce")]
        for index, (hx, hy, parent) in enumerate(hydrogen_positions, start=1):
            atom = f"waterH{index}"
            put(scene, atom, "H", hx, hy)
            scene.bond(parent, atom)
        product_label_y = 143 if i == 5 else 109
        scene.label(352, product_label_y, right)
        if left:
            scene.label(223 if i == 3 else 191, product_label_y, left)
        if i in {2, 3}:
            scene.label(ox, oy - 36, "H₂O")
        frame = snapshot(scene, t, title, note, labels, ("p1", "p6"))
        if i == 1:
            frame["arcs"] = {
                "sc3": [353, 41], "sc4": [355, -29], "sc5": [321, 19],
                "so2": [373, 11], "so4": [294, 2], "so5": [380, -15],
            }
        elif i == 2:
            frame["arcs"] = {"so2": [390, -40], "waterH1": [417, -43], "waterH2": [372, -47]}
        elif i == 4:
            frame["arcs"] = {"so2": [405, -25], "waterH1": [438, -35], "waterH2": [331, -40]}
        elif i == 5:
            frame["arcs"] = {"waterH1": [396, -28], "waterH2": [309, -14]}
        frames.append(frame)

    atoms = frames[0]["atoms"]
    left = ["sc4", "sc5", "sc6", "so4", "so5", "so6"]
    right = ["sc1", "sc2", "sc3", "so1", "so3"]
    shared = [lysine_art(atoms), phosphate_art(atoms, "p1", "C1 phosphate retained by DHAP"),
              phosphate_art(atoms, "p6", "C6 phosphate retained by G3P")]
    relay_hydrogens = [hydrogen_art(h, "Hydrogen in the water relay") for h in ("waterH1", "waterH2")]
    frames.insert(1, {**frames[0], "t": .08, "title": "Fructose ring in detail",
                      "note": "The five-membered ring is intact. O5 links C5 to C2."})
    oxygen = glyph(["so2"], ["so2"], "circle", "O", ["OH", "OH", "O", "", "", "OH", "O", "O"], 8, "Oxygen on C2")
    water = glyph(["so2", "waterH1", "waterH2"], ["so2"], "circle", "O", "H₂O", 13, "Water")
    reveal_trace = left + right
    ring_backbone = backbone_art(reveal_trace, reveal_trace, "Fructose carbon backbone")
    ring_backbone["collapsedRings"] = [
        {"frame": 0, "atoms": ["sc2", "sc3", "sc4", "sc5", "so5"], "label": "F",
         "ports": {"so1": "sc2", "so6": "sc5"}, "hide": ["so2"]},
    ]
    reveal = [
        ring_backbone,
        *shared, oxygen, *relay_hydrogens,
    ]
    for frame in frames[:3]:
        frame["visuals"] = {"shapes": reveal}
    for i, frame in enumerate(frames[3:], start=2):
        pieces = [*shared, water] if i in {2, 3} else [*shared, oxygen, *relay_hydrogens]
        if i < 3:
            backbones = [backbone_art(left + right, left + right, "Open fructose chain")]
        else:
            backbones = [backbone_art(left, left, "Glyceraldehyde 3-phosphate"),
                         backbone_art(right, right, "C1–C3 fragment")]
        frame["visuals"] = {"shapes": [*backbones, *pieces]}
    released = frames[-1]
    frames.append({**released, "t": 1, "title": "Products",
                   "note": "The products separate. The DHAP drawing turns to match its orientation in the next reaction.",
                   "productTurn": "sc2", "arcs": {}})
    dhap = right + ["so2"] + members(atoms, "p1")
    gap = left + members(atoms, "p6")
    offsets = {**dict.fromkeys(dhap, 31), **dict.fromkeys(gap, -18)}
    frames[-1]["atoms"] = {id_: [element, x + offsets.get(id_, 0), y, z]
                           for id_, (element, x, y, z) in released["atoms"].items()}
    label_offsets = {"DHAP": 31, "G3P": -18}
    frames[-1]["labels"] = [[x + label_offsets[name], y, name] for x, y, name in released["labels"]]
    return frames, "sc3", MCSA + "222/", {
        "visuals": frames[-1]["visuals"], "protein": {"prefix": "lys", "anchor": "lyscb", "label": "Lys"},
    }


def triose_scene():
    rows = [
        (0, "Reactant", "DHAP carries its carbonyl at C2.", "DHAP"),
        (.28, "Glutamate abstracts a proton", "A catalytic glutamate abstracts a proton at the unphosphorylated end of DHAP.", "DHAP"),
        (.52, "Enediol(ate) forms", "A temporary C1=C2 bond links the two oxygen-bearing carbons. The phosphate stays on C3.", "Enediol(ate)"),
        (.76, "Aldehyde forms", "Glutamate returns a proton at C2. The histidine relay from O1 to O2 is shown as a single arc.", "G3P"),
        (1, "Product", "This G3P joins the G3P made directly by aldolase. Each can enter the payoff phase.", "G3P"),
    ]
    frames = []
    for i, (t, title, note, tag) in enumerate(rows):
        scene = Scene()
        terminal_y = -12 if i <= 2 else -5
        scene.group("s", 318, 0, {
            "c1": ("C", DIAGONAL, terminal_y, 2), "c2": ("C", 0, 0, 3),
            "c3": ("C", -DIAGONAL, terminal_y, 2),
            "o1": ("O", 2 * DIAGONAL if i <= 2 else DIAGONAL + 12, 0 if i <= 2 else -26, 2),
            "o2": ("O", 0, 24, 4),
            "o3": ("O", -2 * DIAGONAL, 0, 3),
        }, [
            ("c1", "c2", 1.5 if i == 1 else 2 if i == 2 else 1), ("c2", "c3"), ("c3", "o3"),
            ("c1", "o1", 2 if i >= 3 else 1), ("c2", "o2", 2 if i == 0 else 1.5 if i == 1 else 1),
        ])
        attached_phosphate(scene, "p3", "so3", -1)
        labels = {"so2": "O⁻"} if i in {1, 2} else {}
        glutamate_tip(scene, 352, -67, i in {1, 2})
        hx, hy, bonded = (346, -28, "sc1") if i == 0 else (
            (334, -40, "gluo") if i <= 2 else (318, -18, "sc2"))
        put(scene, "proton", "H", hx, hy)
        scene.bond(bonded, "proton")
        oxygen = "so1" if i <= 2 else "so2"
        ox, oy = position(scene, oxygen)
        put(scene, "hydroxylH", "H", ox + (13 if i <= 2 else 7), oy + (8 if i <= 2 else 14))
        scene.bond(oxygen, "hydroxylH")
        if i not in {1, 2}:
            labels["gluo"] = "O⁻"
        scene.label(310, 64, tag)
        frame = snapshot(scene, t, title, note, labels, ("p3",))
        frame["notation"]["orders"].extend([["glucd", "gluo", 1], ["glucd", "gluo2", 2]])
        if i == 3:
            frame["arcs"] = {"proton": [302, -17], "hydroxylH": [375, 55]}
        frames.append(frame)
    atoms = frames[0]["atoms"]
    chain = ["sc1", "sc2", "sc3", "so1", "so2", "so3"]
    triose = backbone_art(chain, chain, "Triose backbone")
    shapes = [
        triose,
        hydrogen_art("hydroxylH", "Hydrogen relayed from O1 to O2", size=5.2),
        phosphate_art(atoms, "p3", "Phosphate retained on C3"), hydrogen_art("proton", "Proton exchanged with Glu"),
        glutamate_art(atoms),
    ]
    return frames, "sc2", MCSA + "324/", {
        "visuals": {"shapes": shapes}, "protein": {"prefix": "glu", "anchor": "glucb", "label": "Glu"},
    }


def oriented_phosphate(scene, prefix, x, y, angle):
    phosphate(scene, prefix, x, y)
    c, s = cos(radians(angle)), sin(radians(angle))
    for atom in members(scene.atoms, prefix):
        element, px, py, z = scene.atoms[atom]
        dx, dy = px - x, py - y
        scene.atoms[atom] = [element, x + dx * c - dy * s, y + dx * s + dy * c, z]


def phosphoglycerate(scene, x, y):
    scene.group("s", x, y, {
        "c1": ("C", DIAGONAL, 12, 4), "a": ("O", DIAGONAL, 36, 4),
        "u": ("O", 2 * DIAGONAL, 0, 3), "c2": ("C", 0, 0, 4),
        "o2": ("O", 0, -24, 4), "c3": ("C", -DIAGONAL, 12, 2),
        "o3": ("O", -2 * DIAGONAL, 0, 2),
    }, [("c1", "a", 1.5), ("c1", "u", 1.5), ("c1", "c2"), ("c2", "o2"), ("c2", "c3"), ("c3", "o3")])


def histidine(scene, x, y):
    # Anchor the imidazole at the side-chain methylene so phosphohistidine stays in view.
    scene.group("his", x, y, {
        "ne": ("N", 0, 0, 3), "ce": ("C", -22.8, -7.4, 3), "nd": ("N", -22.8, -31.4, 3),
        "cg": ("C", 0, -38.8, 3), "cd": ("C", 14.1, -19.4, 3), "cb": ("C", 7.4, -61.6, 3),
    }, [("ne", "ce"), ("ce", "nd", 2), ("nd", "cg"), ("cg", "cd", 2), ("cd", "ne"), ("cg", "cb")])


def mutase_scene():
    rows = [
        (0, 330, 43, "Reactants", "3-phosphoglycerate carries the lower phosphate. The enzyme starts with a different phosphate on His8.", "3-PG"),
        (.25, 326, 45, "Histidine donates phosphate", "The C2 oxygen accepts the phosphoryl group from His8. Glu86 assists proton transfer through a water relay.", "3-PG"),
        (.49, 325, 32, "2,3-BPG intermediate", "Both phosphoryl groups are on the same glycerate. The original group remains at C3.", "2,3-BPG"),
        (.74, 368, 17, "Histidine takes back phosphate", "The original C3 phosphoryl group transfers to His8. Arg59 and His181 help stabilize reactive states in the active site.", "2,3-BPG"),
        (1, 410, 43, "Products", "2-phosphoglycerate keeps the phosphate donated by the enzyme. His8 is rephosphorylated with the original C3 group.", "2-PG"),
    ]
    frames = []
    hx, hy = 317, -68
    for i, (t, sx, sy, title, note, tag) in enumerate(rows):
        scene = Scene()
        histidine(scene, hx, hy)
        phosphoglycerate(scene, sx, sy)
        x2, y2 = position(scene, "so2")
        x3, y3 = position(scene, "so3")
        # The missing arm of the phosphate cross faces its attached nitrogen or oxygen.
        incoming = (hx, hy + BOND, 90) if i == 0 else (
            ((hx + x2) / 2 + 6, (hy + y2) / 2 + 12, -45) if i == 1 else (x2, y2 - BOND, -90))
        outgoing = (x3 - BOND, y3, 180) if i <= 2 else (
            ((hx + x3) / 2 - BOND, (hy + y3) / 2 - 5, 145) if i == 3 else (hx, hy + BOND, 90))
        oriented_phosphate(scene, "loan", *incoming)
        oriented_phosphate(scene, "return", *outgoing)
        # Match the terminal oxygen order of the incoming 3-PG pose from phosphoglycerate kinase.
        a, b = scene.atoms["returna"], scene.atoms["returnb"]
        a[1:3], b[1:3] = b[1:3], a[1:3]
        if i <= 1:
            scene.bond("hisne", "loanP", 1 if i == 0 else .55)
        if i >= 1:
            scene.bond("so2", "loanP", .55 if i == 1 else 1)
        if i <= 3:
            scene.bond("so3", "returnP", .55 if i == 3 else 1)
        if i >= 3:
            scene.bond("hisne", "returnP", .55 if i == 3 else 1)
        labels = {}
        if i == 0:
            labels["so2"] = "OH"
        if i == 4:
            labels["so3"] = "OH"
        if i == 2:
            labels["hisne"] = "NH"
        scene.label(sx - 5, sy + 57, tag)
        frame = snapshot(scene, t, title, note, labels, ("loan", "return"))
        carboxyl_notation(frame)
        frames.append(frame)

    atoms = frames[0]["atoms"]
    backbone = members(atoms, "s")
    chain = ["sc1", "sc2", "sc3", "so2", "so3", "sa", "su"]
    shapes = [
        backbone_art(backbone, chain, "Glycerate backbone"),
        glyph(members(atoms, "his"), ["hisne", "hiscg"], "pentagon", "N", "", 23,
              "Catalytic histidine", ports={"hiscb": 0, "hisne": 3}),
        phosphate_art(atoms, "loan", "Phosphate donated by histidine"),
        phosphate_art(atoms, "return", "Original C3 phosphate returned to histidine"),
    ]
    shapes[2]["label"] = "P₁"
    shapes[3]["label"] = "P₂"
    return frames, "loanP", MCSA + "504/", {
        "visuals": {"shapes": shapes}, "protein": {"prefix": "his", "anchor": "hiscb", "label": "His8"},
    }


def enolase_scene():
    rows = [
        (0, "Reactant", "2-phosphoglycerate carries a hydrogen at C2 and a hydroxyl at C3.", "2-PG"),
        (.26, "Lysine abstracts a proton", "Lysine takes the C2 proton. The resulting carbanion/enolate is stabilized by magnesium ions.", "Enolate"),
        (.52, "C3 hydroxyl is protonated", "Catalytic glutamate supplies a proton to the leaving hydroxyl, setting up loss of water.", "Protonated intermediate"),
        (.77, "Water leaves", "The C3–O bond breaks and the C2=C3 bond forms. The C2 phosphate stays attached.", "PEP"),
        (1, "Products", "Phosphoenolpyruvate and water separate. Exchange of protons with the catalytic residues is shown schematically.", "PEP"),
    ]
    frames = []
    for i, (t, title, note, tag) in enumerate(rows):
        scene = Scene()
        sx, sy = (336, 35) if i < 3 else (352, 35) if i == 3 else (323, 38)
        phosphoglycerate(scene, sx, sy)
        if i == 0:
            for atom in ("sc1", "sc3", "sa", "su"):
                scene.atoms[atom][2] -= 8
        lysine_tip(scene, 385, -19)
        oriented_phosphate(scene, "p2", sx - 17, sy - 41, -135)
        scene.bond("so2", "p2P")
        scene.bonds.remove(["sc3", "so3", 1])
        scene.atoms["waterO"] = scene.atoms.pop("so3")
        if i <= 2:
            scene.bond("sc3", "waterO")
        else:
            scene.bonds.remove(["sc2", "sc3", 1])
            scene.bond("sc2", "sc3", 2)
            put(scene, "waterO", "O", 241 if i == 3 else 202, 48 if i == 3 else 65)
        wx, wy = position(scene, "waterO")
        put(scene, "waterH", "H", wx - 13, wy - (11 if i >= 3 else 7))
        scene.bond("waterO", "waterH")
        put(scene, "acidH", "H", 258, -10)
        if i >= 2:
            put(scene, "acidH", "H", wx + (13 if i >= 3 else -6), wy + (-11 if i >= 3 else 15))
            scene.bond("waterO", "acidH")
        if i == 0:
            put(scene, "carbonH", "H", sx, sy + 18)
            scene.bond("sc2", "carbonH")
        elif i < 4:
            put(scene, "carbonH", "H", 397, -7)
            scene.bond("lysn", "carbonH")
        else:
            put(scene, "carbonH", "H", 243, -10)
        scene.label(sx, 124, tag)
        if i >= 3:
            scene.label(wx, wy + 39, "H₂O")
        if i in {0, 1, 4}:
            scene.label(241 if i == 4 else 256, -28, "H⁺ relay")
        labels = {"lysn": "NH₂⁺" if i in {1, 2, 3} else "NH₂"}
        if i < 2:
            labels["acidH"] = "H⁺"
        if i == 4:
            labels["carbonH"] = "H⁺"
        if i in {1, 2}:
            # One resonance contributor of the enzyme-stabilized enolate.
            scene.bonds.remove(["sc1", "sa", 1.5])
            scene.bonds.remove(["sc1", "su", 1.5])
            scene.bonds.remove(["sc1", "sc2", 1])
            scene.bond("sc1", "sa")
            scene.bond("sc1", "su")
            scene.bond("sc1", "sc2", 2)
            labels.update({"sa": "O⁻", "su": "O⁻", "lysn": "NH₂⁺"})
        if i == 2:
            labels["waterO"] = "O⁺"
        frame = snapshot(scene, t, title, note, labels, ("p2",))
        if i in {0, 3, 4}:
            carboxyl_notation(frame)
        if i == 1:
            frame["arcs"] = {"carbonH": [329, 125, 445, 60]}
        elif i == 2:
            frame["arcs"] = {"acidH": [245, 64]}
        elif i == 3:
            frame["arcs"] = {"acidH": [281, 60]}
        elif i == 4:
            frame["arcs"] = {"carbonH": [402, -91]}
        frames.append(frame)

    atoms = frames[0]["atoms"]
    backbone = members(atoms, "s")
    chain = ["sc1", "sc2", "sc3", "so2", "sa", "su"]
    shared = [
        backbone_art(backbone, chain, "Glycerate backbone"),
        lysine_art(atoms), phosphate_art(atoms, "p2", "Phosphate retained on C2"),
        hydrogen_art("carbonH", "Hydrogen originally on C2"),
    ]
    hydroxyl = glyph(["waterO", "waterH"], ["waterO"], "circle", "O", "OH", 9, "Leaving hydroxyl")
    water = glyph(["waterO", "waterH", "acidH"], ["waterO"], "circle", "O", "H₂O", 13, "Water")
    visuals = {"shapes": [*shared, hydroxyl, hydrogen_art("acidH", "Hydrogen from the proton relay")]}
    for frame in frames[3:]:
        frame["visuals"] = {"shapes": [*shared, water]}
    return frames, "waterO", MCSA + "311/", {
        "visuals": visuals, "protein": {"prefix": "lys", "anchor": "lyscb", "label": "Lys"},
    }


def additional_scenes():
    return {
        "hk": kinase_scene(True),
        "pgi": isomerase_scene(),
        "aldo": aldolase_scene(),
        "tpi": triose_scene(),
        "pgm": mutase_scene(),
        "eno": enolase_scene(),
        "pk": kinase_scene(False),
    }
