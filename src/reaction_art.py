from math import atan2, cos, radians, sin


BOND = 24
DIAGONAL = BOND * cos(radians(30))
ALIGNMENT, HANDOFF, SEPARATION = .28, .53, .78


class Scene:
    def __init__(self):
        self.atoms = {}
        self.bonds = []
        self.labels = []

    def group(self, prefix, x, y, atoms, bonds):
        for name, (element, dx, dy, z) in atoms.items():
            self.atoms[prefix + name] = [element, x + dx, y + dy, z]
        for a, b, *order in bonds:
            self.bond(prefix + a, prefix + b, *order)

    def bond(self, a, b, order=1):
        self.bonds.append([a, b, order])

    def label(self, x, y, name):
        self.labels.append([x, y, name])

    def frame(self, t, title, note):
        return dict(t=t, title=title, note=note, atoms=self.atoms,
                    bonds=self.bonds, labels=self.labels)


def amine_hydrogen_positions(scene, nitrogen, backbone):
    """Project an amine as three evenly spaced bonds on the 2D page."""

    _, x, y, _ = scene.atoms[nitrogen]
    _, cx, cy, _ = scene.atoms[backbone]
    direction = atan2(cy - y, cx - x)
    radius = BOND * .67
    return [(x + radius * cos(direction + radians(turn)), y + radius * sin(direction + radians(turn)))
            for turn in (-120, 120)]


def phosphate(scene, p, x, y, orientation=1, fourth=False, rotation=None):
    # Use the same square projection at each endpoint. Two oxygens turn together at the handoff.
    b = (0, BOND)
    c = (orientation * BOND, 0)
    if rotation is not None:
        turn = radians(90 * rotation)
        spread = radians(5) * sin(2 * turn)
        b = (BOND * sin(turn - spread), BOND * cos(turn - spread))
        c = (-BOND * cos(turn + spread), BOND * sin(turn + spread))
    atoms = {
        "P": ("P", 0, 0, 3), "a": ("O", 0, -BOND, 9),
        "b": ("O", *b, 3), "c": ("O", *c, -9),
    }
    if fourth:
        atoms["d"] = ("O", -orientation * BOND, 0, 4)
    scene.group(p, x, y, atoms, [("P", name) for name in atoms if name != "P"])


def nucleotide(scene, x, y):
    # Heavy-atom topology of ADP, drawn with its terminal oxygen toward the substrate.
    atoms = {
        "bridge": ("O", 0, 0, 4), "pb": ("P", BOND, 0, 3),
        "bo1": ("O", BOND, -BOND, 4), "bo2": ("O", BOND, BOND, 0),
        "ab": ("O", 2 * BOND, 0, 5), "pa": ("P", 3 * BOND, 0, 2),
        "ao1": ("O", 3 * BOND, -BOND, 5), "ao2": ("O", 3 * BOND, BOND, 0),
        "o5": ("O", 4 * BOND, 0, -2), "c5": ("C", 5 * BOND, 0, 2),
        "c4": ("C", 140.8, 12, 3), "c3": ("C", 148.2, 34.8, 2),
        "c2": ("C", 172.2, 34.8, 4), "c1": ("C", 179.6, 12, 2),
        "o4": ("O", 160.2, -2.1, 7), "o3": ("O", 134.1, 54.2, 0),
        "o2": ("O", 186.3, 54.2, 1),
        "n9": ("N", 203.6, 12, 0), "c8": ("C", 189.5, -7.4, 3),
        "n7": ("N", 203.6, -26.8, 2), "c5a": ("C", 226.4, -19.4, 0),
        "c4a": ("C", 226.4, 4.6, 3), "n3": ("N", 247.2, 16.6, 2),
        "c2a": ("C", 268, 4.6, 1), "n1": ("N", 268, -19.4, 0),
        "c6": ("C", 247.2, -31.4, 5), "n6": ("N", 247.2, -55.4, 4),
    }
    bonds = [
        ("bridge", "pb"), ("pb", "bo1"), ("pb", "bo2"), ("pb", "ab"),
        ("ab", "pa"), ("pa", "ao1"), ("pa", "ao2"), ("pa", "o5"),
        ("o5", "c5"), ("c5", "c4"), ("c4", "c3"), ("c3", "c2"),
        ("c2", "c1"), ("c1", "o4"), ("o4", "c4"), ("c3", "o3"),
        ("c2", "o2"), ("c1", "n9"), ("n9", "c8"), ("c8", "n7", 2),
        ("n7", "c5a"), ("c5a", "c4a", 2), ("c4a", "n9"),
        ("c4a", "n3"), ("n3", "c2a", 2), ("c2a", "n1"),
        ("n1", "c6", 2), ("c6", "c5a"), ("c6", "n6"),
    ]
    # Angle the base away from the glycosidic bond while keeping its two rings rigid.
    c, s = cos(radians(19)), sin(radians(19))
    _, pivot_x, pivot_y, _ = atoms["n9"]
    for name in ("n9", "c8", "n7", "c5a", "c4a", "n3", "c2a", "n1", "c6", "n6"):
        element, dx, dy, z = atoms[name]
        dx, dy = dx - pivot_x, dy - pivot_y
        atoms[name] = (element, pivot_x - 2 + dx * c - dy * s, pivot_y - 2 + dx * s + dy * c, z)
    scene.group("nt", x, y, atoms, bonds)


def fructose(scene, x, y):
    radius = BOND / (2 * sin(radians(36)))
    branch_x, branch_y = BOND * cos(radians(42)), BOND * sin(radians(42))
    center = -2 * branch_x - radius
    ring = [(center + radius * cos(radians(i * 72)), radius * sin(radians(i * 72))) for i in range(5)]
    c6_x = ring[3][0] + BOND * cos(radians(216))
    c6_y = ring[3][1] + BOND * sin(radians(216))
    atoms = {
        "o1": ("O", 0, 0, 7), "c1": ("C", -branch_x, branch_y, 2),
        "c2": ("C", *ring[0], 3), "c3": ("C", *ring[1], 1),
        "c4": ("C", *ring[2], 4), "c5": ("C", *ring[3], 1),
        "o5": ("O", *ring[4], 5), "o2": ("O", -branch_x, -branch_y, 1),
        "o3": ("O", center + (radius + BOND) * cos(radians(72)), (radius + BOND) * sin(radians(72)), 3),
        "o4": ("O", center + (radius + BOND) * cos(radians(144)), (radius + BOND) * sin(radians(144)), 2),
        "c6": ("C", c6_x, c6_y, 3), "o6": ("O", c6_x - BOND, c6_y, 1),
    }
    bonds = [
        ("o1", "c1"), ("c1", "c2"), ("c2", "c3"), ("c3", "c4"),
        ("c4", "c5"), ("c5", "o5"), ("o5", "c2"), ("c2", "o2"),
        ("c3", "o3"), ("c4", "o4"), ("c5", "c6"), ("c6", "o6"),
    ]
    scene.group("s", x, y, atoms, bonds)
    phosphate(scene, "p6", x + c6_x - 2 * BOND, y + c6_y, orientation=-1)
    scene.bond("so6", "p6P")


def phosphate_notation(prefix, labels, orders):
    labels.update({prefix + "b": "O⁻", prefix + "c": "O⁻"})
    orders.append([prefix + "P", prefix + "a", 2])


def glyph(members, center, shape, element, label, size, name=None, ports=None):
    result = dict(members=members, center=center, shape=shape, element=element,
                  label=label, size=size)
    if name:
        result["name"] = name
    if ports:
        result["ports"] = ports
    return result


def backbone_art(members, trace, name, element="O", width=4.7):
    """Follow selected internal bonds, using their actual positions as join points."""
    result = glyph(members, trace, "backbone", element, "", width, name)
    result["trace"] = trace
    return result


def aspartate_art(atoms):
    side_chain = [atom for atom in atoms if atom.startswith("base")]
    return backbone_art(side_chain, ["basecb", "basecg", "baseo", "baseo2"],
                        "Catalytic aspartate", "C", width=3.7)


def nucleotide_art(atoms):
    beta = ["ntbridge", "ntpb", "ntbo1", "ntbo2", "ntab"]
    alpha = ["ntpa", "ntao1", "ntao2"]
    ribose = ["nto5", "ntc5", "ntc4", "ntc3", "ntc2", "ntc1", "nto4", "nto3", "nto2"]
    base = [atom for atom in atoms if atom.startswith("nt") and atom not in beta + alpha + ribose]
    return [
        glyph(ribose, ["ntc1", "ntc2", "ntc3", "ntc4", "nto4"], "pentagon", "O", "R", 22,
              "Ribose", ports={"nto5": 4, "ntc1": 1}),
        glyph(base, ["ntc5a", "ntc4a", "ntn1", "ntc8"], "fused", "N", "A", 25,
              "Adenine", ports={"ntn9": 3}),
        glyph(beta, ["ntpb"], "circle", "P", "P", 10.5, "Beta phosphate"),
        glyph(alpha, ["ntpa"], "circle", "P", "P", 10.5, "Alpha phosphate"),
    ]


def nucleotide_notation(frame):
    labels = {"nto2": "OH", "nto3": "OH", "ntn6": "NH₂", "ntao2": "O⁻", "ntbo2": "O⁻"}
    orders = [["ntpa", "ntao1", 2], ["ntpb", "ntbo1", 2]]
    if not any({a, b} == {"moveP", "ntbridge"} for a, b, _ in frame["bonds"]):
        labels["ntbridge"] = "O⁻"
    return labels, orders
