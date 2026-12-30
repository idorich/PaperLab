"""Shared 2D endpoint outlines for the mapped glycolysis intermediates."""

from copy import deepcopy
from itertools import permutations
from math import atan2, copysign, tan

from reaction_art import BOND, glyph


AXES = ((1, 0), (0, 1), (-1, 0), (0, -1))
RINGS = {"g6p", "f6p", "fbp"}


def neighbors(frame):
    adjacent = {id_: {} for id_ in frame["atoms"]}
    for a, b, order in frame["bonds"]:
        if order > 0:
            adjacent[a][b] = adjacent[b][a] = order
    return adjacent


def phosphorus_crosses(frame):
    """Draw stable phosphoryl groups as equal orthogonal bonds around P."""

    atoms = frame["atoms"]
    adjacent = neighbors(frame)
    for phosphorus, (element, px, py, depth) in list(atoms.items()):
        if element != "P" or len(adjacent[phosphorus]) != 4:
            continue
        if any(order < 1 for order in adjacent[phosphorus].values()):
            # The leaving and arriving bonds can turn in the transition poses.
            continue
        branches = list(adjacent[phosphorus])
        terminal = [id_ for id_ in branches if atoms[id_][0] == "O" and len(adjacent[id_]) == 1]
        links = [id_ for id_ in branches if id_ not in terminal]
        vectors = {id_: (atoms[id_][1] - px, atoms[id_][2] - py) for id_ in branches}
        if len(links) == 1:
            link = links[0]
            dx, dy = vectors[link]
            if abs(dx) > abs(dy) + 1e-6:
                axis = copysign(1, dx), 0
            else:
                axis = 0, copysign(1, dy)
            _, x, y, _ = atoms[link]
            px, py = x - axis[0] * BOND, y - axis[1] * BOND
            atoms[phosphorus] = [element, px, py, depth]
            locked = [axis]
        else:
            # Shared oxygens in ATP and ADP stay with both neighboring phosphorus atoms.
            locked = [max(AXES, key=lambda axis: axis[0] * vectors[id_][0] + axis[1] * vectors[id_][1])
                      for id_ in links]
        available = [axis for axis in AXES if axis not in locked]
        if len(available) != len(terminal):
            continue
        positions = max(permutations(available), key=lambda axes: sum(
            ax * vectors[id_][0] + ay * vectors[id_][1] for id_, (ax, ay) in zip(terminal, axes)))
        for id_, (ax, ay) in zip(terminal, positions):
            atoms[id_] = ["O", px + ax * BOND, py + ay * BOND, atoms[id_][3]]


def route_phosphate_oxygens(before, after, prefix):
    """Keep the terminal oxygen bonds extended as an illustrated phosphate turns."""
    _, x0, y0, _ = before["atoms"][prefix + "P"]
    _, x1, y1, _ = after["atoms"][prefix + "P"]
    shift_x, shift_y = (x1 - x0) / 3, (y1 - y0) / 3
    arcs = after.setdefault("arcs", {})
    for suffix in "abc":
        atom = prefix + suffix
        _, ox0, oy0, _ = before["atoms"][atom]
        _, ox1, oy1, _ = after["atoms"][atom]
        a, b = ox0 - x0, oy0 - y0
        c, d = ox1 - x1, oy1 - y1
        # The cubic follows the turn around phosphorus as its center translates.
        turn = atan2(a * d - b * c, a * c + b * d)
        tangent = 4 / 3 * tan(turn / 4)
        arcs[atom] = [
            ox0 - tangent * b + shift_x, oy0 + tangent * a + shift_y,
            ox1 + tangent * d - shift_x, oy1 - tangent * c - shift_y,
        ]


def centroid(points):
    return tuple(sum(point[axis] for point in points) / len(points) for axis in (0, 1))


def pose_template(frame, atom_ids, reference, orientations):
    """Match an unscaled template to the old carbon center, without changing its angles."""

    atoms = frame["atoms"]
    current = [(atoms[id_][1], atoms[id_][2]) for id_ in atom_ids]
    x, y = centroid([point for id_, point in zip(atom_ids, current) if atoms[id_][0] == "C"])
    sx, sy = min(orientations, key=lambda signs: sum(
        (x + signs[0] * dx - old_x)**2 + (y + signs[1] * dy - old_y)**2
        for (dx, dy), (old_x, old_y) in zip(reference, current)))
    positions = {id_: (x + sx * dx, y + sy * dy) for id_, (dx, dy) in zip(atom_ids, reference)}
    for hydrogen, bond in neighbors(frame).items():
        if atoms[hydrogen][0] != "H" or not bond:
            continue
        owner = next(iter(bond))
        if owner not in positions:
            continue
        hx, hy = atoms[hydrogen][1:3]
        ox, oy = atoms[owner][1:3]
        nx, ny = positions[owner]
        atoms[hydrogen][1:3] = (hx + nx - ox, hy + ny - oy)
    for id_, point in positions.items():
        atoms[id_][1:3] = point


def render_groups(step, frame):
    return frame.get("visuals", step["visuals"])["shapes"]


def template_groups(step, frame_index, members):
    """Take a static snapshot of the shared molecule's cutouts."""

    groups = []
    for spec in render_groups(step, step["frames"][frame_index]):
        if not set(spec["members"]) <= members:
            continue
        spec = deepcopy(spec)
        for field in ("label", "shape"):
            if isinstance(spec[field], list):
                spec[field] = spec[field][frame_index]
        # Closed rings are animated by the scene's existing ring-opening frames.
        spec.pop("collapsedRings", None)
        groups.append(spec)
    return groups


def shared_cutouts(step, frame, groups, mapping):
    ids = set(mapping.values())
    shapes = []
    matched = set()
    existing = render_groups(step, frame)
    for spec in groups:
        spec = deepcopy(spec)
        for field in ("members", "center", "trace"):
            if field in spec:
                spec[field] = [mapping[id_] for id_ in spec[field]]
        if "ports" in spec:
            spec["ports"] = {mapping[id_]: port for id_, port in spec["ports"].items() if id_ in mapping}
        if spec["element"] == "P":
            original = next((group for group in existing if group["center"] == spec["center"]), None)
            if original:
                label = original["label"]
                frame_index = next(i for i, keyframe in enumerate(step["frames"]) if keyframe is frame)
                spec["label"] = label[frame_index] if isinstance(label, list) else label
                spec["name"] = original.get("name", spec.get("name", "Phosphate"))
        shapes.append(spec)
        matched.update(spec["members"])
    if matched != ids:
        return
    for spec in existing:
        rest = set(spec["members"]) - ids
        if not rest:
            continue
        if len(rest) == len(spec["members"]):
            shapes.append(spec)
            continue
        for id_ in sorted(rest):
            element = frame["atoms"][id_][0]
            shapes.append(glyph([id_], [id_], "circle", element, element, 5.2 if element == "H" else 8))
    frame["visuals"] = {"shapes": shapes}


def stable_frames(step, endpoint, ids):
    """Include consecutive frames as long as the shared heavy-atom group is intact."""

    def bond_signature(frame):
        return {tuple(sorted((a, b))): order for a, b, order in frame["bonds"]
                if (a in ids or b in ids) and all(frame["atoms"][id_][0] != "H" for id_ in (a, b))}

    frames = step["frames"]
    signature = bond_signature(frames[endpoint])
    for frame in frames if endpoint == 0 else reversed(frames):
        if bond_signature(frame) != signature:
            break
        yield frame


def turn_product(released, product, ids):
    """Approximate a half-turn with a common cubic arc for the intact product."""
    start, end = released["atoms"], product["atoms"]
    carbons = [id_ for id_ in ids if start[id_][0] == "C"]
    sx, sy = centroid([start[id_][1:3] for id_ in carbons])
    ex, ey = centroid([end[id_][1:3] for id_ in carbons])
    dx, dy = (ex - sx) / 3, (ey - sy) / 3
    for id_ in ids:
        x, y = start[id_][1:3]
        tx, ty = end[id_][1:3]
        # The long phosphate end sweeps below the enzyme as the product moves away.
        product["arcs"][id_] = [x + dx - (y - sy) * 4 / 3, y + dy + (x - sx) * 4 / 3,
                                 tx - dx + (ty - ey) * 4 / 3, ty - dy - (tx - ex) * 4 / 3]


def standardize_molecules(steps, moves):
    """Share the next reactant's stable geometry wherever that metabolite recurs."""

    for step in steps:
        for frame in step["frames"]:
            frame["atoms"] = deepcopy(frame["atoms"])
            phosphorus_crosses(frame)

    for name in dict.fromkeys(move["metabolite"] for move in moves):
        routes = [move for move in moves if move["metabolite"] == name]
        reference_move = routes[0]
        # The payoff glycerates use the source pose so the second phosphate can leave without a reorientation.
        source_reference = name in {"3pg", "2pg"}
        reference_step = steps[reference_move["from" if source_reference else "to"]]
        reference_atoms = [pair[0 if source_reference else 1] for pair in reference_move["atoms"]]
        reference_index = len(reference_step["frames"]) - 1 if source_reference else 0
        reference_frame = reference_step["frames"][reference_index]
        atoms = reference_frame["atoms"]
        x, y = centroid([atoms[id_][1:3] for id_ in reference_atoms if atoms[id_][0] == "C"])
        pose = [(atoms[id_][1] - x, atoms[id_][2] - y) for id_ in reference_atoms]
        groups = template_groups(reference_step, reference_index, set(reference_atoms)) if name not in RINGS else []
        visited = set()
        for move in routes:
            target_map = {canonical: local for canonical, (_, local) in zip(reference_atoms, move["atoms"], strict=True)}
            source_map = {canonical: local for canonical, (local, _) in zip(reference_atoms, move["atoms"], strict=True)}
            for index, endpoint, mapping in ((move["from"], -1, source_map), (move["to"], 0, target_map)):
                ids = list(mapping.values())
                key = index, endpoint, tuple(ids)
                if key in visited:
                    continue
                visited.add(key)
                step = steps[index]
                product = step["frames"][-1]
                released = step["frames"][-2]
                turns = endpoint == -1 and product.get("productTurn") in ids
                # A sugar ring can face the enzyme from either side. Open chains use one common pose.
                orientations = ((1, 1), (-1, 1)) if name in RINGS else ((1, 1),)
                for frame in stable_frames(step, endpoint, set(ids)):
                    pose_template(frame, ids, pose, ((-1, -1),) if turns and frame is released else orientations)
                    if groups:
                        shared_cutouts(step, frame, groups, mapping)
                if turns:
                    turn_product(released, product, ids)
                    del product["productTurn"]
