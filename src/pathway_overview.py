"""Connectivity and carbon provenance for one glucose through glycolysis."""


METABOLITES = {
    "glucose": ("Glucose", "Glucose", "sugar"),
    "g6p": ("G6P", "Glucose 6-phosphate", "sugar"),
    "f6p": ("F6P", "Fructose 6-phosphate", "sugar"),
    "fbp": ("F1,6BP", "Fructose 1,6-bisphosphate", "sugar"),
    "gap": ("G3P", "Glyceraldehyde 3-phosphate", "sugar"),
    "dhap": ("DHAP", "Dihydroxyacetone phosphate", "sugar"),
    "bpg": ("1,3-BPG", "1,3-Bisphosphoglycerate", "organic-acid"),
    "3pg": ("3-PG", "3-Phosphoglycerate", "organic-acid"),
    "2pg": ("2-PG", "2-Phosphoglycerate", "organic-acid"),
    "pep": ("PEP", "Phosphoenolpyruvate", "organic-acid"),
    "pyruvate": ("Pyruvate", "Pyruvate", "organic-acid"),
    "atp": ("ATP", "Adenosine triphosphate", "nucleotide"),
    "adp": ("ADP", "Adenosine diphosphate", "nucleotide"),
    "nad": ("NAD⁺", "Oxidized nicotinamide adenine dinucleotide", "redox-cofactor"),
    "nadh": ("NADH", "Reduced nicotinamide adenine dinucleotide", "redox-cofactor"),
}

GLUCOSE_CARBONS = (1, 2, 3, 4, 5, 6)
DHAP_CARBONS = (3, 2, 1)
DIRECT_CARBONS = (4, 5, 6)
STAGES = [
    [(name, GLUCOSE_CARBONS)] for name in ("glucose", "g6p", "f6p", "fbp")
] + [[("gap", DIRECT_CARBONS), ("dhap", DHAP_CARBONS)]] + [
    [(name, DIRECT_CARBONS), (name, DHAP_CARBONS)]
    for name in ("gap", "bpg", "3pg", "2pg", "pep", "pyruvate")
]

# Quantities per enzyme turnover. The second G3P doubles the payoff reactions.
CARRIERS = {
    "hk": ({"atp": 1}, {"adp": 1}), "pfk": ({"atp": 1}, {"adp": 1}),
    "gapdh": ({"nad": 1}, {"nadh": 1}),
    "pgk": ({"adp": 1}, {"atp": 1}), "pk": ({"adp": 1}, {"atp": 1}),
}
ACRONYMS = ("HK", "PGI", "PFK", "ALDO", "TPI", "GAPDH", "PGK", "PGM", "ENO", "PK")
ORDER = ("hk", "pgi", "pfk", "aldo", "tpi", "gapdh", "pgk", "pgm", "eno", "pk")


def sequential(prefix, positions):
    return [f"{prefix}{position}" for position in positions]


def phosphate(prefix):
    return [prefix + atom for atom in "Pabc"]


def carbon_sites(carbons, oxygens):
    return sequential("sc", carbons) + sequential("so", oxygens)


def component(frame, atom):
    connected = {atom}
    pending = [atom]
    neighbors = {key: [] for key in frame["atoms"]}
    for a, b, order in frame["bonds"]:
        if order > 0:
            neighbors[a].append(b)
            neighbors[b].append(a)
    while pending:
        for neighbor in neighbors[pending.pop()]:
            if neighbor not in connected:
                connected.add(neighbor)
                pending.append(neighbor)
    return sorted(connected)


def handoffs(steps):
    hexose = carbon_sites(range(1, 7), range(1, 7))
    triose = carbon_sites((1, 2, 3), (1, 2, 3))
    carbons = sequential("sc", (1, 2, 3))
    gap = carbons + ["scarbonyl", "soh2", "so3"] + phosphate("p3")
    bpg = gap + ["piP", "pia", "pib", "pic", "pid"]
    glycerate = carbons + ["sa", "su", "so2", "so3"]
    pep = carbons + ["sa", "su", "so2"]
    results = []

    def add(source, target, metabolite, start, end, lane=0):
        before, after = steps[source]["frames"][-1], steps[target]["frames"][0]
        outgoing = component(before, start[0])
        incoming = component(after, end[0])
        pairs = list(zip(start, end, strict=True))
        assert len(set(start)) == len(start) and len(set(end)) == len(end)
        assert set(start) <= set(outgoing) and set(end) <= set(incoming)
        assert all(before["atoms"][a][0] == after["atoms"][b][0] for a, b in pairs)
        # Every pictured heavy atom of the intermediate must move. Explicit hydrogens can differ by scene.
        assert set(outgoing) - set(start) <= {a for a in outgoing if before["atoms"][a][0] == "H"}
        assert set(incoming) - set(end) <= {a for a in incoming if after["atoms"][a][0] == "H"}
        results.append({"from": source, "to": target, "lane": lane, "metabolite": metabolite,
                        "outgoing": outgoing, "incoming": incoming, "atoms": pairs})

    add(0, 1, "g6p", hexose + phosphate("move"), hexose + phosphate("p6"))
    add(1, 2, "f6p", hexose + phosphate("p6"), hexose + phosphate("p6"))
    add(2, 3, "fbp", hexose + phosphate("p6") + phosphate("move"), hexose + phosphate("p6") + phosphate("p1"))
    add(3, 4, "dhap", carbon_sites((3, 2, 1), (3, 2, 1)) + phosphate("p1"), triose + phosphate("p3"))
    add(3, 5, "gap", carbon_sites((4, 5, 6), (4, 5, 6)) + phosphate("p6"), gap)
    add(4, 5, "gap", triose + phosphate("p3"), gap, lane=1)
    for lane in (0, 1):
        add(5, 6, "bpg", bpg, gap + phosphate("move") + ["so1"], lane)
        add(6, 7, "3pg", carbons + ["scarbonyl", "so1", "soh2", "so3"] + phosphate("p3"),
            glycerate + phosphate("return"), lane)
        add(7, 8, "2pg", glycerate + phosphate("loan"), glycerate[:-1] + ["waterO"] + phosphate("p2"), lane)
        add(8, 9, "pep", pep + phosphate("p2"), pep + phosphate("move"), lane)
    return results


def overview_data(steps, moves):
    assert tuple(step["id"] for step in steps) == ORDER
    assert all(sorted(carbon for _, copy in stage for carbon in copy) == list(GLUCOSE_CARBONS)
               for stage in STAGES)
    reactions = []
    for index, step in enumerate(steps):
        reactants = [move["metabolite"] for move in moves if move["to"] == index] or [name for name, _ in STAGES[index]]
        products = [move["metabolite"] for move in moves if move["from"] == index] or [name for name, _ in STAGES[index + 1]]
        caption = " → ".join(" + ".join(METABOLITES[name][0] for name in dict.fromkeys(side))
                             for side in (reactants, products))
        reactions.append({"label": ACRONYMS[index], "turns": 1 if index < 5 else 2,
                          "carriers": CARRIERS.get(step["id"]), "caption": caption})
    provenance = [[{atom: f"{i}/{lane}/{atom}" for atom in step["frames"][0]["atoms"]}
                   for lane in range(reaction["turns"])]
                  for i, (step, reaction) in enumerate(zip(steps, reactions))]
    for move in sorted(moves, key=lambda move: move["from"]):
        source = provenance[move["from"]]
        before = source[move["lane"] if len(source) > 1 else 0]
        after = provenance[move["to"]][move["lane"]]
        after.update({to: before[atom] for atom, to in move["atoms"]})
    for reaction, tracks in zip(reactions, provenance):
        reaction["atomOrigins"] = tracks
    for index, tracks in enumerate(provenance):
        expected = ((GLUCOSE_CARBONS,) if index < 4 else (DHAP_CARBONS,) if index == 4
                    else (DIRECT_CARBONS, DHAP_CARBONS))
        for track, carbons in zip(tracks, expected, strict=True):
            assert all(track[f"sc{site}"] == f"0/0/sc{origin}" for site, origin in enumerate(carbons, 1))
    return {
        "metabolites": {id_: {"label": label, "name": name, "family": family}
                        for id_, (label, name, family) in METABOLITES.items()},
        "stages": [[{"metabolite": metabolite, "origins": origins} for metabolite, origins in stage] for stage in STAGES],
        "reactions": reactions,
        "handoffs": moves,
        "substrate": component(steps[0]["frames"][0], "sc1"),
    }
