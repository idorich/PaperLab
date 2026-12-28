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
    "hk": ("atp", "adp"), "pfk": ("atp", "adp"), "gapdh": ("nad", "nadh"),
    "pgk": ("adp", "atp"), "pk": ("adp", "atp"),
}
ACRONYMS = ("HK", "PGI", "PFK", "ALDO", "TPI", "GAPDH", "PGK", "PGM", "ENO", "PK")
ORDER = ("hk", "pgi", "pfk", "aldo", "tpi", "gapdh", "pgk", "pgm", "eno", "pk")
ICONS = {
    "glucose": ("hexagon", 0), "g6p": ("hexagon", 1), "f6p": ("pentagon", 1),
    "fbp": ("pentagon", 2), "gap": ("chain", 1), "dhap": ("chain", 1),
    "bpg": ("chain", 2), "3pg": ("chain", 1), "2pg": ("chain", 1),
    "pep": ("chain", 1), "pyruvate": ("chain", 0),
}


def overview_data(steps):
    assert tuple(step["id"] for step in steps) == ORDER
    assert all(sorted(carbon for _, copy in stage for carbon in copy) == list(GLUCOSE_CARBONS)
               for stage in STAGES)
    reactions = []
    for index, step in enumerate(steps):
        tracks = ((GLUCOSE_CARBONS,) if index < 4 else (DHAP_CARBONS,) if index == 4
                  else (DIRECT_CARBONS, DHAP_CARBONS))
        atom_maps = [{f"sc{site}": origin for site, origin in enumerate(track, 1)} for track in tracks]
        for atom_map in atom_maps:
            for frame in step["frames"]:
                assert all(frame["atoms"][atom][0] == "C" for atom in atom_map)
        reactions.append({"label": ACRONYMS[index], "turns": len(tracks), "carriers": CARRIERS.get(step["id"]),
                          "carbonMaps": atom_maps})
    return {
        "metabolites": {id_: {"label": label, "name": name, "family": family, "icon": ICONS.get(id_)}
                        for id_, (label, name, family) in METABOLITES.items()},
        "stages": [[{"metabolite": metabolite, "origins": origins} for metabolite, origins in stage] for stage in STAGES],
        "reactions": reactions,
    }
