"""Gibbs energies for the three display conditions, in kJ/mol."""

from math import log


ALBERTY = "https://www.wolframcloud.com/objects/nbarch/2018/10/2018-10-10r1k2s/BasicBiochemData2.nb"
PARK = ("https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnchembio.2077/"
        "MediaObjects/41589_2016_BFnchembio2077_MOESM583_ESM.pdf")
ERYTHROCYTE = "https://www.jstage.jst.go.jp/article/biochemistry1922/59/2/59_2_139/_pdf#page=3"
# Use the matched red-cell estimates from Minakami and Yoshikawa, Table III.
ERYTHROCYTE_HK = -10.0 * 4.184
ERYTHROCYTE_ATP_HYDROLYSIS = -14.3 * 4.184
# One reported red-cell profile for the overview. Approximate values, in reaction order.
RED_CELL_SOURCE = "https://www.rose-hulman.edu/~brandt/Chem330/Glycolysis_handout.pdf#page=14"
RED_CELL = dict(zip(
    ("hk", "pgi", "pfk", "aldo", "tpi", "gapdh", "pgk", "pgm", "eno", "pk"),
    (-33.9, -2.92, -18.8, -.23, 2.41, -1.29, .10, .83, 1.10, -23.0),
))

# Alberty's specific uncomplexed species at 298.15 K, 1 bar, zero ionic strength.
FORMATION = {
    "glucose": -915.90, "G6P2-": -1763.94, "F6P2-": -1760.80, "FBP4-": -2601.40,
    "DHAP2-": -1296.26, "GAP2-": -1288.60, "BPG4-": -2356.14, "3PG3-": -1502.54,
    "2PG3-": -1496.38, "PEP3-": -1263.65, "pyruvate-": -472.27,
    "ATP4-": -2768.10, "ADP3-": -1906.13, "NADox-": 0, "NADH2-": 22.65,
    "HPO4(2-)": -1096.10, "H+": 0, "H2O": -237.19,
}
REACTIONS = {
    "hk": (("glucose", "ATP4-"), ("G6P2-", "ADP3-", "H+")),
    "pgi": (("G6P2-",), ("F6P2-",)),
    "pfk": (("F6P2-", "ATP4-"), ("FBP4-", "ADP3-", "H+")),
    "aldo": (("FBP4-",), ("DHAP2-", "GAP2-")),
    "tpi": (("DHAP2-",), ("GAP2-",)),
    "gapdh": (("GAP2-", "NADox-", "HPO4(2-)"), ("BPG4-", "NADH2-", "H+")),
    "pgk": (("BPG4-", "ADP3-"), ("3PG3-", "ATP4-")),
    "pgm": (("3PG3-",), ("2PG3-",)),
    "eno": (("2PG3-",), ("PEP3-", "H2O")),
    "pk": (("PEP3-", "ADP3-", "H+"), ("pyruvate-", "ATP4-")),
}

# Ionic reference reactions that sum to the net equations for the coupled steps.
ATP_HYDROLYSIS_EQUATION = "ATP⁴⁻ + H₂O → ADP³⁻ + HPO₄²⁻ + H⁺"
ATP_FORMATION_EQUATION = "ADP³⁻ + HPO₄²⁻ + H⁺ → ATP⁴⁻ + H₂O"
PHOSPHATE_TRANSFER_REFERENCES = {
    "hk": "Glucose + HPO₄²⁻ → G6P²⁻ + H₂O",
    "pfk": "F6P²⁻ + HPO₄²⁻ → F1,6BP⁴⁻ + H₂O",
    "pgk": "1,3-BPG⁴⁻ + H₂O → 3-PG³⁻ + HPO₄²⁻ + H⁺",
    "pk": "PEP³⁻ + H₂O → Pyruvate⁻ + HPO₄²⁻",
}

# Park et al., Supplementary Table 4, iBMK column. Hexokinase uses the
# separately labeled erythrocyte estimate because that table starts at PGI.
CELLULAR = {
    "hk": ERYTHROCYTE_HK, "pgi": -.53, "pfk": -13.37, "aldo": -4.87, "tpi": -.79,
    "gapdh": -2.03, "pgk": -2.20, "pgm": -5.30, "eno": -5.42, "pk": -3.76,
}


def reaction_energy(reactants, products):
    return round(sum(FORMATION[item] for item in products) - sum(FORMATION[item] for item in reactants), 2)


def add_conditions(step):
    step_id = step["id"]
    chemical = {
        "delta": reaction_energy(*REACTIONS[step_id]),
        "note": "Calculated for specified ionic species at 298.15 K, 1 bar and zero ionic strength, with H⁺ at unit activity.",
        "source": ["Alberty · species formation energies", ALBERTY],
    }
    cell = {
        "delta": CELLULAR[step_id],
        "context": "Human red cells" if step_id == "hk" else "Mouse iBMK cells",
        "note": ("Human red-cell estimates for hexokinase and ATP hydrolysis. Glucose phosphorylation is inferred by subtraction. Steps 2–10 use a separate iBMK dataset."
                 if step_id == "hk" else "Estimated for mouse iBMK cells from the reported concentrations and flux constraints."),
        "source": (["Minakami and Yoshikawa · red-cell estimates, Table III", ERYTHROCYTE] if step_id == "hk"
                   else ["Park et al. · Table S4, iBMK cells", PARK + "#page=5"]),
    }
    if step_id == "tpi":
        cell["note"] += " GAP consumption by the next reaction keeps GAP low relative to DHAP, making this step slightly favorable."
    red_cell = {
        "delta": RED_CELL[step_id], "context": "Red-cell reference",
        "note": "Approximate erythrocyte values from one published table. A positive estimate implies reverse net flux under those conditions, and near-zero estimates are sensitive to concentration measurements.",
        "source": ["Brandt · erythrocyte free-energy table", RED_CELL_SOURCE],
    }
    if "coupling" in step and "illustration" not in step["coupling"]:
        # Use the ATP hydrolysis reference and the complementary reaction so
        # both terms use the selected condition and add up to its net ΔG.
        atp = next(group["term"] for group in step["coupling"]["groups"] if "nt" in group["prefixes"])
        sign = -1 if step_id in {"pgk", "pk"} else 1
        for group in step["coupling"]["groups"]:
            if group["term"] == atp:
                group["referenceEquation"] = ATP_HYDROLYSIS_EQUATION if sign == 1 else ATP_FORMATION_EQUATION
            else:
                group["referenceEquation"] = PHOSPHATE_TRANSFER_REFERENCES[step_id]
        hydrolysis = reaction_energy(("ATP4-", "H2O"), ("ADP3-", "HPO4(2-)", "H+"))
        cell_hydrolysis = (ERYTHROCYTE_ATP_HYDROLYSIS if step_id == "hk" else
                           -30.5 + .0083144626 * 310.15 * log(.000569 * .00583 / .00467))
        for mode, atp_hydrolysis in [(chemical, hydrolysis), (cell, cell_hydrolysis)]:
            terms = [[name, round(sign * atp_hydrolysis, 2) if i == atp else
                      round(mode["delta"] - sign * atp_hydrolysis, 2)]
                     for i, (name, _) in enumerate(step["terms"])]
            mode["terms"] = terms
            if mode is chemical:
                terms[atp][0] = "ATP⁴⁻ hydrolysis" if sign == 1 else "ATP⁴⁻ formation"
                chemical["note"] += f" ATP⁴⁻ hydrolysis refers to {ATP_HYDROLYSIS_EQUATION}."
            elif step_id != "hk":
                mode["note"] += " The ATP term is an approximate concentration correction to the −30.5 kJ/mol reference."
        transfer = round(sign * ERYTHROCYTE_ATP_HYDROLYSIS, 2)
        red_cell["terms"] = [[name, transfer if i == atp else round(red_cell["delta"] - transfer, 2)]
                             for i, (name, _) in enumerate(step["terms"])]
        red_cell["note"] += " Coupled terms use a separate red-cell ATP hydrolysis estimate (Minakami and Yoshikawa)."
    step["conditions"] = {"chemical": chemical, "cellular": cell, "red-cell": red_cell}
