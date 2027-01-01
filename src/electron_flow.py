"""Electron paths for the elementary events illustrated by the keyframes."""

from reaction_art import ALIGNMENT, SEPARATION


def flow(start, end, source, destination, *, acceptor=None, via=None, redox=False, charge_site=None, count=2):
    entry = {"start": start, "end": end, "from": source.split(), "to": destination.split(), "count": count}
    if acceptor:
        entry["acceptor"] = acceptor
    if via:
        entry["via"] = via
    if redox:
        entry["redox"] = True
    if charge_site:
        entry["chargeSite"] = charge_site
    return entry


def phosphorylation(oxygen, leaving_oxygen, end=SEPARATION):
    return [
        flow(ALIGNMENT, end, oxygen, f"{oxygen} moveP", acceptor="moveP"),
        flow(ALIGNMENT, end, f"moveP {leaving_oxygen}", leaving_oxygen),
    ]


def add_electron_flow(step):
    by_reaction = {
        "hk": phosphorylation("so6", "ntbridge"),
        "pgi": [
            flow(.22, .49, "gluo2", "gluo2 proton", acceptor="proton"),
            flow(.22, .49, "sc2 proton", "sc1 sc2"),
            flow(.22, .49, "sc1 so1", "so1"),
            flow(.49, .76, "sc1 sc2", "sc1 proton", acceptor="proton"),
            flow(.49, .76, "gluo2 proton", "gluo2"),
            flow(.76, .91, "so5", "so5 sc2", acceptor="sc2"),
            flow(.76, .91, "sc2 so2", "so2"),
        ],
        "pfk": phosphorylation("so1", "ntbridge"),
        "pgk": phosphorylation("ntbridge", "so1"),
        "pk": phosphorylation("ntbridge", "so2", .69),
        "aldo": [
            flow(.18, .32, "lysn", "lysn sc2", acceptor="sc2"),
            flow(.18, .32, "sc2 so2", "so2"),
            flow(.58, .79, "so2", "so2 sc2", acceptor="sc2"),
        ],
        "tpi": [
            flow(0, .28, "gluo", "gluo proton", acceptor="proton"),
            flow(0, .52, "sc1 proton", "sc1 sc2"),
            flow(0, .52, "sc2 so2", "so2"),
            flow(.52, .76, "sc1 sc2", "sc2 proton", acceptor="proton"),
            flow(.52, .76, "gluo proton", "gluo"),
        ],
        "gapdh": [
            flow(0, .27, "cyS", "cyS sc1", acceptor="sc1"),
            flow(0, .27, "sc1 scarbonyl", "scarbonyl"),
            flow(.27, .53, "sc1 hydride", "nc4 hydride", acceptor="nc4", via="hydride",
                 redox=True, charge_site="nn1"),
            flow(.27, .53, "scarbonyl", "sc1 scarbonyl"),
            flow(.27, .53, "nc4 nc5", "nc5 nc6"),
            flow(.27, .53, "nc6 nn1", "nn1"),
            flow(.53, .76, "pid", "pid sc1", acceptor="sc1"),
            flow(.53, .76, "sc1 scarbonyl", "scarbonyl"),
            flow(.76, 1, "scarbonyl", "scarbonyl sc1"),
            flow(.76, 1, "sc1 cyS", "cyS"),
        ],
        "pgm": [
            flow(0, .49, "so2", "so2 loanP", acceptor="loanP"),
            flow(0, .49, "hisne loanP", "hisne"),
            flow(.49, 1, "hisne", "hisne returnP", acceptor="returnP"),
            flow(.49, 1, "so3 returnP", "so3"),
        ],
        "eno": [
            flow(0, .26, "lysn", "lysn carbonH", acceptor="carbonH"),
            flow(0, .26, "sc2 carbonH", "sc1 sc2"),
            flow(0, .26, "sc1 sa", "sa"),
            flow(.26, .52, "waterO", "waterO acidH", acceptor="acidH"),
            flow(.52, .77, "sc1 sc2", "sc2 sc3"),
            flow(.52, .77, "sc3 waterO", "waterO"),
        ],
    }
    if step["id"] in by_reaction:
        step["electronFlow"] = by_reaction[step["id"]]
    if step["id"] == "gapdh":
        step["explainMechanism"] = True
