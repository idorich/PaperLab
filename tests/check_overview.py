"""Browser regressions for overview energy, carrier timing, and the reaction endpoint."""

from argparse import ArgumentParser
from pathlib import Path

from playwright.sync_api import expect, sync_playwright


def check_energy_marks(page):
    page.wait_for_function("overview.layout")
    for mode, first_direction in (("cellular", 1), ("chemical", -1)):
        result = page.evaluate("""mode => {
          ui['energy-condition'].value = mode;
          layoutOverview();
          const checks = [];
          for (const index of [0, 5]) {
            seekOverview(overview.timeline.reactions[index].start);
            const station = overview.layout.stations[index];
            const { left, width, netStartY, netEndY } = station;
            const tickAt = (x, y) => {
              const pixels = overviewContext.getImageData(Math.round(x - scroller.scrollLeft), Math.floor(y) - 1, 1, 3).data;
              return [0, 4, 8].some(i => pixels[i + 3] >= 130 && pixels[i] < 190 &&
                pixels[i + 1] < 205 && pixels[i + 2] < 195);
            };
            const visibility = [false, true, false].map(open => {
              mapUI['overview-energy'].setAttribute('aria-pressed', String(open));
              drawCascade();
              return [tickAt(left + 8, netStartY), tickAt(left + width - 8, netEndY)];
            });
            checks.push({
              visibility,
              direction: Math.sign(netEndY - netStartY),
              counted: Math.abs(station.netEnd - station.netStart - station.step.delta * station.slots.length) < 1e-8,
            });
          }
          return checks;
        }""", mode)
        assert result[0]["direction"] == first_direction, (mode, result)
        for tick in result:
            assert tick["visibility"] == [[False, False], [True, True], [False, False]], (mode, tick)
            assert tick["counted"], (mode, tick)


def check_carrier_timing(page):
    for mode in ("keyframes", "continuous"):
        page.locator("#playback-mode").evaluate("""(input, mode) => {
          input.value = mode;
          input.dispatchEvent(new Event('change'));
        }""", mode)
        for index, progress, name, atp, nadh in (
            (0, .30, "ATP", "0", "0"),
            (0, .66, "ADP", "−1", "0"),
            (5, .27, "NAD⁺", "−2", "0"),
            (5, .60, "NADH", "−2", "+2"),
            (5, .27, "NAD⁺", "−2", "0"),
            (6, .42, "ADP", "−2", "+2"),
            (6, .65, "ATP", "0", "+2"),
            (9, .73, "ATP", "+2", "+2"),
        ):
            observed = page.evaluate("""([index, progress]) => {
              const reaction = overview.timeline.reactions[index];
              seekOverview(reaction.start + timeAtProgress(reaction.plan, progress) / reaction.rate);
              const station = overview.layout.stations[index];
              const scene = cascadePose(station, pathwayPosition().progress);
              return [station.carrierBadges[0].name.textContent,
                mapData().metabolites[carrierSpecies(scene.step, scene.bonds, scene.positions.has('ntpa'))].label,
                mapUI['overview-atp'].textContent, mapUI['overview-nadh'].textContent,
                mapUI['overview-atp'].dataset.tone, mapUI['overview-nadh'].dataset.tone];
            }""", [index, progress])
            tones = {"+": "warm", "−": "cool", "0": "neutral"}
            assert observed == [name, name, f"ATP: {atp}", f"NADH: {nadh}", tones[atp[0]], tones[nadh[0]]], (
                mode, index, progress, observed)


def check_overview_geometry(page):
    turn = page.evaluate("""() => {
      const clip = overview.timeline.segments.find(clip => clip.index === 1 && clip.moves);
      const move = clip.moves[0];
      const motion = overview.layout.motions.get(move);
      const poses = [0, .35, .49, .5, .51, .65, 1].map(progress => sampleHandoff(move, progress));
      const samePose = (actual, expected) => [...expected.positions].every(([id, point]) =>
        Math.hypot(actual.positions.get(id).x - point.x, actual.positions.get(id).y - point.y) < 1e-6);
      seekOverview(lerp(clip.start, clip.end, .48));
      return {
        edge: poses.map(pose => pose.widthFactor),
        level: poses.every(pose => pose.center.y === motion.start.y),
        endpoints: samePose(poses[0].from, motion.before) && samePose(poses.at(-1).to, motion.after),
        trace: overview.hits.some(hit => hit.id === 'sc3' && hit.origin && hit.rx < hit.r),
        paneTops: overview.layout.stations
          .filter(station => station.step.protein).every(station => station.panel.top === station.top),
      };
    }""")
    start, approach, almost_edge, edge, turned, departing, end = turn["edge"]
    assert start == end == 1, turn
    assert start > approach > almost_edge > edge < turned < departing < end, turn
    assert edge < .025, turn
    assert all(turn[name] for name in ("level", "endpoints", "trace", "paneTops")), turn


def check_hexokinase_handoff(page):
    expect(page.locator("#upcoming-reactants")).to_have_value("ghost")
    appearances = page.evaluate("""() => {
      const station = overview.layout.stations[0];
      const move = station.slots[0].departures[0];
      const { start, end } = move.window;
      const paint = drawCascadeMolecule;
      const protein = drawProtein;
      try {
        drawProtein = () => {};
        return [start - 1, (start + end) / 2, end + 1].map(time => {
          let appearance;
          drawCascadeMolecule = (scene, mapping, options) => {
            if (scene.positions.has('ntpa')) appearance = [options.opacity ?? 1, options.labels];
          };
          drawStation(station, time);
          return appearance;
        });
      } finally {
        drawCascadeMolecule = paint;
        drawProtein = protein;
      }
    }""")
    assert appearances[0] == [1, True] and appearances[2] == [1, True], appearances
    assert appearances[1][0] < .3, appearances


def check_reaction_endpoint(page):
    page.locator("#overview-toggle").click()
    labels = page.evaluate("""() => {
      const labels = [];
      const drawLabel = label;
      try {
        label = (text, ...args) => { labels.push(text); drawLabel(text, ...args); };
        selectStep(9);
      } finally { label = drawLabel; }
      return labels;
    }""")
    assert {"Net", "PEP", "ADP", "kJ/mol"} <= set(labels), labels
    assert not any("autoscaled" in label.lower() or "Reference reactions" in label for label in labels)
    assert "Illustrative barriers" in labels and "Forward reaction sequence" in labels, labels
    page.evaluate("selectStep(5)")
    scrub = page.get_by_role("slider", name="Reaction progress")
    scrub.press("End")
    expect(page.locator("#position")).to_have_text("100%")
    expect(page.locator("#frame-title")).to_have_text("Products")
    scrub.press("ArrowLeft")
    expect(scrub).to_have_value("760")
    expect(scrub).to_have_attribute("aria-valuetext", "Phosphate attacks · 76%")
    expect(page.locator("#position")).to_have_text("76%")
    page.evaluate("seekProgress(.9999)")
    expect(scrub).to_have_value("999")
    expect(page.locator("#frame-title")).to_have_text("Phosphate attacks")


def check_toolbar_help(page):
    help_triggers = (("#overview-atp", "#overview-atp-breakdown"),
                     ("#overview-nadh", "#overview-nadh-breakdown"),
                     ("#overview-energy", "#overview-energy-help"))
    for trigger, tooltip in help_triggers:
        page.locator(trigger).hover()
        expect(page.locator(tooltip)).to_be_visible()
        assert page.locator(".overview-toolbar [role=tooltip]:visible").count() == 1
        page.locator(trigger).click()
        expect(page.locator(tooltip)).to_be_hidden()
    expect(page.locator("#overview-energy")).to_have_attribute("aria-pressed", "true")
    page.locator("#overview-energy").click()
    expect(page.locator("#overview-energy")).to_have_attribute("aria-pressed", "false")


def check_overview_shortcuts(page):
    page.evaluate("seekOverview(0)")
    page.keyboard.press("ArrowRight")
    assert page.evaluate("overview.time === overview.timeline.reactions[1].start")
    page.keyboard.press("ArrowLeft")
    assert page.evaluate("overview.time === 0")

    bounds = page.locator("#overview-progress").bounding_box()
    x = page.evaluate("""() => {
      const { left, width } = mapUI['overview-keyframes'].getBoundingClientRect();
      const { start, completedAt } = overview.timeline.reactions[5];
      return left + width * (start + completedAt) / 2 / overview.timeline.duration;
    }""")
    page.mouse.move(x, bounds["y"] + bounds["height"] / 2)
    group = page.locator("#overview-detail-frames")
    expect(group).to_be_hidden()
    expect(group).to_be_visible(timeout=2200)
    frame = group.get_by_role("button", name="Hydride in transit · 40%")
    frame.hover()
    expect(page.locator("#control-tooltip")).to_have_text("Hydride in transit · 40%")
    frame.click()
    assert page.evaluate("pathwayPosition().index === 5 && pathwayPosition().progress === .40")
    page.keyboard.press("ArrowRight")
    assert page.evaluate("pathwayPosition().progress === .53")
    page.locator("#overview-stage").hover()
    expect(group).to_be_hidden()

    badge_states = page.evaluate("""() => {
      const { joinedAt } = overview.timeline;
      const at = joinedAt.get(5);
      const badges = overview.layout.stations.slice(5).map(station => station.countBadge);
      const colors = () => badges.map(badge => badge.hasAttribute('data-joined'));
      seekOverview(at - 1);
      const before = colors();
      seekOverview(at + 1);
      const joined = colors();
      const pulse = badges.map(badge => badge.getAnimations().length > 0);
      seekOverview(0);
      return { before, joined, pulse, rewound: colors() };
    }""")
    assert badge_states == {"before": [False] * 5, "joined": [True] * 5,
                            "pulse": [True, False, False, False, False], "rewound": [False] * 5}
    assert page.evaluate("""() => {
      const reactions = Array.from({ length: 6 }, () => ({ turns: 2 }));
      const edges = [[0, 1], [1, 2], [1, 3], [2, 4], [3, 4], [4, 5]]
        .map(([from, to]) => ({ from, to }));
      const { convergence } = scheduleHandoffs(edges, reactions);
      const batch = root => [...multiplicityBatch(root, edges, reactions, convergence)].join(',');
      return batch(0) === '0,1' && batch(2) === '2' && batch(4) === '4,5';
    }""")


def check_quick_controls(page):
    quick = page.locator("#quick-controls")
    vertical = page.locator("#quick-speed-input")
    horizontal = page.locator("#playback-speed")
    page.locator("#overview-play").click(button="right")
    expect(quick).to_be_visible()
    assert vertical.evaluate("input => getComputedStyle(input).writingMode") == "vertical-lr"
    vertical.fill("0.5")
    expect(horizontal).to_have_value("0.5")
    expect(vertical).to_have_attribute("aria-valuetext", "0.5×")
    assert page.evaluate("""() => {
      seekOverview(0);
      const raf = requestAnimationFrame;
      try {
        requestAnimationFrame = () => 0;
        overview.previousTime = 100;
        playOverview(140);
        return overview.time === 20;
      } finally { requestAnimationFrame = raf; stopOverview(); }
    }""")
    page.keyboard.press("Escape")
    expect(quick).to_be_hidden()

    page.locator("#overview-toggle").click()
    page.locator("#play").click(button="right")
    expect(vertical).to_have_value("0.5")
    assert page.evaluate("""() => {
      selectStep(0);
      const raf = requestAnimationFrame;
      try {
        requestAnimationFrame = () => 0;
        playFrame(100);
        playFrame(140);
        return state.elapsed === 20;
      } finally { requestAnimationFrame = raf; pause(); }
    }""")
    page.locator("#settings-open").click()
    expect(quick).to_be_hidden()
    page.locator("#playback-options > summary").click()
    horizontal.fill("1")
    expect(vertical).to_have_value("1")
    page.locator("#playback-options > summary").click()
    page.locator("#settings-close").click()

    canvas = page.locator("#canvas").bounding_box()
    atom = page.evaluate("atomHitAreas.find(hit => hit.id === 'sc1')")
    page.mouse.click(canvas["x"] + atom["x"], canvas["y"] + atom["y"], button="right")
    quick.get_by_role("button", name="Skeletal notation").click()
    expect(page.locator("#molecule-view")).to_have_value("skeletal")
    page.locator("#overview-toggle").click()
    page.evaluate("seekOverview(0)")
    canvas = page.locator("#overview-canvas").bounding_box()
    atom = page.evaluate("overview.hits.find(hit => hit.id === 'sc1' && hit.origin?.startsWith('0/'))")
    page.mouse.click(canvas["x"] + atom["x"] - page.evaluate("scroller.scrollLeft"), canvas["y"] + atom["y"], button="right")
    quick.get_by_role("button", name="Automatic").click()
    expect(page.locator("#molecule-view")).to_have_value("auto")


def check_spacebar(page):
    page.evaluate("seekOverview(overview.timeline.reactions[1].start)")
    page.locator("#overview-restart").focus()
    page.keyboard.down("Space")
    page.keyboard.down("Space")
    page.keyboard.up("Space")
    expect(page.locator("#overview-play")).to_have_text("Pause pathway")
    assert page.evaluate("overview.time >= overview.timeline.reactions[1].start")
    page.keyboard.press("Space")
    expect(page.locator("#overview-play")).to_have_text("Play pathway")

    page.locator("#overview-toggle").click()
    page.evaluate("selectStep(0)")
    page.locator("#next-reaction").focus()
    page.keyboard.press("Space")
    expect(page.locator("#play")).to_have_text("Pause")
    assert page.evaluate("state.index === 0")
    page.locator("#play").press("Space")
    expect(page.locator("#play")).to_have_text("Play")
    page.locator("#settings-open").click()
    page.locator("#settings-close").press("Space")
    assert page.evaluate("state.playback !== null && ui.settings.open")
    page.locator("#settings-close").press("Space")
    assert page.evaluate("state.playback === null && ui.settings.open")
    page.locator("#settings-close").click()
    page.locator("#overview-toggle").click()


def check_reaction_interface(page):
    page.evaluate("selectStep(0)")
    buttons = ("#pathway-open", "#previous-reaction", "#next-reaction", "#overview-toggle", "#settings-open")
    positions = [page.locator(button).bounding_box() for button in buttons]
    assert [position["x"] for position in positions] == sorted(position["x"] for position in positions)
    for energy in ("chemical", "biochemical", "red-cell", "cellular"):
        page.locator("#energy-condition").evaluate("""(select, value) => {
          select.value = value;
          select.dispatchEvent(new Event('change'));
        }""", energy)
        assert [page.locator(button).bounding_box() for button in buttons] == positions

    tooltip = page.locator("#control-tooltip")
    delta = page.locator("#delta")
    assert "Mouse iBMK cells" not in delta.inner_text()
    delta.hover()
    expect(tooltip).to_contain_text("iBMK")
    assert not delta.get_attribute("title")
    page.locator("#settings-open").click()
    drawer = page.locator("#settings")
    expect(drawer.locator(".settings-section[open]")).to_have_count(0)
    expect(drawer.locator(".settings-section > summary").first).to_have_text("Representation")
    representation = drawer.locator("#representation-options > summary")
    representation.press("Enter")
    expect(page.locator("#molecule-view")).to_be_visible()
    page.locator("#molecule-view").select_option("skeletal")
    representation.click()
    expect(page.locator("#molecule-view")).to_be_hidden()
    for section, control, help_id in (
        ("#energy-options", "#energy-condition", "#energy-condition-help"),
        ("#playback-options", "#playback-mode", "#playback-help"),
    ):
        page.locator(section + " > summary").click()
        expect(page.locator(help_id)).to_be_hidden()
        target = page.locator(control)
        target.hover()
        expect(drawer.locator("#control-tooltip")).to_be_visible()
        expect(tooltip).to_have_text(page.locator(help_id).text_content())
        assert not target.get_attribute("title")
        page.locator(section + " > summary").click()
        expect(tooltip).to_be_hidden()
    page.locator("#molecule-view").evaluate("""select => {
      select.value = 'auto';
      select.dispatchEvent(new Event('change'));
    }""")
    page.locator("#settings-close").click()

    canvas = page.locator("#canvas").bounding_box()
    bounds = page.evaluate("energyHitAreas.find(area => area.color === C.donor && area.right - area.left === 14)")
    page.mouse.move(canvas["x"] + bounds["left"] + 1, canvas["y"] + (bounds["top"] + bounds["bottom"]) / 2)
    tip = page.locator("#atom-tooltip")
    expect(tip).to_contain_text("kJ/mol")
    assert tip.evaluate("(tip) => tip.style.getPropertyValue('--tooltip-color')") == bounds["color"]
    bounds = page.evaluate("energyHitAreas.find(area => area.text.startsWith('ATP hydrolysis'))")
    page.mouse.move(canvas["x"] + bounds["left"] + 2, canvas["y"] + (bounds["top"] + bounds["bottom"]) / 2)
    expect(tip).to_contain_text("ATP hydrolysis")
    expect(tip).to_contain_text("ATP⁴⁻ + H₂O → ADP³⁻ + HPO₄²⁻ + H⁺")
    atom = page.evaluate("atomHitAreas.findLast(hit => hit.element === 'O')")
    page.mouse.move(canvas["x"] + atom["x"], canvas["y"] + atom["y"])
    expect(tip).to_be_visible()
    assert tip.evaluate("(tip) => tip.style.getPropertyValue('--tooltip-color')") == page.evaluate("atoms.O[0]")

    page.locator("#pathway-open").click()
    phase = page.locator("#pathway .phase").first
    first_step = phase.locator(".step").first
    expect(first_step).to_have_text("01Hexokinase")
    first_step.hover()
    expect(page.locator("#pathway-drawer #control-tooltip")).to_be_visible()
    expect(tooltip).to_contain_text("Glucose + ATP")
    assert first_step.evaluate("button => getComputedStyle(button).userSelect") == "none"
    assert first_step.bounding_box()["x"] > phase.locator("summary").bounding_box()["x"]
    phase.locator("summary").click()
    expect(first_step).to_be_hidden()
    phase.locator("summary").press("Enter")
    expect(first_step).to_be_visible()
    first_step.click()
    expect(page.locator("#pathway-drawer")).not_to_be_visible()


def check_molecule_tooltips(page):
    canvas = page.locator("#canvas").bounding_box()
    tip = page.locator("#atom-tooltip")
    page.evaluate("selectStep(7); seekProgress(.25)")
    histidine = page.evaluate("atomHitAreas.find(hit => hit.id === 'hisne')")
    page.mouse.move(canvas["x"] + histidine["x"], canvas["y"] + histidine["y"])
    expect(tip.locator("strong")).to_have_text("Nitrogen ε2")
    expect(tip).to_contain_text("histidine")
    assert "Origin:" not in tip.inner_text()
    page.evaluate("selectStep(1)")
    carbon = page.evaluate("atomHitAreas.find(hit => hit.id === 'sc3')")
    page.mouse.move(canvas["x"] + carbon["x"], canvas["y"] + carbon["y"])
    expect(tip.locator("strong")).to_have_text("Carbon 3")
    expect(tip.locator("div")).to_have_text("Origin: glucose C3")


def check_electron_flow(page):
    page.evaluate("selectStep(5)")
    caption = page.locator("#mechanism-caption")
    expect(caption).to_be_visible()
    expect(caption.locator("strong")).to_have_text("Reactants")
    page.evaluate("seekProgress(.14)")
    expect(page.locator("#show-electron-flow")).to_have_count(0)
    assert page.evaluate("!nucleophilicAttackEnabled")
    assert not page.evaluate("atomHitAreas.some(hit => hit.description === 'Transferring electron pair')")

    assert page.evaluate("""() => {
      const sample = progress => {
        const panel = {left: 0, width: 0, baseline: 0, atomScale: 1, centerX: 0, energyScale: 0, proteinShift: 0};
        const scene = sampleReactionScene(state.data.steps[6], panel, progress);
        return reactivityCues(scene, true);
      };
      const incoming = bondKey('ntbridge', 'moveP');
      const outgoing = bondKey('so1', 'moveP');
      const setup = sample(.28);
      const early = sample(.43);
      const late = sample(.60);
      const product = sample(.78);
      return setup.sites.get('moveP').sign === 'δ+' && setup.sites.get('ntbridge').sign === '−'
        && early.bonds.get(incoming).anchor === 'ntbridge' && early.bonds.get(outgoing).anchor === 'so1'
        && early.bonds.get(incoming).reach < late.bonds.get(incoming).reach
        && early.bonds.get(outgoing).reach > late.bonds.get(outgoing).reach
        && late.sites.has('moveP') && product.bonds.size === 0 && product.sites.size === 0;
    }""")

    geometry = page.evaluate("""() => {
      const step = current();
      const panel = { left: 0, width: 0, baseline: 0, atomScale: 1, centerX: 0, energyScale: 0, proteinShift: 0 };
      const adduct = sampleReactionScene(step, panel, .27);
      const transit = sampleReactionScene(step, panel, .40);
      const product = sampleReactionScene(step, panel, .53);
      const hydrogen = scene => scene.positions.get('hydride');
      const flow = activeElectronFlow(adduct);
      return {
        displayedOH: adduct.positions.get('relayH').opacity === 1 &&
          adduct.bonds.some(bond => bond.b === 'relayH' && bond.a === 'scarbonyl' && bond.order === 1),
        curved: hydrogen(transit).y > Math.max(hydrogen(adduct).y, hydrogen(product).y) + 15,
        hasPreattackBond: electronBondReplacements(flow).has(bondKey('sc1', 'hydride')),
        chargeGlowGrows: flow[0].glow > activeElectronFlow(sampleReactionScene(step, panel, .247))[0].glow,
        noHydrideBondsInTransit: transit.bonds.every(bond => bond.order === 0 ||
          (bond.a !== 'hydride' && bond.b !== 'hydride')),
        sameSize: ballRadius(hydrogen(adduct), 1) === ballRadius(adduct.positions.get('releasedH'), 1),
        spectatorCharge: !changingCharge(step, 'p3b') && changingCharge(step, 'cyS'),
      };
    }""")
    assert all(geometry.values()), geometry

    for view in ("balls", "skeletal", "shapes"):
        page.locator("#molecule-view").evaluate("""(select, view) => {
          select.value = view;
          select.dispatchEvent(new Event('change'));
        }""", view)
        page.evaluate("seekProgress(.40)")
        expect(caption.locator("strong")).to_have_text("Hydride in transit")
        assert page.evaluate("atomHitAreas.some(hit => hit.description.startsWith('Hydride’s electron pair'))")
    page.locator("#molecule-view").evaluate("""select => {
      select.value = 'auto';
      select.dispatchEvent(new Event('change'));
    }""")
    assert page.evaluate("atomHitAreas.some(hit => hit.id === 'nn1' && hit.description.includes('Charge +'))")
    page.evaluate("seekProgress(.49)")
    assert page.evaluate("atomHitAreas.some(hit => hit.id === 'nn1' && hit.description.includes('Charge +'))")
    page.evaluate("seekProgress(.53)")
    assert page.evaluate("atomHitAreas.some(hit => hit.id === 'nn1' && !hit.description.includes('Charge +'))")
    assert not page.evaluate("atomHitAreas.some(hit => hit.description.startsWith('Hydride’s electron pair'))")
    page.evaluate("seekProgress(.76)")
    assert page.evaluate("atomHitAreas.some(hit => hit.id === 'releasedH' && hit.description.includes('Proton (H⁺)'))")
    page.evaluate("selectStep(4)")
    expect(caption).to_be_hidden()


def check_illustrative_energy(page):
    assert page.evaluate("""() => {
      const original = state.data.steps[5];
      const modes = ['chemical', 'biochemical', 'cellular', 'red-cell'];
      return modes.every(mode => {
        const step = stepWithEnergy(original, mode);
        const [{value: fall}, {value: rise}] = couplingTerms(step);
        const travel = id => moleculeOffset(step, id, 1, 1) - moleculeOffset(step, id, 0, 1);
        return fall < 0 && rise > 0 && Math.abs(fall + rise - step.delta) < 1e-8
          && travel('sc1') > 0 && travel('nn1') < 0
          && transferProgress(step, .27) === .5 && transferProgress(step, .53) === .5
          && (mode === 'biochemical' ? step.delta === original.delta : step.delta === original.conditions[mode].delta);
      });
    }""")
    page.evaluate("selectStep(5); seekProgress(.40)")
    graph = page.evaluate("""() => {
      const curve = drawCurve;
      const legend = boundedLabel;
      const dashes = {}, names = [];
      try {
        drawCurve = (x, y, color, width, dash) => {
          if ([C.net, C.donor, C.acceptor].includes(color)) dashes[color] = dash;
          curve(x, y, color, width, dash);
        };
        boundedLabel = (name, ...args) => { names.push(name); legend(name, ...args); };
        draw();
        const ranges = energyHitAreas.filter(area => area.text.startsWith('Illustrative range'));
        const rail = ranges.find(area => !area.hit);
        const legendBox = energyHitAreas.find(area => !area.hit && area.text.startsWith('NAD⁺ → NADH\\nIllustrative range'));
        const trace = energyHitAreas.find(area => area.hit && area.text.startsWith('NAD⁺ → NADH\\nIllustrative range'));
        const traceX = trace.right - (trace.right - trace.left) * .14;
        let traceY = trace.top;
        while (traceY <= trace.bottom && !trace.hit(traceX, traceY)) traceY++;
        return { netSolid: dashes[C.net]?.length === 0,
          estimatedDashed: dashes[C.donor]?.length > 0 && dashes[C.acceptor]?.length > 0,
          names, softEdge: [rail.right + 24, rail.top + 5],
          points: [[(rail.left + rail.right) / 2, (rail.top + rail.bottom) / 2],
            [legendBox.left + 6, (legendBox.top + legendBox.bottom) / 2], [traceX, traceY + 2]] };
      } finally { drawCurve = curve; boundedLabel = legend; }
    }""")
    assert graph["netSolid"] and graph["estimatedDashed"], graph
    assert {"Net", "G3P (est)", "NAD⁺ (est)"}.issubset(graph["names"]), graph
    canvas = page.locator("#canvas").bounding_box()
    tip = page.locator("#atom-tooltip")
    for x, y in graph["points"]:
        page.mouse.move(canvas["x"] + x, canvas["y"] + y)
        expect(tip).to_contain_text("Illustrative range")
        expect(tip).to_contain_text("reference couple")
    x, y = graph["softEdge"]
    page.mouse.move(canvas["x"] + x, canvas["y"] + y)
    assert tip.evaluate("tip => tip.hidden || !tip.textContent.includes('Illustrative range')")
    page.locator("#overview-toggle").click()
    assert page.evaluate("""() => {
      const station = overview.layout.stations[5];
      const start = cascadePose(station, 0);
      const end = cascadePose(station, 1);
      const travel = id => end.positions.get(id).y - start.positions.get(id).y;
      return travel('sc1') > 0 && travel('nn1') < 0
        && Math.abs(station.netEnd - station.netStart - 2 * station.step.delta) < 1e-8;
    }""")


def check_narrow_layout(page):
    page.wait_for_function("overview.layout")
    page.evaluate("seekOverview(overview.timeline.reactions[5].completedAt - 1)")
    closed = page.locator("#overview-scroll").bounding_box()
    page.locator("#overview-energy").tap()
    expect(page.locator("#overview-energy")).to_have_attribute("aria-pressed", "true")
    expect(page.locator("#overview-energy-help")).to_be_hidden()
    assert page.locator("#overview-scroll").bounding_box() == closed
    assert page.evaluate("overview.layout.stations.every(station => station.width + 24 <= scroller.clientWidth)")
    page.locator("#overview-toggle").tap()
    expect(page.locator("#delta")).to_be_visible()
    for button in ("#previous-reaction", "#next-reaction", "#overview-toggle", "#settings-open"):
        bounds = page.locator(button).bounding_box()
        assert bounds["x"] >= 0 and bounds["x"] + bounds["width"] <= 320, (button, bounds)
    assert page.evaluate("document.documentElement.scrollWidth === innerWidth")
    expect(page.locator("#show-molecules")).to_have_attribute("aria-pressed", "true")
    progress = page.locator("#scrub").input_value()
    page.locator("#show-energy").tap()
    assert page.evaluate("!atomHitAreas.length && energyHitAreas.length > 0")
    page.locator("#show-molecules").tap()
    assert page.evaluate("atomHitAreas.length > 0")
    expect(page.locator("#scrub")).to_have_value(progress)


def check_focus_view(page):
    page.evaluate("seekProgress(.53)")
    button = page.locator("#fullscreen-toggle")
    settings = page.locator("#settings-open")
    assert settings.bounding_box()["x"] + settings.bounding_box()["width"] <= button.bounding_box()["x"]
    height = page.locator(".viewport").bounding_box()["height"]
    expect(button).to_have_attribute("aria-label", "Enter focus view")
    button.tap()
    expect(button).to_have_attribute("aria-label", "Exit focus view")
    expect(page.locator("#scrub")).to_have_value("530")
    assert page.locator(".viewport").bounding_box()["height"] > height
    button.tap()
    expect(button).to_have_attribute("aria-label", "Enter focus view")
    page.keyboard.press("f")
    expect(button).to_have_attribute("aria-label", "Exit focus view")
    page.keyboard.press("f")
    expect(button).to_have_attribute("aria-label", "Enter focus view")


def check_short_landscape(page):
    page.evaluate("selectStep(2)")
    page.locator("#show-energy").tap()
    graph = page.evaluate("""() => {
      const net = drawEnergyEndpoints;
      const profile = drawMechanismProfile;
      let energy, barrier;
      try {
        drawEnergyEndpoints = (step, plot) => { energy = plot; net(step, plot); };
        drawMechanismProfile = (curve, plot, progress) => { barrier = plot; profile(curve, plot, progress); };
        draw();
        return { sideBySide: energy.left + energy.width === barrier.left,
          energySpan: energy.yMax - energy.yMin, fits: document.documentElement.scrollHeight === innerHeight };
      } finally {
        drawEnergyEndpoints = net;
        drawMechanismProfile = profile;
      }
    }""")
    assert graph["sideBySide"] and graph["fits"] and graph["energySpan"] >= 80, graph
    page.locator("#overview-toggle").tap()
    captions = page.locator(".overview-caption")
    expect(captions).to_have_count(10)
    expect(captions.nth(0)).to_have_text("Glucose → G6P")
    expect(captions.nth(4)).to_have_text("DHAP → G3P")
    assert page.evaluate("document.documentElement.scrollHeight === innerHeight")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--chromium", help="Path to an installed Chrome or Chromium binary")
    parser.add_argument("--preview", type=Path, default=Path(__file__).resolve().parents[1] / "index.html")
    args = parser.parse_args()
    url = args.preview.resolve().as_uri() + "#overview"
    errors = []
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(executable_path=args.chromium)
        page = browser.new_page(viewport={"width": 1440, "height": 900}, device_scale_factor=1)
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.goto(url)
        check_energy_marks(page)
        check_overview_geometry(page)
        check_carrier_timing(page)
        check_hexokinase_handoff(page)
        check_toolbar_help(page)
        check_overview_shortcuts(page)
        check_quick_controls(page)
        check_spacebar(page)
        check_reaction_endpoint(page)
        check_reaction_interface(page)
        check_molecule_tooltips(page)
        check_electron_flow(page)
        check_illustrative_energy(page)
        mobile = browser.new_page(viewport={"width": 320, "height": 608}, is_mobile=True, has_touch=True)
        mobile.on("pageerror", lambda error: errors.append(str(error)))
        mobile.goto(url)
        check_narrow_layout(mobile)
        mobile.add_init_script("Object.defineProperty(document, 'fullscreenEnabled', { value: false })")
        mobile.goto(args.preview.resolve().as_uri())
        check_focus_view(mobile)
        landscape = browser.new_page(viewport={"width": 721, "height": 353}, is_mobile=True, has_touch=True)
        landscape.on("pageerror", lambda error: errors.append(str(error)))
        landscape.goto(args.preview.resolve().as_uri())
        check_short_landscape(landscape)
        assert not errors, errors
    print("Overview geometry, energy marks, carrier timing and handoff, tooltips, reaction interface, electron flow, and mobile layout passed.")


if __name__ == "__main__":
    main()
