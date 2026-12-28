const overview = {
  open: false, pin: null, hover: null, time: 0, elapsedAtStart: 0, started: 0,
  animation: null, redraw: null, layout: null, timeline: null, hits: [],
};
const mapUI = Object.fromEntries([
  "overview", "overview-title", "overview-toggle", "overview-play", "overview-restart",
  "overview-atp", "overview-nadh", "overview-source", "overview-options", "overview-view",
  "overview-scroll", "overview-track", "overview-canvas", "overview-tooltip", "overview-stations",
  "overview-progress", "overview-keyframes", "overview-stage", "overview-ghosts", "overview-follow",
  "trace-atom", "trace-note", "highlight-carriers", "highlight-family",
].map(id => [id, byId(id)]));
const mapData = () => state.data === builtIn ? builtIn.overview : null;
const activeCarbon = () => overview.hover ?? overview.pin;
const surface = mapUI["overview-canvas"];
const scroller = mapUI["overview-scroll"];
const overviewContext = surface.getContext("2d");

function configureOverview() {
  const available = Boolean(mapData());
  mapUI["overview-toggle"].hidden = !available;
  mapUI["overview-options"].hidden = !available;
  ui["energy-condition"].querySelector('[value="red-cell"]').hidden = !available;
  if (!available && overview.open) showOverview(false);
  overview.pin = overview.hover = null;
  overview.timeline = null;
  overview.layout = null;
  updateTrace();
}

function overviewMode() {
  const mode = ui["energy-condition"].value;
  return mode === "cellular" ? "red-cell" : mode;
}

function showOverview(open, destination) {
  if (open && !mapData()) return;
  const position = overview.open && overview.timeline ? pathwayPosition() : null;
  pause();
  stopOverview();
  overview.open = open;
  overview.hover = null;
  document.body.classList.toggle("overview-open", open);
  for (const id of ["overview", "overview-title"]) mapUI[id].hidden = !open;
  mapUI["overview-toggle"].textContent = open ? "Reaction view" : "Overview";
  mapUI["overview-toggle"].setAttribute("aria-expanded", open);
  ui["energy-condition"].querySelector('[value="cellular"]').hidden = open;
  if (open && ui["energy-condition"].value === "cellular") {
    ui["energy-condition"].value = "red-cell";
    updateEnergyDisplay();
  }
  history.replaceState(null, "", open ? "#overview" : location.href.split("#")[0]);
  if (open) {
    if (!overview.timeline) {
      buildCascadeTimeline();
      const reaction = overview.timeline.reactions[state.index];
      overview.time = reaction.start + timeAtProgress(reaction.plan, state.progress) / reaction.rate;
    }
    layoutOverview();
    seekOverview(overview.time);
  } else if (mapData() && (position || destination !== undefined)) {
    selectStep(destination ?? position.index);
    if (position && state.index === position.index) seekProgress(position.progress);
  }
}

function buildCascadeTimeline() {
  const { handoffs } = mapData();
  const rate = 2.15;
  let time = 0;
  const segments = [];
  const reactions = state.data.steps.map((step, index) => {
    const plan = makePlaybackPlan(step.frames, ui["playback-mode"].value);
    const reaction = { index, plan, rate, start: time, end: time + plan.duration / rate };
    segments.push(reaction);
    time = reaction.end;
    const moves = handoffs.filter(move => move.from === index);
    if (moves.length) {
      const handoff = { index, moves, start: time, end: time + (moves.some(move => move.to > index + 1) ? 1650 : 1200) };
      segments.push(handoff);
      for (const move of moves) move.window = { start: handoff.start, end: handoff.end };
      time = handoff.end;
    }
    return reaction;
  });
  overview.timeline = { segments, reactions, duration: time };
  const markers = reactions.map(({ start, index }) => {
    const button = node("button", undefined, "overview-marker");
    button.type = "button";
    button.title = `${index + 1}. ${state.data.steps[index].enzyme}`;
    button.setAttribute("aria-label", "Go to " + button.title);
    button.style.left = start / time * 100 + "%";
    button.addEventListener("click", () => { stopOverview(); seekOverview(start); });
    return button;
  });
  mapUI["overview-keyframes"].replaceChildren(...markers);
}

function pathwayPosition() {
  const { segments } = overview.timeline;
  const clip = segments.find(item => overview.time < item.end) ?? segments.at(-1);
  const progress = clip.moves ? 1 : progressAtTime(clip.plan, (overview.time - clip.start) * clip.rate);
  return { index: clip.index, progress, clip };
}

function makeCarrierBadge(pair, turns, data) {
  const badge = node("span", undefined, "overview-carrier");
  const [from, to] = pair;
  badge.title = `${turns} ${data.metabolites[to === "adp" ? from : to].label} ${to === "adp" ? "spent" : "made"} per glucose`;
  const family = mapUI["highlight-family"].value;
  for (const [side, id] of pair.entries()) {
    if (side) badge.append(node("span", "→"));
    const color = id === "atp" || id === "nadh" ? "warm" : "cool";
    const token = node("span", data.metabolites[id].label,
      "carrier-token" + (mapUI["highlight-carriers"].checked ? ` ${color}` : ""));
    token.classList.toggle("overview-dim", Boolean(family && family !== data.metabolites[id].family));
    badge.append(token);
  }
  if (turns > 1) badge.append(node("span", `×${turns}`));
  return badge;
}

function layoutOverview() {
  if (!overview.open || !mapData()) return;
  const width = scroller.clientWidth;
  const height = scroller.clientHeight;
  if (!width || !height) return;
  const data = mapData();
  const mode = overviewMode();
  const steps = state.data.steps.map(step => stepWithEnergy(step, mode));
  const cumulative = [0];
  for (const [index, step] of steps.entries()) cumulative.push(cumulative.at(-1) + step.delta * data.reactions[index].turns);
  const min = Math.min(...cumulative);
  const max = Math.max(...cumulative);
  let left = 14;
  const headerHeight = 39;
  const drop = Math.min(height * .22, 194);
  const heightForPair = (height - drop - headerHeight - 20) / 2;
  const stations = steps.map((step, index) => {
    const reaction = data.reactions[index];
    const substrate = index === 0 ? data.substrate : null;
    const turns = reaction.turns;
    const top = 10 + (max - cumulative[index]) / (max - min || 1) * drop;
    const panelHeight = turns === 2 ? heightForPair : height - drop - headerHeight - 20;
    const footprint = reactionFootprint(step);
    const unitWidth = Math.max(step.coupling ? 625 : 145, footprint.right - footprint.left);
    const unitHeight = Math.max(...footprint.samples.map(frame => frame.bottom)) - Math.min(...footprint.samples.map(frame => frame.top));
    // Use enough width for the available vertical scale, then let the shared fitter refine it.
    const targetScale = Math.min(2.25, panelHeight / Math.max(step.coupling ? 350 : 145, unitHeight));
    const stationWidth = Math.ceil(Math.max(Math.min(width * .85, 305), unitWidth * targetScale + 78));
    const panels = Array.from({ length: turns }, (_, lane) => {
      const panelTop = top + headerHeight + lane * panelHeight;
      const panel = panelLayout(step, left, panelTop, stationWidth, panelHeight);
      const fitted = fitMoleculeScale(step, panel);
      const incoming = data.handoffs.find(move => move.to === index && move.lane === lane);
      const departures = data.handoffs.filter(move => move.from === index && (turns === 1 || move.lane === lane));
      return { panel: fitted, incoming, departures, incomingIds: new Set(incoming?.incoming ?? substrate ?? []) };
    });
    const station = { step, left, top, width: stationWidth, height: headerHeight + panelHeight * turns, panels, index };
    left += stationWidth + 14;
    return station;
  });
  mapUI["overview-track"].style.width = left + "px";
  mapUI["overview-track"].style.setProperty("--overview-screen", width + "px");
  mapUI["overview-stations"].replaceChildren(...stations.map((station, index) => {
    const bar = node("div", undefined, "overview-station");
    bar.style.cssText = `left:${station.left + 5}px;top:${station.top + 5}px;width:${station.width - 10}px`;
    const button = node("button", `${index + 1}. ${station.step.enzyme}`);
    button.type = "button";
    button.title = `Open reaction · ${signed(station.step.delta * station.panels.length)} kJ/mol glucose`;
    button.addEventListener("click", () => openOverviewReaction(index));
    bar.append(button);
    const reaction = data.reactions[index];
    if (reaction.carriers) bar.append(makeCarrierBadge(reaction.carriers, reaction.turns, data));
    else if (reaction.turns === 2) bar.append(node("span", "×2", "station-count"));
    return bar;
  }));
  const source = mode === "biochemical" ? state.data.sources[0] : steps[0].energySource;
  const sourceLink = mapUI["overview-source"];
  sourceLink.href = source[1];
  sourceLink.textContent = mode === "red-cell" ? "Red-cell ΔG estimates" : mode === "chemical" ? "Chemical standard" : "Biochemical standard";
  sourceLink.title = source[0];
  const motions = new Map(data.handoffs.map(move => [move, prepareHandoff(move, stations, height)]));
  overview.layout = { stations, width, height, motions };
  drawCascade();
  syncOverview();
}

function sceneWithAtoms(scene, keep) {
  const positions = new Map([...scene.positions].filter(([id]) => keep(id)));
  const bonds = scene.bonds.filter(({ a, b }) => positions.has(a) && positions.has(b));
  const specs = sceneGlyphs(scene, "shapes") ?? stableFragments(scene.step);
  const glyphs = [];
  const assigned = new Set();
  for (const spec of specs) {
    const members = spec.members.filter(id => positions.has(id));
    if (!members.length || !spec.center.every(id => positions.has(id))) continue;
    const collapsedRings = spec.collapsedRings?.filter(ring => ring.atoms.every(id => positions.has(id)));
    glyphs.push({ ...spec, members, collapsedRings, trace: spec.trace?.filter(id => positions.has(id)) });
    members.forEach(id => assigned.add(id));
  }
  for (const [id, atom] of positions) {
    if (assigned.has(id)) continue;
    glyphs.push({ members: [id], center: [id], shape: "circle", element: atom.element,
      size: (atoms[atom.element] ?? atoms.C)[1], label: atom.element });
  }
  const step = scene.step.protein && !positions.has(scene.step.protein.anchor)
    ? { ...scene.step, protein: undefined } : scene.step;
  return { ...scene, step, positions, bonds, glyphs, labels: [] };
}

function carbonMap(index, lane) {
  const maps = mapData()?.reactions[index]?.carbonMaps;
  return maps?.[maps.length > 1 ? lane : 0];
}

function drawCascadeMolecule(scene, mapping, opacity = 1, withLabels = false) {
  if (!scene.positions.size || opacity <= .002) return;
  const view = mapUI["overview-view"].value;
  const count = atomHitAreas.length;
  ctx.save();
  ctx.globalAlpha *= opacity;
  moleculeRenderers[view](scene);
  if (opacity >= .35) drawCarbonTrace(scene, view, mapping);
  if (withLabels) drawSceneLabels(scene, view);
  ctx.restore();
  if (opacity < .3) atomHitAreas.length = count;
  else for (let i = count; i < atomHitAreas.length; i += 1) {
    atomHitAreas[i].origin = mapping?.[atomHitAreas[i].id];
  }
}

function drawStation(station, lane, time) {
  const { step, index } = station;
  const { panel, incoming, incomingIds, departures } = station.panels[lane];
  const reaction = overview.timeline.reactions[index];
  const progress = time < reaction.start ? 0 : progressAtTime(reaction.plan, (time - reaction.start) * reaction.rate);
  const arrived = !incoming || time >= incoming.window.end;
  const outgoing = new Set(departures.filter(move => time >= move.window.start).flatMap(move => move.outgoing));
  const active = arrived && !outgoing.size;
  const scene = sampleReactionScene(step, panel, progress);
  const mapping = carbonMap(index, lane);
  if (step.protein) drawProtein(step.protein, scene.positions.get(step.protein.anchor), panel, scene.scale, true);
  if (!arrived && mapUI["overview-ghosts"].checked) {
    const docking = Math.max(0, (time - incoming.window.start) / (incoming.window.end - incoming.window.start));
    drawCascadeMolecule(sceneWithAtoms(scene, id => incomingIds.has(id)), {}, .22 * (1 - ease(docking)));
  }
  const visible = active ? scene : sceneWithAtoms(scene, id => (arrived || !incomingIds.has(id)) && !outgoing.has(id));
  const selectedFamily = mapUI["highlight-family"].value;
  const family = mapData().metabolites[mapData().stages[index][lane]?.metabolite]?.family;
  if (selectedFamily && active && progress === 0 && family !== selectedFamily) {
    drawCascadeMolecule(sceneWithAtoms(visible, id => incomingIds.has(id)), mapping, .38);
    drawCascadeMolecule(sceneWithAtoms(visible, id => !incomingIds.has(id)), mapping);
  } else {
    drawCascadeMolecule(visible, mapping, 1, active && time >= reaction.start);
  }
}

function moveEndpoints(move, stations) {
  const source = stations[move.from];
  const destination = stations[move.to];
  const before = sceneWithAtoms(sampleReactionScene(source.step, source.panels[source.panels.length === 1 ? 0 : move.lane].panel, 1),
    id => move.outgoing.includes(id));
  const after = sceneWithAtoms(sampleReactionScene(destination.step, destination.panels[move.lane].panel, 0),
    id => move.incoming.includes(id));
  return { before, after };
}

function centerOf(points) {
  return { x: points.reduce((sum, p) => sum + p.x, 0) / points.length,
    y: points.reduce((sum, p) => sum + p.y, 0) / points.length };
}

function rotated(x, y, angle) {
  return { x: x * Math.cos(angle) - y * Math.sin(angle), y: x * Math.sin(angle) + y * Math.cos(angle) };
}

function prepareHandoff(move, stations, height) {
  const { before, after } = moveEndpoints(move, stations);
  const start = centerOf(move.atoms.map(([a]) => before.positions.get(a)));
  const end = centerOf(move.atoms.map(([, b]) => after.positions.get(b)));
  let dotProduct = 0, crossProduct = 0;
  for (const [a, b] of move.atoms) {
    const from = before.positions.get(a), to = after.positions.get(b);
    const sx = from.x - start.x, sy = from.y - start.y, ex = to.x - end.x, ey = to.y - end.y;
    dotProduct += sx * ex + sy * ey;
    crossProduct += sx * ey - sy * ex;
  }
  const angle = Math.atan2(crossProduct, dotProduct);
  const obstacles = [];
  for (let index = move.from; index <= move.to; index += 1) {
    const station = stations[index];
    for (const slot of station.panels) {
      const outgoing = slot.departures.flatMap(transfer => transfer.outgoing);
      const ending = index === move.from;
      const scene = sampleReactionScene(station.step, slot.panel, ending ? 1 : 0);
      for (const [id, atom] of scene.positions) {
        if (ending ? outgoing.includes(id) : slot.incomingIds.has(id)) continue;
        obstacles.push({ ...atom, radius: (atoms[atom.element] ?? atoms.C)[1] * scene.scale });
      }
    }
  }
  const preferred = move.to > move.from + 1 ? -Math.min(100, height * .15) : 0;
  const spacing = Math.min(44, height * .085);
  const candidates = [preferred, preferred - spacing, preferred + spacing, preferred - 2 * spacing, preferred + 2 * spacing];
  // Compare a few smooth paths against the enzyme and cofactors left in the neighboring stations.
  const motion = { before, after, start, end, angle, bend: preferred };
  let best = Infinity;
  for (const bend of candidates) {
    motion.bend = bend;
    let cost = Math.abs(bend - preferred) / 12;
    for (let sample = 2; sample <= 8; sample += 1) {
      const t = sample / 10;
      const center = handoffCenter(motion, t);
      for (const [a, b] of move.atoms) {
        const from = before.positions.get(a), to = after.positions.get(b);
        const point = handoffAtom(from, to, motion, center, t);
        const margin = 19 + Math.max(0, 19 - point.y, point.y - height + 34);
        cost += (margin - 19) ** 2;
        for (const obstacle of obstacles) {
          const radius = obstacle.radius + (atoms[from.element] ?? atoms.C)[1] * lerp(before.scale, after.scale, t) + 6;
          const dx = Math.abs(point.x - obstacle.x), dy = Math.abs(point.y - obstacle.y);
          if (dx < radius && dy < radius) cost += Math.max(0, radius - Math.hypot(dx, dy)) ** 2 / 100;
        }
      }
    }
    if (cost < best) { best = cost; motion.bestBend = bend; }
  }
  return { ...motion, bend: motion.bestBend };
}

function handoffCenter({ start, end, bend }, t) {
  return { x: lerp(start.x, end.x, t), y: lerp(start.y, end.y, t) + Math.sin(Math.PI * t) ** 2 * bend };
}

function handoffAtom(from, to, { start, end, angle }, center, t) {
  const target = rotated(to.x - end.x, to.y - end.y, -angle);
  const point = rotated(lerp(from.x - start.x, target.x, t), lerp(from.y - start.y, target.y, t), angle * t);
  return { x: center.x + point.x, y: center.y + point.y };
}

function sampleHandoff(move, ratio) {
  const motion = overview.layout.motions.get(move);
  const { before, after, start, end, angle } = motion;
  const t = ease(ratio);
  const center = handoffCenter(motion, t);
  const scale = lerp(before.scale, after.scale, t);
  const transformedBefore = new Map();
  const transformedAfter = new Map();
  for (const [a, b] of move.atoms) {
    const from = before.positions.get(a), to = after.positions.get(b);
    const { x, y } = handoffAtom(from, to, motion, center, t);
    transformedBefore.set(a, { ...from, x, y });
    transformedAfter.set(b, { ...to, x, y });
  }
  // Explicit hydrogens can be drawn in only one scene. Keep each attached to its mapped neighbor.
  function addImplicitHydrogens(scene, positions, midpoint, localAngle) {
    for (const [id, atom] of scene.positions) {
      if (positions.has(id)) continue;
      const connection = scene.bonds.find(bond => bond.a === id || bond.b === id);
      const neighbor = connection && (connection.a === id ? connection.b : connection.a);
      const point = positions.get(neighbor) ?? center;
      const reference = scene.positions.get(neighbor) ?? midpoint;
      const offset = rotated((atom.x - reference.x) * scale / scene.scale, (atom.y - reference.y) * scale / scene.scale, localAngle);
      positions.set(id, { ...atom, x: point.x + offset.x, y: point.y + offset.y });
    }
    return { ...scene, scale, positions };
  }
  return {
    center,
    from: addImplicitHydrogens(before, transformedBefore, start, angle * t),
    to: addImplicitHydrogens(after, transformedAfter, end, angle * (t - 1)),
  };
}

function drawHandoff(move, clip, left, right) {
  const ratio = (overview.time - clip.start) / (clip.end - clip.start);
  const { from, to, center } = sampleHandoff(move, ratio);
  if (center.x < left - 160 || center.x > right + 160) return;
  const fade = intervalProgress(ratio, .36, .64);
  const metabolite = mapData().metabolites[move.metabolite];
  const selected = mapUI["highlight-family"].value;
  const alpha = selected && selected !== metabolite.family ? .38 : 1;
  drawCascadeMolecule(from, carbonMap(move.from, move.lane), (1 - fade) * alpha);
  drawCascadeMolecule(to, carbonMap(move.to, move.lane), fade * alpha);
  const visible = fade < .5 ? from : to;
  const bottom = Math.max(...[...visible.positions.values()].map(atom => atom.y));
  label(metabolite.label, center.x, bottom + Math.max(15, 13 * visible.scale), C.text, Math.max(11, 12 * visible.scale), "center", 650);
}

function drawCascade() {
  if (!overview.open || !overview.layout) return;
  const { stations, width, height } = overview.layout;
  const pixel = window.devicePixelRatio || 1;
  if (surface.width !== Math.round(width * pixel) || surface.height !== Math.round(height * pixel)) {
    surface.width = Math.round(width * pixel);
    surface.height = Math.round(height * pixel);
  }
  const left = scroller.scrollLeft;
  const right = left + width;
  const { index, clip } = pathwayPosition();
  const previousContext = ctx;
  const previousHits = atomHitAreas;
  ctx = overviewContext;
  atomHitAreas = [];
  ctx.setTransform(pixel, 0, 0, pixel, -left * pixel, 0);
  ctx.clearRect(left, 0, width, height);
  try {
    for (const station of stations) {
      if (station.left > right || station.left + station.width < left) continue;
      const { left: x, top, width: w, height: h } = station;
      ctx.beginPath();
      ctx.roundRect(x, top, w, h, 9);
      ctx.fillStyle = C.paper;
      ctx.fill();
      ctx.strokeStyle = station.index === index ? "#a8bcb0" : "#dfd9cb";
      ctx.lineWidth = 1;
      ctx.stroke();
      for (const [lane, { panel }] of station.panels.entries()) {
        if (lane) line(x + 18, panel.top, x + w - 18, panel.top, C.grid, 1);
        drawStation(station, lane, overview.time);
      }
    }
    for (const move of clip.moves ?? []) drawHandoff(move, clip, left, right);
  } finally {
    overview.hits = atomHitAreas;
    atomHitAreas = previousHits;
    ctx = previousContext;
  }
}

function moveCamera(immediate) {
  if (!overview.layout || !mapUI["overview-follow"].checked) return;
  const { stations, width } = overview.layout;
  const { index, clip, progress } = pathwayPosition();
  const station = stations[index];
  let focus;
  if (clip.moves) {
    // Follow DHAP at the split by default. The direct G3P takes the bypass ahead of it.
    const followed = clip.moves.find(move => Object.values(carbonMap(move.to, move.lane)).includes(overview.pin)) ?? clip.moves[0];
    const ratio = (overview.time - clip.start) / (clip.end - clip.start);
    focus = handoffCenter(overview.layout.motions.get(followed), ease(ratio)).x;
  } else {
    const lane = station.panels.length === 2 && overview.pin && overview.pin <= 3 ? 1 : 0;
    const scene = sampleReactionScene(station.step, station.panels[lane].panel, progress);
    const carbonX = centerOf(Object.keys(carbonMap(index, lane)).map(id => scene.positions.get(id))).x;
    focus = lerp(carbonX, station.left + station.width * .5, Math.min(.64, width / station.width * .42));
  }
  const target = Math.max(0, Math.min(scroller.scrollWidth - width, focus - width * .47));
  scroller.scrollLeft = immediate ? target : lerp(scroller.scrollLeft, target, .2);
}

function syncOverview() {
  if (!overview.open || !overview.timeline || !overview.layout) return;
  const { index, clip } = pathwayPosition();
  const data = mapData();
  const name = state.data.steps[index].enzyme;
  const stage = clip.moves ? `Handoff · ${clip.moves.map(move => data.metabolites[move.metabolite].label)
    .filter((label, i, labels) => labels.indexOf(label) === i).join(" + ")}` : `${index + 1}. ${name}`;
  if (mapUI["overview-stage"].textContent !== stage) mapUI["overview-stage"].textContent = stage;
  const position = mapUI["overview-progress"];
  position.value = Math.round(overview.time / overview.timeline.duration * Number(position.max));
  position.setAttribute("aria-valuetext", stage);
  const completed = overview.timeline.reactions.filter(reaction => overview.time >= reaction.end).length;
  let spent = 0, made = 0, nadh = 0;
  for (const { carriers, turns } of data.reactions.slice(0, completed)) {
    if (carriers?.[0] === "atp") spent += turns;
    if (carriers?.[1] === "atp") made += turns;
    if (carriers?.[1] === "nadh") nadh += turns;
  }
  const atp = `ATP ${spent} spent · ${made} made · ${signed(made - spent, 0)} net`;
  const nad = `NADH ${nadh} made`;
  if (mapUI["overview-atp"].textContent !== atp) mapUI["overview-atp"].textContent = atp;
  if (mapUI["overview-nadh"].textContent !== nad) mapUI["overview-nadh"].textContent = nad;
  for (const [i, marker] of [...mapUI["overview-keyframes"].children].entries()) {
    const button = mapUI["overview-stations"].children[i].querySelector("button");
    for (const element of [marker, button]) {
      if (i === index) element.setAttribute("aria-current", "step");
      else element.removeAttribute("aria-current");
    }
  }
}

function seekOverview(time) {
  overview.time = Math.max(0, Math.min(time, overview.timeline.duration));
  moveCamera(true);
  drawCascade();
  syncOverview();
}

function stopOverview() {
  if (overview.animation !== null) cancelAnimationFrame(overview.animation);
  overview.animation = null;
  mapUI["overview-play"].textContent = "Play pathway";
}

function playOverview(now) {
  overview.time = Math.min(overview.timeline.duration, overview.elapsedAtStart + now - overview.started);
  moveCamera(false);
  drawCascade();
  syncOverview();
  if (overview.time >= overview.timeline.duration) { stopOverview(); return; }
  overview.animation = requestAnimationFrame(playOverview);
}

function openOverviewReaction(index) {
  showOverview(false, index);
  ui.enzyme.setAttribute("tabindex", "-1");
  ui.enzyme.focus();
}

function currentCarbonMap() {
  const maps = mapData()?.reactions[state.index]?.carbonMaps;
  if (!maps) return undefined;
  const origin = overview.pin ?? activeCarbon();
  return maps.length === 2 && origin && Object.values(maps[1]).includes(origin) ? maps[1] : maps[0];
}

function carbonOrigin(id) {
  return id ? currentCarbonMap()?.[id] ?? null : null;
}

function drawCarbonTrace(scene, view, mapping = currentCarbonMap()) {
  const origin = activeCarbon();
  if (!origin || !mapping) return;
  const id = Object.entries(mapping).find(([, carbon]) => carbon === origin)?.[0];
  const atom = scene.positions.get(id);
  if (!atom) return;
  const glyph = sceneGlyphs(scene, view)?.find(spec => spec.members.includes(id));
  const face = glyph && ringCollapse(glyph, scene);
  const shape = Array.isArray(glyph?.shape) ? glyph.shape[scene.frameIndex] : glyph?.shape;
  if (glyph && (face?.amount > .35 || shape === "pentagon" || shape === "hexagon")) {
    dot(atom.x, atom.y, Math.max(4, 3.4 * scene.scale), "#a77ac8", "#f6eefb");
    return;
  }
  const radius = atoms.C[1] * scene.scale + 3;
  dot(atom.x, atom.y, radius + 3, "#a977c523");
  dot(atom.x, atom.y, radius, "#a977c515", "#9c69bd");
}

function updateTrace() {
  mapUI["trace-atom"].value = overview.pin ?? "";
  const origin = overview.pin;
  const end = mapData()?.stages.at(-1).find(copy => copy.origins.includes(origin));
  mapUI["trace-note"].textContent = end ? `Glucose C${origin} → pyruvate C${end.origins.indexOf(origin) + 1} in one copy` : "";
}

function pinCarbon(origin) {
  overview.pin = origin;
  overview.hover = null;
  updateTrace();
  if (overview.open) drawCascade();
  else draw();
}

function previewCarbon(origin) {
  if (origin === overview.hover) return;
  overview.hover = origin;
  if (overview.open) drawCascade();
  else draw();
}

function cascadeHit(event) {
  const bounds = surface.getBoundingClientRect();
  const x = event.clientX - bounds.left + scroller.scrollLeft;
  const y = event.clientY - bounds.top;
  return overview.hits.findLast(hit => Math.hypot(x - hit.x, y - hit.y) <= hit.r + 3);
}

surface.addEventListener("pointermove", event => {
  if (event.pointerType === "touch") return;
  const hit = cascadeHit(event);
  const tip = mapUI["overview-tooltip"];
  tip.hidden = !hit;
  if (hit) {
    tip.textContent = hit.description + (hit.origin ? ` · from glucose C${hit.origin}` : "");
    tip.style.left = Math.max(4, Math.min(innerWidth - tip.offsetWidth - 4, event.clientX + 10)) + "px";
    tip.style.top = Math.max(4, event.clientY - tip.offsetHeight - 6) + "px";
  }
  previewCarbon(hit?.origin ?? null);
});
surface.addEventListener("pointerleave", () => { mapUI["overview-tooltip"].hidden = true; previewCarbon(null); });
surface.addEventListener("click", event => {
  const origin = cascadeHit(event)?.origin;
  if (origin) pinCarbon(origin === overview.pin ? null : origin);
});
mapUI["overview-toggle"].addEventListener("click", () => showOverview(!overview.open));
mapUI["overview-play"].addEventListener("click", () => {
  if (overview.animation !== null) { stopOverview(); return; }
  if (overview.time >= overview.timeline.duration) seekOverview(0);
  overview.elapsedAtStart = overview.time;
  overview.started = performance.now();
  mapUI["overview-play"].textContent = "Pause pathway";
  overview.animation = requestAnimationFrame(playOverview);
});
mapUI["overview-restart"].addEventListener("click", () => { stopOverview(); seekOverview(0); scroller.scrollLeft = 0; });
mapUI["overview-progress"].addEventListener("input", event => {
  stopOverview();
  seekOverview(Number(event.target.value) / Number(event.target.max) * overview.timeline.duration);
});
ui["playback-mode"].addEventListener("change", () => {
  if (!overview.timeline) return;
  const { index, progress, clip } = pathwayPosition();
  const transfer = clip.moves ? (overview.time - clip.start) / (clip.end - clip.start) : null;
  stopOverview();
  buildCascadeTimeline();
  const reaction = overview.timeline.reactions[index];
  if (transfer === null) seekOverview(reaction.start + timeAtProgress(reaction.plan, progress) / reaction.rate);
  else {
    const handoff = overview.timeline.segments.find(segment => segment.index === index && segment.moves);
    seekOverview(lerp(handoff.start, handoff.end, transfer));
  }
});
mapUI["trace-atom"].addEventListener("change", event => pinCarbon(Number(event.target.value) || null));
for (const id of ["highlight-carriers", "highlight-family"]) mapUI[id].addEventListener("change", layoutOverview);
for (const id of ["overview-view", "overview-ghosts"]) mapUI[id].addEventListener("change", drawCascade);
mapUI["overview-follow"].addEventListener("change", () => { moveCamera(true); drawCascade(); });
scroller.addEventListener("scroll", () => {
  mapUI["overview-tooltip"].hidden = true;
  if (overview.redraw === null && overview.animation === null) overview.redraw = requestAnimationFrame(() => {
    overview.redraw = null;
    drawCascade();
  });
}, { passive: true });
scroller.addEventListener("wheel", event => {
  if (event.ctrlKey || event.shiftKey || Math.abs(event.deltaX) > Math.abs(event.deltaY)) return;
  scroller.scrollLeft += event.deltaY;
  event.preventDefault();
}, { passive: false });
document.addEventListener("keydown", event => {
  if (event.key === "Escape" && overview.pin && !ui.settings.open && !ui["pathway-drawer"].open) pinCarbon(null);
});
new ResizeObserver(layoutOverview).observe(scroller);
