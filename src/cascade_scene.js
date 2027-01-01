function centerOf(points) {
  return { x: points.reduce((sum, p) => sum + p.x, 0) / points.length,
    y: points.reduce((sum, p) => sum + p.y, 0) / points.length };
}

function atomTrack(index, lane) {
  const tracks = mapData()?.reactions[index]?.atomOrigins;
  return tracks?.[tracks.length > 1 ? lane : 0];
}

function handoffLane(move, end) {
  const reaction = mapData().reactions[move[end]];
  return reaction.turns === 1 ? 0 : move[end === "from" ? "sourceLane" : "targetLane"] ?? move.lane;
}

function representativeLane(index) {
  if (mapData()?.reactions[index]?.turns !== 2) return 0;
  const origin = activeAtom();
  return origin && Object.values(atomTrack(index, 0)).includes(origin) ? 0 : 1;
}

function detailAtomTrack() {
  return atomTrack(state.index, representativeLane(state.index));
}

function backboneCenter(scene, membership) {
  const carbons = [...scene.positions].filter(([id]) => /^sc\d+$/.test(id) && (!membership || membership.includes(id)));
  return centerOf(carbons.map(([, atom]) => atom));
}

function backboneDelta(step) {
  const group = step.coupling?.groups.find(item => item.prefixes.some(prefix => "sc1".startsWith(prefix)));
  return group ? step.terms[group.term][1] : step.delta;
}

function cascadeEnergyBounds(step, index, route, cumulative, handoffs) {
  let top = Math.min(-route[index], -route[index + 1], -cumulative[index], -cumulative[index + 1]);
  let bottom = Math.max(-route[index], -route[index + 1], -cumulative[index], -cumulative[index + 1]);
  const panel = { left: 0, width: 0, baseline: 0, atomScale: 0, centerX: 0,
    energyScale: step.coupling ? 1 : 0, proteinShift: 0 };
  for (const frame of step.frames) {
    const t = frame.t;
    const y = -lerp(route[index], route[index + 1], transferProgress(step, t));
    const scene = sampleReactionScene(step, panel, t);
    const shift = y - backboneCenter(scene).y;
    for (const point of scene.positions.values()) {
      top = Math.min(top, point.y + shift);
      bottom = Math.max(bottom, point.y + shift);
    }
  }
  for (const move of handoffs) {
    if (move.from !== index) continue;
    top = Math.min(top, -route[move.to]);
    bottom = Math.max(bottom, -route[move.to]);
  }
  return { top, bottom };
}

function placeCascadeScene(step, index, panel, progress, y, branches = []) {
  const scene = sampleReactionScene(step, panel, progress);
  const backbone = backboneCenter(scene);
  const shift = y - backbone.y;
  const separation = branches.length ? intervalProgress(progress, step.frames.at(-2).t, 1) : 0;
  const shifts = new Map();
  if (separation > 0) for (const { move, y: target } of branches) {
    const offset = (target - shift - backboneCenter(scene, move.outgoing).y) * separation;
    for (const id of move.outgoing) shifts.set(id, offset);
  }
  const positions = new Map([...scene.positions].map(([id, point]) => [id, { ...point, y: point.y + shift + (shifts.get(id) ?? 0) }]));
  const labels = !separation ? scene.labels : scene.labels.map(([x, row, name, group]) => {
    const branch = branches.find(({ move }) => mapData().metabolites[move.metabolite].label === name);
    const labelShift = branch ? (shifts.get(branch.move.outgoing[0]) ?? 0) / scene.scale : 0;
    return [x, row + labelShift, name, group];
  });
  return { ...scene, positions, labels, panel: { ...panel, baseline: panel.baseline + shift } };
}

function envelopeForOverview(step, index) {
  const key = step.frames;
  const cached = overviewEnvelopes.get(key);
  if (cached) return cached;
  const panel = { left: 0, width: 0, baseline: 0, atomScale: 1, centerX: 0, energyScale: 0, proteinShift: 0 };
  const moves = mapData().handoffs.filter(move => move.from === index);
  const branches = mapData().reactions[index].turns === 1 && moves.length > 1
    ? moves.map(move => ({ move, y: 0 })) : [];
  let top = -60, bottom = 70;
  function include(y, radius) { top = Math.min(top, y - radius); bottom = Math.max(bottom, y + radius); }
  for (const [i, frame] of step.frames.entries()) {
    const next = step.frames[i + 1];
    const count = next ? 6 : 1;
    for (let j = 0; j < count; j += 1) {
      const t = next ? lerp(frame.t, next.t, j / count) : frame.t;
      const scene = placeCascadeScene(step, index, panel, t, 0, branches);
      for (const atom of scene.positions.values()) include(atom.y, (atoms[atom.element] ?? atoms.C)[1] + 7);
      for (const glyph of sceneGlyphs(scene, "shapes") ?? []) {
        if (glyph.shape === "backbone") continue;
        include(centerOf(glyph.center.map(id => scene.positions.get(id))).y, glyph.size + 5);
      }
      for (const [, row] of scene.labels) include(scene.panel.baseline + row, 11);
    }
  }
  const bounds = { top, bottom };
  overviewEnvelopes.set(key, bounds);
  return bounds;
}

function cascadePose(station, progress) {
  const { step, index, panel, startY, endY, branches } = station;
  const y = lerp(startY, endY, transferProgress(step, progress));
  return placeCascadeScene(step, index, panel, progress, y, branches);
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

function registerTraceSites(scene, view, mapping, start = 0) {
  if (!mapping) return;
  const provenance = id => ({ origin: mapping[id], stepId: scene.step.id, frameIndex: scene.frameIndex });
  for (let i = start; i < atomHitAreas.length; i += 1) {
    const hit = atomHitAreas[i];
    Object.assign(hit, provenance(hit.id));
  }
  if (view !== "shapes") return;
  // The simplified rings still expose their mapped vertices as tracing targets.
  for (const glyph of sceneGlyphs(scene, view) ?? []) {
    const ring = ringCollapse(glyph, scene);
    const ids = ring?.amount > .55 ? ring.atoms : glyph.shape === "backbone" ? [] : glyph.center;
    for (const id of ids) {
      const point = scene.positions.get(id);
      if (point && mapping[id]) {
        atomHitAreas.push({ id, x: point.x, y: point.y, r: Math.max(3, 4 * scene.scale), element: point.element, ...provenance(id),
          description: atomDescription(scene, id, point) });
      }
    }
  }
}

function drawAtomTrace(scene, view, mapping) {
  const origin = activeAtom();
  if (!origin || !mapping) return;
  const id = Object.entries(mapping).find(([, atomOrigin]) => atomOrigin === origin)?.[0];
  const atom = scene.positions.get(id);
  if (!atom) return;
  const glyph = sceneGlyphs(scene, view)?.find(spec => spec.members.includes(id));
  const face = glyph && ringCollapse(glyph, scene);
  const shape = Array.isArray(glyph?.shape) ? glyph.shape[scene.frameIndex] : glyph?.shape;
  if (glyph && (face?.amount > .35 || shape === "pentagon" || shape === "hexagon")) {
    dot(atom.x, atom.y, Math.max(4, 3.4 * scene.scale), "#a77ac8", "#f6eefb");
    return;
  }
  const radius = (atoms[atom.element] ?? atoms.C)[1] * scene.scale + 3;
  dot(atom.x, atom.y, radius + 3, "#a977c523");
  dot(atom.x, atom.y, radius, "#a977c515", "#9c69bd");
}

function paintGhost(scene, view, opacity, highlights) {
  if (ghostLayer.width !== surface.width || ghostLayer.height !== surface.height) {
    ghostLayer.width = surface.width;
    ghostLayer.height = surface.height;
  }
  ghostContext.resetTransform();
  ghostContext.clearRect(0, 0, ghostLayer.width, ghostLayer.height);
  ghostContext.setTransform(ctx.getTransform());
  const previous = ctx;
  try {
    ctx = ghostContext;
    moleculeRenderers[view](scene, highlights);
  } finally { ctx = previous; }
  ctx.save();
  ctx.resetTransform();
  ctx.globalAlpha = opacity;
  ctx.drawImage(ghostLayer, 0, 0);
  ctx.restore();
}

const familyHighlight = { halo: "#84a8786b", paper: "#ccdcbf" };

function drawCascadeMolecule(scene, mapping, { opacity = 1, labels = false, ghost = false, familyMembers, electronFlow = [] } = {}) {
  if (!scene.positions.size || opacity <= .002) return;
  const view = moleculeView();
  const count = atomHitAreas.length;
  const carrier = carrierHighlight(scene);
  const highlights = carrier ? [carrier] : [];
  if (familyMembers?.size) {
    const members = new Set([...familyMembers].filter(id => scene.positions.has(id) && !carrier?.members.has(id)));
    if (members.size) highlights.unshift({ members, ...familyHighlight });
  }
  if (ghost) paintGhost(scene, view, opacity, highlights);
  else {
    ctx.save();
    ctx.globalAlpha *= opacity;
    moleculeRenderers[view](scene, highlights, electronFlow);
    if (labels) drawSceneLabels(scene, view, false);
    ctx.restore();
  }
  if (ghost || opacity >= .3) {
    registerTraceSites(scene, view, mapping, count);
    drawAtomTrace(scene, view, mapping);
  } else atomHitAreas.length = count;
}

function connectedAtoms(scene, anchor, scope) {
  const members = new Set(anchor ? [anchor] : []);
  for (const atom of members) {
    for (const { a, b, order } of scene.bonds) {
      if (order < .5 || scope && order === .5) continue;
      const neighbor = a === atom ? b : b === atom ? a : undefined;
      if (neighbor && (!scope || scope.has(neighbor))) members.add(neighbor);
    }
  }
  return members;
}

function stationFamilyMembers(scene, { substrate, products, scope }) {
  if (!highlightedFamilies.size) return;
  const compounds = scene.progress === 1 ? products : [substrate];
  const members = new Set();
  for (const { family, ids } of compounds) {
    if (!highlightedFamilies.has(family)) continue;
    for (const id of ids) {
      if (scene.positions.get(id)?.element !== "C" || members.has(id)) continue;
      for (const neighbor of connectedAtoms(scene, id, scope)) members.add(neighbor);
    }
  }
  return members;
}

function carrierTone(id) {
  return ["atp", "gtp", "nadh", "nadph", "fadh2"].includes(id) ? "warm" : "cool";
}

function carrierSpecies(step, bonds, nucleotide) {
  const prefix = step.coupling?.transfer?.prefix;
  const movingAtom = nucleotide ? prefix && prefix + "P" : "hydride";
  const carrierSite = nucleotide ? "ntbridge" : "nc4";
  // Use the drawn bond order for both the molecule highlight and the carrier count.
  const attached = bonds.some(({ a, b, order }) => order > .5 &&
    (a === movingAtom && b === carrierSite || b === movingAtom && a === carrierSite));
  return nucleotide ? (attached ? "atp" : "adp") : (attached ? "nadh" : "nad");
}

function carrierHighlight(scene) {
  const energy = mapUI["highlight-carriers"].checked;
  if (!energy && !highlightedFamilies.size) return;
  const nucleotide = scene.positions.has("ntpa");
  if (!nucleotide && !scene.positions.has("nn1")) return;
  const prefix = nucleotide ? "nt" : "n";
  const members = new Set([...scene.positions.keys()].filter(id => id.startsWith(prefix)));
  const id = carrierSpecies(scene.step, scene.bonds, nucleotide);
  if (id === "atp") {
    for (const id of scene.positions.keys()) {
      if (id.startsWith(scene.step.coupling.transfer.prefix)) members.add(id);
    }
  } else if (id === "nadh") members.add("hydride");
  if (!energy) return highlightedFamilies.has(mapData().metabolites[id]?.family) ? { members, ...familyHighlight } : undefined;
  const warm = carrierTone(id) === "warm";
  return { members, halo: warm ? "#cf685d6b" : "#8faed656", paper: warm ? "#e8c4ba" : "#cbd9e9" };
}

function drawStation(station, time) {
  const { step, index, slots, panel } = station;
  const lane = representativeLane(index);
  const slot = slots[lane];
  const { incoming, incomingIds, departures } = slot;
  const reaction = overview.timeline.reactions[index];
  const progress = time < reaction.start ? 0 : progressAtTime(reaction.plan, (time - reaction.start) * reaction.rate);
  const arrived = !incoming || time >= incoming.window.end;
  const outgoing = new Set(departures.filter(move => time >= move.window.start).flatMap(move => move.outgoing));
  const active = arrived && !outgoing.size;
  const scene = cascadePose(station, progress);
  const mapping = atomTrack(index, lane);
  const familyMembers = stationFamilyMembers(scene, slot.compounds);
  const paint = (subset, options) => drawCascadeMolecule(subset, mapping, { familyMembers, ...options });
  if (step.protein) drawProtein(step.protein, scene.positions.get(step.protein.anchor), panel, scene.scale, true);
  const upcoming = mapUI["upcoming-reactants"].value;
  if (!arrived && upcoming !== "none") {
    const dock = (time - incoming.window.start) / (incoming.window.end - incoming.window.start);
    paint(sceneWithAtoms(scene, id => incomingIds.has(id)),
      { opacity: (upcoming === "ghost" ? .24 : 1) * (1 - intervalProgress(dock, .55, 1)), ghost: true });
  }
  const visible = active ? scene : sceneWithAtoms(scene, id => (arrived || !incomingIds.has(id)) && !outgoing.has(id));
  if (outgoing.size) {
    const enzyme = connectedAtoms(visible, visible.step.protein?.anchor);
    let opacity = 1;
    for (const { window: { start, end } } of departures) {
      if (time <= start || time >= end) continue;
      const passing = (time - start) / (end - start);
      const fade = intervalProgress(passing, 0, .28) * (1 - intervalProgress(passing, .72, 1));
      opacity = Math.min(opacity, lerp(1, .18, fade));
    }
    const waiting = departures.filter(move => time < move.window.start);
    const holding = new Set(waiting.flatMap(move => move.outgoing));
    const retained = sceneWithAtoms(visible, id => holding.has(id));
    const names = new Set(waiting.map(move => mapData().metabolites[move.metabolite].label));
    retained.labels = scene.labels.filter(([, , title]) => names.has(title));
    const remaining = sceneWithAtoms(visible, id => !enzyme.has(id) && !holding.has(id));
    const outgoingNames = new Set(departures.map(move => mapData().metabolites[move.metabolite].label));
    remaining.labels = scene.labels.filter(([, , title]) => !outgoingNames.has(title));
    paint(sceneWithAtoms(visible, id => enzyme.has(id)));
    paint(remaining, { opacity, ghost: opacity < 1, labels: opacity === 1 });
    paint(retained, { labels: true });
    return;
  }
  const animating = active && time >= reaction.start && time < reaction.completedAt;
  if (animating) visible.reactivity = reactivityCues(visible, ui["show-electron-flow"].checked);
  const electronFlow = animating ? activeElectronFlow(visible) : [];
  paint(visible, { labels: active && time >= reaction.start, electronFlow });
  if (animating) {
    const view = moleculeView();
    drawElectronFlow(visible, view, electronFlow);
    drawReactivityLabels(visible, view);
  }
}

function prepareHandoff(move, stations) {
  const source = stations[move.from];
  const destination = stations[move.to];
  const before = sceneWithAtoms(cascadePose(source, 1), id => move.outgoing.includes(id));
  const after = sceneWithAtoms(cascadePose(destination, 0), id => move.incoming.includes(id));
  const start = backboneCenter(before);
  const end = backboneCenter(after);
  const sameDirection = move.atoms.reduce((score, [a, b]) => score +
    (before.positions.get(a).x - start.x) * (after.positions.get(b).x - end.x), 0);
  return { before, after, start, end, mirrored: sameDirection < 0 };
}

function handoffCenter(move, ratio) {
  const { start, end } = overview.layout.motions.get(move);
  return { x: lerp(start.x, end.x, ease(ratio)), y: start.y };
}

function sampleHandoff(move, ratio) {
  const { before, after, start, end, mirrored } = overview.layout.motions.get(move);
  const t = ease(ratio);
  const center = handoffCenter(move, ratio);
  const scale = lerp(before.scale, after.scale, t);
  const facing = mirrored && ratio >= .5 ? -1 : 1;
  const widthFactor = mirrored ? Math.max(.012, Math.abs(Math.cos(Math.PI * intervalProgress(ratio, .16, .84)))) : 1;
  const transformedBefore = new Map(), transformedAfter = new Map();
  for (const [a, b] of move.atoms) {
    const from = before.positions.get(a), to = after.positions.get(b);
    // Align both poses in the source orientation before turning the cutout through edge-on.
    const endX = (to.x - end.x) * (mirrored ? -1 : 1);
    const x = center.x + facing * lerp(from.x - start.x, endX, t);
    const y = center.y + lerp(from.y - start.y, to.y - end.y, t);
    transformedBefore.set(a, { ...from, x, y });
    transformedAfter.set(b, { ...to, x, y });
  }
  function positionExplicitHydrogens(scene, positions, midpoint) {
    for (const [id, atom] of scene.positions) {
      if (positions.has(id)) continue;
      const connection = scene.bonds.find(bond => bond.a === id || bond.b === id);
      const neighbor = connection && (connection.a === id ? connection.b : connection.a);
      const point = positions.get(neighbor) ?? center;
      const reference = scene.positions.get(neighbor) ?? midpoint;
      positions.set(id, { ...atom, x: point.x + (atom.x - reference.x) * scale / scene.scale,
        y: point.y + (atom.y - reference.y) * scale / scene.scale });
    }
    return { ...scene, positions, scale };
  }
  return { center, widthFactor, from: positionExplicitHydrogens(before, transformedBefore, start),
    to: positionExplicitHydrogens(after, transformedAfter, end) };
}

function visibleHandoffs(clip) {
  const moves = clip.moves ?? [];
  return moves.filter(move => {
    const from = mapData().reactions[move.from];
    if (from.turns === 1 || clip.joins.includes(move.to) || clip.splits.includes(move.from)) return true;
    return handoffLane(move, "from") === representativeLane(move.from);
  });
}

function drawHandoff(move, clip, left, right) {
  const ratio = (overview.time - clip.start) / (clip.end - clip.start);
  const { from, to, center, widthFactor } = sampleHandoff(move, ratio);
  if (center.x < left - 160 || center.x > right + 160) return;
  const joining = move.window.joins;
  const targetLane = handoffLane(move, "to");
  const merged = joining && targetLane !== representativeLane(move.to);
  const lead = merged && clip.moves.find(other => other.to === move.to && other !== move &&
    handoffLane(other, "to") === representativeLane(move.to));
  let visibility = 1;
  if (lead) {
    const footprint = overview.layout.motions.get(move).after;
    const xs = [...footprint.positions.values()].map(atom => atom.x);
    const width = Math.max(...xs) - Math.min(...xs) + 12 * footprint.scale;
    visibility = intervalProgress(Math.abs(center.x - handoffCenter(lead, ratio).x), 0, width);
  }
  const metabolite = mapData().metabolites[move.metabolite];
  const entering = ratio >= .5;
  const visible = entering ? to : from;
  const origin = entering ? atomTrack(move.to, targetLane) : atomTrack(move.from, handoffLane(move, "from"));
  const familyMembers = highlightedFamilies.has(metabolite.family) ? new Set(visible.positions.keys()) : undefined;
  const firstHit = atomHitAreas.length;
  ctx.save();
  ctx.translate(center.x * (1 - widthFactor), 0);
  ctx.scale(widthFactor, 1);
  drawCascadeMolecule(visible, origin, { opacity: visibility, ghost: visibility < .99, familyMembers });
  ctx.restore();
  if (widthFactor < 1) {
    for (let i = firstHit; i < atomHitAreas.length; i += 1) {
      const hit = atomHitAreas[i];
      hit.x = center.x + (hit.x - center.x) * widthFactor;
      hit.rx = hit.r * widthFactor;
    }
  }
  const bottom = Math.max(...[...visible.positions.values()].map(atom => atom.y));
  if (!merged || ratio < .67) {
    const name = joining && ratio >= .87 ? `${metabolite.label} ×${mapData().reactions[move.to].turns}` : metabolite.label;
    label(name, center.x, bottom + Math.max(15, 13 * visible.scale), C.text, Math.max(11, 12 * visible.scale), "center", 650);
  }
}
