const ink = { O: "#a4423a", N: "#375b9b", P: "#87531f", H: "#237565", S: "#816922" };
const fallbackShapes = new WeakMap();

function atomDescription(scene, id, atom) {
  const names = scene.step.atomNames;
  const name = names && Object.hasOwn(names, id) ? names[id] : undefined;
  if (name) return Array.isArray(name) ? name[scene.frameIndex] : name;
  return elementNames[atom.element] || atom.element;
}

function oxygenDescription(scene, id, atom) {
  const description = atomDescription(scene, id, atom);
  const notation = scene.selected.notation?.labels?.[id];
  return notation?.includes("⁻") || notation?.includes("⁺") ? description + " · " + notation : description;
}

const chargeDigits = "⁰¹²³⁴⁵⁶⁷⁸⁹";
const reactiveCharges = new WeakMap();

function atomCharge(frame, id) {
  const text = frame.notation?.labels?.[id];
  const charge = text?.match(/([⁰¹²³⁴⁵⁶⁷⁸⁹]*)([⁺⁻])$/u);
  if (!charge) return "";
  const magnitude = [...charge[1]].map(digit => chargeDigits.indexOf(digit)).join("");
  return magnitude + (charge[2] === "⁺" ? "+" : "−");
}

function changingCharge(step, id) {
  if (!reactiveCharges.has(step.frames)) {
    const first = step.frames[0];
    reactiveCharges.set(step.frames, new Set(Object.keys(first.atoms).filter(atom =>
      step.frames.some(frame => atomCharge(frame, atom) !== atomCharge(first, atom)))));
  }
  return reactiveCharges.get(step.frames).has(id);
}

function ballRadius(atom, scale) {
  return atom.element === "H" ? Math.max(3.6, 5.6 * scale) : (atoms[atom.element] ?? atoms.C)[1] * scale;
}

function drawChargeGlow(x, y, radius, color, amount) {
  if (amount <= .001) return;
  const edge = radius * lerp(.18, .89, amount);
  const glow = ctx.createRadialGradient(x, y, 0, x, y, edge);
  glow.addColorStop(0, color + "e0");
  glow.addColorStop(.48, color + "99");
  glow.addColorStop(1, color + "00");
  ctx.save();
  ctx.globalAlpha *= amount;
  dot(x, y, edge, glow);
  ctx.restore();
}

function protonRadius(scale) {
  return Math.max(5.6, 6.8 * scale);
}

function moleculeBondColor(a, b) {
  return a.protein || b.protein ? "#8d8b85" : C.bond;
}

function drawContextFragment(scene, id, atom) {
  const { x, y } = atom;
  const scale = scene.scale;
  const path = new Path2D();
  path.moveTo(x - 5 * scale, y);
  path.bezierCurveTo(x + 1 * scale, y - 7 * scale, x + 4 * scale, y - 25 * scale,
    x + 12 * scale, y - 27 * scale);
  path.bezierCurveTo(x + 26 * scale, y - 32 * scale, x + 30 * scale, y - 11 * scale,
    x + 21 * scale, y - 6 * scale);
  path.bezierCurveTo(x + 16 * scale, y - 1 * scale, x + 5 * scale, y + 8 * scale, x - 5 * scale, y);
  path.closePath();
  paintCardstock(path, "#92a5b6", scale);
  atomHitAreas.push({ id, x: x + 10 * scale, y: y - 11 * scale, r: 16 * scale,
    description: atomDescription(scene, id, atom) });
}

function drawBallAndStick(scene, highlights = [], electronFlow = []) {
  const { positions, bonds, scale } = scene;
  const replacements = electronBondReplacements(electronFlow);
  for (const highlight of highlights) {
    const halo = new Path2D();
    for (const id of highlight.members) {
      const atom = positions.get(id);
      const margin = scene.step.contextFragments?.includes(id) ? 19 : 6;
      const radius = ((atoms[atom.element] ?? atoms.C)[1] + margin) * scale;
      if (atom.opacity !== undefined && atom.opacity < .15) continue;
      halo.moveTo(atom.x + radius, atom.y);
      halo.arc(atom.x, atom.y, radius, 0, Math.PI * 2);
      halo.closePath();
    }
    ctx.fillStyle = highlight.halo;
    ctx.fill(halo);
  }
  for (const { a, b, order } of bonds) {
    const from = positions.get(a);
    const to = positions.get(b);
    const replacement = replacements.get(bondKey(a, b));
    ctx.save();
    ctx.globalAlpha *= Math.min(from.opacity ?? 1, to.opacity ?? 1);
    if (replacement?.pi) {
      const angle = Math.atan2(replacement.to.y - replacement.from.y, replacement.to.x - replacement.from.x);
      const dx = -Math.sin(angle) * 2.65 * scale;
      const dy = Math.cos(angle) * 2.65 * scale;
      drawBond({ x: from.x + dx, y: from.y + dy }, { x: to.x + dx, y: to.y + dy }, 1,
        moleculeBondColor(from, to), scale);
    } else if (!replacement && !drawReactivityBond(scene, a, b, from, to, moleculeBondColor(from, to),
      Math.max(1.4, 2.9 * scale), "balls")) {
      drawBond(from, to, order, moleculeBondColor(from, to), scale);
    }
    ctx.restore();
  }
  const ordered = [...positions].sort((a, b) => a[1].z - b[1].z);
  for (const [id, atom] of ordered) {
    const opacity = atom.opacity ?? 1;
    if (opacity <= .002) continue;
    if (scene.step.contextFragments?.includes(id)) {
      drawContextFragment(scene, id, atom);
      continue;
    }
    const { x, y, protein } = atom;
    const active = electronFlow.find(event => event.flow.chargeSite === id);
    const chargedFrame = active ? scene.step.frames.findLast(frame => frame.t <= active.flow.start) : scene.selected;
    const charge = atomCharge(chargedFrame, id);
    const hydrogen = atom.element === "H";
    const proton = hydrogen && charge === "+" && !bonds.some(bond => bond.order > .12 && (bond.a === id || bond.b === id));
    const r = ballRadius(atom, scale);
    const fill = hydrogen ? "#78b5a6" : protein ? proteinAtoms[atom.element] ?? "#81817d" : (atoms[atom.element] ?? atoms.C)[0];
    const cue = scene.reactivity?.sites.get(id);
    ctx.save();
    ctx.globalAlpha *= opacity;
    dot(x + .7 * scale, y + 1.4 * scale, r, "#302b222e");
    dot(x, y, r, fill);
    if (active && charge) drawChargeGlow(x, y, r, "#ffab44", active.glow);
    if (cue) drawChargeGlow(x, y, r, cue.kind === "acceptor" ? "#80bfff" : "#ffac4b", cue.amount);
    const formal = proton || !hydrogen ? charge : "";
    if (formal || cue) {
      const reacts = changingCharge(scene.step, id);
      const phosphateOxygen = atom.element === "O" && bonds.some(bond =>
        bond.order > .5 && (bond.a === id && positions.get(bond.b).element === "P"
          || bond.b === id && positions.get(bond.a).element === "P"));
      const spectator = hydrogen ? ink.H : protein || phosphateOxygen ? "#4c403d" : ink[atom.element] ?? "#343634";
      const color = reacts && !hydrogen ? mixWithPaper(fill, .72) : spectator;
      if (formal && (!cue || formal === cue.sign || cue.amount < .12)) {
        drawLettering(formal, x, y, r * 1.58, r * 1.68, color, scale, false);
      } else if (cue) {
        ctx.globalAlpha *= cue.amount;
        const partial = cue.sign.startsWith("δ");
        const siteInk = partial ? cue.kind === "acceptor" ? "#173d60" : "#54260f" : mixWithPaper(fill, .72);
        drawLettering(cue.sign, x, y, r * 1.61, r * (partial ? 1.18 : 1.68), siteInk, scale, false);
      }
    }
    ctx.restore();
    const description = proton ? atomDescription(scene, id, atom) + " · Proton (H⁺)"
      : charge && !hydrogen ? atomDescription(scene, id, atom) + " · Charge " + charge : atomDescription(scene, id, atom);
    if (opacity > .15) atomHitAreas.push({ id, x, y, r, element: atom.element, description });
  }
}

function labelClearance(atom, start, ux, uy) {
  if (!atom.text) return 0;
  const dx = start.x - atom.x;
  const dy = start.y - atom.y;
  if (Math.abs(dx) >= atom.halfWidth || Math.abs(dy) >= atom.halfHeight) return 0;
  const exitX = ux === 0 ? Infinity : (Math.sign(ux) * atom.halfWidth - dx) / ux;
  const exitY = uy === 0 ? Infinity : (Math.sign(uy) * atom.halfHeight - dy) / uy;
  return Math.min(exitX, exitY);
}

function ringSide(neighbors, points, a, b) {
  const queue = [[a]];
  const visited = new Set([a]);
  for (const path of queue) {
    if (path.length >= 7) continue;
    for (const next of neighbors.get(path.at(-1)) ?? []) {
      if (path.length === 1 && next === b || visited.has(next)) continue;
      if (next === b) {
        const from = points.get(a);
        const to = points.get(b);
        const interior = path.slice(1).reduce((sum, id) => {
          const point = points.get(id);
          return sum + (to.x - from.x) * (point.y - from.y) - (to.y - from.y) * (point.x - from.x);
        }, 0);
        return Math.sign(interior);
      }
      visited.add(next);
      queue.push([...path, next]);
    }
  }
  return 0;
}

function skeletalBondStrokes(from, to, order, side, scale) {
  if (order <= .025) return [];
  const dx = to.x - from.x;
  const dy = to.y - from.y;
  const length = Math.hypot(dx, dy);
  if (length < .1) return [];
  const ux = dx / length;
  const uy = dy / length;
  const strokes = [];
  function stroke(offset, opacity, dashed = false, shorten = false) {
    if (opacity <= .01) return;
    const start = { x: from.x - uy * offset, y: from.y + ux * offset };
    const end = { x: to.x - uy * offset, y: to.y + ux * offset };
    const inset = shorten ? Math.min(length * .14, 4.1 * scale) : 0;
    const trimStart = Math.min(length * .44, labelClearance(from, start, ux, uy) + inset);
    const trimEnd = Math.min(length * .44, labelClearance(to, end, -ux, -uy) + inset);
    strokes.push({ a: { x: start.x + ux * trimStart, y: start.y + uy * trimStart },
      b: { x: end.x - ux * trimEnd, y: end.y - uy * trimEnd }, opacity, dashed });
  }
  if (order < 1) {
    const solid = intervalProgress(order, .76, 1);
    const opacity = .18 + .82 * order;
    stroke(0, opacity * (1 - solid), true);
    stroke(0, opacity * solid);
    return strokes;
  }
  const secondary = intervalProgress(order, 1, 1.5);
  const solid = intervalProgress(order, 1.5, 2);
  const centered = !side && (from.text && to.text || order > 2);
  const spacing = (centered ? 2.45 : 4.1) * scale * secondary;
  stroke(centered ? -spacing : 0, 1);
  stroke(spacing * (side || 1), secondary * (1 - solid), true, !centered);
  stroke(spacing * (side || 1), secondary * solid, false, !centered);
  stroke(0, Math.max(0, order - 2));
  return strokes;
}

function bendImplicitCarbons(scene, points) {
  const neighbors = new Map();
  for (const { a, b, start, end } of scene.bonds) {
    if (start < .9 || end < .9) continue;
    for (const [key, other] of [[a, b], [b, a]]) {
      if (!neighbors.has(key)) neighbors.set(key, []);
      neighbors.get(key).push({ other, single: start === 1 && end === 1 });
    }
  }
  for (const [id, pair] of neighbors) {
    const point = points.get(id);
    if (point.element !== "C" || point.text || pair.length !== 2 || !pair.every(bond => bond.single)) continue;
    const a = scene.positions.get(pair[0].other);
    const b = scene.positions.get(pair[1].other);
    const cross = (a.x - point.x) * (b.y - point.y) - (a.y - point.y) * (b.x - point.x);
    const length = Math.hypot(b.x - a.x, b.y - a.y);
    if (length === 0 || Math.abs(cross) / length > 1.6 * scene.scale) continue;
    const bend = 4.5 * scene.scale;
    point.x += (a.y - b.y) * bend / length;
    point.y += (b.x - a.x) * bend / length;
  }
}

function strokeBacking(path, color, width) {
  ctx.strokeStyle = color;
  ctx.lineWidth = width;
  ctx.lineCap = ctx.lineJoin = "round";
  ctx.stroke(path);
}

function drawSkeletalBacking(scene, points, { members, paper }) {
  const path = new Path2D();
  for (const { a, b, order } of scene.bonds) {
    if (order < .5 || !members.has(a) || !members.has(b)) continue;
    const from = points.get(a), to = points.get(b);
    path.moveTo(from.x, from.y);
    path.lineTo(to.x, to.y);
  }
  ctx.save();
  strokeBacking(path, paper, Math.max(5, 7.5 * scene.scale));
  ctx.restore();
}

function drawSkeletal(scene, highlights = []) {
  const { scale, selected, before, after, bonds, positions, ratio } = scene;
  const alpha = ctx.globalAlpha;
  const fontSize = Math.max(9, Math.min(27, 11.5 * scale));
  ctx.font = "750 " + fontSize + "px system-ui, sans-serif";
  const points = new Map();
  const connected = new Set(bonds.filter(bond => bond.order > .025).flatMap(({ a, b }) => [a, b]));
  for (const [id, atom] of positions) {
    const text = selected.notation?.labels?.[id] ?? (atom.element === "C" && connected.has(id) ? "" : atom.element);
    points.set(id, { ...atom, text,
      halfWidth: ctx.measureText(text).width / 2 + 1.7 * scale,
      halfHeight: fontSize * .49 + 1.3 * scale });
  }
  bendImplicitCarbons(scene, points);
  for (const highlight of highlights) drawSkeletalBacking(scene, points, highlight);
  const overrides = frame => new Map((frame.notation?.orders ?? []).map(([a, b, order]) => [bondKey(a, b), order]));
  const startOrders = overrides(before);
  const endOrders = overrides(after);
  const neighbors = new Map([...positions.keys()].map(id => [id, []]));
  for (const { a, b, start, end } of bonds) {
    if (start < .9 || end < .9) continue;
    neighbors.get(a).push(b);
    neighbors.get(b).push(a);
  }
  ctx.save();
  ctx.shadowColor = "#302b2217";
  ctx.shadowOffsetY = Math.max(.7, scale);
  for (const { a, b, start, end } of bonds) {
    const key = bondKey(a, b);
    const order = lerp(startOrders.get(key) ?? start, endOrders.get(key) ?? end, ratio);
    const from = points.get(a);
    const to = points.get(b);
    ctx.globalAlpha = alpha * Math.min(from.opacity ?? 1, to.opacity ?? 1);
    if (drawReactivityBond(scene, a, b, from, to, moleculeBondColor(from, to), Math.max(1.2, 1.85 * scale), "labels")) continue;
    const side = order > 1 && order <= 2 ? ringSide(neighbors, points, a, b) : 0;
    for (const stroke of skeletalBondStrokes(from, to, order, side, scale)) {
      ctx.globalAlpha = alpha * stroke.opacity * Math.min(from.opacity ?? 1, to.opacity ?? 1);
      ctx.lineCap = stroke.dashed ? "round" : "butt";
      ctx.setLineDash(stroke.dashed ? [2.3 * scale, 3.2 * scale] : []);
      line(stroke.a.x, stroke.a.y, stroke.b.x, stroke.b.y, moleculeBondColor(from, to), Math.max(1.2, 1.85 * scale));
    }
  }
  ctx.globalAlpha = alpha;
  ctx.setLineDash([]);
  for (const [id, atom] of points) {
    const opacity = atom.opacity ?? 1;
    if (opacity <= .002) continue;
    ctx.globalAlpha = alpha * opacity;
    const cue = scene.reactivity?.sites.get(id);
    if (cue && atomCharge(selected, id) === cue.sign) {
      drawChargeGlow(atom.x, atom.y, fontSize * .84, cue.kind === "acceptor" ? "#85bbf3" : "#ffb350", cue.amount);
    }
    if (atom.text) {
      const color = atom.protein && atom.element !== "H" ? "#626260" : ink[atom.element] || "#454745";
      label(atom.text, atom.x, atom.y + .3, color, fontSize, "center", 750);
    }
    const r = atom.text ? Math.max(atom.halfWidth, atom.halfHeight) : Math.max(4, 4 * scale);
    if (opacity > .15) atomHitAreas.push({ id, x: atom.x, y: atom.y, r, element: atom.element, description: atomDescription(scene, id, atom) });
  }
  ctx.restore();
}

function stableFragments(step) {
  if (fallbackShapes.has(step)) return fallbackShapes.get(step);
  const first = step.frames[0];
  const last = step.frames.at(-1);
  const lastBonds = new Set(last.bonds.map(([a, b]) => bondKey(a, b)));
  const adjacent = new Map(Object.keys(first.atoms).map(id => [id, []]));
  for (const [a, b] of first.bonds) {
    if (!lastBonds.has(bondKey(a, b))) continue;
    adjacent.get(a).push(b);
    adjacent.get(b).push(a);
  }
  const left = new Set(adjacent.keys());
  const fragments = [];
  for (const start of left) {
    left.delete(start);
    const members = [start];
    for (const id of members) {
      for (const neighbor of adjacent.get(id)) if (left.delete(neighbor)) members.push(neighbor);
    }
    const element = first.atoms[start][0];
    const single = members.length === 1;
    const group = step.coupling?.groups.find(item => members.some(id => item.prefixes.some(prefix => id.startsWith(prefix))));
    const phosphorus = members.find(id => first.atoms[id][0] === "P");
    const phosphate = phosphorus && members.every(id => id === phosphorus || first.atoms[id][0] === "O");
    const circle = single || phosphate;
    const trace = members.filter(id => first.atoms[id][0] !== "H");
    fragments.push({ members, center: phosphate ? [phosphorus] : members,
      element: circle ? (phosphate ? "P" : element) : "C", shape: circle ? "circle" : "backbone",
      trace: trace.length ? trace : members,
      size: circle ? (phosphate ? 10.5 : (atoms[element] ?? atoms.C)[1] + 2) : 4.7,
      label: phosphate ? "P" : single ? element : "",
      name: phosphate ? "Phosphate group" : single ? elementNames[element] : group?.label || "Molecular fragment" });
  }
  fallbackShapes.set(step, fragments);
  return fragments;
}

function regularVertices(sides, rotation = -Math.PI / 2) {
  return Array.from({ length: sides }, (_, i) => {
    const angle = rotation + i * 2 * Math.PI / sides;
    return [Math.cos(angle), Math.sin(angle)];
  });
}

function centerPolygon(vertices) {
  let area = 0;
  let cx = 0;
  let cy = 0;
  vertices.forEach(([x, y], i) => {
    const [u, v] = vertices[(i + 1) % vertices.length];
    const cross = x * v - u * y;
    area += cross;
    cx += (x + u) * cross;
    cy += (y + v) * cross;
  });
  return vertices.map(([x, y]) => [x - cx / (3 * area), y - cy / (3 * area)]);
}

// The adenine silhouette is a regular pentagon and hexagon sharing one side.
const pentagonWidth = Math.cos(Math.PI / 10);
const pentagonShoulder = .5 + Math.sin(Math.PI / 10);
const hexagonWidth = Math.sqrt(3) / 2;
const glyphVertices = {
  triangle: regularVertices(3),
  diamond: regularVertices(4),
  pentagon: regularVertices(5),
  hexagon: regularVertices(6, 0),
  fused: centerPolygon([
    [0, -.5], [-pentagonWidth, -pentagonShoulder], [-pentagonWidth - Math.sin(Math.PI / 5), 0],
    [-pentagonWidth, pentagonShoulder], [0, .5], [hexagonWidth, 1], [hexagonWidth * 2, .5],
    [hexagonWidth * 2, -.5], [hexagonWidth, -1],
  ]).map(([x, y]) => [.78 * x, .78 * y]),
  fork: [[-.125, -1], [.125, -1], [.125, -.08], [.91, .36], [.785, .58], [0, .14],
    [-.785, .58], [-.91, .36], [-.125, -.08]],
};
const glyphPorts = { ...glyphVertices, fork: [[0, -1], [-.848, .47], [.848, .47]] };
const glyphShapes = new Set([...Object.keys(glyphVertices), "circle", "pill", "backbone"]);
const fusedHexagonCenter = (glyphVertices.fused[0][0] + glyphVertices.fused[6][0]) / 2;

function glyphPath(shape, x, y, radius) {
  const path = new Path2D();
  if (shape === "circle") {
    path.arc(x, y, radius, 0, Math.PI * 2);
  } else if (shape === "pill") {
    path.roundRect(x - 1.36 * radius, y - .71 * radius, 2.72 * radius, 1.42 * radius, .4 * radius);
  } else {
    glyphVertices[shape].forEach(([dx, dy], i) => {
      const px = x + dx * radius;
      const py = y + dy * radius;
      if (i === 0) path.moveTo(px, py);
      else path.lineTo(px, py);
    });
  }
  path.closePath();
  return path;
}

function mixWithPaper(hex, paperMix) {
  const channels = [1, 3, 5].map((index, i) =>
    Math.round(lerp(parseInt(hex.slice(index, index + 2), 16), [251, 248, 241][i], paperMix)));
  return "rgb(" + channels.join(", ") + ")";
}

const paperGrainLevels = { surface: .52, cut: 1.15 };
const grainTiles = new Map();
const paperPatterns = new Map();

function cardstockTile(stock) {
  if (grainTiles.has(stock)) return grainTiles.get(stock);
  const tile = document.createElement("canvas");
  const size = tile.width = tile.height = 160;
  const strength = paperGrainLevels[stock];
  const paint = tile.getContext("2d");
  const pixels = paint.createImageData(size, size);
  let seed = 19477;
  function random() {
    seed = (Math.imul(1664525, seed) + 1013904223) >>> 0;
    return seed / 4294967296;
  }
  const cells = 10;
  const pulp = Array.from({ length: cells * cells }, () => random() - .5);
  const cell = (x, y) => pulp[(y % cells) * cells + x % cells];
  for (let y = 0; y < size; y += 1) {
    for (let x = 0; x < size; x += 1) {
      const u = x * cells / size, v = y * cells / size;
      const ix = Math.floor(u), iy = Math.floor(v);
      const across = ease(u - ix), down = ease(v - iy);
      const mottling = lerp(lerp(cell(ix, iy), cell(ix + 1, iy), across),
        lerp(cell(ix, iy + 1), cell(ix + 1, iy + 1), across), down);
      const grain = (random() - .5) * .62 + mottling * .48;
      const i = (y * size + x) * 4;
      const shade = grain < 0 ? 45 : 255;
      pixels.data[i] = pixels.data[i + 1] = pixels.data[i + 2] = shade;
      pixels.data[i + 3] = Math.abs(grain) * 35 * strength;
    }
  }
  paint.putImageData(pixels, 0, 0);
  paint.lineCap = "round";
  for (let i = 0; i < 220; i += 1) {
    const x = 5 + random() * (size - 10), y = 5 + random() * (size - 10);
    const length = 1.2 + random() * 3.6;
    const angle = random() * Math.PI;
    paint.strokeStyle = random() < .65 ? "#413325" : "#fffcf0";
    paint.globalAlpha = (.025 + random() * .038) * strength;
    paint.lineWidth = .42 + random() * .26;
    paint.beginPath();
    paint.moveTo(x, y);
    paint.lineTo(x + Math.cos(angle) * length, y + Math.sin(angle) * length);
    paint.stroke();
  }
  grainTiles.set(stock, tile);
  return tile;
}

function cardstockGrain(stock = "cut") {
  if (!paperPatterns.has(stock)) paperPatterns.set(stock, ctx.createPattern(cardstockTile(stock), "repeat"));
  return paperPatterns.get(stock);
}

function drawLettering(text, x, y, room, size, color, scale, inset = true) {
  ctx.font = "700 " + size + "px system-ui, sans-serif";
  size *= Math.min(1, room / ctx.measureText(text).width);
  ctx.font = "700 " + size + "px system-ui, sans-serif";
  ctx.textAlign = "left";
  ctx.textBaseline = "alphabetic";
  const { actualBoundingBoxLeft: l, actualBoundingBoxRight: r,
    actualBoundingBoxAscent: a, actualBoundingBoxDescent: d } = ctx.measureText(text);
  const left = x + (l - r) / 2;
  const baseline = y + (a - d) / 2;
  if (inset) {
    ctx.fillStyle = "#fffaf189";
    ctx.fillText(text, left, baseline + Math.max(.55, .7 * scale));
  }
  ctx.fillStyle = inset ? color + "df" : color;
  ctx.fillText(text, left, baseline);
}

function paintOutline(path, { color, radius }, rule = "nonzero") {
  ctx.save();
  ctx.fillStyle = ctx.strokeStyle = color;
  ctx.lineWidth = 2 * radius;
  ctx.lineJoin = "round";
  ctx.setLineDash([]);
  ctx.fill(path, rule);
  ctx.stroke(path);
  ctx.restore();
}

function paintCardstock(path, base, scale, rule = "nonzero", outline, paperMix = .5) {
  if (outline) {
    paintOutline(path, outline, rule);
    return;
  }
  ctx.save();
  ctx.shadowColor = "#30291e45";
  ctx.shadowOffsetX = .25 * scale;
  ctx.shadowOffsetY = Math.max(1, 1.55 * scale);
  ctx.shadowBlur = Math.max(1.3, 2.2 * scale);
  ctx.fillStyle = mixWithPaper(base, paperMix);
  ctx.fill(path, rule);
  ctx.shadowColor = "transparent";
  ctx.fillStyle = cardstockGrain();
  ctx.fill(path, rule);
  ctx.restore();
}

function ringCollapse(spec, scene) {
  const frames = scene.step.frames;
  for (const ring of spec.collapsedRings ?? []) {
    const frame = frames[ring.frame];
    const amount = frame === scene.before ? 1 - scene.ratio : frame === scene.after ? scene.ratio : 0;
    if (amount > .001) return { ...ring, amount };
  }
  const sides = spec.shape === "hexagon" ? 6 : spec.shape === "pentagon" ? 5 : 0;
  if (sides && spec.element === "O" && spec.center.length === sides && typeof spec.label === "string") {
    return { atoms: spec.center, amount: 1, label: spec.label, hide: [] };
  }
  return null;
}

function ringFace(collapse, scene) {
  const points = collapse.atoms.map(id => scene.positions.get(id));
  const x = points.reduce((sum, p) => sum + p.x, 0) / points.length;
  const y = points.reduce((sum, p) => sum + p.y, 0) / points.length;
  const expansion = 1 + .18 * collapse.amount;
  const project = point => ({ x: x + (point.x - x) * expansion, y: y + (point.y - y) * expansion });
  return { x, y, project, points: points.map(project) };
}

function drawRingFace(glyph, scene, base, color, outline) {
  const { collapse, face, spec } = glyph;
  const { x, y, points } = face;
  const path = new Path2D();
  for (const size of [1, 1 - collapse.amount]) {
    if (size === 0) continue;
    points.forEach((point, i) => {
      const px = lerp(x, point.x, size);
      const py = lerp(y, point.y, size);
      if (i === 0) path.moveTo(px, py);
      else path.lineTo(px, py);
    });
    path.closePath();
  }
  paintCardstock(path, base, scene.scale, "evenodd", outline);
  if (outline) return;
  ctx.save();
  ctx.globalAlpha *= intervalProgress(collapse.amount, .62, .95);
  const radius = Math.min(...points.map(point => Math.hypot(point.x - x, point.y - y)));
  drawLettering(collapse.label, x, y, radius * 1.52, Math.min(radius * .67, 16 * scene.scale), color, scene.scale);
  ctx.restore();
  if (collapse.amount > .5) {
    atomHitAreas.push({ id: spec.center[0], x, y, r: radius, element: spec.element, description: collapse.label });
  }
}

function drawGlyph(glyph, scale, outline) {
  const { x, y, radius, spec, text, protein, proton } = glyph;
  if (glyph.opacity <= .001) return;
  const base = protein ? "#898985" : (atoms[spec.element] ?? atoms.C)[0];
  const color = protein ? "#525350" : ink[spec.element] || "#454745";
  ctx.save();
  ctx.globalAlpha *= glyph.opacity;
  paintCardstock(glyphPath(spec.shape, x, y, radius), base, scale, "nonzero", outline);
  if (!outline && text && radius >= 4.1) {
    // The six-membered ring is just to the right of the fused silhouette's centroid.
    const fused = spec.shape === "fused";
    const room = radius * (fused ? .96 : spec.shape === "pill" ? 2.19 : 1.55);
    const size = proton ? radius * 1.73 : Math.min((fused ? 12.5 : 16) * scale, radius * (text.length === 1 ? .91 : .61));
    drawLettering(text, x + (fused ? fusedHexagonCenter * radius : 0), y, room, size, color, scale,
      !proton && !/[⁺⁻]$/u.test(text));
  }
  ctx.restore();
  const r = radius * (spec.shape === "pill" || spec.shape === "fused" ? 1.3 : 1);
  if (!outline && glyph.opacity > .15) {
    atomHitAreas.push({ id: spec.center[0], x, y, r, element: spec.element, description: spec.name || text || "Molecular fragment" });
  }
}

function cardstockStrip(path, from, to, radius) {
  const length = Math.hypot(to.x - from.x, to.y - from.y);
  if (length < .01) return null;
  const nx = (from.y - to.y) / length * radius;
  const ny = (to.x - from.x) / length * radius;
  path.moveTo(from.x - nx, from.y - ny);
  path.lineTo(to.x - nx, to.y - ny);
  path.lineTo(to.x + nx, to.y + ny);
  path.lineTo(from.x + nx, from.y + ny);
  path.closePath();
  return { nx, ny };
}

function drawBondOutline(from, to, radius, dash, outline) {
  const path = new Path2D();
  if (!dash) {
    cardstockStrip(path, from, to, radius);
  } else {
    const length = Math.hypot(to.x - from.x, to.y - from.y);
    const [on, gap] = dash;
    for (let distance = 0; distance < length; distance += on + gap) {
      const start = blendPoint(from, to, distance / length);
      const end = blendPoint(from, to, Math.min(length, distance + on) / length);
      cardstockStrip(path, start, end, radius);
      for (const { x, y } of [start, end]) {
        path.moveTo(x + radius, y);
        path.arc(x, y, radius, 0, Math.PI * 2);
        path.closePath();
      }
    }
  }
  paintOutline(path, outline);
}

function engraveDoubleBond({ from, to, nx, ny, order }, scale, color) {
  ctx.save();
  ctx.globalAlpha *= .62 * Math.min(1, order - 1);
  for (const side of [-.34, .34]) {
    line(lerp(from.x, to.x, .25) + nx * side, lerp(from.y, to.y, .25) + ny * side,
      lerp(from.x, to.x, .75) + nx * side, lerp(from.y, to.y, .75) + ny * side, color, Math.max(.55, .85 * scale));
  }
  ctx.restore();
}

function drawBackbone(glyph, scene, outline) {
  const { positions, bonds, scale } = scene;
  const { spec, protein, radius, collapse } = glyph;
  const faceBase = protein ? "#898985" : (atoms[spec.element] ?? atoms.C)[0];
  const faceInk = protein ? "#62625c" : (ink[spec.element] || "#535554");
  const detail = 1 - (collapse?.amount ?? 0);
  if (detail <= .001) {
    drawRingFace(glyph, scene, faceBase, faceInk, outline);
    return;
  }
  const trace = new Set(spec.trace);
  const layers = new Map();
  const layerFor = element => {
    if (!layers.has(element)) layers.set(element, { path: new Path2D(), doubleBonds: [] });
    return layers.get(element);
  };
  ctx.save();
  const opacity = ctx.globalAlpha * detail * glyph.opacity;
  ctx.globalAlpha = opacity;
  for (const id of trace) {
    const atom = positions.get(id);
    const { x, y, element } = atom;
    const { path } = layerFor(element);
    path.moveTo(x + radius, y);
    path.arc(x, y, radius, 0, Math.PI * 2);
    path.closePath();
    if (!outline && detail > .15) {
      const description = Object.hasOwn(scene.step.atomNames ?? {}, id)
        ? atomDescription(scene, id, atom) : spec.name || atomDescription(scene, id, atom);
      atomHitAreas.push({ id, x, y, r: radius, element,
        description: element === "O" ? oxygenDescription(scene, id, atom) : description });
    }
  }
  for (const { a, b, order } of bonds) {
    if (!trace.has(a) || !trace.has(b) || order <= .025) continue;
    const from = positions.get(a);
    const to = positions.get(b);
    if (order < .78) {
      drawBond(from, to, order, moleculeBondColor(from, to), scale, 1.85, outline);
      continue;
    }
    // Extend the substituent's cardstock underneath the carbon joint.
    const element = from.element === "C" ? to.element : from.element;
    const { path, doubleBonds } = layerFor(element);
    const normal = cardstockStrip(path, from, to, radius);
    if (normal && order > 1.025) doubleBonds.push({ from, to, ...normal, order });
  }
  const ordered = [...layers].sort(([a], [b]) => Number(a === "C") - Number(b === "C"));
  for (const [element, { path, doubleBonds }] of ordered) {
    const base = protein && element === "C" ? "#898985" : (atoms[element] ?? atoms.C)[0];
    const color = ink[element] || "#535554";
    ctx.globalAlpha = opacity;
    paintCardstock(path, base, scale, "nonzero", outline);
    if (!outline) for (const bond of doubleBonds) engraveDoubleBond(bond, scale, color);
  }
  ctx.restore();
  if (collapse) drawRingFace(glyph, scene, faceBase, faceInk, outline);
}

function polygonPort(glyph, atomId, scene) {
  if (glyph.spec.shape === "backbone" || glyph.collapse) {
    const atom = scene.positions.get(atomId);
    if (!glyph.collapse) return atom;
    let ringVertex = glyph.collapse.ports?.[atomId] ?? atomId;
    if (!glyph.collapse.atoms.includes(ringVertex)) {
      const visited = new Set([atomId]);
      const members = new Set(glyph.spec.members);
      for (const id of visited) {
        if (glyph.collapse.atoms.includes(id)) { ringVertex = id; break; }
        for (const { a, b, order } of scene.bonds) {
          const next = a === id ? b : b === id ? a : null;
          if (order > .45 && members.has(next)) visited.add(next);
        }
      }
    }
    const projected = glyph.face.project(scene.positions.get(ringVertex));
    return { x: lerp(atom.x, projected.x, glyph.collapse.amount), y: lerp(atom.y, projected.y, glyph.collapse.amount) };
  }
  const vertices = glyphPorts[glyph.spec.shape];
  if (!vertices) return null;
  const indexed = glyph.spec.ports?.[atomId];
  // An atom has one attachment point on its glyph. A moving partner cannot change it.
  const reference = scene.step.frames[0].atoms;
  const [, x, y] = reference[atomId];
  const dx = x - glyph.spec.center.reduce((sum, id) => sum + reference[id][1], 0) / glyph.spec.center.length;
  const dy = y - glyph.spec.center.reduce((sum, id) => sum + reference[id][2], 0) / glyph.spec.center.length;
  const best = vertices[indexed] ?? vertices.reduce((nearest, point) =>
    point[0] * dx + point[1] * dy > nearest[0] * dx + nearest[1] * dy ? point : nearest);
  return { x: glyph.x + glyph.radius * best[0], y: glyph.y + glyph.radius * best[1] };
}

function roundPort(glyph, aim) {
  const dx = aim.x - glyph.x;
  const dy = aim.y - glyph.y;
  const length = Math.hypot(dx, dy) || 1;
  const rim = glyph.spec.shape === "pill" ? .82 * glyph.radius : glyph.radius;
  return { x: glyph.x + rim * dx / length, y: glyph.y + rim * dy / length };
}

function blendPoint(from, to, amount) {
  return { x: lerp(from.x, to.x, amount), y: lerp(from.y, to.y, amount) };
}

function oxygenTabs(scene, glyphs, owners) {
  const tabs = new Map();
  for (const { a, b, start, end, order } of scene.bonds) {
    const [carbon, oxygen] = scene.positions.get(a).element === "O" ? [b, a] : [a, b];
    const atom = scene.positions.get(oxygen);
    const root = scene.positions.get(carbon);
    if (root.element !== "C" || atom.element !== "O" || order <= .025) continue;
    const body = glyphs[owners.get(carbon)];
    const tip = glyphs[owners.get(oxygen)];
    if (body.spec.shape !== "backbone" || body === tip || tip.spec.shape !== "circle") continue;
    const phosphate = tip.spec.element === "P";
    if (!phosphate && tip.spec.center[0] !== oxygen) continue;
    const presence = lerp(Math.min(1, start), Math.min(1, end), scene.ratio);
    const attached = intervalProgress(presence, .14, .9);
    const amount = attached * (1 - (body.collapse?.amount ?? 0));
    if (amount <= .001 || (tabs.get(oxygen)?.amount ?? 0) >= amount) continue;
    tabs.set(oxygen, { carbon, from: root, to: blendPoint(root, atom, .68 + .32 * attached), port: atom,
      radius: body.radius, amount, opacity: amount * tip.opacity, order, tip, phosphate });
  }
  return tabs;
}

function drawOxygenTab(id, tab, scene, outline) {
  const { from, to, radius, order, opacity } = tab;
  if (opacity < .001) return;
  const path = new Path2D();
  const normal = cardstockStrip(path, from, to, radius);
  if (!normal) return;
  path.moveTo(to.x + radius, to.y);
  path.arc(to.x, to.y, radius, 0, Math.PI * 2);
  path.closePath();
  ctx.save();
  ctx.globalAlpha *= opacity;
  paintCardstock(path, atoms.O[0], scene.scale, "nonzero", outline);
  if (!outline && order > 1.025) engraveDoubleBond({ from, to, ...normal, order }, scene.scale, ink.O);
  ctx.restore();
  if (!outline && opacity > .15) {
    const description = oxygenDescription(scene, id, scene.positions.get(id));
    atomHitAreas.push({ id, x: to.x, y: to.y, r: radius, element: "O", description });
  }
}

function drawGlyphLink(a, b, atomA, atomB, order, scene, outline) {
  const aTab = scene.oxygenTabs?.get(atomA);
  const bTab = scene.oxygenTabs?.get(atomB);
  const joint = aTab?.carbon === atomB ? aTab : bTab?.carbon === atomA ? bTab : null;
  const alpha = Math.min(a.opacity, b.opacity) * (1 - (joint?.amount ?? 0));
  if (alpha < .001) return;
  const aVertex = polygonPort(a, atomA, scene);
  const bVertex = polygonPort(b, atomB, scene);
  const aPort = aVertex ?? roundPort(a, bVertex ?? b);
  const bPort = bVertex ?? roundPort(b, aVertex ?? a);
  const from = aTab && !joint ? blendPoint(aPort, aTab.port, aTab.amount) : aPort;
  const to = bTab && !joint ? blendPoint(bPort, bTab.port, bTab.amount) : bPort;
  const source = a.spec.shape === "backbone" ? aVertex : a;
  const target = b.spec.shape === "backbone" ? bVertex : b;
  if ((to.x - from.x) * (target.x - source.x) + (to.y - from.y) * (target.y - source.y) <= 0) return;
  const key = bondKey(atomA, atomB);
  if (!outline && scene.electronLinks.has(key)) {
    const dx = to.x - from.x;
    const dy = to.y - from.y;
    scene.electronPorts.set(key, { ...blendPoint(from, to, .5), key,
      span: Math.hypot(dx, dy) + 1.2 * scene.scale, angle: Math.atan2(dy, dx) });
    const replacement = scene.electronBonds.get(key);
    if (replacement && !replacement.pi) return;
    if (replacement) order = Math.min(1, order);
  }
  const strip = a.spec.shape === "backbone" || b.spec.shape === "backbone";
  ctx.save();
  ctx.globalAlpha *= alpha;
  const color = moleculeBondColor(a, b);
  if (outline || !drawReactivityBond(scene, atomA, atomB, from, to, color, Math.max(1.4, 1.85 * scene.scale))) {
    drawBond(from, to, strip ? order : Math.min(1, order), color, scene.scale, 1.85, outline);
  }
  ctx.restore();
}

function shapeLayout(visuals) {
  return visuals?.shapes ?? visuals?.groups ?? visuals?.molecules;
}

function sceneGlyphs(scene, view) {
  if (view === "shapes") return scene.glyphs ?? shapeLayout(scene.selected.visuals) ?? shapeLayout(scene.step.visuals);
}

function drawMoleculeShapes(scene, highlights = [], electronFlow = []) {
  const { step, scale, positions, frameIndex, bonds } = scene;
  const specs = sceneGlyphs(scene, "shapes") ?? stableFragments(step);
  const electronBonds = electronBondReplacements(electronFlow);
  const electronLinks = new Set(electronFlow.flatMap(({ source, target }) => [source.key, target.key]).filter(Boolean));
  const electronPorts = new Map();
  if (electronLinks.size) scene.electronPorts = electronPorts;
  const owners = new Map();
  const visibility = new Map();
  const collapses = specs.map(spec => ringCollapse(spec, scene));
  for (const collapse of collapses) {
    if (!collapse) continue;
    for (const id of collapse.hide) visibility.set(id, 1 - collapse.amount);
  }
  const glyphs = specs.map((spec, index) => {
    spec.members.forEach(id => owners.set(id, index));
    const center = spec.center.map(id => positions.get(id));
    const shape = Array.isArray(spec.shape) ? spec.shape[frameIndex] : spec.shape;
    const collapse = collapses[index];
    const proton = spec.element === "H" && spec.members.length === 1 && atomCharge(scene.selected, spec.members[0]) === "+";
    const text = Array.isArray(spec.label) ? spec.label[frameIndex] : spec.label;
    return { spec: { ...spec, shape }, text: proton ? "+" : text, proton,
      collapse, face: collapse ? ringFace(collapse, scene) : null,
      opacity: spec.members.reduce((amount, id) => Math.min(amount, visibility.get(id) ?? 1, positions.get(id).opacity ?? 1), 1),
      radius: proton ? protonRadius(scale) : spec.size * scale, protein: center.every(atom => atom.protein),
      x: center.reduce((sum, atom) => sum + atom.x, 0) / center.length,
      y: center.reduce((sum, atom) => sum + atom.y, 0) / center.length };
  });
  const tabs = oxygenTabs(scene, glyphs, owners);
  const linkedScene = { ...scene, oxygenTabs: tabs, electronBonds, electronLinks, electronPorts };
  const tabOpacity = new Map();
  for (const tab of tabs.values()) {
    if (!tab.phosphate) tabOpacity.set(tab.tip, (tabOpacity.get(tab.tip) ?? 1) * (1 - tab.amount));
  }
  // Paint the same silhouettes with a round, fixed-width stroke beneath the original artwork.
  function paintPieces(outline, members) {
    const includes = id => !members || members.has(id);
    for (const { a, b, order } of bonds) {
      const from = owners.get(a), to = owners.get(b);
      const key = bondKey(a, b);
      if (from !== to && (order > .025 || electronLinks.has(key) || linkedScene.reactivity?.bonds.has(key))
        && includes(a) && includes(b)) {
        drawGlyphLink(glyphs[from], glyphs[to], a, b, order, linkedScene, outline);
      }
    }
    for (const [id, tab] of tabs) {
      if (!includes(id) || !includes(tab.carbon)) continue;
      if (tab.phosphate && includes(tab.tip.spec.center[0])) {
        const rim = roundPort(tab.tip, tab.to);
        ctx.save();
        ctx.globalAlpha *= tab.opacity;
        drawBond(tab.to, rim, 1, C.bond, scale, 1.85, outline);
        ctx.restore();
      }
      drawOxygenTab(id, tab, scene, outline);
    }
    for (const glyph of glyphs) {
      if (!glyph.spec.members.every(includes)) continue;
      const piece = tabOpacity.has(glyph) ? { ...glyph, opacity: glyph.opacity * tabOpacity.get(glyph) } : glyph;
      if (piece.spec.shape === "backbone" || piece.collapse) drawBackbone(piece, scene, outline);
      else drawGlyph(piece, scale, outline);
    }
  }
  for (const { members, paper } of highlights) paintPieces({ color: paper, radius: 3 }, members);
  if (step.protein) {
    const anchor = positions.get(step.protein.anchor);
    const glyph = glyphs[owners.get(step.protein.anchor)];
    const end = polygonPort(glyph, step.protein.anchor, scene) ?? roundPort(glyph, anchor);
    line(anchor.x, anchor.y, end.x, end.y, "#8a8984", Math.max(1.4, 2.5 * scale));
  }
  paintPieces();
}

const moleculeRenderers = {
  balls: drawBallAndStick,
  skeletal: drawSkeletal,
  shapes: drawMoleculeShapes,
};
