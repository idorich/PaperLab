// Retain the overlay for future iterations. The display settings do not expose it.
const nucleophilicAttackEnabled = false;

function frameBondOrder(frame, key) {
  return frame.bonds.find(([a, b]) => bondKey(a, b) === key)?.[2] ?? 0;
}

function reactivityCues(scene, enabled) {
  if (!enabled) return;
  const { frames, electronFlow = [] } = scene.step;
  const bonds = new Map();
  const sites = new Map();
  function site(id, kind, sign, amount) {
    if (!scene.positions.has(id) || amount <= (sites.get(id)?.amount ?? .001)) return;
    sites.set(id, { kind, sign, amount });
  }
  for (const flow of electronFlow) {
    if (flow.count !== 2 || flow.redox || electronFlow.some(redox => redox.redox &&
      redox.start === flow.start && redox.end === flow.end)) continue;
    const lead = Math.max(0, flow.start - Math.min(.055, (flow.end - flow.start) * .24));
    if (scene.progress < lead || scene.progress >= flow.end) continue;
    const before = frames.findLast(frame => frame.t <= flow.start);
    const after = frames.find(frame => frame.t >= flow.end);
    const ratio = Math.max(0, (scene.progress - flow.start) / (flow.end - flow.start));
    const cueIn = intervalProgress(scene.progress, lead, Math.max(flow.start, (flow.end - flow.start) * .12));
    const cueOut = 1 - intervalProgress(ratio, .71, 1);
    const amount = cueIn * cueOut;

    if (flow.acceptor) {
      const donor = flow.from.find(id => flow.to.includes(id) && id !== flow.acceptor) ?? flow.from[0];
      site(donor, "donor", atomCharge(before, donor) || "δ−", amount);
      site(flow.acceptor, "acceptor", atomCharge(before, flow.acceptor) || "δ+", amount);
    }
    if (ratio <= 0) continue;

    for (const [ids, forming] of [[flow.from, false], [flow.to, true]]) {
      if (ids.length !== 2 || !ids.every(id => scene.positions.has(id))) continue;
      const key = bondKey(...ids);
      const start = frameBondOrder(before, key);
      const end = frameBondOrder(after, key);
      if (forming ? end - start < .15 : start - end < .15) continue;
      const other = forming ? flow.from : flow.to;
      const anchor = ids.find(id => other.includes(id) && id !== flow.acceptor) ?? ids[0];
      const rest = Math.min(start, end);
      const solid = forming ? intervalProgress(ratio, .69, 1) : 1 - intervalProgress(ratio, .02, .37);
      const reach = forming ? intervalProgress(ratio, .02, .69) : 1 - intervalProgress(ratio, .21, .90);
      const color = forming ? intervalProgress(ratio, .02, .27) * (1 - solid)
        : (1 - solid) * (1 - intervalProgress(ratio, .82, .91));
      bonds.set(key, { anchor, rest, solid, reach, color });
      if (!forming && other.length === 1) {
        const leaving = other[0];
        const glow = intervalProgress(ratio, .52, .88) * (1 - intervalProgress(ratio, .88, 1));
        site(leaving, "leaving", atomCharge(after, leaving) || "δ−", glow);
      }
    }
  }
  return { bonds, sites };
}

function drawReactivityBond(scene, a, b, from, to, color, width, clearance = "ports") {
  const cue = scene.reactivity?.bonds.get(bondKey(a, b));
  if (!cue) return false;
  const { scale } = scene;
  const [origin, far] = cue.anchor === a ? [from, to] : [to, from];
  const dx = far.x - origin.x;
  const dy = far.y - origin.y;
  const span = Math.hypot(dx, dy);
  if (span < .1) return true;
  const ux = dx / span, uy = dy / span;
  const spacing = cue.rest > .5 ? 2.65 * scale : 0;
  function inset(point, direction) {
    if (clearance === "balls") return Math.min(span * .47, ballRadius(point, scale));
    if (clearance === "labels") return Math.min(span * .44, labelClearance(point, point, ux * direction, uy * direction));
    return 0;
  }
  const startPad = inset(origin, 1);
  const endPad = inset(far, -1);
  function shift(point, along, side) {
    return { x: point.x + ux * along - uy * side, y: point.y + uy * along + ux * side };
  }
  const start = shift(origin, startPad, spacing);
  const end = shift(far, -endPad, spacing);
  ctx.save();
  ctx.setLineDash([]);
  ctx.lineCap = "round";
  if (spacing) {
    const left = shift(origin, startPad, -spacing);
    const right = shift(far, -endPad, -spacing);
    line(left.x, left.y, right.x, right.y, color, width);
  }
  const alpha = ctx.globalAlpha;
  ctx.globalAlpha = alpha * cue.solid;
  if (cue.solid > .001) line(start.x, start.y, end.x, end.y, color, width);
  if (cue.reach > .001 && cue.color > .001) {
    const tip = blendPoint(start, end, cue.reach);
    ctx.globalAlpha = alpha * cue.color;
    ctx.setLineDash([3.2 * scale, 2.9 * scale]);
    line(start.x, start.y, tip.x, tip.y, donorInk, width * 1.17);
  }
  ctx.restore();
  return true;
}

function drawReactivityLabels(scene, view) {
  if (view === "balls" || !scene.reactivity?.sites.size) return;
  const { scale } = scene;
  for (const [id, cue] of scene.reactivity.sites) {
    if (view === "skeletal" && atomCharge(scene.selected, id) === cue.sign) continue;
    const atom = scene.positions.get(id);
    const size = Math.max(9, 10 * scale);
    const cold = cue.kind === "acceptor";
    const x = atom.x + (cold && view === "skeletal" ? size * .82 : 0);
    const y = atom.y - size;
    const color = cold ? acceptorInk : donorInk;
    drawChargeGlow(x, y, size * .9, cold ? "#85bbf3" : "#ffb350", cue.amount);
    ctx.save();
    ctx.globalAlpha *= cue.amount;
    drawLettering(cue.sign, x, y, size * 1.6, size, color, scale, false);
    ctx.restore();
  }
}
