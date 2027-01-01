const donorInk = "#be7130";
const acceptorInk = "#6c9dde";
const electronPaper = { pair: ["#d89529", "#6d3616"], single: ["#892d28", "#682019"] };

// A bond has an axis with no preferred end. Keep the pair's rotation on that axis.
function bondAxis(angle) {
  return angle > Math.PI / 2 ? angle - Math.PI : angle < -Math.PI / 2 ? angle + Math.PI : angle;
}

function electronEndpoint(scene, ids, frame, radius) {
  const from = scene.positions.get(ids[0]);
  if (ids.length === 1 || !from) return from && { ...from, span: 0, angle: 0 };
  const to = scene.positions.get(ids[1]);
  if (!to) return null;
  const angle = Math.atan2(to.y - from.y, to.x - from.x);
  const length = Math.hypot(to.x - from.x, to.y - from.y);
  const cos = Math.cos(angle);
  const sin = Math.sin(angle);
  const key = bondKey(...ids);
  const order = frame.bonds.find(([a, b]) => bondKey(a, b) === key)?.[2];
  const pi = order >= 1.5;
  const rail = pi ? 2.65 * scene.scale : 0;
  const start = ballRadius(from, scene.scale) - radius * .2;
  const end = ballRadius(to, scene.scale) - radius * .2;
  const center = (length + start - end) / 2;
  return { x: from.x + cos * center + sin * rail, y: from.y + sin * center - cos * rail,
    span: Math.max(radius, length - start - end), angle, key, from, to, pi };
}

function activeElectronFlow(scene, showMechanism) {
  const active = [];
  const radius = Math.max(2.6, 3.9 * scene.scale);
  for (const flow of scene.step.electronFlow ?? []) {
    const lead = flow.redox ? .035 : 0;
    if ((!showMechanism && !flow.redox) || scene.progress < flow.start - lead || scene.progress >= flow.end) continue;
    const before = scene.step.frames.findLast(frame => frame.t <= flow.start);
    const after = scene.step.frames.find(frame => frame.t >= flow.end);
    const source = electronEndpoint(scene, flow.from, before, radius);
    const target = electronEndpoint(scene, flow.to, after, radius);
    const acceptor = flow.acceptor && scene.positions.get(flow.acceptor);
    const carrier = flow.via && scene.positions.get(flow.via);
    if (!source || !target || (flow.via && !carrier)) continue;
    const t = Math.max(0, (scene.progress - flow.start) / (flow.end - flow.start));
    const arrival = intervalProgress(t, .77, .99);
    const departure = intervalProgress(t, .05, .29);
    const strength = (lead ? intervalProgress(scene.progress, flow.start - lead, flow.start)
      : intervalProgress(t, .02, .18)) * (1 - intervalProgress(t, .94, 1));
    active.push({ flow, source, target, acceptor, carrier, t, arrival, departure, strength, radius });
  }
  return active;
}

function electronBondReplacements(active) {
  const bonds = new Map();
  for (const { source, target, t, strength } of active) {
    if (strength < .55 || t > .97) continue;
    if (source.key) bonds.set(source.key, source);
    if (target.key) bonds.set(target.key, target);
  }
  return bonds;
}

function markReactiveSite(site, color, scale, amount) {
  const radius = Math.max(5, ballRadius(site, scale) * .86);
  const light = ctx.createRadialGradient(site.x, site.y, 0, site.x, site.y, radius);
  light.addColorStop(0, color + "c2");
  light.addColorStop(.46, color + "8c");
  light.addColorStop(1, color + "00");
  ctx.save();
  ctx.globalAlpha *= amount;
  dot(site.x, site.y, radius, light);
  ctx.restore();
}

function lonePairPosition(site, toward, scale, radius) {
  if (site.key) return site;
  const dx = toward.x - site.x;
  const dy = toward.y - site.y;
  const distance = Math.hypot(dx, dy) || 1;
  const offset = ballRadius(site, scale) + radius * .55;
  return { x: site.x + dx * offset / distance, y: site.y + dy * offset / distance };
}

function drawElectronPacket(point, count, radius, angle, bondLength, shape, scale, alpha, description) {
  const [paper, ink] = count === 1 ? electronPaper.single : electronPaper.pair;
  const lobe = lerp(radius, Math.max(1.6, radius * .54), shape);
  const diameter = count === 1 ? radius * 2 : radius * 3.55;
  const half = lerp(diameter, Math.max(radius * 2, bondLength), shape) / 2;
  const center = Math.max(0, half - lobe);
  const path = new Path2D();
  const waist = lobe * lerp(.42, 1, shape);
  if (center > .01) {
    path.rect(-center, -waist, center * 2, waist * 2);
    path.moveTo(-center + lobe, 0);
    path.arc(-center, 0, lobe, 0, Math.PI * 2);
  }
  path.moveTo(center + lobe, 0);
  path.arc(center, 0, lobe, 0, Math.PI * 2);
  ctx.save();
  ctx.globalAlpha *= alpha;
  ctx.translate(point.x, point.y);
  ctx.rotate(angle);
  paintCardstock(path, paper, scale);
  for (let i = 0; i < count; i += 1) {
    const x = (i - (count - 1) / 2) * half * .92;
    drawLettering("−", x, 0, Math.min(lobe * 1.5, half * .72), lobe * 1.9, ink, scale);
  }
  ctx.restore();
  if (alpha > .45) atomHitAreas.push({ ...point, r: half, description, tooltipColor: paper });
}

function drawElectronFlow(scene, view, active) {
  const showMechanism = ui["show-electron-flow"].checked;
  const { scale } = scene;
  for (const { flow, source, target, acceptor, carrier, t, arrival, departure, strength, radius } of active) {
    if (showMechanism && acceptor && t < .53) {
      const cue = 1 - intervalProgress(t, .19, .53);
      if (!source.key && !atomCharge(scene.selected, flow.from[0])) markReactiveSite(source, donorInk, scale, cue);
      if (!atomCharge(scene.selected, flow.acceptor)) markReactiveSite(acceptor, acceptorInk, scale, cue);
    }
    const expanded = view === "balls";
    const alpha = expanded ? strength : strength * intervalProgress(t, .06, .24);
    if (alpha < .01) continue;
    const travel = intervalProgress(t, .19, .85);
    let point;
    if (carrier) {
      const attached = { x: carrier.x, y: carrier.y + ballRadius(carrier, scale) + radius * .55 };
      point = t < .5 ? blendPoint(source, attached, departure) : blendPoint(attached, target, arrival);
    } else {
      const from = lonePairPosition(source, target, scale, radius);
      const to = lonePairPosition(target, source, scale, radius);
      point = blendPoint(from, to, travel);
      const arch = Math.min(22 * scale, Math.hypot(to.x - from.x, to.y - from.y) * .28);
      point.y -= arch * Math.sin(Math.PI * travel);
    }
    const fromBond = t < .5;
    const anchor = fromBond ? source : target;
    const shape = anchor.key && expanded ? fromBond ? 1 - departure : arrival : 0;
    const description = carrier ? "Hydride’s electron pair · two electrons travel with hydrogen"
      : flow.count === 1 ? "Transferring electron" : "Transferring electron pair";
    drawElectronPacket(point, flow.count, radius, bondAxis(anchor.angle) * shape, anchor.span, shape, scale, alpha, description);
  }
}
