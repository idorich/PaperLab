const donorInk = "#9e4823";
const acceptorInk = "#294e91";

function electronSite(scene, ids) {
  const a = scene.positions.get(ids[0]);
  if (ids.length === 1 || !a) return a;
  const b = scene.positions.get(ids[1]);
  return b && { x: (a.x + b.x) / 2, y: (a.y + b.y) / 2 };
}

function activeElectronFlow(scene, showMechanism) {
  const active = [];
  for (const flow of scene.step.electronFlow ?? []) {
    if ((!showMechanism && !flow.redox) || scene.progress < flow.start || scene.progress >= flow.end) continue;
    const source = electronSite(scene, flow.from);
    const target = electronSite(scene, flow.to);
    const acceptor = flow.acceptor && scene.positions.get(flow.acceptor);
    const carrier = flow.via && scene.positions.get(flow.via);
    if (!source || !target || flow.via && !carrier) continue;
    const t = (scene.progress - flow.start) / (flow.end - flow.start);
    active.push({ flow, source, target, acceptor, carrier, t });
  }
  return active;
}

function markReactiveSite(scene, site, ids, color, amount) {
  const scale = scene.scale;
  const charge = ids.length === 1 && atomCharge(scene, ids[0]);
  const radius = Math.max(3.4, 4.1 * scale);
  ctx.save();
  ctx.globalAlpha *= amount;
  if (charge) {
    // Accent the site near its upper edge so the charge remains legible.
    const height = Math.max(7, (atoms[site.element]?.[1] ?? 9) * scale);
    dot(site.x, site.y - height, radius * .72, color, "#fff8e8");
  } else {
    dot(site.x, site.y, radius, color, "#fff8e8");
  }
  ctx.restore();
}

function drawElectronPacket(point, count, radius, scale, alpha, description) {
  const { x, y } = point;
  const width = radius * (count === 1 ? 2 : 3.8);
  const path = new Path2D();
  path.roundRect(x - width / 2, y - radius, width, radius * 2, radius);
  ctx.save();
  ctx.globalAlpha *= alpha;
  paintCardstock(path, "#e5a04d", scale);
  for (let i = 0; i < count; i += 1) {
    const center = x + (i - (count - 1) / 2) * radius * 1.55;
    drawLettering("−", center, y, radius * 1.4, radius * 1.7, "#6e351b", scale);
  }
  ctx.restore();
  if (alpha > .45) atomHitAreas.push({ x, y, r: width / 2, description, tooltipColor: "#e5a04d" });
}

function drawElectronFlow(scene) {
  const showMechanism = ui["show-electron-flow"].checked;
  const active = activeElectronFlow(scene, showMechanism);
  const scale = scene.scale;
  const radius = Math.max(4.2, 5.2 * scale);
  for (const { flow, source, target, acceptor, carrier, t } of active) {
    if (showMechanism && acceptor && t < .60) {
      const cue = 1 - intervalProgress(t, .35, .60);
      markReactiveSite(scene, source, flow.from, donorInk, cue);
      markReactiveSite(scene, acceptor, [flow.acceptor], acceptorInk, cue);
    }
    const fade = intervalProgress(t, .08, .24) * (1 - intervalProgress(t, .82, 1));
    if (fade < .01) continue;
    const travel = intervalProgress(t, .17, .96);
    let point;
    if (carrier) {
      // Keep the electron pair alongside its hydrogen until both reach the new C–H bond.
      const attached = { x: carrier.x, y: carrier.y + radius * 2.2 };
      const from = t < .5 ? source : attached;
      const to = t < .5 ? attached : target;
      const phase = t < .5 ? intervalProgress(t, .17, .39) : intervalProgress(t, .65, .96);
      point = blendPoint(from, to, phase);
      if (t > .32 && t < .78) {
        ctx.save();
        ctx.globalAlpha *= fade * .6;
        line(carrier.x, carrier.y, point.x, point.y, donorInk, 1.2);
        ctx.restore();
      }
    } else {
      const curve = Math.min(24 * scale, Math.hypot(target.x - source.x, target.y - source.y) * .24);
      point = blendPoint(source, target, travel);
      point.y -= curve * Math.sin(Math.PI * travel);
    }
    const description = carrier ? "Hydride’s electron pair · two electrons travel with hydrogen"
      : flow.count === 1 ? "Transferring electron" : "Transferring electron pair";
    drawElectronPacket(point, flow.count, radius, scale, fade * (acceptor || carrier ? 1 : .77), description);
  }
}
