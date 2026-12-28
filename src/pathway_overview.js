const overview = {
  open: false, pin: null, hover: null, playing: null, started: null, plan: null,
  geometry: null, plotStages: [], stepButtons: [], pickedStage: null,
};
const mapUI = Object.fromEntries([
  "overview", "overview-title", "overview-toggle", "overview-play", "overview-restart",
  "overview-atp", "overview-nadh", "overview-source", "overview-plot", "overview-options",
  "trace-atom", "trace-note", "trace-sites", "highlight-carriers", "highlight-family",
  "overview-preview", "overview-preview-title", "overview-inspect",
].map(id => [id, byId(id)]));
const mapData = () => state.data === builtIn ? builtIn.overview : null;
const onPhone = () => matchMedia("(max-width: 799px)").matches;
const activeCarbon = () => overview.hover ?? overview.pin;

function configureOverview() {
  const available = Boolean(mapData());
  mapUI["overview-toggle"].hidden = !available;
  mapUI["overview-options"].hidden = !available;
  ui["energy-condition"].querySelector('[value="red-cell"]').hidden = !available;
  overview.pin = overview.hover = overview.pickedStage = null;
  if (!available && overview.open) showOverview(false);
  renderTraceSites();
  updateTrace();
}

function showOverview(open) {
  if (open && !mapData()) return;
  pause();
  stopOverview();
  overview.open = open;
  overview.hover = null;
  document.body.classList.toggle("overview-open", open);
  for (const id of ["overview", "overview-title", "overview-preview"]) mapUI[id].hidden = !open;
  mapUI["overview-toggle"].textContent = open ? "Reaction view" : "Overview";
  mapUI["overview-toggle"].setAttribute("aria-expanded", open);
  ui["energy-condition"].querySelector('[value="cellular"]').hidden = open;
  if (open && ui["energy-condition"].value === "cellular") {
    ui["energy-condition"].value = "red-cell";
    updateEnergyDisplay();
  }
  history.replaceState(null, "", open ? "#overview" : location.href.split("#")[0]);
  layoutOverview();
  syncDisplay();
}

function overviewEnergy(step) {
  const mode = ui["energy-condition"].value;
  if (mode === "biochemical") return step.delta;
  return step.conditions[mode === "cellular" ? "red-cell" : mode].delta;
}

function svgNode(kind, attributes, value) {
  const element = document.createElementNS("http://www.w3.org/2000/svg", kind);
  for (const [name, content] of Object.entries(attributes)) element.setAttribute(name, content);
  if (value !== undefined) element.textContent = value;
  return element;
}

function positionOverlay(element, x, y) {
  element.style.left = `${x}px`;
  element.style.top = `${y}px`;
  return element;
}

function buildStage(stage, index, point, cumulative, mobile, data) {
  const first = data.metabolites[stage[0].metabolite];
  const different = stage[1] && stage[0].metabolite !== stage[1].metabolite;
  const caption = first.label + (different ? " + DHAP" : stage.length > 1 ? " ×2" : "");
  const button = node("button", undefined, "overview-stage");
  button.type = "button";
  const energy = signed(cumulative) + " kJ per mol glucose";
  const fullName = stage.map(copy => data.metabolites[copy.metabolite].name).join(" + ");
  button.title = `${fullName} · ${energy} · Inspect carbons`;
  button.setAttribute("aria-label", button.title);
  button.dataset.family = first.family;
  button.toggleAttribute("data-inspected", overview.pickedStage === index);
  const pointIcon = node("span", undefined, "overview-stage-point");
  if (!mobile) {
    const [shape, phosphates] = first.icon;
    pointIcon.dataset.shape = shape;
    pointIcon.append(node("span", undefined, "overview-stage-silhouette"));
    for (let i = 0; i < phosphates; i += 1) pointIcon.append(node("span", undefined, "overview-stage-phosphate"));
  }
  button.append(pointIcon, node("span", caption, "overview-stage-label"));
  button.addEventListener("click", () => inspectStage(index));
  const tracer = node("span", undefined, "overview-tracer");
  tracer.hidden = true;
  positionOverlay(button, point.x, point.y);
  positionOverlay(tracer, point.x + (mobile ? 26 : 0), point.y - (mobile ? 16 : 24));
  return { button, tracer, stage };
}

function carrierBadge(pair, turns, data) {
  const [from, to] = pair;
  const badge = node("span", undefined, "overview-carrier");
  const action = to === "adp" ? "spent" : "made";
  badge.title = `${turns} ${data.metabolites[to === "adp" ? from : to].label} ${action} per glucose`;
  for (const [index, id] of pair.entries()) {
    if (index) badge.append(node("span", "→"));
    const color = id === "atp" || id === "nadh" ? "warm" : "cool";
    const token = node("span", data.metabolites[id].label,
      "carrier-token" + (mapUI["highlight-carriers"].checked ? ` ${color}` : ""));
    token.classList.toggle("overview-dim", familyDimmed(data.metabolites[id].family));
    badge.append(token);
  }
  badge.append(node("span", `×${turns}`));
  return badge;
}

function familyDimmed(family) {
  const selected = mapUI["highlight-family"].value;
  return Boolean(selected && selected !== family);
}

function layoutOverview() {
  const data = mapData();
  if (!overview.open || !data) return;
  if (onPhone()) stopOverview();
  const plot = mapUI["overview-plot"];
  const width = plot.clientWidth;
  const height = plot.clientHeight;
  const mobile = onPhone();
  const compact = !mobile && width < 1130;
  if (!width || !height) return;
  const mode = ui["energy-condition"].value;
  const source = mode === "chemical" ? state.data.steps[0].conditions.chemical.source
    : mode === "biochemical" ? state.data.sources[0] : state.data.steps[0].conditions["red-cell"].source;
  const reference = mapUI["overview-source"];
  reference.href = source[1];
  reference.textContent = mode === "chemical" ? "Chemical standard" : mode === "biochemical"
    ? "Biochemical standard" : "Red-cell estimates";
  reference.title = source[0];

  const deltas = state.data.steps.map((step, index) => overviewEnergy(step) * data.reactions[index].turns);
  const cumulative = [0];
  for (const delta of deltas) cumulative.push(cumulative.at(-1) + delta);
  const stepSize = Math.max(...cumulative) - Math.min(...cumulative) > 150 ? 50 : 25;
  const min = Math.floor(Math.min(...cumulative) / stepSize) * stepSize;
  const max = Math.ceil(Math.max(...cumulative) / stepSize) * stepSize;
  const fraction = value => (max - value) / (max - min || 1);
  const left = mobile ? 35 : 69;
  const right = mobile ? Math.round(width * .49) : width - 56;
  const top = mobile ? 52 : 61;
  const bottom = mobile ? height - 27 : height - (compact ? 98 : 84);
  const points = cumulative.map((value, index) => ({
    x: lerp(left, right, mobile ? fraction(value) : index / deltas.length),
    y: lerp(top, bottom, mobile ? index / deltas.length : fraction(value)),
  }));
  const svg = svgNode("svg", { viewBox: `0 0 ${width} ${height}`, "aria-hidden": "true" });
  svg.append(svgNode("text", { x: mobile ? 13 : left, y: 21, class: "overview-axis" },
    mobile ? "Cumulative ΔG drops to the right · kJ/mol glucose" : "Cumulative ΔG · kJ/mol glucose"));
  for (let value = min; value <= max; value += stepSize) {
    const label = value === 0 ? "0" : signed(value, 0);
    if (mobile && value !== min && value !== max && value !== 0) continue;
    const across = lerp(left, right, fraction(value));
    const down = lerp(top, bottom, fraction(value));
    svg.append(svgNode("line", mobile
      ? { x1: across, x2: across, y1: top - 8, y2: bottom, stroke: C.grid }
      : { x1: left - 3, x2: right + 17, y1: down, y2: down, stroke: C.grid }));
    svg.append(svgNode("text", mobile
      ? { x: across, y: top - 13, class: "overview-axis", "text-anchor": "middle" }
      : { x: left - 11, y: down + 4, class: "overview-axis", "text-anchor": "end" }, label));
  }
  if (!mobile) {
    svg.append(svgNode("text", { x: (points[0].x + points[5].x) / 2, y: 43, class: "overview-phases", "text-anchor": "middle" }, "ATP investment"));
    svg.append(svgNode("text", { x: (points[5].x + points[10].x) / 2, y: 43, class: "overview-phases", "text-anchor": "middle" }, "Payoff · two trioses"));
  }
  const path = svgNode("polyline", { points: points.map(({ x, y }) => `${x},${y}`).join(" "),
    fill: "none", stroke: "#517267", "stroke-width": 2.4, "stroke-linecap": "round", "stroke-linejoin": "round" });
  svg.append(path);
  const split = points[4];
  const payoff = points[5];
  const bypassX = (split.x + payoff.x) / 2;
  const bypassY = (split.y + payoff.y) / 2;
  const bypass = mobile
    ? `M ${split.x} ${split.y} Q ${Math.max(7, bypassX - 48)} ${bypassY} ${payoff.x} ${payoff.y}`
    : `M ${split.x} ${split.y} Q ${bypassX} ${bypassY + 84} ${payoff.x} ${payoff.y}`;
  svg.append(svgNode("path", { d: bypass, fill: "none", stroke: "#949287", "stroke-width": 1.6,
    "stroke-dasharray": "4 3", "data-g3p-bypass": "" }));
  if (!mobile) svg.append(svgNode("text", { x: bypassX, y: bypassY + 55, class: "overview-axis",
    "text-anchor": "middle" }, "G3P bypasses TPI"));

  overview.stepButtons = data.reactions.map((reaction, index) => {
    const step = state.data.steps[index];
    const a = points[index];
    const b = points[index + 1];
    const x = mobile ? width - 57 : (a.x + b.x) / 2;
    const y = mobile ? (a.y + b.y) / 2 : height - (compact ? 61 : 46);
    const button = node("button", undefined, "button overview-reaction");
    button.type = "button";
    button.title = `${step.enzyme} · ${signed(deltas[index])} kJ/mol glucose`;
    button.setAttribute("aria-label", `Open reaction ${index + 1}, ${button.title}`);
    button.append(node("span", String(index + 1), "overview-number"), node("span", reaction.label));
    button.addEventListener("click", () => openOverviewReaction(index));
    positionOverlay(button, x, y);
    const badgeY = y + (compact && index === 6 ? 43 : 25);
    const badge = reaction.carriers ? positionOverlay(carrierBadge(reaction.carriers, reaction.turns, data), x, badgeY) : null;
    if (reaction.carriers && !mobile) {
      svg.append(svgNode("line", { x1: x, y1: (a.y + b.y) / 2 + 5, x2: x, y2: y - 17,
        stroke: "#aeada1", "stroke-dasharray": "3 4" }));
    }
    return { button, badge };
  });
  const marker = svgNode("circle", { r: 6.5, fill: "#286653", stroke: C.paper, "stroke-width": 2 });
  svg.append(marker);
  overview.geometry = { points, marker, bypass: svg.querySelector("[data-g3p-bypass]") };
  overview.plotStages = data.stages.map((stage, index) => buildStage(stage, index, points[index], cumulative[index], mobile, data));
  for (const { button } of overview.plotStages) button.classList.toggle("overview-dim", Boolean(familyDimmed(button.dataset.family)));
  plot.replaceChildren(svg,
    ...overview.plotStages.flatMap(({ button, tracer }) => [button, tracer]),
    ...overview.stepButtons.flatMap(({ button, badge }) => badge ? [button, badge] : [button]));
  renderOverviewTrace();
  syncOverview();
}

function syncOverview() {
  const data = mapData();
  if (!overview.open || !overview.geometry || !data) return;
  const { points, marker } = overview.geometry;
  const from = points[state.index];
  const to = points[state.index + 1];
  marker.setAttribute("cx", lerp(from.x, to.x, state.progress));
  marker.setAttribute("cy", lerp(from.y, to.y, state.progress));
  for (const [index, { button }] of overview.stepButtons.entries()) {
    if (index === state.index) button.setAttribute("aria-current", "step");
    else button.removeAttribute("aria-current");
  }
  const completed = state.index + Number(state.progress >= 1);
  let spent = 0, made = 0, nadh = 0;
  for (const { carriers, turns } of data.reactions.slice(0, onPhone() ? data.reactions.length : completed)) {
    if (carriers?.[0] === "atp") spent += turns;
    if (carriers?.[1] === "atp") made += turns;
    if (carriers?.[1] === "nadh") nadh += turns;
  }
  const net = made - spent;
  const atpReading = `ATP ${spent} spent · ${made} made · ${signed(net, 0)} net`;
  const nadhReading = `NADH ${nadh} made`;
  if (mapUI["overview-atp"].textContent !== atpReading) mapUI["overview-atp"].textContent = atpReading;
  if (mapUI["overview-nadh"].textContent !== nadhReading) mapUI["overview-nadh"].textContent = nadhReading;
  const step = current();
  const title = `${state.index + 1}. ${step.enzyme}`;
  if (mapUI["overview-preview-title"].textContent !== title) mapUI["overview-preview-title"].textContent = title;
}

function inspectStage(index) {
  stopOverview();
  overview.pickedStage = index;
  const lastStage = mapData().stages.length - 1;
  selectStep(Math.min(index, lastStage - 1));
  if (index === lastStage) seekProgress(1);
  for (const [i, { button }] of overview.plotStages.entries()) button.toggleAttribute("data-inspected", i === index);
  renderTraceSites();
  if (onPhone()) mapUI["trace-sites"].scrollIntoView({ block: "nearest" });
}

function renderTraceSites() {
  const group = mapUI["trace-sites"];
  const data = mapData();
  const stage = data?.stages[overview.pickedStage];
  group.hidden = !stage;
  group.replaceChildren();
  if (!stage) return;
  for (const [copy, occurrence] of stage.entries()) {
    const { name, label } = data.metabolites[occurrence.metabolite];
    group.append(node("span", label + (stage[0].metabolite === stage[1]?.metabolite ? ` ${copy + 1}` : "")));
    for (const [index, origin] of occurrence.origins.entries()) {
      const button = node("button", `C${index + 1}`, "button");
      button.type = "button";
      button.dataset.origin = origin;
      button.title = `${name} C${index + 1} · from glucose C${origin}`;
      button.setAttribute("aria-label", button.title);
      button.setAttribute("aria-pressed", origin === overview.pin);
      button.addEventListener("pointerenter", event => { if (event.pointerType !== "touch") previewCarbon(origin); });
      button.addEventListener("pointerleave", () => previewCarbon(null));
      button.addEventListener("focus", () => previewCarbon(origin));
      button.addEventListener("blur", () => previewCarbon(null));
      button.addEventListener("click", () => pinCarbon(overview.pin === origin ? null : origin));
      group.append(button);
    }
  }
}

function currentCarbonMap() {
  const maps = mapData()?.reactions[state.index]?.carbonMaps;
  if (!maps) return undefined;
  if (maps.length === 1) return maps[0];
  const origin = overview.pin ?? activeCarbon();
  return origin && Object.values(maps[1]).includes(origin) ? maps[1] : maps[0];
}

function carbonOrigin(id) {
  return id ? currentCarbonMap()?.[id] ?? null : null;
}

function renderOverviewTrace() {
  const origin = activeCarbon();
  if (overview.geometry) {
    overview.geometry.bypass.setAttribute("stroke", origin >= 4 ? "#8659a4" : "#949287");
    overview.geometry.bypass.setAttribute("stroke-width", origin >= 4 ? "2.5" : "1.6");
  }
  for (const { stage, tracer, button } of overview.plotStages) {
    const match = stage.find(copy => copy.origins.includes(origin));
    tracer.hidden = !match;
    if (!match) continue;
    const local = match.origins.indexOf(origin) + 1;
    const different = stage[1] && stage[0].metabolite !== stage[1].metabolite;
    const name = mapData().metabolites[match.metabolite].label;
    tracer.textContent = (different ? `${name} ` : "") + `C${local}` + (stage.length === 2 && !different ? " · 1/2" : "");
    tracer.title = `${name} C${local} from glucose C${origin}`;
    button.classList.remove("overview-dim");
  }
  for (const { tracer, button } of overview.plotStages) {
    if (tracer.hidden) button.classList.toggle("overview-dim", Boolean(familyDimmed(button.dataset.family)));
  }
}

function updateTrace() {
  mapUI["trace-atom"].value = overview.pin ?? "";
  const origin = overview.pin;
  const end = mapData()?.stages.at(-1).find(copy => copy.origins.includes(origin));
  mapUI["trace-note"].textContent = end ? `Glucose C${origin} ends at C${end.origins.indexOf(origin) + 1} of one pyruvate.` : "";
  for (const button of mapUI["trace-sites"].querySelectorAll("[data-origin]")) {
    button.setAttribute("aria-pressed", Number(button.dataset.origin) === origin);
  }
  renderOverviewTrace();
}

function pinCarbon(origin) {
  overview.pin = origin;
  overview.hover = null;
  updateTrace();
  draw();
}

function previewCarbon(origin) {
  if (origin === overview.hover) return;
  overview.hover = origin;
  renderOverviewTrace();
  draw();
}

function drawCarbonTrace(scene, view) {
  const origin = activeCarbon();
  if (!origin) return;
  const id = Object.entries(currentCarbonMap() ?? {}).find(([, carbon]) => carbon === origin)?.[0];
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

function openOverviewReaction(index) {
  if (state.index !== index) selectStep(index);
  showOverview(false);
  ui.enzyme.setAttribute("tabindex", "-1");
  ui.enzyme.focus();
}

function stopOverview() {
  if (overview.playing !== null) cancelAnimationFrame(overview.playing);
  overview.playing = null;
  overview.started = null;
  overview.plan = null;
  mapUI["overview-play"].textContent = "Play pathway";
}

function playOverviewFrame(now) {
  overview.started ??= now;
  overview.plan ??= makePlaybackPlan(current().frames, "keyframes");
  const elapsed = now - overview.started;
  const time = Math.min(overview.plan.duration, elapsed * 2.8);
  state.progress = progressAtTime(overview.plan, time);
  syncDisplay();
  if (time >= overview.plan.duration && elapsed >= overview.plan.duration / 2.8 + 320) {
    if (state.index === state.data.steps.length - 1) { stopOverview(); return; }
    selectStep(state.index + 1);
    overview.started = now;
    overview.plan = null;
  }
  overview.playing = requestAnimationFrame(playOverviewFrame);
}

mapUI["overview-toggle"].addEventListener("click", () => showOverview(!overview.open));
mapUI["overview-inspect"].addEventListener("click", () => openOverviewReaction(state.index));
mapUI["overview-play"].addEventListener("click", () => {
  if (overview.playing !== null) { stopOverview(); return; }
  pause();
  if (state.progress >= 1) selectStep((state.index + 1) % state.data.steps.length);
  const offset = timeAtProgress(makePlaybackPlan(current().frames, "keyframes"), state.progress);
  overview.started = performance.now() - offset / 2.8;
  mapUI["overview-play"].textContent = "Pause pathway";
  overview.playing = requestAnimationFrame(playOverviewFrame);
});
mapUI["overview-restart"].addEventListener("click", () => { stopOverview(); selectStep(0); });
mapUI["trace-atom"].addEventListener("change", event => pinCarbon(Number(event.target.value) || null));
for (const id of ["highlight-carriers", "highlight-family"]) mapUI[id].addEventListener("change", layoutOverview);
for (const id of ["play", "prev", "next", "scrub", "pathway-open"]) {
  ui[id].addEventListener(id === "scrub" ? "input" : "click", stopOverview);
}
document.addEventListener("keydown", event => {
  if (event.key === "Escape" && overview.pin && !ui.settings.open && !ui["pathway-drawer"].open) pinCarbon(null);
});
new ResizeObserver(layoutOverview).observe(mapUI["overview-plot"]);
