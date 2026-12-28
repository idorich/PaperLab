const overview = {
  open: false, pin: null, hover: null, time: 0, elapsedAtStart: 0, started: 0,
  animation: null, redraw: null, layout: null, timeline: null, hits: [],
};
const mapUI = Object.fromEntries([
  "overview", "overview-title", "overview-toggle", "overview-play", "overview-restart",
  "overview-atp", "overview-nadh", "overview-source", "overview-options",
  "overview-scroll", "overview-track", "overview-canvas", "overview-tooltip", "overview-stations",
  "overview-progress", "overview-keyframes", "overview-stage", "upcoming-reactants", "overview-follow",
  "trace-note", "clear-trace", "highlight-carriers", "highlight-family",
].map(id => [id, byId(id)]));
const mapData = () => state.data === builtIn ? builtIn.overview : null;
const activeAtom = () => overview.hover ?? overview.pin;
const surface = mapUI["overview-canvas"];
const scroller = mapUI["overview-scroll"];
const overviewContext = surface.getContext("2d");
const ghostLayer = document.createElement("canvas");
const ghostContext = ghostLayer.getContext("2d");
const overviewEnvelopes = new WeakMap();

function moleculeView() {
  const selected = ui["molecule-view"].value;
  return selected === "auto" ? (overview.open ? "shapes" : "balls") : selected;
}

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
  const mode = ui["energy-condition"].value;
  const steps = state.data.steps.map(step => stepWithEnergy(step, mode));
  const cumulative = [0];
  for (const [index, step] of steps.entries()) cumulative.push(cumulative.at(-1) + step.delta * data.reactions[index].turns);
  const min = Math.min(...cumulative);
  const max = Math.max(...cumulative);
  const footprints = steps.map((step, index) => envelopeForOverview(step, index));
  const upper = Math.max(...footprints.map(bounds => -bounds.top));
  const lower = Math.max(...footprints.map(bounds => bounds.bottom));
  const headerHeight = 37;
  const usable = Math.max(30, height - headerHeight - 34);
  const pixelsPerEnergy = usable * .38 / (max - min || 1);
  const atomScale = Math.min(2.5, usable * .62 / (upper + lower));
  const y = index => 14 + headerHeight + upper * atomScale + (max - cumulative[index]) * pixelsPerEnergy;
  let left = 14;
  const stations = steps.map((step, index) => {
    const reaction = data.reactions[index];
    const substrate = index === 0 ? data.substrate : null;
    const footprint = reactionFootprint(step);
    const stationWidth = Math.ceil(Math.max(250, (footprint.right - footprint.left) * atomScale + 92));
    const startY = y(index);
    const endY = y(index + 1);
    const top = Math.min(startY, endY) - upper * atomScale - headerHeight;
    const bottom = Math.max(startY, endY) + lower * atomScale + 11;
    const panel = { left, width: stationWidth, top: top + headerHeight, height: bottom - top - headerHeight,
      baseline: 0, atomScale, centerX: (footprint.left + footprint.right) / 2, energyScale: 0, proteinShift: 0 };
    const slots = Array.from({ length: reaction.turns }, (_, lane) => {
      const incoming = data.handoffs.find(move => move.to === index && move.lane === lane);
      const departures = data.handoffs.filter(move => move.from === index && (reaction.turns === 1 || move.lane === lane));
      return { incoming, departures, incomingIds: new Set(incoming?.incoming ?? substrate ?? []) };
    });
    const station = { step, left, top, width: stationWidth, height: bottom - top, startY, endY, panel, slots, index,
      branches: index === 3 ? slots[0].departures : [] };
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
    button.title = `Open reaction · ${signed(station.step.delta * station.slots.length, 2)} kJ/mol glucose` +
      (station.step.energyContext ? ` · ${station.step.energyContext}` : "");
    button.addEventListener("click", () => openOverviewReaction(index));
    bar.append(button);
    const reaction = data.reactions[index];
    if (reaction.carriers) bar.append(makeCarrierBadge(reaction.carriers, reaction.turns, data));
    if (reaction.turns === 2) {
      const count = node("span", "×2", "station-count");
      count.title = "Two triose copies per glucose share this animation";
      bar.append(count);
    }
    return bar;
  }));
  const source = mode === "biochemical" ? state.data.sources[0] : mode === "cellular" ? steps[4].energySource : steps[0].energySource;
  const sourceLink = mapUI["overview-source"];
  sourceLink.href = source[1];
  sourceLink.textContent = mode === "cellular" ? "Cellular estimates · mixed sources" : mode === "red-cell" ? "Red-cell reference"
    : mode === "chemical" ? "Chemical standard" : "Biochemical standard";
  sourceLink.title = mode === "cellular" ? "Hexokinase uses human red-cell data. Steps 2–10 use mouse iBMK estimates. This is a composite cellular profile for cytosolic glycolysis." : source[0];
  const motions = new Map(data.handoffs.map(move => [move, prepareHandoff(move, stations)]));
  overview.layout = { stations, width, height, motions };
  drawCascade();
  syncOverview();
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
      line(x + 1, x + 14, station.startY, "#9da99f", 1.4);
      line(x + w - 14, x + w - 1, station.endY, "#9da99f", 1.4);
      drawStation(station, overview.time);
    }
    for (const move of visibleHandoffs(clip)) drawHandoff(move, clip, left, right);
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
    const moves = visibleHandoffs(clip);
    const followed = moves.find(move => Object.values(atomTrack(move.to, move.lane)).includes(activeAtom())) ?? moves[0];
    const ratio = (overview.time - clip.start) / (clip.end - clip.start);
    const { start, end } = overview.layout.motions.get(followed);
    focus = lerp(start.x, end.x, ease(ratio));
  } else {
    const center = backboneCenter(cascadePose(station, progress));
    focus = lerp(center.x, station.left + station.width * .5, Math.min(.64, width / station.width * .42));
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

function originName(origin) {
  if (!origin) return "";
  const [index, , id] = origin.split("/");
  const step = builtIn.steps[Number(index)];
  if (!step) return "";
  if (index === "0" && /^s[co]\d+$/.test(id)) return "glucose " + id.slice(1).toUpperCase();
  const name = step.atomNames?.[id];
  const element = step.frames[0].atoms[id]?.[0];
  return (Array.isArray(name) ? name[0] : name) || elementNames[element] || element || "atom";
}

function tracedTooltip(hit) {
  const origin = originName(hit.origin);
  return origin && origin !== hit.description ? `${hit.description} · origin ${origin}` : hit.description;
}

function updateTrace() {
  const origin = overview.pin;
  const data = mapData();
  let note = origin ? `Tracing ${originName(origin)}` : "";
  if (origin && data) {
    const final = data.reactions.at(-1).atomOrigins;
    const found = final.map(track => Object.keys(track).find(id => track[id] === origin)).find(id => /^sc\d+$/.test(id ?? ""));
    if (found) note = `${originName(origin)} → pyruvate C${found.slice(2)} in one copy`;
  }
  mapUI["trace-note"].textContent = note;
  mapUI["clear-trace"].hidden = !origin;
}

function pinAtom(origin) {
  overview.pin = origin;
  overview.hover = null;
  updateTrace();
  if (overview.open) drawCascade();
  else draw();
}

function previewAtom(origin) {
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
    tip.textContent = tracedTooltip(hit);
    tip.style.left = Math.max(4, Math.min(innerWidth - tip.offsetWidth - 4, event.clientX + 10)) + "px";
    tip.style.top = Math.max(4, event.clientY - tip.offsetHeight - 6) + "px";
  }
  previewAtom(hit?.origin ?? null);
});
surface.addEventListener("pointerleave", () => { mapUI["overview-tooltip"].hidden = true; previewAtom(null); });
surface.addEventListener("click", event => {
  const origin = cascadeHit(event)?.origin;
  if (origin) pinAtom(origin === overview.pin ? null : origin);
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
mapUI["clear-trace"].addEventListener("click", () => pinAtom(null));
for (const id of ["highlight-carriers", "highlight-family"]) mapUI[id].addEventListener("change", layoutOverview);
mapUI["upcoming-reactants"].addEventListener("change", drawCascade);
const representationPreference = "paperlab.molecule-view";
try {
  const saved = localStorage.getItem(representationPreference);
  if (["auto", "balls", "shapes", "skeletal"].includes(saved)) ui["molecule-view"].value = saved;
} catch { /* local file storage can be unavailable */ }
ui["molecule-view"].addEventListener("change", () => {
  try { localStorage.setItem(representationPreference, ui["molecule-view"].value); } catch { /* keep the session preference */ }
  updateOptions();
  if (overview.open) drawCascade();
  else draw();
});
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
  if (event.key === "Escape" && overview.pin && !ui.settings.open && !ui["pathway-drawer"].open) pinAtom(null);
});
new ResizeObserver(layoutOverview).observe(scroller);
