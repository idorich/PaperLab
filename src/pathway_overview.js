const overview = {
  open: false, pin: null, hover: null, time: 0, previousTime: null,
  animation: null, redraw: null, layout: null, timeline: null, hits: [], badgeTime: 0,
};
const mapUI = Object.fromEntries([
  "overview", "overview-title", "overview-toggle", "overview-play", "overview-restart",
  "overview-atp", "overview-nadh", "overview-atp-breakdown", "overview-nadh-breakdown",
  "overview-energy", "overview-energy-values", "overview-illustrative-energy", "overview-source", "overview-options",
  "overview-scroll", "overview-track", "overview-canvas", "overview-tooltip", "overview-stations", "overview-sheets",
  "overview-timeline", "overview-progress", "overview-keyframes", "overview-detail-frames", "overview-stage", "upcoming-reactants", "overview-follow",
  "trace-note", "clear-trace", "highlight-carriers", "highlight-families",
].map(id => [id, byId(id)]));
const mapData = () => state.data === builtIn ? builtIn.overview : null;
const activeAtom = () => overview.hover ?? overview.pin;
const surface = mapUI["overview-canvas"];
const scroller = mapUI["overview-scroll"];
const overviewContext = surface.getContext("2d");
const ghostLayer = document.createElement("canvas");
const ghostContext = ghostLayer.getContext("2d");
const overviewEnvelopes = new WeakMap();
const highlightedFamilies = new Set();
let toolbarHelp = null;
let detailTarget = null;
let detailTimer = null;
const familyLabels = {
  sugar: "Sugars and sugar phosphates", "organic-acid": "Organic acids and derivatives",
  nucleotide: "Nucleotides", "redox-cofactor": "Redox cofactors",
  "fatty-acid": "Fatty acids", "amino-acid": "Amino acids",
};

function moleculeView() {
  const selected = ui["molecule-view"].value;
  return selected === "auto" ? (overview.open ? "shapes" : "balls") : selected;
}

function configureOverview() {
  const data = mapData();
  const available = Boolean(data);
  mapUI["overview-toggle"].hidden = !available;
  mapUI["overview-options"].hidden = !available;
  ui["energy-condition"].querySelector('[value="red-cell"]').hidden = !available;
  if (!available && overview.open) showOverview(false);
  overview.pin = overview.hover = null;
  overview.timeline = null;
  overview.layout = null;
  clearOverviewDetails();
  const families = new Set(Object.values(data?.metabolites ?? {}).map(metabolite => metabolite.family));
  mapUI["highlight-families"].replaceChildren(...[...families].map(family => {
    const input = node("input");
    input.type = "checkbox";
    input.value = family;
    input.checked = highlightedFamilies.has(family);
    const label = node("label");
    label.append(input, " " + (familyLabels[family] ?? family.replaceAll("-", " ")));
    return label;
  }));
  updateTrace();
}

function showOverview(open, destination) {
  if (open && !mapData()) return;
  const position = overview.open && overview.timeline ? pathwayPosition() : null;
  pause();
  stopOverview();
  clearOverviewDetails();
  closeQuickControls();
  showToolbarHelp(null);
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

function scheduleHandoffs(handoffs, pathwayReactions) {
  const convergence = new Map();
  const releases = new Map();
  for (const [index, reaction] of pathwayReactions.entries()) {
    const inputs = handoffs.filter(move => move.to === index);
    if (reaction.turns > 1 && new Set(inputs.map(move => move.from)).size > 1) {
      convergence.set(index, inputs.sort((a, b) => a.from - b.from));
    }
  }
  for (const move of handoffs) {
    const merge = convergence.get(move.to);
    const release = merge ? Math.max(...merge.map(input => input.from)) : move.from;
    if (!releases.has(release)) releases.set(release, []);
    releases.get(release).push(move);
  }
  return { convergence, releases };
}

function multiplicityBatch(first, handoffs, reactions, convergence) {
  const batch = new Set([first]);
  let index = first;
  while (true) {
    const destinations = new Set(handoffs.filter(move => move.from === index).map(move => move.to));
    if (destinations.size !== 1) break;
    const [next] = destinations;
    if (batch.has(next) || convergence.has(next) || reactions[next].turns !== reactions[first].turns) break;
    batch.add(next);
    index = next;
  }
  return batch;
}

function buildCascadeTimeline() {
  clearOverviewDetails();
  const { handoffs, reactions: pathwayReactions } = mapData();
  const { convergence, releases } = scheduleHandoffs(handoffs, pathwayReactions);
  const rate = 2.15;
  const playback = ui["playback-mode"].value;
  let time = 0;
  const segments = [];
  const reactions = state.data.steps.map((step, index) => {
    const plan = makePlaybackPlan(step.frames, playback);
    const completedAt = time + plan.duration / rate;
    const pauseAtProducts = playback === "keyframes" ? (pathwayReactions[index].carriers ? 430 : 260) : 0;
    const reaction = { index, plan, rate, start: time, completedAt, end: completedAt + pauseAtProducts };
    segments.push(reaction);
    time = reaction.end;
    const moves = releases.get(index);
    if (moves?.length) {
      const joins = [...new Set(moves.map(move => move.to).filter(to => convergence.has(to)))];
      const splits = [...new Set(moves.map(move => move.from))].filter(from => pathwayReactions[from].turns > 1 &&
        new Set(moves.filter(move => move.from === from).map(move => move.to)).size > 1);
      const handoff = { index, moves, joins, splits, start: time, end: time + (joins.length ? 1820 : splits.length ? 1680 : 1200) };
      segments.push(handoff);
      for (const move of moves) {
        const merge = convergence.get(move.to);
        move.window = { start: handoff.start, end: handoff.end, joins: Boolean(merge) };
      }
      time = handoff.end;
    }
    return reaction;
  });
  const joinedAt = new Map();
  for (const segment of segments) {
    for (const first of segment.joins ?? []) {
      const time = lerp(segment.start, segment.end, .85);
      for (const index of multiplicityBatch(first, handoffs, pathwayReactions, convergence)) joinedAt.set(index, time);
    }
  }
  overview.timeline = { segments, reactions, convergence, joinedAt, duration: time };
  const markers = reactions.map(({ start, index }) => {
    const button = node("button", undefined, "overview-marker");
    button.type = "button";
    button.dataset.tooltip = `${index + 1}. ${state.data.steps[index].enzyme}`;
    button.setAttribute("aria-label", "Go to " + button.dataset.tooltip);
    button.style.left = start / time * 100 + "%";
    button.addEventListener("click", () => { stopOverview(); seekOverview(start); });
    return button;
  });
  mapUI["overview-keyframes"].replaceChildren(...markers);
}

function clearOverviewDetails() {
  clearTimeout(detailTimer);
  detailTimer = null;
  detailTarget = null;
  const details = mapUI["overview-detail-frames"];
  if (details.contains(tooltipTrigger)) hideControlTooltip();
  details.hidden = true;
  details.replaceChildren();
}

function revealOverviewDetails(index) {
  const details = mapUI["overview-detail-frames"];
  const { start, plan, rate } = overview.timeline.reactions[index];
  const next = overview.timeline.reactions[index + 1]?.start ?? overview.timeline.duration;
  const { frames, enzyme } = state.data.steps[index];
  details.style.setProperty("--detail-start", `${start / overview.timeline.duration * 100}%`);
  details.style.setProperty("--detail-end", `${(1 - next / overview.timeline.duration) * 100}%`);
  details.setAttribute("aria-label", `${enzyme} keyframes`);
  details.replaceChildren(...frames.map((frame, offset) => {
    const time = start + timeAtProgress(plan, frame.t) / rate;
    const marker = node("button", undefined, "overview-detail-marker");
    marker.type = "button";
    marker.dataset.time = time;
    marker.dataset.tooltip = keyframeTooltip(frame, offset);
    marker.setAttribute("aria-label", marker.dataset.tooltip);
    marker.style.left = `${time / overview.timeline.duration * 100}%`;
    marker.addEventListener("click", () => { stopOverview(); seekOverview(time); });
    return marker;
  }));
  details.hidden = false;
  syncOverviewDetails();
}

function syncOverviewDetails() {
  for (const marker of mapUI["overview-detail-frames"].children) {
    if (Math.abs(Number(marker.dataset.time) - overview.time) < .1) marker.setAttribute("aria-current", "step");
    else marker.removeAttribute("aria-current");
  }
}

function stepOverviewMarker(direction) {
  if (!overview.timeline) return;
  const times = overview.timeline.reactions.map(reaction => reaction.start);
  times.push(...[...mapUI["overview-detail-frames"].children].map(marker => Number(marker.dataset.time)), overview.timeline.duration);
  times.sort((a, b) => a - b);
  const next = direction > 0 ? times.find(time => time > overview.time + .1)
    : times.findLast(time => time < overview.time - .1);
  if (next === undefined) return;
  stopOverview();
  seekOverview(next);
}

const overviewTimeline = mapUI["overview-timeline"];
overviewTimeline.addEventListener("pointermove", event => {
  if (event.pointerType === "touch" || event.buttons || !overview.timeline
    || event.target.closest(".overview-detail-marker")) return;
  const bounds = mapUI["overview-keyframes"].getBoundingClientRect();
  const fraction = Math.max(0, Math.min(1, (event.clientX - bounds.left) / bounds.width));
  const { index } = overview.timeline.reactions.findLast(reaction => reaction.start <= fraction * overview.timeline.duration);
  if (index === detailTarget) return;
  clearOverviewDetails();
  detailTarget = index;
  detailTimer = setTimeout(() => revealOverviewDetails(index), 1000);
});
overviewTimeline.addEventListener("pointerleave", clearOverviewDetails);

function pathwayPosition() {
  const { segments } = overview.timeline;
  const clip = segments.find(item => overview.time < item.end) ?? segments.at(-1);
  const sampled = clip.moves ? 1 : progressAtTime(clip.plan, (overview.time - clip.start) * clip.rate);
  const progress = state.data.steps[clip.index].frames.find(frame => Math.abs(frame.t - sampled) < 1e-9)?.t ?? sampled;
  return { index: clip.index, progress, clip };
}

function createStationBadge(station, reaction, data) {
  const tray = node("div", undefined, "station-badges");
  tray.style.left = station.left + station.width - 13 + "px";
  tray.style.top = station.top + station.height - 12 + "px";
  if (mapUI["highlight-carriers"].checked && reaction.carriers) {
    const count = Math.max(...reaction.carriers.map(side => Object.keys(side).length));
    station.carrierBadges = Array.from({ length: count }, () => {
      const carrier = node("span", undefined, "carrier-badge");
      const name = node("span", undefined, "carrier-name");
      const multiplier = node("span", undefined, "carrier-count");
      carrier.append(name, multiplier);
      tray.append(carrier);
      return { carrier, name, multiplier };
    });
  }
  if (reaction.turns > 1) {
    tray.classList.add("station-badges--repeated");
    const count = node("button", `×${reaction.turns}`, "station-count");
    count.type = "button";
    count.dataset.tooltip = `${reaction.turns} copies per glucose`;
    count.setAttribute("aria-label", count.dataset.tooltip);
    count.setAttribute("aria-pressed", "false");
    const previewTotals = show => { station.previewTotals = show; syncStationBadge(station, data); };
    count.addEventListener("pointerenter", () => previewTotals(true));
    count.addEventListener("pointerleave", () => previewTotals(false));
    count.addEventListener("focus", () => previewTotals(true));
    count.addEventListener("blur", () => previewTotals(false));
    count.addEventListener("click", () => {
      station.pinTotals = !station.pinTotals;
      count.setAttribute("aria-pressed", station.pinTotals);
      syncStationBadge(station, data);
    });
    tray.append(count);
    station.countBadge = count;
  }
  return tray;
}

function syncStationBadge(station, data) {
  if (!station.carrierBadges) return;
  const product = station.carrierProduct;
  const amounts = Object.entries(data.reactions[station.index].carriers[Number(product)]);
  const showTotal = station.slots.length > 1 && (station.previewTotals || station.pinTotals);
  for (const [index, badge] of station.carrierBadges.entries()) {
    const amount = amounts[index];
    badge.carrier.hidden = !amount;
    if (!amount) continue;
    const [id, perTurn] = amount;
    const quantity = perTurn * (showTotal ? station.slots.length : 1);
    const key = `${id}/${product}/${quantity}`;
    if (badge.state === key) continue;
    badge.state = key;
    badge.name.textContent = data.metabolites[id].label;
    badge.carrier.dataset.tone = product ? carrierTone(id) : "pending";
    badge.multiplier.hidden = quantity === 1;
    badge.multiplier.textContent = `×${quantity}`;
    badge.carrier.dataset.tooltip = `${quantity} ${badge.name.textContent} ${showTotal ? "per glucose" : "per turnover"}`;
  }
}

function stationCompounds(data, step, index, lane, incoming, incomingIds, departures) {
  const familyOf = id => data.metabolites[id].family;
  const substrate = { family: familyOf(incoming?.metabolite ?? data.stages[0][0].metabolite), ids: incomingIds };
  const products = departures.map(({ metabolite, outgoing }) => ({ family: familyOf(metabolite), ids: outgoing }));
  if (!products.length) {
    const bonds = step.frames.at(-1).bonds.map(([a, b, order]) => ({ a, b, order }));
    products.push({ family: familyOf(data.stages[index + 1][lane].metabolite), ids: connectedAtoms({ bonds }, "sc1") });
  }
  const scope = new Set([...incomingIds, ...products.flatMap(product => [...product.ids])]);
  return { substrate, products, scope };
}

function layoutOverview() {
  if (!overview.open || !mapData()) return;
  const width = scroller.clientWidth;
  const height = scroller.clientHeight;
  if (!width || !height) return;
  const viewportChanged = overview.layout && (overview.layout.width !== width || overview.layout.height !== height);
  const data = mapData();
  const mode = ui["energy-condition"].value;
  const steps = state.data.steps.map(step => stepWithEnergy(step, mode));
  const cumulative = [0];
  const route = [0];
  for (const [index, step] of steps.entries()) cumulative.push(cumulative.at(-1) + step.delta * data.reactions[index].turns);
  for (const step of steps) route.push(route.at(-1) + backboneDelta(step));
  const energyBounds = steps.map((step, index) => cascadeEnergyBounds(step, index, route, cumulative, data.handoffs));
  const min = Math.min(...energyBounds.map(bounds => bounds.top));
  const max = Math.max(...energyBounds.map(bounds => bounds.bottom));
  const footprints = steps.map((step, index) => envelopeForOverview(step, index));
  const upper = Math.max(...footprints.map(bounds => -bounds.top));
  const lower = Math.max(...footprints.map(bounds => bounds.bottom));
  const short = shortLandscape.matches;
  const headerHeight = short ? 30 : 37;
  const topMargin = short ? 8 : 14;
  const paneBottom = short ? 34 : 47;
  const usable = Math.max(30, height - headerHeight - (short ? 50 : 87));
  const energyShare = short ? .30 : .44;
  const pixelsPerEnergy = usable * energyShare / (max - min || 1);
  const atomScale = Math.min(2.5, usable * (1 - energyShare) / (upper + lower));
  const compact = width <= 1050;
  const paneLimit = width - 28;
  const panePadding = compact ? Math.min(48, width * .12) : 92;
  const y = energy => topMargin + headerHeight + upper * atomScale + (energy - min) * pixelsPerEnergy;
  let left = 14;
  const stations = steps.map((step, index) => {
    const reaction = data.reactions[index];
    const substrate = index === 0 ? data.substrate : null;
    const footprint = reactionFootprint(step);
    const span = footprint.right - footprint.left;
    const paneScale = compact ? Math.min(atomScale, (paneLimit - panePadding) / span) : atomScale;
    const stationWidth = Math.ceil(Math.max(250, span * paneScale + panePadding));
    const startY = y(-route[index]);
    const endY = y(-route[index + 1]);
    const top = y(energyBounds[index].top) - upper * atomScale - headerHeight;
    const bottom = y(energyBounds[index].bottom) + lower * atomScale + paneBottom;
    const panel = { left, width: stationWidth, top, height: bottom - top,
      baseline: 0, atomScale: paneScale, centerX: (footprint.left + footprint.right) / 2,
      energyScale: step.coupling ? pixelsPerEnergy : 0, proteinShift: 0 };
    const slots = Array.from({ length: reaction.turns }, (_, lane) => {
      const incoming = data.handoffs.find(move => move.to === index && handoffLane(move, "to") === lane);
      const departures = data.handoffs.filter(move => move.from === index && handoffLane(move, "from") === lane);
      const incomingIds = new Set(incoming?.incoming ?? substrate ?? []);
      return { incoming, departures, incomingIds, compounds: stationCompounds(data, step, index, lane, incoming, incomingIds, departures) };
    });
    const branches = reaction.turns === 1 && slots[0].departures.length > 1
      ? slots[0].departures.map(move => ({ move, y: y(-route[move.to]) })) : [];
    const netStart = cumulative[index], netEnd = cumulative[index + 1];
    const station = { step, left, top, width: stationWidth, height: bottom - top, startY, endY, panel, slots, index, branches,
      netStart, netEnd, netStartY: y(-netStart), netEndY: y(-netEnd) };
    left += stationWidth + (reaction.turns > 1 ? 27 : 14);
    return station;
  });
  mapUI["overview-track"].style.width = left + "px";
  mapUI["overview-track"].style.setProperty("--overview-screen", width + "px");
  mapUI["overview-sheets"].replaceChildren(...stations.map(station => {
    const sheet = node("div", undefined, "overview-sheet");
    sheet.style.cssText = `left:${station.left}px;top:${station.top}px;width:${station.width}px;height:${station.height}px`;
    station.sheet = sheet;
    return sheet;
  }));
  mapUI["overview-stations"].replaceChildren(...stations.map((station, index) => {
    const bar = node("div", undefined, "overview-station");
    bar.style.cssText = `left:${station.left + 5}px;top:${station.top - 4}px;width:${station.width - 10}px`;
    const button = node("button", `${index + 1}. ${station.step.enzyme}`);
    button.type = "button";
    station.headerButton = button;
    button.dataset.tooltip = `Open reaction · ${signed(station.step.delta * station.slots.length, 2)} kJ/mol glucose` +
      (station.step.energyContext ? ` · ${station.step.energyContext}` : "");
    button.addEventListener("click", () => openOverviewReaction(index));
    bar.append(button);
    const reaction = data.reactions[index];
    const caption = node("p", reaction.caption, "overview-caption");
    const badgeSpace = reaction.carriers && mapUI["highlight-carriers"].checked ? 112 : 32;
    caption.style.cssText = `left:${station.left + 12}px;top:${station.top + station.height - 12}px;max-width:${station.width - badgeSpace}px`;
    return [bar, caption, createStationBadge(station, reaction, data)];
  }).flat());
  const source = mode === "biochemical" ? state.data.sources[0] : mode === "cellular" ? steps[4].energySource : steps[0].energySource;
  const sourceLink = mapUI["overview-source"];
  sourceLink.href = source[1];
  sourceLink.textContent = mode === "cellular" ? "Cellular estimates · mixed sources" : mode === "red-cell" ? "Red-cell reference"
    : mode === "chemical" ? "Chemical standard" : "Biochemical standard";
  sourceLink.dataset.tooltip = mode === "cellular" ? "Hexokinase uses human red-cell data. Steps 2–10 use mouse iBMK estimates. This is a composite cellular profile for cytosolic glycolysis." : source[0];
  const motions = new Map(data.handoffs.map(move => [move, prepareHandoff(move, stations)]));
  overview.layout = { stations, width, height, motions };
  if (viewportChanged) moveCamera(true);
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
  const { clip } = pathwayPosition();
  const previousContext = ctx;
  const previousHits = atomHitAreas;
  ctx = overviewContext;
  atomHitAreas = [];
  ctx.setTransform(pixel, 0, 0, pixel, -left * pixel, 0);
  ctx.clearRect(left, 0, width, height);
  try {
    for (const station of stations) {
      if (station.left > right || station.left + station.width < left) continue;
      if (mapUI["overview-energy"].getAttribute("aria-pressed") === "true") {
        const { left: x, width: w } = station;
        line(x + 1, station.netStartY, x + 14, station.netStartY, "#758a7d", 1.4);
        line(x + w - 14, station.netEndY, x + w - 1, station.netEndY, "#758a7d", 1.4);
        label(signed(station.netStart), x + 5, station.netStartY - 9, C.muted, 10, "left", 650);
        label(signed(station.netEnd), x + w - 5, station.netEndY - 9, C.muted, 10, "right", 650);
      }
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
  let anchor = .47;
  if (clip.moves) {
    // Follow DHAP at the split by default. The direct G3P takes the bypass ahead of it.
    const moves = visibleHandoffs(clip);
    const followed = moves.find(move => Object.values(atomTrack(move.to, handoffLane(move, "to"))).includes(activeAtom())) ?? moves[0];
    const ratio = (overview.time - clip.start) / (clip.end - clip.start);
    if (clip.joins.length && !activeAtom()) {
      const centers = moves.map(move => handoffCenter(move, ratio));
      focus = (Math.min(...centers.map(center => center.x)) + Math.max(...centers.map(center => center.x))) / 2;
    } else focus = handoffCenter(followed, ratio).x;
  } else if (station.width <= width - 24) {
    focus = station.left + station.width / 2;
    anchor = .5;
  } else {
    const center = backboneCenter(cascadePose(station, progress));
    focus = lerp(center.x, station.left + station.width * .5, Math.min(.64, width / station.width * .42));
  }
  const target = Math.max(0, Math.min(scroller.scrollWidth - width, focus - width * anchor));
  scroller.scrollLeft = immediate ? target : lerp(scroller.scrollLeft, target, .2);
}

function carrierProductShown(step, reaction, progress) {
  if (!reaction.carriers || progress <= 0) return false;
  if (progress >= 1) return true;
  const atoms = step.frames[0].atoms;
  const nucleotide = Object.hasOwn(atoms, "ntpa");
  if (!nucleotide && !Object.hasOwn(atoms, "nn1")) return false;
  const bonds = sampleReactionBonds(...framePair(step.frames, progress));
  return Object.hasOwn(reaction.carriers[1], carrierSpecies(step, bonds, nucleotide));
}

function syncOverview() {
  if (!overview.open || !overview.timeline || !overview.layout) return;
  const { index, progress, clip } = pathwayPosition();
  const data = mapData();
  const name = state.data.steps[index].enzyme;
  const stage = clip.moves ? `${clip.joins.length ? "Converging" : clip.splits.length ? "Splitting" : "Handoff"} · ${clip.moves.map(move => data.metabolites[move.metabolite].label)
    .filter((label, i, labels) => labels.indexOf(label) === i).join(" + ")}` : `${index + 1}. ${name}`;
  if (mapUI["overview-stage"].textContent !== stage) mapUI["overview-stage"].textContent = stage;
  const position = mapUI["overview-progress"];
  const progressFraction = overview.time / overview.timeline.duration;
  position.value = Math.round(progressFraction * Number(position.max));
  position.style.setProperty("--track-fill", `${progressFraction * 100}%`);
  position.setAttribute("aria-valuetext", stage);
  const changedHere = carrierProductShown(state.data.steps[index], data.reactions[index], progress);
  const shownChanges = data.reactions.slice(0, index + Number(changedHere));
  for (const id of ["atp", "nadh"]) {
    const used = shownChanges.reduce((sum, { carriers, turns }) => sum + (carriers?.[0][id] ?? 0) * turns, 0);
    const made = shownChanges.reduce((sum, { carriers, turns }) => sum + (carriers?.[1][id] ?? 0) * turns, 0);
    updateCarrierTally(id, data.metabolites[id].label, made, used);
  }
  const stations = overview.layout.stations;
  const { step, netStart, netEnd } = stations[index];
  const energy = `Step ${index + 1} · ${signed(netStart)} → ${signed(netEnd)} kJ/mol glucose`;
  if (mapUI["overview-energy-values"].textContent !== energy) mapUI["overview-energy-values"].textContent = energy;
  mapUI["overview-illustrative-energy"].hidden = !step.coupling?.illustration;
  for (const [i, marker] of [...mapUI["overview-keyframes"].children].entries()) {
    const button = stations[i].headerButton;
    stations[i].sheet.toggleAttribute("data-active", i === index);
    for (const element of [marker, button]) {
      if (i === index) element.setAttribute("aria-current", "step");
      else element.removeAttribute("aria-current");
    }
    stations[i].carrierProduct = i < index || i === index && changedHere;
    syncStationBadge(stations[i], data);
  }
  syncMultiplicityPulse(stations);
  syncOverviewDetails();
}

const prefersReducedMotion = () => matchMedia("(prefers-reduced-motion: reduce)").matches;

function updateCarrierTally(id, name, made, used) {
  const element = mapUI[`overview-${id}`];
  const amount = made - used;
  const net = signed(amount, 0);
  const value = `${name}: ${net}`;
  const breakdown = mapUI[`overview-${id}-breakdown`];
  const details = `${name} per glucose · ${made} made · ${used} used · ${net} net`;
  if (breakdown.textContent !== details) breakdown.textContent = details;
  if (element.textContent === value) return;
  const changed = Boolean(element.textContent);
  element.textContent = value;
  element.dataset.tone = amount > 0 ? "warm" : amount < 0 ? "cool" : "neutral";
  if (changed) {
    element.getAnimations().forEach(animation => animation.cancel());
    element.animate([{ backgroundColor: "var(--tally-flash)" }, { backgroundColor: "var(--tally-paper)" }],
      { duration: prefersReducedMotion() ? 220 : 850, easing: "ease-out" });
  }
}

function syncMultiplicityPulse(stations) {
  const crosses = time => overview.badgeTime < time && overview.time >= time && overview.time - time < 650;
  const rewound = time => overview.badgeTime >= time && overview.time < time;
  for (const [index, joinedAt] of overview.timeline.joinedAt) {
    const badge = stations[index].countBadge;
    if (rewound(joinedAt)) badge?.getAnimations().forEach(animation => animation.cancel());
    badge?.toggleAttribute("data-joined", overview.time >= joinedAt);
  }
  for (const clip of overview.timeline.segments) {
    if (!clip.moves) continue;
    const joinTime = lerp(clip.start, clip.end, .85);
    if (rewound(clip.start)) {
      for (const index of clip.splits) stations[index].countBadge?.getAnimations().forEach(animation => animation.cancel());
    }
    const joined = crosses(joinTime) ? clip.joins : [];
    const split = crosses(clip.start) ? clip.splits : [];
    for (const index of [...joined, ...split]) {
      const badge = stations[index].countBadge;
      if (!badge) continue;
      const frames = prefersReducedMotion()
        ? [{ backgroundColor: "#e1edbf" }, { backgroundColor: "#b7d1a5" }]
        : [{ transform: "scale(1)" }, { transform: "scale(1.23) rotate(-11deg)" },
          { transform: "scale(1.13) rotate(9deg)" }, { transform: "scale(1.04) rotate(-5deg)" }, { transform: "scale(1) rotate(0deg)" }];
      badge.animate(frames, { duration: 780, easing: "ease-in-out" });
    }
  }
  overview.badgeTime = overview.time;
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
  overview.previousTime = null;
  mapUI["overview-play"].textContent = "Play pathway";
}

function playOverview(now) {
  const elapsed = overview.previousTime === null ? 0 : Math.min(50, now - overview.previousTime);
  overview.previousTime = now;
  overview.time = Math.min(overview.timeline.duration, overview.time + elapsed * playbackSpeed);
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

function tooltipOrigin(hit) {
  if (!hit.origin) return "";
  const [index, , id] = hit.origin.split("/");
  const source = builtIn.steps[Number(index)];
  if (!source || source.protein && id.startsWith(source.protein.prefix)) return "";
  if (source.id === hit.stepId) {
    const names = source.atomNames?.[id];
    if (!Array.isArray(names) || names[0] === names[hit.frameIndex]) return "";
  }
  const name = originName(hit.origin);
  if (!name || name === hit.description) return "";
  const [atom, ...context] = name.split(" · ");
  return (atom === elementNames[hit.element] || atom === hit.element ? context : [atom, ...context]).join(", ");
}

function renderAtomTooltip(tip, hit) {
  const [title, ...details] = hit.description.split(" · ");
  const origin = tooltipOrigin(hit);
  if (origin) details.push("Origin: " + origin);
  tip.replaceChildren(node("strong", title), ...details.map(detail => node("div", detail)));
  setTooltipTint(tip, hit.tooltipColor ?? atoms[hit.element]?.[0]);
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
  return overview.hits.findLast(hit =>
    Math.hypot((x - hit.x) / ((hit.rx ?? hit.r) + 3), (y - hit.y) / (hit.r + 3)) <= 1);
}

function showOverviewAtomTooltip(event, hit) {
  const tip = mapUI["overview-tooltip"];
  tip.hidden = !hit;
  if (hit) {
    renderAtomTooltip(tip, hit);
    tip.style.left = Math.max(4, Math.min(innerWidth - tip.offsetWidth - 4, event.clientX + 10)) + "px";
    tip.style.top = Math.max(4, event.clientY - tip.offsetHeight - 6) + "px";
  }
}

surface.addEventListener("pointermove", event => {
  if (event.pointerType === "touch") return;
  const hit = cascadeHit(event);
  showOverviewAtomTooltip(event, hit);
  previewAtom(hit?.origin ?? null);
});
surface.addEventListener("pointerleave", () => { mapUI["overview-tooltip"].hidden = true; previewAtom(null); });
surface.addEventListener("click", event => {
  const hit = cascadeHit(event);
  const origin = hit?.origin;
  if (origin) pinAtom(origin === overview.pin ? null : origin);
  if (event.pointerType === "touch") showOverviewAtomTooltip(event, hit);
});
mapUI["overview-toggle"].addEventListener("click", () => showOverview(!overview.open));
function toggleOverviewPlayback() {
  if (!overview.timeline) return;
  if (overview.animation !== null) { stopOverview(); return; }
  if (overview.time >= overview.timeline.duration) seekOverview(0);
  mapUI["overview-play"].textContent = "Pause pathway";
  overview.animation = requestAnimationFrame(playOverview);
}
mapUI["overview-play"].addEventListener("click", toggleOverviewPlayback);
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
mapUI["highlight-carriers"].addEventListener("change", layoutOverview);
mapUI["highlight-families"].addEventListener("change", ({ target }) => {
  if (target.checked) highlightedFamilies.add(target.value);
  else highlightedFamilies.delete(target.value);
  drawCascade();
});
function showToolbarHelp(trigger) {
  toolbarHelp?.removeAttribute("data-show-help");
  toolbarHelp = trigger;
  trigger?.setAttribute("data-show-help", "");
}
for (const id of ["overview-atp", "overview-nadh", "overview-energy"]) {
  const trigger = mapUI[id];
  const dismiss = () => { if (toolbarHelp === trigger) showToolbarHelp(null); };
  trigger.addEventListener("pointerenter", event => {
    if (event.pointerType !== "touch") showToolbarHelp(trigger);
  });
  trigger.addEventListener("pointerleave", dismiss);
  trigger.addEventListener("focus", () => {
    if (trigger.matches(":focus-visible")) showToolbarHelp(trigger);
  });
  trigger.addEventListener("blur", dismiss);
  trigger.addEventListener("click", dismiss);
  trigger.addEventListener("keydown", event => { if (event.key === "Escape") dismiss(); });
}
mapUI["overview-energy"].addEventListener("click", event => {
  const trigger = event.currentTarget;
  trigger.setAttribute("aria-pressed", String(trigger.getAttribute("aria-pressed") !== "true"));
  drawCascade();
});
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
  if (!event.defaultPrevented && event.key === "Escape" && overview.pin && !ui.settings.open && !ui["pathway-drawer"].open) pinAtom(null);
});
new ResizeObserver(layoutOverview).observe(scroller);
