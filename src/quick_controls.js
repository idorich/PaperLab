const speedPreference = "paperlab.playback-speed";
const speedInputs = [ui["playback-speed"], ui["quick-speed-input"]];
const speedValues = document.querySelectorAll("[data-speed-value]");
const quickControls = ui["quick-controls"];
const representationControl = ui["molecule-view"];
let quickTrigger = null;

function setPlaybackSpeed(value) {
  const speed = Number(value);
  if (!finite(speed) || speed < Number(speedInputs[0].min) || speed > Number(speedInputs[0].max)) return;
  playbackSpeed = speed;
  const text = `${speed}×`;
  for (const input of speedInputs) {
    input.value = speed;
    input.setAttribute("aria-valuetext", text);
  }
  for (const output of speedValues) output.value = text;
}

try { setPlaybackSpeed(localStorage.getItem(speedPreference) ?? 1); } catch { setPlaybackSpeed(1); }
for (const input of speedInputs) {
  input.addEventListener("input", () => {
    setPlaybackSpeed(input.value);
    try { localStorage.setItem(speedPreference, playbackSpeed); } catch { /* keep the session preference */ }
  });
}

const quickRepresentations = [...representationControl.options].map(option => {
  const button = node("button", option.value === "auto" ? "Automatic" : option.textContent, "button");
  button.type = "button";
  button.value = option.value;
  button.addEventListener("click", () => {
    representationControl.value = option.value;
    representationControl.dispatchEvent(new Event("change"));
    closeQuickControls();
  });
  return button;
});
ui["quick-representation"].append(...quickRepresentations);

function closeQuickControls(restoreFocus = false) {
  if (quickControls.hidden) return;
  quickControls.hidden = true;
  if (restoreFocus) quickTrigger?.focus({ preventScroll: true });
  quickTrigger = null;
}

function openQuickControls(kind, x, y, trigger = null) {
  hideControlTooltip();
  ui["quick-speed"].hidden = kind !== "speed";
  ui["quick-representation"].hidden = kind !== "representation";
  quickControls.hidden = false;
  quickTrigger = trigger;
  const width = quickControls.offsetWidth;
  const height = quickControls.offsetHeight;
  const left = kind === "speed" ? x - width / 2 : x;
  const top = y >= height + 12 ? y - height - 6 : y + 8;
  quickControls.style.left = `${Math.max(6, Math.min(innerWidth - width - 6, left))}px`;
  quickControls.style.top = `${Math.max(6, Math.min(innerHeight - height - 6, top))}px`;
  if (kind === "speed") ui["quick-speed-input"].focus({ preventScroll: true });
  else {
    for (const button of quickRepresentations) {
      button.setAttribute("aria-pressed", String(button.value === representationControl.value));
    }
    quickRepresentations.find(button => button.value === representationControl.value)?.focus({ preventScroll: true });
  }
}

for (const button of [ui.play, mapUI["overview-play"]]) {
  button.addEventListener("contextmenu", event => {
    event.preventDefault();
    const { left, width, top } = button.getBoundingClientRect();
    openQuickControls("speed", left + width / 2, top, button);
  });
}
ui.canvas.addEventListener("contextmenu", event => {
  const bounds = ui.canvas.getBoundingClientRect();
  const previous = pointer;
  pointer = { x: event.clientX - bounds.left, y: event.clientY - bounds.top };
  const hit = pointedAtom();
  pointer = previous;
  if (!hit?.id) return;
  event.preventDefault();
  pointer = null;
  showAtomTooltip();
  previewAtom(null);
  openQuickControls("representation", event.clientX, event.clientY);
});
surface.addEventListener("contextmenu", event => {
  if (!cascadeHit(event)?.id) return;
  event.preventDefault();
  showOverviewAtomTooltip(event, null);
  previewAtom(null);
  openQuickControls("representation", event.clientX, event.clientY);
});
document.addEventListener("pointerdown", event => {
  if (!quickControls.contains(event.target)) closeQuickControls();
});
window.addEventListener("resize", () => closeQuickControls());
