"""Browser regressions for overview energy, carrier timing, and the reaction endpoint."""

from argparse import ArgumentParser
from pathlib import Path

from playwright.sync_api import expect, sync_playwright


def check_energy_marks(page):
    page.wait_for_function("overview.layout")
    for mode, first_direction in (("cellular", 1), ("chemical", -1)):
        result = page.evaluate("""mode => {
          ui['energy-condition'].value = mode;
          layoutOverview();
          const checks = [];
          for (const index of [0, 5]) {
            seekOverview(overview.timeline.reactions[index].start);
            const station = overview.layout.stations[index];
            const { left, width, netStartY, netEndY } = station;
            const tickAt = (x, y) => {
              const pixels = overviewContext.getImageData(Math.round(x - scroller.scrollLeft), Math.floor(y) - 1, 1, 3).data;
              return [0, 4, 8].some(i => pixels[i + 3] === 255 && pixels[i] < 190 &&
                pixels[i + 1] < 205 && pixels[i + 2] < 195);
            };
            const visibility = [false, true, false].map(open => {
              mapUI['overview-energy'].open = open;
              drawCascade();
              return [tickAt(left + 8, netStartY), tickAt(left + width - 8, netEndY)];
            });
            checks.push({
              visibility,
              direction: Math.sign(netEndY - netStartY),
              counted: Math.abs(station.netEnd - station.netStart - station.step.delta * station.slots.length) < 1e-8,
            });
          }
          return checks;
        }""", mode)
        assert result[0]["direction"] == first_direction, (mode, result)
        for tick in result:
            assert tick["visibility"] == [[False, False], [True, True], [False, False]], (mode, tick)
            assert tick["counted"], (mode, tick)


def check_carrier_timing(page):
    for mode in ("keyframes", "continuous"):
        page.locator("#playback-mode").evaluate("""(input, mode) => {
          input.value = mode;
          input.dispatchEvent(new Event('change'));
        }""", mode)
        for index, progress, name, atp, nadh in (
            (0, .30, "ATP", "0", "0"),
            (0, .66, "ADP", "−1", "0"),
            (5, .27, "NAD⁺", "−2", "0"),
            (5, .60, "NADH", "−2", "+2"),
            (5, .27, "NAD⁺", "−2", "0"),
            (6, .42, "ADP", "−2", "+2"),
            (6, .65, "ATP", "0", "+2"),
            (9, .73, "ATP", "+2", "+2"),
        ):
            observed = page.evaluate("""([index, progress]) => {
              const reaction = overview.timeline.reactions[index];
              seekOverview(reaction.start + timeAtProgress(reaction.plan, progress) / reaction.rate);
              const station = overview.layout.stations[index];
              const scene = cascadePose(station, pathwayPosition().progress);
              return [station.carrierBadges[0].name.textContent,
                mapData().metabolites[carrierSpecies(scene.step, scene.bonds, scene.positions.has('ntpa'))].label,
                mapUI['overview-atp'].textContent, mapUI['overview-nadh'].textContent];
            }""", [index, progress])
            assert observed == [name, name, f"ATP: {atp}", f"NADH: {nadh}"], (mode, index, progress, observed)


def check_reaction_endpoint(page):
    page.locator("#overview-toggle").click()
    labels = page.evaluate("""() => {
      const labels = [];
      const drawLabel = label;
      try {
        label = (text, ...args) => { labels.push(text); drawLabel(text, ...args); };
        selectStep(9);
      } finally { label = drawLabel; }
      return labels;
    }""")
    assert "Net ΔG" in labels and "Reference reactions · molecule motion" in labels, labels
    assert "Illustrative barriers" in labels and "Forward reaction sequence" in labels, labels
    page.evaluate("selectStep(5)")
    scrub = page.get_by_role("slider", name="Reaction progress")
    scrub.press("End")
    expect(page.locator("#position")).to_have_text("100%")
    expect(page.locator("#frame-title")).to_have_text("Products")
    scrub.press("ArrowLeft")
    expect(scrub).to_have_value("999")
    expect(scrub).to_have_attribute("aria-valuetext", "99%")
    expect(page.locator("#position")).to_have_text("99%")
    page.evaluate("seekProgress(.9999)")
    expect(scrub).to_have_value("999")
    expect(page.locator("#frame-title")).to_have_text("Phosphate attacks")


def check_narrow_layout(page):
    page.wait_for_function("overview.layout")
    page.evaluate("seekOverview(overview.timeline.reactions[5].completedAt - 1)")
    closed = page.locator("#overview-scroll").bounding_box()
    page.locator("#overview-energy summary").tap()
    explanation = page.locator("#overview-energy .flyout")
    expect(explanation).to_be_visible()
    expect(page.locator("#overview-energy-values")).to_contain_text("Step 6")
    box = explanation.bounding_box()
    scene = page.locator("#overview-scroll").bounding_box()
    assert box["y"] + box["height"] <= scene["y"], (box, scene)
    assert scene["height"] > closed["height"] * .65, (closed, scene)
    assert page.evaluate("document.documentElement.scrollWidth === innerWidth")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--chromium", help="Path to an installed Chrome or Chromium binary")
    parser.add_argument("--preview", type=Path, default=Path(__file__).resolve().parents[1] / "index.html")
    args = parser.parse_args()
    url = args.preview.resolve().as_uri() + "#overview"
    errors = []
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(executable_path=args.chromium)
        page = browser.new_page(viewport={"width": 1440, "height": 900}, device_scale_factor=1)
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.goto(url)
        check_energy_marks(page)
        check_carrier_timing(page)
        check_reaction_endpoint(page)
        mobile = browser.new_page(viewport={"width": 320, "height": 608}, is_mobile=True, has_touch=True)
        mobile.on("pageerror", lambda error: errors.append(str(error)))
        mobile.goto(url)
        check_narrow_layout(mobile)
        assert not errors, errors
    print("Optional ticks, carrier timing, reaction labels, endpoint, and narrow-screen help passed.")


if __name__ == "__main__":
    main()
