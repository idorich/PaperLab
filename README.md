# PaperLab

PaperLab builds a self-contained glycolysis explorer from the Python reaction data and browser UI in `src/`.

## Local preview

Run `python src/build_data.py` from the repository root to regenerate `index.html`. Open the generated file in a browser and reload it after each build. Pass `--preview PATH` to also refresh a bookmarked preview file elsewhere on this PC.

Run `python tests/check_overview.py` to check the optional energy marks, carrier timing, reaction slider, and narrow-screen help with Python Playwright. Pass `--chromium PATH` to use an installed browser binary.

Keep drafts on a local working branch. GitHub Pages publishes from `main` in the public repository. After milestone approval, verify the build and interaction, fetch `origin/main`, and integrate the approved milestone into the publishing branch. Push explicitly to `origin/main` and verify the result at the [public site](https://idorich.github.io/PaperLab/).

## Overview data

Pane edge ticks share one vertical scale for cumulative net reaction free energy per mole of starting glucose. Coupled molecules follow their individual transfer terms on the same scale. An intermediate keeps its own reference height during each same-compartment handoff. The default cellular profile uses human erythrocyte data for hexokinase and [mouse iBMK estimates](https://doi.org/10.1038/nchembio.2077) for steps 2–10. The individual reaction titles identify the source context. Standard conditions and an approximate red-cell profile are also available.

Handoffs in `src/pathway_overview.py` map the heavy atoms of each intermediate from product to substrate. The build uses those mappings to apply shared endpoint drawings and orthogonal phosphate groups. Direct G3P waits at aldolase while DHAP is converted. Both G3P copies then travel directly to the same docking point at GAPDH. The payoff shares one drawn pose and a ×2 badge, with distinct atom identities for the two copies. Hover or click an atom to trace its mapped appearances, including upcoming reactant previews.
