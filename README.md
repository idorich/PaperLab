# PaperLab

PaperLab builds a self-contained glycolysis explorer from the Python reaction data and browser UI in `src/`.

## Local preview

Run `python src/build_data.py` from the repository root to regenerate `index.html`. Open the generated file in a browser and reload it after each build. Pass `--preview PATH` to also refresh a bookmarked preview file elsewhere on this PC.

Keep drafts on a local working branch. GitHub Pages publishes from `main` in the public repository. After milestone approval, verify the build and interaction, fetch `origin/main`, and integrate the approved milestone into the publishing branch. Push explicitly to `origin/main` and verify the result at the [public site](https://idorich.github.io/PaperLab/).

## Overview data

The vertical desktop scale uses cumulative reaction free energy per mole of starting glucose. The mobile map shows the same values left to right. Use the settings to review the selected conditions. The overview defaults to a consistent [approximate erythrocyte profile](https://www.rose-hulman.edu/~brandt/Chem330/Glycolysis_handout.pdf#page=14).

Carbon provenance is specified for the glycolytic carbon backbone in `src/pathway_overview.py`. The two triose copies retain distinct origins, even where the map displays a single stage with a count of two.
