# Documentation

## Inputs

| Load | Why |
|:--|:--|
| `make.jl`, `figures.jl`, `formulas.jl` | build, figures computed at build time, formulas generated with Symbolics |
| `src/*.md` | the pages (Theory, Guides, Reference) |
| `references/docs_design.md` | the design shared with the other packages, pages, formulas, figures |

## Process

Formulas are generated, never typed by hand; figures come in a light and a dark variant; the shared CSS stays identical
across repositories; the original-research attributions stay.
- `make.jl` sets `canonical = "https://rcalxrc08.github.io/VibratoMonteCarlo.jl/"` in `Documenter.HTML`, so search engines index one copy of each page; change it with the deployment.
- GR is capped at 0.73.27 in `Project.toml`: from 0.73.28 (0.73.29 included), once a process has drawn a few
  figures, GR draws new colours with its colormap's (purple, grey) instead of the theme's
  ([sciapp/gr#210](https://github.com/sciapp/gr/issues/210), closed as fixed in 0.73.29, which still does it;
  checked 2026-12-11). Remove the cap when a GR release draws `docs/figures.jl` in the theme colours.

## Outputs

`julia --project=docs docs/make.jl` builds `docs/build`; `DeployPage.yml` publishes it.
