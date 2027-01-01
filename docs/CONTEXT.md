# Documentation

## Inputs

| Load | Why |
|:--|:--|
| `make.jl`, `figures.jl`, `formulas.jl` | build, figures computed at build time, formulas generated with Symbolics |
| `src/*.md` | the pages (Tutorial, Guides, Explanation, Reference) |
| `references/docs_design.md` | the design shared with the other packages, pages, formulas, figures |

## Process

Formulas are generated, never typed by hand; figures come in a light and a dark variant; the shared CSS stays identical
across repositories; the original-research attributions stay.
- `make.jl` sets `canonical = "https://rcalxrc08.github.io/VibratoMonteCarlo.jl/"` in `Documenter.HTML`, so search engines index one copy of each page; change it with the deployment.
- GR excludes 0.73.28 and 0.73.29 in `Project.toml` (`"0.73 - 0.73.27, 0.73.30"`): once a process has drawn a few
  figures, those two releases draw new colours with GR's colormap (purple, grey) instead of the theme's
  ([sciapp/gr#210](https://github.com/sciapp/gr/issues/210)). 0.73.30 draws like 0.73.27 (checked 2026-12-13 on the
  seven docs builds against the sites built with 0.73.27: the same colours on every page, but for the shades of
  FinancialMonteCarlo's hero gradient, within 10/255). Both stop drawing new colours after about 900 distinct colours
  in one process; the figures the docs draw with GR stay well below.

## Outputs

`julia --project=docs docs/make.jl` builds `docs/build`; `DeployPage.yml` publishes it.
