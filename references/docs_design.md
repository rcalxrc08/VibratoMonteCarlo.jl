# Documentation design

_The Documenter site: who reads it, what each page is for, how it looks._ (Layer 3 reference: stable facts, loaded only when a stage CONTEXT.md lists it.)

## The reader

A quant or a Julia programmer who simulates a price and needs its Greeks, and gets noise or zero. Also a researcher interested in Vibrato Saltando or in the Spectral Theorem.

What the package does and similar ones do not, in the order the home page shows it, each with code and its result:

1. The Greeks of a binary option are right, at any order, where those of a plain simulation are zero or noise.
2. Models with jumps have a method of their own, Vibrato Saltando.
3. The gamma of an American option contains the exercise boundary in Black–Scholes.

## The pages

One job for each page ([Diataxis](https://diataxis.fr)): a tutorial, how-to guides, explanations, a reference. `make.jl` has their order.

| Page | The question it answers |
|:--|:--|
| `index.md` | What is it, and is it for me? |
| `tutorial.md` | What goes wrong in a plain simulation, and how do I repair it? |
| `methods.md` | Which method for my model, and what can it not do? |
| `usage.md` | How do I price a smile or an American option, and get an error? |
| `ad.md` | Which differentiation package? |
| `gpu.md` | How do I use a GPU? |
| `lrm.md`, `vibrato.md`, `spectral.md`, `refinements.md`, `american.md` | Why does it work? All the mathematics, with its proofs |
| `api.md`, `references.md` | Reference |

- An address never disappears. FinancialFFT.jl links to these headings of `spectral.md`: keep `#dual-spectral-theorem`, `#The-general-dual-theorem`, `#The-Fourier-dictionary`, `#The-multipliers-of-the-models`, `#Where-the-two-theorems-meet`, `#Algorithm-and-properties`, `#Integrability,-and-the-same-limit-in-Monte-Carlo`. The personal website links to `vibrato/#Vibrato-Saltando-Montecarlo`, and FinancialMonteCarlo.jl has linked to `lrm/#Pathwise-Method`.
- Vibrato Saltando and the Spectral Theorem are original work of the author (Nicola Scaramuzzino): the home page, the History note of `spectral.md` and the "Original contribution" note of `vibrato.md` say so. Keep it.

## Rules for the content and the look

They are those of FinancialCalibrator.jl, in its `references/docs_design.md`: the answer first, plain English, no internal names nor issue numbers, a table only for a lookup with two or three columns, one picture on the home page. For this package:

- A limit that changes a result is in `methods.md` ("What each method cannot do"), or in `usage.md` for American options. `references/method_limits.md` has the measurements behind it.
- A Greek on a page is next to the formula, or to `CosMethod` of FinancialFFT.
- A statement of the theory is `!!! theorem "…"` with its hypotheses, and its proof `!!! details "Proof"`.

## How it is built

- Derived formulas are never typed by hand: `docs/formulas.jl` generates them with Symbolics at build time from `VibratoMonteCarlo.log_density`, and each is shown by an `@eval` block calling `Main.DocumentationFormulas.<name>()`. Simplify with `δ = √h` as a plain symbol, since Symbolics does not cancel `sqrt(T)`. Check new formulas numerically before publishing them.
- `figures.jl` draws the picture of the home page (an SVG written by hand, from the variables of its `@example` block) and the figures of the guides, in a light and a dark variant.
- Citations are `[key](@cite)` (DocumenterCitations, author-year) with the entries in `docs/src/refs.bib`.
- `style.css`, `site.css`, `home.css`, `figures.css`, `theme.js` and `page.js` are identical in the docs of all the rcalxrc08 packages: edit them together.
- The logo is drawn by `etc/logo.jl`; `make.jl` copies it and the favicon from `etc/`.
- Local preview: `CI=true julia --project=docs docs/make.jl`, three minutes, then serve `docs/build` over HTTP. `DeployPage.yml` publishes the site from Actions.
