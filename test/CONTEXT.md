# Tests

## Inputs

| Load | Why |
|:--|:--|
| `runtests.jl` | the explicit list of the files, all included, or those of `test_args` |
| `utils.jl` | backends loaded, model constructors, `test_value_and_derivatives` |
| `context.jl` | the context layers follow the code: run it after moving, adding or renaming a file (seconds) |
| `references/testing.md` | what each file covers, seeds and tolerances, durations |
| `references/method_limits.md` | settings known to miss a tolerance |
| `references/workflows.md` | commands, CI, the GPU project |

## Process

Add a test to the file of the stage it checks; a new file goes into `runtests.jl` and one line of `files` in `.github/workflows/CI.yml` (a job per line, in parallel; `context.jl` checks it), and guards on `TEST_UTILS_LOADED`.
Test through the public API (exported or documented names), so that uncovered code is dead code, code of a GPU or a rule of
an AD back-end (#99); a test of an internal that no price can isolate says why in a comment, "Internals on purpose".
Calibrate a tolerance on the spread over several seeds, not on one run. GPU tests go to `cuda/runtests.jl` (opt-in, own
project).

## Outputs

`julia --project -e 'import Pkg; Pkg.test()'`: about 12 minutes on Julia 1.11 (`Pkg.test(test_args = ["levy", "plans"])` runs `levy.jl` and `plans.jl` only); `cuda/runtests.jl` about 4 minutes on an
MX150.
