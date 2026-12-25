# BoxCox: instructions for AI agents

MATLAB code for maximum likelihood regression with Box–Cox or exponential transformations of the dependent variable and the regressors, optionally with a heteroskedastic error. Model, options and output fields: [README.md](README.md). Below, `<BoxCox>` is the folder that holds this file and `<Tools>` a clone of https://github.com/czaj/Tools.

## Files

- `BOXCOX.m`: `Results = BOXCOX(INPUT,EstimOpt)`, the function a user calls (or `BOXCOX_loop`). Checks the options, estimates with `fminunc`, computes the covariance matrix, prints the table.
- `LL_boxcox.m`: negative log-likelihood of each observation for the full parameter vector (one position for Y, each regressor and each variance variable).
- `LL_boxcox_MATlike.m`: objective for `fminunc`; maps the estimated parameters to the full vector and sums.
- `BOXCOX_loop.m`: `[Results,LL] = BOXCOX_loop(INPUT,EstimOpt,k)`, repeated estimation from random starting values; returns the run with the highest log-likelihood (with `EstimOpt.OutputFile` that run is estimated once more, so that the file holds what is returned).
- `demo.m`: six models on simulated data. `tests/`: `run_BoxCox_tests.m`, `test_boxcox.m`.

## Running

- Needs the Optimization Toolbox, the Statistics and Machine Learning Toolbox and Tools on the path. Nothing asks for input or opens a window, so everything runs under `matlab -batch`:

      matlab -batch "addpath('<BoxCox>'); addpath(genpath('<Tools>')); my_script"

- Demo (a few seconds): replace `my_script` by `demo`.
- Tests (about 20 s, exit code 1 if a check fails): `matlab -batch "run('<BoxCox>/tests/run_BoxCox_tests.m')"`. Run them after every change to an `.m` file and add a check for every defect you fix.
- `EstimOpt.Diagnostics = 'off'` shortens the log. To keep the printed output away from the screen use `[txt,Results] = evalc('BOXCOX(INPUT,EstimOpt)')`.
- After an estimation check `Results.gain`: above 0.001 or `NaN` means that the maximum of the likelihood was not reached (a warning is printed; see README, Convergence). The exit flag of `fminunc` does not tell: it is usually 5 in both cases.
- Standard errors that are `NaN` for every parameter (with a warning) mean that the matrix behind them is not positive definite: the estimates are not at a maximum, a parameter is not identified, a regressor with an exponential transformation varies little around a large mean (subtract a constant from it: the same model), or `HessEstFix = 0` was used. Do not report such estimates before the cause is known (README, Standard errors).
- For a fixed data set the result is deterministic; `BOXCOX_loop` draws its starting values from the global random stream (`rng`).
- `BOXCOX` leaves the last point of `fminunc` in `global B_backup` (through `outputf` of Tools) and sets `format shortG; format compact`. It never starts from `B_backup` itself; starting values go into `EstimOpt.b0`. With Tools before 25 December 2026 run `clear global B_backup` before estimating a DCE or CDM model in the same session, or it may start from these values.

## Conventions of the owner

- Standard errors from the inverse of the observed Hessian: the default (`EstimOpt.HessEstFix = 3`). Use BHHH (1, 2) only when the user asks for it, and do not use 0 for inference (see README, Standard errors). The line "Covariance matrix:" of the output says which one the table has. Results estimated before 25 December 2026 without the option have BHHH standard errors. No robust (sandwich) covariance unless the user asks for it.
- Report estimates with standard errors and significance stars, `***` p<0.01, `**` p<0.05, `*` p<0.10, with the legend, and keep non-significant estimates.
- The stars printed for `Theta`, `Sigma` and `Lambda` test the reported value against 0. Say what is tested, or compute the relevant test (`Lambda` = 1 linear, `Lambda` = 0 logarithm, `Theta` = 1 no effect, which is 0 in `Results.bhat`) from `Results.bhat` and `Results.std`. `Results.ihess`, for joint tests, has no rows for fixed parameters; `Results.bhat` does (its elements that belong to `ihess` are `Results.bhat(~isnan(Results.std))`).

## Where the results are

`BOXCOX` writes a results file only when `EstimOpt.OutputFile` is set, so set it whenever you estimate a model for the user, for example `EstimOpt.OutputFile = fullfile(pwd,'boxcox_<model>.xlsx')`. If that file exists it is kept and the new one is `boxcox_<model>(1).xlsx`: take the name from `Results.OutputFile`. After you estimate a model for the user, always tell the user where the results are: give a link to the results file (the path on the line `Results saved to:` at the end of the output, also in `Results.OutputFile`) and, when the user may want the full screen output, to the log (`Screen output saved to:`, `Results.OutputLog`; `BOXCOX` reports a log only if a diary is on). Quote estimates from that file or from the returned struct, with standard errors and significance stars (*** p<0.01, ** p<0.05, * p<0.10).

## Changing the code

- Keep changes minimal and in the style of the file; do not reformat or rename. The files use Windows line endings in a working tree with `core.autocrlf=true`; check `git diff --stat` before committing.
- A transformation parameter shared by several variables occupies several positions of the full parameter vector. Derivatives with respect to it must be summed over all of them (`EstimOpt.TransActiveAll`, `EstimOpt.TransStructX`).
- Do not change defaults, option names or the layout of `Results` without the owner's decision: existing scripts depend on them.
