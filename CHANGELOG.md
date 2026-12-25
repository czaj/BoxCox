# Changelog

## Unreleased (after 1.0.0)

Estimate again:

- **Models in which the search stopped before the maximum of the likelihood**, with the same
  exit flag as at the maximum: an exponential transformation with a negative parameter of a
  regressor of its own, or with a parameter shared by Y and regressors; an exponential
  transformation of Y from values of about 10 on; two or more variance variables; and ordinary
  Box-Cox models in which Y or a regressor is of the order of 1000 or more. `BOXCOX` now goes on
  to the maximum and reports in `Results.gain` whether it was reached; a stored result can be
  checked by estimating it again. Results that were at the maximum are unchanged.

Standard errors to recompute:

- Models in which several variables share one transformation parameter, with the default
  `HessEstFix`: the standard errors were wrong (in examples by 50% to 250%), and so was the
  gradient with `GradObj = 'on'`.
- `HessEstFix = 3` (numerical Hessian) gave `NaN` or arbitrary numbers; it is now the observed
  Hessian.
- Tables with standard errors of 0.0000 and p-values `NaN`: the matrix behind them was not
  positive definite and none of the standard errors of the model can be relied on. They are now
  `NaN`, with a warning.

Fixed: crashes when Y and two or more regressors share the exponential parameter and with some
option values; start values of exponential variance parameters; the option `'central'`;
`BOXCOX_loop` returns the best run also when a results file is written.

New: `EstimOpt.OutputFile` writes the table to a file, `Results.OutputFile` and the last line of
the output say where it is; tests (`tests/run_BoxCox_tests.m`), a full README, `AGENTS.md` for AI
coding agents.
