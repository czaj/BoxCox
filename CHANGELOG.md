# Changelog

## 1.1.0 (26 December 2026)

Estimate again:

- **Models in which the search stopped before the maximum of the likelihood**, with the same
  exit flag as at the maximum: an exponential transformation with a negative parameter of a
  regressor of its own, or with a parameter shared by Y and regressors; an exponential
  transformation of Y from values of about 10 on; two or more variance variables; and ordinary
  Box-Cox models in which Y or a regressor is of the order of 1000 or more. `BOXCOX` now goes on
  to the maximum and reports in `Results.gain` whether it was reached; a stored result can be
  checked by estimating it again. Results that were at the maximum are unchanged.

Standard errors to recompute:

- Models in which several variables share one transformation parameter, with BHHH standard errors
  (`HessEstFix = 1`, the default of 1.0.0, or 2): the standard errors were wrong (in examples by
  50% to 250%), and so was the gradient with `GradObj = 'on'`.
- `HessEstFix = 3` (numerical Hessian) gave `NaN` or arbitrary numbers; it is now the observed
  Hessian.
- Tables with standard errors of 0.0000 and p-values `NaN`: the matrix behind them was not
  positive definite and none of the standard errors of the model can be relied on. They are now
  `NaN`, with a warning.
- Models with a transformed regressor that varies little around a large mean (such as values from
  10 to 11 or from 15 to 16) with `HessEstFix = 1`, the default of 1.0.0: the standard errors of its
  coefficient, of its transformation parameter and of the constant can be off by up to 100%, because
  the scores are not accurate enough. Those of the new default are right, and so are those of
  `HessEstFix = 2`.

Changed default (a value that you set yourself is kept):

- **Standard errors come from the inverse of the observed Hessian** (`HessEstFix = 3`), as in the
  DCE, CDM and DistFit packages; the default was BHHH, the inverse of the outer product of the
  scores. Estimates and log-likelihoods do not change. For a correct model the two usually differ
  little (up to 6% in five models of `demo.m`), for a misspecified one by more. With a Box-Cox
  variance variable that has values close to 1 (model 5 of `demo.m`) BHHH is far off also for a
  correct model: in a simulation 1.5 times the spread of the estimates, the new standard errors
  0.98 to 1.01 times. The Hessian is calculated in parameters that are centred at the means of the
  variables, so that the standard errors of a transformed regressor with little variation do not
  depend on the last digits of the search. The output says which matrix was used. The old behaviour:
  `EstimOpt.HessEstFix = 1`.

Fixed: crashes when Y and two or more regressors share the exponential parameter and with some
option values; start values of exponential variance parameters; the option `'central'`;
`BOXCOX_loop` returns the best run also when a results file is written; the error `BOXCOX:Tools`
before the estimation when Tools or its subfolders are not on the path.

New: `EstimOpt.OutputFile` writes the table to a file, `Results.OutputFile` and the last line of
the output say where it is. An existing file is kept, the new one is `<name>(1).xlsx`,
`<name>(2).xlsx`, ...; `EstimOpt.xlsOverwrite = 1` replaces it. Tests
(`tests/run_BoxCox_tests.m`), a full README, `AGENTS.md` for AI coding agents.
