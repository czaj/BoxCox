# BoxCox

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25133492.svg)](https://doi.org/10.5281/zenodo.25133492)

Box–Cox regression in MATLAB: maximum likelihood estimation of a regression in which the dependent variable and any of the regressors can be transformed with a Box–Cox or an exponential transformation whose parameters are estimated together with the coefficients, optionally with an error variance that depends on covariates.

## Model

For observation *i*

    t_Y(y_i) = sum_k beta_k * t_k(x_ik) + e_i,     e_i ~ N(0, s_i^2),     s_i = sigma * prod_m h_m(z_im)

Each variable has its own entry in `EstimOpt.TransStruct`:

| entry | transformation | estimated parameter | shown in the table as |
|---|---|---|---|
| positive number | Box–Cox: `(v^lambda - 1)/lambda`, `log(v)` at `lambda = 0`; `v` must be positive | `lambda` | `Lambda`: `lambda` |
| negative number, regressor | exponential: `exp(theta*x)` | `theta` | `Theta`: `exp(theta)`, so that the transformed variable is `Theta^x` |
| negative number, dependent variable | exponential: `exp(alpha*y)`, `alpha > 0` | `log(alpha)` | `Theta0`: `exp(alpha)` |
| `NaN` or 0 | none | | `NaN` |

Variables with the same number share one parameter (for example `[1 NaN 1 1]`: one `lambda` for Y and two regressors). A regressor that shares the negative number of the dependent variable is transformed with the same `alpha`; a variance variable that shares it enters with `theta = log(alpha)`, and its row of the table shows `alpha`, not `exp(alpha)`.

The standard deviation of the error is multiplied by `abs((z^lambda - 1)/lambda)` for a Box–Cox entry and by `exp(theta*z)` for an exponential entry of each column `z` of `INPUT.Xh`. A Box–Cox variance variable must be greater than 1; if the minimum of one of them is not, every Box–Cox variance variable is shifted so that its minimum is 1.01 and a warning is printed.

The likelihood is that of `y`: it contains the Jacobian of the transformation of the dependent variable, `(lambda - 1)*log(y)` or `log(alpha) + alpha*y`.

Keep the variables of an exponential transformation at a moderate scale: `exp(theta*x)` overflows during the search when `theta*x` gets large, and `fminunc` then stops with `returned Inf`. From a regressor with large values that vary little, such as a calendar year, subtract a constant `c`. The model stays the same: `theta`, `sigma` and the log-likelihood do not change, and the coefficient is multiplied by `exp(theta*c)`.

## Requirements

- MATLAB with the Optimization Toolbox (`fminunc`) and the Statistics and Machine Learning Toolbox (`regress`, `normcdf`; `unifrnd` and `normrnd` in `BOXCOX_loop` and the demo). Tested with R2026b.
- The [Tools](https://github.com/czaj/Tools) library: `cprintf`, `rgb`, `numdiff`, `outputf`, `pv`, `star_sig`, `star_sig_cell`, and `jacobianest`, `hessian` from its `DERIVESTsuite` folder (needed for the default standard errors). Without them `BOXCOX` stops with the error `BOXCOX:Tools` before the estimation.

## Installation

    git clone https://github.com/czaj/BoxCox.git
    git clone https://github.com/czaj/Tools.git

and in MATLAB

```matlab
addpath('<path>/BoxCox');
addpath(genpath('<path>/Tools'));
```

## Example

```matlab
rng(1);
n = 2000;
x = 1 + 2*rand(n,1);
INPUT.Xa = [ones(n,1), x];                                   % regressors; the constant is a column of ones
INPUT.Y = (1 + 0.5*(2 + 1*x + 0.5*randn(n,1))).^(1/0.5);     % (Y^0.5 - 1)/0.5 = 2 + x + e, sd(e) = 0.5

EstimOpt.TransStruct = [1 NaN NaN];    % Box-Cox for Y; constant and x not transformed
EstimOpt.NamesY = {'y'};
EstimOpt.NamesA = {'const';'x'};
EstimOpt.Diagnostics = 'off';          % no fminunc diagnostics block
EstimOpt.OutputFile = 'boxcox_results.xlsx';                 % optional: table and statistics in a file
Results = BOXCOX(INPUT,EstimOpt);
```

prints the iterations of the optimiser and (R2026b)

```
                           Box-Cox-exponential regression model

Linear coefficients                           Transformation coefficients
var       coef.      st.err.   p-value        param.  active     coef.      st.err.   p-value
y                                             Lambda0      1    0.5021***    0.0611    0.0000
const    1.9593***    0.0650    0.0000        NaN          0       NaN          NaN       NaN
x        1.0228***    0.1376    0.0000        NaN          0       NaN          NaN       NaN

Standard deviation of the error parameter
var       coef.      st.err.   p-value
Sigma    0.5025***    0.0675    0.0000

LL at convergence: -3636.5523
Covariance matrix: inverse of the numerical (observed) Hessian
[...]
Results saved to: <current folder>\boxcox_results.xlsx
```

`demo.m` estimates six further models (both transformations, two parameters, with and without heteroskedasticity) on simulated data: `matlab -batch "addpath('<path>/BoxCox'); addpath(genpath('<path>/Tools')); demo"`, a few seconds.

## Input

`Results = BOXCOX(INPUT,EstimOpt)`

- `INPUT.Y`: n-by-1 dependent variable.
- `INPUT.Xa`: n-by-NVARA regressors. A constant is not added: include a column of ones.
- `INPUT.Xh` (optional): n-by-NVARH variables of the error variance.

Missing values are not handled: remove the rows with `NaN` first (otherwise `fminunc` stops with `Objective function is undefined at initial point` or `returned NaN when evaluated`).

`[Results,LL] = BOXCOX_loop(INPUT,EstimOpt,k)` estimates the model `k` times, the first time from the usual starting values and then from these values multiplied by random factors between 0.3 and 1.8 (set `rng` first to make this repeatable), and returns the run with the highest log-likelihood and the `k` log-likelihoods. A run that stops with an error (random starting values from which `exp(theta*x)` overflows) is reported with a warning and has the log-likelihood `NaN`; the others count. A starting value of 0 stays 0: to vary the exponential transformation parameters, which start at 0 by default, give other values in `EstimOpt.b0`.

## Options (fields of `EstimOpt`, all optional)

| field | default | meaning |
|---|---|---|
| `TransStruct` | no transformation of Y and Xa; exponential for every column of Xh | Row vector with one entry for Y, one for each column of Xa and one for each column of Xh (see Model). If the entries for Xh are left out, an exponential variance function with a separate parameter for each column is assumed. Every column of Xh must have an entry different from `NaN`. |
| `TransActive` | all parameters estimated | Vector with an entry for Y, for each column of Xa and for each column of Xh (also when `TransStruct` leaves out those for Xh); a 0 in the first position of a parameter fixes it at the value in `NotActive`. |
| `NotActive` | | Values of the fixed parameters, in the order of `TransStruct` (`lambda`, `theta`, or `log(alpha)` for the exponential transformation of Y). `TransStruct = [1 NaN NaN]`, `TransActive = [0 0 0]`, `NotActive = 0` is the log-linear model. |
| `b0` | OLS of Y on Xa; 1 for Box–Cox and 0 for exponential parameters; log of the OLS residual standard deviation | Starting values: `[beta; estimated transformation parameters in the order of TransStruct; log(sigma)]`. A vector of the wrong length is ignored with a warning. |
| `HessEstFix` | 3 | Covariance matrix of the estimates: 3 (observed Hessian), 1 or 2 (BHHH) or 0, see Standard errors. Any other value stops with `BOXCOX:HessEstFix` before the estimation. |
| `Algorithm` | `'quasi-newton'` | `'trust-region'` needs `GradObj = 'on'`. |
| `GradObj` | `'off'` | `'off'`: `fminunc` differentiates numerically; `'on'`: the gradient is computed by `numdiff` (also numerical; the package has no analytical gradient). |
| `Hessian` | `'off'`; `'user-supplied'` with `'trust-region'` | `'user-supplied'` gives `fminunc` the BHHH approximation. |
| `FinDiffType` | `'forward'` | `'central'` for central differences (in `fminunc`, in the gradient and in the scores of `HessEstFix = 1`). |
| `MaxIter`, `MaxFunEvals` | 1e6, 1e8 | Limits of `fminunc`. |
| `TolFun`, `TolX` | `EPS` | Tolerances of `fminunc`. |
| `EPS` | 1e-12 | Default tolerance; also the value below which `abs(lambda)` is treated as 0 (logarithm). |
| `FunValCheck`, `Diagnostics` | `'on'`, `'on'` | Passed to `fminunc`; `Diagnostics = 'off'` shortens the output. |
| `NamesY`, `NamesA`, `NamesH` | `'Y'`, `'1'`, `'2'`, ... | Names for the table (cell arrays of character vectors or string arrays). |
| `spacing`, `precision` | 4, 4 | Layout of the printed table. |
| `NP`, `NVARA` | rows of Y, columns of Xa | Read from the data. Leave them unset: they are not compared with the data, and another `NP` gives wrong statistics (`LL0`, `stats`). `Results.EstimOpt` holds both, so remove them before you use it with other data. |
| `OutputFile` | no file | Name of a results file. The table and the statistics of the model are written to it (`.xlsx` if the name has no extension; `.csv` and the other formats of `writecell` work as well). An existing file is kept: the new one gets `(1)`, `(2)`, ... added to its name, and `Results.OutputFile` holds that name. A name without a folder is taken relative to the current folder. With `BOXCOX_loop` the file is written once, for the run that is returned (that run is estimated once more from its starting values). |
| `xlsOverwrite` | 0 | 1 replaces an existing results file (its first sheet, if it is a workbook). |

## Standard errors

| `HessEstFix` | covariance matrix |
|---|---|
| 3 (default) | Inverse of the numerical Hessian of the log-likelihood at the estimates (the observed Hessian, `hessian` of DERIVESTsuite). In a model with a constant it is calculated in parameters in which every transformation has the value 0 and the slope 1 at the mean of its variable, and carried over to the parameters of the table (delta method): in those themselves it would depend on the last digits of the search when a transformed regressor varies little around its mean. |
| 1 | BHHH: inverse of the outer product of the numerical scores (`numdiff`). The default until 25 December 2026, also of version 1.0.0. The standard errors can be off by up to 100%, without a sign, for a transformed regressor that varies little around a large mean (such as values from 10 to 11): use 3 or 2 there. |
| 2 | BHHH with scores from `jacobianest` (slower, more accurate derivatives). |
| 0 | Inverse of the Hessian returned by `fminunc`. With a numerical gradient this matrix is imprecise: in test models its standard errors differed from those of option 3 by up to several hundred percent, and in half of them it was not positive definite. Not recommended. |

The line "Covariance matrix:" under the table, and the same row of the results file, say which one was used. The estimates do not depend on it.

If the matrix is not positive definite, its inverse is not a covariance matrix (variances can be negative): every standard error is then `NaN`, a warning is printed, and the table has no p-values and no stars. The estimates are not at a maximum of the likelihood (see Convergence), a parameter is not identified (collinear regressors, a parameter without effect on the likelihood), or the matrix is inaccurate (option 0). Version 1.0.0 and earlier printed standard errors of 0.0000 with the p-value `NaN` in this case, next to others that looked ordinary but cannot be relied on.

No robust (sandwich) covariance is computed. `p-value` is the two-sided normal test of the reported coefficient against 0, and the stars mean `***` p<0.01, `**` p<0.05, `*` p<0.10. For `Theta` and `Sigma` the reported value and its standard error (delta method) refer to `exp(theta)`, `exp(alpha)` and `sigma`, so the test against 0 is not informative for them: no effect of an exponential transformation is `Theta = 1`. For `Lambda`, 0 is the logarithm and 1 the linear form.

## Convergence

`fminunc` works with a numerical gradient here, and in badly conditioned models it gets stuck before the maximum of the likelihood. Its exit flag does not show this: it is usually 5, as at the maximum. `BOXCOX` therefore computes the gain in the log-likelihood that one more step promises (`Results.gain`). Above 0.001 the search goes on with BHHH steps, once from the point where `fminunc` stopped and once from the linear regression; the better result is returned and a line of the output says so. No steps are added when `fminunc` ended at `MaxIter` or `MaxFunEvals`.

If the maximum is still not reached, a warning is printed and `Results.gain` stays above 0.001. It is `NaN`, also with a warning, when the log-likelihood does not depend on one of the parameters at the estimates (for example because `exp(theta*x)` is practically 0 for every observation) or when its derivatives overflow. Estimate again from the point where the search ended (`EstimOpt.b0 = Results.bhat`, without the fixed parameters), from other starting values or with `BOXCOX_loop`. If the warning stays, the likelihood may have no maximum: `log(alpha)` of an exponential transformation of Y can fall without limit when Y is a linear or concave function of the regressors, and the parameter of a regressor without effect can go to infinity. A `Results.gain` of practically 0 shows a maximum, not that there is no higher one: for an exponential transformation of a regressor compare starting values with `theta` below and above 0.

This matters most for an exponential transformation of a regressor: the default search starts at `theta = 0`, where the transformed variable equals the constant, and when `theta` is negative `fminunc` alone ends at a small positive value instead. `fminunc` also stops early in models in which Y and a regressor share an exponential parameter, with a transformed regressor that has values near 0 (such as shares) or varies little around a large mean, and with two Box–Cox variance variables, or one that has values very close to 1 (model 5 of `demo.m`). With variables that are far from the order of 1 it can happen in every kind of model, also with Box–Cox transformations only.

Version 1.0.0 and earlier did not test for any of this. With them, an estimation from the default starting values can have ended far below the maximum, without a sign, in the models named above and in ordinary Box–Cox models in natural units: with Y or a regressor of the order of 1000 or more (an exponential transformation of Y: of the order of 10 or more). Estimate such models again.

## Output

The table is printed. A file is written only if `EstimOpt.OutputFile` is given; the last line of the output is then `Results saved to: <full path>` (and `Screen output saved to: <full path>` if a diary is on), printed through `printOutputLinks` of Tools when that function is on the path. The returned structure holds

| field | content |
|---|---|
| `bhat`, `std` | `[beta; one value for each transformation parameter, fixed ones included; log(sigma)]` and the standard errors (`NaN` for a fixed parameter; `NaN` for every parameter when the matrix behind them is not positive definite, see Standard errors). |
| `bhat_full`, `std_full` | The same with one entry for Y, each column of Xa and each column of Xh (`NaN` where no transformation). |
| `LL`, `LL0` | Log-likelihood of the model and of the linear model of Y with a constant only. |
| `stats` | `[LL0; LL; 1 - LL/LL0; AICc/n; n; number of estimated parameters]`. |
| `DetailsA`, `DetailsTS`, `DetailsHet`, `DetailsSIG`, `R` | Coefficient, standard error and p-value as reported, by block and stacked. |
| `R_out` | The printed table as a cell array, ready for `writecell(Results.R_out,'file.xlsx')`. |
| `hess`, `ihess`, `jacobian` | Hessian (or BHHH matrix), its inverse, and the scores (`HessEstFix` 1 and 2), for the estimated parameters only: in the order of `bhat`, but without the fixed parameters. The rows of `ihess` belong to `bhat(~isnan(std))` when standard errors are available. |
| `exitf`, `output`, `g`, `b0_old` | Exit flag and output structure of `fminunc`; gradient at the estimates; starting values used. |
| `gain` | Gain in the log-likelihood that one more step promises: practically 0 at the maximum, above 0.001 or `NaN` when it was not reached (see Convergence). |
| `EstimOpt`, `OptimOpt` | Options as used. |
| `OutputFile`, `OutputLog` | Only with `EstimOpt.OutputFile`: full path of the file written (`''` if it could not be written; a warning is printed) and of the diary of the session (`''` if none is on, or if it was started under a relative name in another folder). |

`BOXCOX` sets the display format of the session to `shortG` and `compact`. Its output function (`outputf` of Tools) leaves the last point of `fminunc` in the global variable `B_backup`. `BOXCOX` itself does not read that variable: its starting values are those of `EstimOpt.b0` or its own. The models of the DCE and CDM packages leave values of another estimation aside unless `EstimOpt.UseBackup = 1` (with Tools before 25 December 2026 they take them as starting values when the number of parameters is the same: run `clear global B_backup` first).

## Tests

    matlab -batch "run('<path>/BoxCox/tests/run_BoxCox_tests.m')"

runs `tests/test_boxcox.m` (about 20 s) and ends with an error if a check fails. The test compares the log-likelihood, the gradient and both kinds of standard errors with an independent computation on simulated data, and checks that the true parameters are recovered. It needs Tools on the path or in a folder `Tools` next to `BoxCox`.

## How to cite

Mikołaj Czajkowski. *BoxCox: Box–Cox regression in MATLAB*. Zenodo, [doi:10.5281/zenodo.25133492](https://doi.org/10.5281/zenodo.25133492). Source code: [czaj/BoxCox](https://github.com/czaj/BoxCox). This DOI covers all versions and resolves to the latest one; the DOI of each release is listed on its Zenodo page. Cite the release you used, or give the commit permalink if you used code between releases.

- **Power transformations of the response or regressors.** Box & Cox (1964). [An Analysis of Transformations](https://doi.org/10.1111/j.2517-6161.1964.tb00553.x).

- **Functional form in international benefit transfer: a nine-country application.** Czajkowski et al. (2017). [Choosing a Functional Form for an International Benefit Transfer: Evidence from a Nine-country Valuation Experiment](https://doi.org/10.1016/j.ecolecon.2017.01.005).

## Licence

Creative Commons Attribution 4.0 International (CC BY 4.0), see `LICENSE`. The code comes without warranty of any kind.

Changes since the last release: [CHANGELOG.md](CHANGELOG.md).
