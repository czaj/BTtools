# BTtools: instructions for AI agents

MATLAB functions for benefit transfer: relative transfer errors (`TEMatrix`) and the minimum tolerance level at which a transferred and an observed value are statistically equivalent (`MTL`, `MTLMatrix`). Definitions, call forms and an example: [README.md](README.md). Below, `<BTtools>` is the folder that holds this file and `<Tools>` a clone of https://github.com/czaj/Tools.

## Files

- `TEMatrix.m`: `TE = TEMatrix(V1,...)`, relative transfer errors, optionally with income adjustment. Needs no MATLAB toolbox (Tools only for its warnings).
- `MTL.m`: `[mtl,x] = MTL(M,E,mtl0,TOSC,no,delta,optimopt)` for one pair of values. `TOSC = 0` (default): two one-sided z-tests, solved with `fmincon`, whose result is replaced by the closed form (below) when it stopped elsewhere; `TOSC = 1`: two one-sided convolutions tests on simulated draws. For other than normal distributions the lines after `V = mvnrnd(M,E,no)` have to be changed, and `M` with them (the comments there show it for lognormal WTP).
- `MTLMatrix.m`: `MTL` (z-tests) for every pair of two sets of values.
- `BT_demo.m`, `BT_demo_data.mat`: nine countries, two programmes; the `.mat` file also holds the results obtained in 2016. `tests/`: `run_BTtools_tests.m`, `test_bttools.m`.

## Running

- Needs the Optimization Toolbox (`fmincon`), the Statistics and Machine Learning Toolbox (`cdf`, `norminv`, `mvnrnd`) and Tools (`cprintf`, `rgb`, `outputf`) on the path. Nothing asks for input or opens a window, so everything runs under `matlab -batch`:

      matlab -batch "addpath('<BTtools>'); addpath(genpath('<Tools>')); my_script"

- Tests (about 10 s, exit code 1 if a check fails): `matlab -batch "run('<BTtools>/tests/run_BTtools_tests.m')"`. Run them after every change to an `.m` file and add a check for every defect you fix.
- `MTL` prints about 40 lines per call (diagnostics and iterations of `fmincon`); use `[txt,mtl] = evalc('MTL(M,E)')` to keep them off the screen, or pass your own `fmincon` options as the seventh argument.
- The convolutions test is slow: two comparisons of `no^2` pairs for every step of size `delta`. Start it from the z-test result (`mtl0`) and choose `no` and `delta` with the time in mind; the complete `BT_demo` takes about 10 minutes. The call with the default settings, `MTL(M,E,[],1)`, typically runs for 10 minutes or longer without any output: it does not hang.
- `MTL` resets the global random number stream on every call (`rng(179424673)`) and changes the display format. If your own code draws random numbers around calls of `MTL`, save `rng` before the call and restore it after.

## What the numbers mean

- `TE(i,j) = (V1(i)*(INC2(j)/INC1(i))^el - V2(j))/V2(j)`: value of site `i` (row, transferred from) used for site `j` (column, observed), as a signed share of the observed value. Not in percent, not in absolute value.
- `MTL` is the smallest tolerance `t` for which the hypothesis `abs(transferred - observed) >= t*observed` is rejected by both one-sided tests at the 5% level. With the z-tests it equals `(abs(m1 - m2) + norminv(0.95)*sqrt(s1^2 + s2^2))/m2`; use this closed form to check a result.
- The two values are treated as independent: the covariance `E(1,2)` does not enter.
- With exactly equal means and no starting value the z-tests version of `MTL` returns 0 (the diagonal of `MTLMatrix(v1,s1)`, and every other pair of exactly equal values); this is a convention for a transfer of a site to itself, not the tolerance implied by the formula. The observed mean `M(2)` must be positive (`MTL:nonPositiveMean` otherwise), the means and the variances free of `NaN` and `Inf` (`MTL:notFinite`) and the step `delta` positive (`MTL:delta`): without these errors the convolutions search would never end. The number of draws must be a positive integer (`MTL:draws`).

## Conventions of the owner

- Report estimates with their standard errors and, where a valid test supports them, significance stars: `***` p<0.01, `**` p<0.05, `*` p<0.10, with the legend. Standard errors of the values that enter these functions should come from the inverse of the observed Hessian of the model that produced them (no robust covariance unless the user asks).
- These functions write no files and print no `Results saved to:` line. If you save results for the user (for example `writematrix(TE,fullfile(pwd,'transfer_errors.xlsx'))`), always tell the user where they are: give a link with the full path of the file.

## Changing the code

- Keep changes minimal and in the style of the file; do not reformat or rename. All `.m` files are UTF-8 with Windows line endings in a working tree with `core.autocrlf=true`; check `git diff --stat` before committing.
- Do not change defaults, argument order or the meaning of the outputs without the owner's decision: existing scripts and the stored demo results depend on them.
