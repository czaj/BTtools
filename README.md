# BTtools

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25133488.svg)](https://doi.org/10.5281/zenodo.25133488)

MATLAB functions for benefit transfer: relative transfer errors (`TEMatrix`) and the minimum tolerance level at which a transferred and an observed value are statistically equivalent (`MTL`, `MTLMatrix`).

These functions could be particularly useful for Benefit Transfer (Czajkowski and Ščasný, 2010; Ahtiainen, Artell, Czajkowski and Meyerhoff, forthcoming). See the supplementary materials for Ahtiainen, Artell, Czajkowski and Meyerhoff, (forthcoming) or BT_demo for illustration.

## TEMatrix (Transfer Error Matrix)

Calculate relative transfer errors (element-wise operation to two arrays with implicit expansion enabled), according to:

    TE = (WTP_transferred - WTP_observed) ./ WTP_observed

where transfered values can be income adjusted, according to a specified (fixed) income elasticity:

    WTP_transferred = WTP_study*(INC_transferred_country/INC_study_country)^elasticity

| call | result |
|---|---|
| `TEMatrix(V1)` | every value of the vector `V1` transferred to every other one |
| `TEMatrix(V1,V2)` | `V1` (transferred from) against `V2` (observed) |
| `TEMatrix(V1,INC1,el)` | as the first form, with incomes `INC1` and elasticity `el` |
| `TEMatrix(V1,V2,INCmtx,el)` | income ratios given as a matrix, `INCmtx(i,j) = INC2(j)/INC1(i)` (with a column `V1` also as a column, one ratio for each row) |
| `TEMatrix(V1,V2,INC1,INC2,el)` | incomes of the study sites and of the policy sites |

Rows (`i`) are the sites a value is transferred from, columns (`j`) the sites where it is observed:

    TE(i,j) = (V1(i)*(INC2(j)/INC1(i))^el - V2(j)) / V2(j)

The error is signed and a share (0.25 is 25%). A column `V1` with a row `V2` gives the matrix of all pairs; two columns of the same length are compared element by element; one value can be compared with a row or a column; matrices of the same size are accepted as well.

## MTL (Minimum Tolerance Level)

The function finds a Minimum Tolerance Level (error rate) that allows for the conclusion that two empirical distributions (distributions of WTP or measures of WTP that are estimated with uncertainty) are 'equivalent' at the 5% significance level. This could be particularly useful for Benefit Transfer (Czajkowski and Ščasný, 2010; Czajkowski et al. 2017).
Equivalence is defined in accordance with Kristofersson and Navrud (2005). The optimization uses Two One Sided Z tests (TOSZ, for normally distributed random variables) or Two One Sided Convolutions tests (TOSC, for all other distributions). The convolutions approach is described by Poe, Giraud and Loomis (2005).

    [mtl,x] = MTL(M,E,mtl0,TOSC,no,delta,optimopt)

| argument | meaning |
|---|---|
| `M` | the two means, `[transferred observed]`; the observed mean must be positive; `NaN` or `Inf` in the means or the variances stops with an error |
| `E` | their 2-by-2 covariance matrix; for two independent estimates `diag([se1 se2].^2)` |
| `mtl0` | starting value (default: the absolute relative transfer error); the result of the z-tests does not depend on it |
| `TOSC` | 0 (default): z-tests, solved with `fmincon`; 1: convolutions tests |
| `no`, `delta` | convolutions tests only: number of draws (default 1000, must be a positive integer) and step of the search (default 1e-6, must be positive) |
| `optimopt` | z-tests only: your own options for `fmincon` |

The null hypothesis is that the two values differ by at least the tolerance, `abs(WTP_transferred - WTP_observed) >= t*WTP_observed`. They are equivalent at tolerance `t` if both one-sided tests reject at the 5% level. `mtl` is the smallest such `t`, as a share of the observed value; `x` is `mtl/mtl0`.

- z-tests: the difference is normal with mean `M(1) - M(2)` and variance `E(1,1) + E(2,2)`, so that `mtl = (abs(M(1) - M(2)) + 1.645*sqrt(E(1,1) + E(2,2)))/M(2)` (for a positive `M(2)`). The result of `fmincon` is compared with this formula; if the two differ by more than 1e-6 of the value, that of the formula is returned and a line of the output says so.
- convolutions tests: `no` values are drawn from each distribution, every draw of one is compared with every draw of the other, and `t` is moved in steps of `delta` from `mtl0` until the larger of the two one-sided probabilities crosses 0.05. As shipped, the draws are normal with negative values set to zero. For other distributions change the lines after `V = mvnrnd(M,E,no)` in `MTL.m`, and set `M` there to the means of the new distributions, because the tolerance is a share of the observed mean `M(2)`. The comments in the file hold the line for lognormal WTP (`M` and `E` are then the means and the variances of log WTP). It needs a positive observed log-mean: if yours is not, add the same constant, for example `log(100)`, to both log-means (a smaller currency unit), which does not change the level.

Things to know:

- The two values are treated as independent: the covariance `E(1,2)` does not enter the z-tests, and the convolutions tests compare every draw of one value with every draw of the other, so a correlation between the two is not used there either.
- With exactly equal means and no starting value the z-tests version returns 0 (the default starting value, the transfer error, is 0 and scales the search). This is what puts zeros on the diagonal of `MTLMatrix(v1,s1)`; with a positive `mtl0` the result is the closed form above.
- The convolutions search stops at the first value on the other side of the 5% boundary: started below the minimum tolerance level it returns the smallest equivalent value on the grid of step `delta`; started above it, the value one step below.
- Every call resets the global random number stream (`rng(179424673)`), so that the draws are the same each time, and sets the display format to `short g`, `compact`.
- A z-tests call prints about 40 lines (diagnostics and iterations of `fmincon`), a convolutions call 4.
- The convolutions search is slow for many draws and a small step: every step compares all pairs of draws twice (about a third of a second with 10,000 draws), and the number of steps is the distance from the starting value to the result divided by `delta`. With the settings of `BT_demo` (10,000 draws, step 0.0001, start at the z-test result) the 72 calls need 8 to 132 steps, 3 to 46 seconds each (7 seconds in the median). With the default settings (1000 draws, step 1e-6, start at the transfer error) a call typically needs more than 100,000 steps, 10 minutes or longer (14 minutes for the pair of the example below), and prints nothing during the search. Give the z-test result as `mtl0` and a step of 1e-3 or 1e-4 instead.
- A starting value that is `NaN`, `Inf` or not positive is replaced by the default one.
- Results of version 1.0.0 and earlier: `MTL` returned the value at which `fmincon` stopped. A few standard errors away from the solution both constraints are flat, and it could stop there, often at 0.1 or 0.0002. Compare z-test levels with the formula above if they were computed with a starting value `mtl0`, from standard errors below about 1% of the observed mean, or for two values that are equal up to rounding (the last two also with `MTLMatrix`). The line for lognormal WTP that the comments of `MTL.m` offered did not change `M`: levels obtained with it are too high by the factor `exp(M(2) + E(2,2)/2)/M(2)`.

## MTLMatrix (Minimum Tolerance Level Matrix)

Calculate Minimum Tolerance Levels (element-wise operation to two arrays with implicit expansion enabled), where transfered values can be income adjusted, according to a specified (fixed) income elasticity:

    WTP_transferred = WTP_study*(INC_transferred_country/INC_study_country)^elasticity

| call | result |
|---|---|
| `MTLMatrix(v1,s1)` | values `v1` with standard errors `s1`: every site against every other one (the diagonal is 0) |
| `MTLMatrix(v1,s1,v2,s2)` | `v1` (transferred from) against `v2` (observed) |
| `MTLMatrix(v1,s1,v2,s2,INCmtx,el)` | with a matrix of income ratios |
| `MTLMatrix(v1,s1,v2,s2,INC1,INC2,el)` | with the incomes of the study sites and of the policy sites |

Rows and columns are as in `TEMatrix`. The income adjustment multiplies the transferred value and its standard error by the same factor. The z-tests are used. Two different sites with exactly equal (income-adjusted) values also get 0, not only the diagonal; the formula above gives their tolerance level. Every observed value must be positive: one that is not stops the whole call (`MTL:nonPositiveMean`).

## Requirements

- MATLAB with the Optimization Toolbox (`fmincon`) and the Statistics and Machine Learning Toolbox (`cdf`, `norminv`, `mvnrnd`) for `MTL` and `MTLMatrix`. Tested with R2026b.
- The [Tools](https://github.com/czaj/Tools) library: `cprintf`, `rgb` (messages) and `outputf` (iteration output of `MTL`).

## Installation

    git clone https://github.com/czaj/BTtools.git
    git clone https://github.com/czaj/Tools.git

and in MATLAB

```matlab
addpath('<path>/BTtools');
addpath(genpath('<path>/Tools'));
```

## Example

```matlab
WTP = [34.0; 22.7; 36.4];      % mean WTP in three countries
SE  = [1.61; 1.56; 1.35];      % standard errors of the means
INC = [30; 22; 35];            % income per capita

TE   = TEMatrix(WTP)           % TE(i,j): value of country i used for country j
TEi  = TEMatrix(WTP,INC,0.7)   % the same with income adjustment, elasticity 0.7
mtl  = MTL([WTP(1) WTP(2)],diag([SE(1) SE(2)].^2))   % from country 1 to country 2
MTLs = MTLMatrix(WTP,SE)       % all pairs
```

gives (R2026b; the output of `fmincon` is left out, numbers as displayed with `format short g`)

```
TE =
            0       0.4978    -0.065934
     -0.33235            0     -0.37637
     0.070588      0.60352            0
TEi =
            0      0.20549     0.040496
     -0.17046            0     -0.13687
     -0.03892      0.15857            0
mtl =
      0.66024
MTLs =
            0      0.66024      0.16088
      0.44081            0       0.4696
      0.17224      0.75301            0
```

The value of country 1 overstates that of country 2 by 49.8% (20.5% after the income adjustment), and the two are equivalent only if differences of up to 66% of the observed value are tolerated. With the convolutions tests, `MTL([WTP(1) WTP(2)],diag([SE(1) SE(2)].^2),mtl,1,2000,1e-3)` returns 0.6632.

`BT_demo.m` does the same for the nine countries of `BT_demo_data.mat` (means `B1`, `B2` and standard errors `S1`, `S2` of two programmes; the file also holds the results obtained in 2016, `EQ1min_tosz`, `EQ1min_tosc` and so on, which the current code reproduces: the z-tests to 1e-15, the convolutions tests exactly). The demo takes about 10 minutes, nearly all of it in the convolutions part.

## Tests

    matlab -batch "run('<path>/BTtools/tests/run_BTtools_tests.m')"

runs `tests/test_bttools.m` (about 10 s) and ends with an error if a check fails. The test compares every call form of `TEMatrix` with the definition, `MTL` and `MTLMatrix` with the closed form given above, and the convolutions test with its defining property. It needs Tools on the path or in a folder `Tools` next to `BTtools`.

## Licence and acknowledgements

The codes are published under a Creative Commons Attribution 4.0 License. This means that you are free to use, share, or modify these codes for any purpose, even commercially. See the citation guidance in this README for the software and the methods you used.

We provide these codes for two reasons:
- Evolution - feel free to study, apply, extend, and build upon what we have accomplished.
- Efficiency - we have put considerable effort into making the codes fast and efficient. We hope to receive feedback; if you have any suggestions for improving these codes or simply making them more elegant – please let us know

The codes come with no warranty – we try to make them error free and as researcher friendly as possible; however, certain errors may remain. The demos and documentation are rather scant; if you want to use these codes, be prepared to spend a significant amount of time understanding them.

You may want to begin by adding the BTtools and Tools folders to your MATLAB path and running `BT_demo`, or refer to http://czaj.org/research/supplementary-materials for software codes that accompany our papers.

We gratefully acknowledge the help of (in alphabetical order and in addition to registered GitHub contributors): Danny Campbell, Richard Carson, Marek Giergiczny, William Greene, Arnie Hole, Klaus Moeltner, Nada Wasi, Maciej Wilamowski, and Kenneth Train, whose examples, comments or suggestions we followed when working on these codes.

## How to cite

Mikołaj Czajkowski. *BTtools: transfer errors and equivalence testing for benefit transfer in MATLAB*. Zenodo, [doi:10.5281/zenodo.25133488](https://doi.org/10.5281/zenodo.25133488). Source code: [czaj/BTtools](https://github.com/czaj/BTtools). This DOI covers all versions and resolves to the latest one; the DOI of each release is listed on its Zenodo page. Cite the release you used, or give the commit permalink if you used code between releases.

- **Income adjustment in international benefit transfer.** Czajkowski & Ščasný (2010). [Study on benefit transfer in an international setting. How to improve welfare estimates in the case of the countries' income heterogeneity?](https://doi.org/10.1016/j.ecolecon.2010.07.008).

- **Comparing functional forms and transfer performance across countries.** Czajkowski et al. (2017). [Choosing a Functional Form for an International Benefit Transfer: Evidence from a Nine-country Valuation Experiment](https://doi.org/10.1016/j.ecolecon.2017.01.005).

For the equivalence criterion in `MTL` and `MTLMatrix`, cite Kristofersson & Navrud (2005), *Validity tests of benefit transfer – are we performing the wrong tests?* For the empirical convolution comparison, cite Poe, Giraud & Loomis (2005), *Computational methods for measuring the difference of empirical distributions*. `TEMatrix` reports the relative transfer error for each pair of values.

Changes since the last release: [CHANGELOG.md](CHANGELOG.md).
