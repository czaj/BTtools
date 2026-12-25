# Changelog

## Unreleased (after 1.0.0)

Levels to recompute:

- `MTL` and `MTLMatrix`, z-tests: 1.0.0 and earlier could return a wrong minimum tolerance
  level without an error, often 0.1 or 0.0002. This concerns levels obtained with a starting
  value `mtl0` of your own, from standard errors below about 1% of the observed mean, or for
  two values that are equal up to rounding. The right level is
  `(abs(m1 - m2) + norminv(0.95)*sqrt(s1^2 + s2^2))/m2`. All other z-test levels are unchanged.
- `MTL`, convolutions test adapted to lognormal WTP with the line `V = exp(V)` from the
  comments: the levels are too high by the factor `exp(M(2) + E(2,2)/2)/M(2)`. The comment now
  gives the whole line. The function as shipped is not affected.
- `MTLMatrix` with one value against a column of sites returned only the first result.

Fixed:

- `MTL`: an observed mean that is not positive, `NaN` or `Inf` in the inputs, a step that is
  not positive or a number of draws that is not a positive integer are errors; they led to an
  endless search or to the starting value as the result.
- `TEMatrix`, `MTLMatrix`: vector inputs described in the headers that the size checks
  rejected; the second output of `MTL` with the convolutions test.
- `MTL.m` is a UTF-8 file.

New: tests (`tests/run_BTtools_tests.m`), a full README, `AGENTS.md` for AI coding agents.
