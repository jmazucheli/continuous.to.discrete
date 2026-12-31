## Submission

This is a new submission.

## Test environments

* Ubuntu 24.04, R 4.6.2 (`R CMD check --as-cran`)
* Ubuntu 24.04, R 4.3.3 (`R CMD check`)

## R CMD check results

0 errors | 0 warnings | 1 note

* New submission.

Nakagawa and Osaki, in the Description field, are the authors of the method and are spelled correctly.

## Global environment

No function of the package modifies the global environment. The function `discretized()` returns the generated functions in a list. The 'fitdistrplus' package finds distribution functions by name. For this reason, the examples, the vignette and the tests that use 'fitdistrplus' explicitly place the generated functions in the workspace with `list2env()`, as a user would do. The tests remove them afterwards.
