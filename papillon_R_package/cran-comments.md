## Submission

This is a new submission.

## Test environments

* local Ubuntu 24.04.5, R 4.6.1, gcc 13.3.0: `R CMD check --as-cran`
* local, same system: tests and examples with the address and undefined behaviour sanitizers of gcc
  (no errors reported)

## R CMD check results

0 errors | 0 warnings | 3 notes

* New submission.
* "Compilation used the following non-portable flag(s): '-mno-omit-leaf-frame-pointer'": this flag comes from the
  configuration of R in Ubuntu; the package sets no compilation flags.
* "Skipping checking HTML validation: no command 'tidy' found": the tool is not installed on the local machine.

## Notes for the reviewers

* PELT (Pruned Exact Linear Time) and CAPA (Collective And Point Anomalies) are names of published methods.
  'papillon' is the name of the pruning rule of the reference in the Description field.
