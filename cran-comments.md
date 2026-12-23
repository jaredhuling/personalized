## New version of 'personalized' -- 0.3.0

* Fixes an error in entropy balancing with WeightIt 2.0.0 or later and in a selection plot with current versions of ggplot2 and plotly
* Adds loss functions and penalties, balancing weights, cross-fitted nuisance models and inference for the value of a treatment rule
* Corrects several calculations. NEWS.md lists the changes that affect existing analyses

## Test environments

* GitHub Actions, R 4.6.2: Ubuntu 26.04, macOS Tahoe 26.7 (arm64) and Windows Server 2022
* win-builder, R-devel (2026-12-21 r91136)
* R-hub, R-devel: Linux, macOS (arm64), Windows, Linux without suggested packages, and valgrind
* local macOS Sequoia, R 4.5.1, with the CRAN versions of all dependencies as of 2026-12-22
* local macOS Sequoia, R 4.5.1, with WeightIt 1.6.0, glmnet 4.1-10 and ggplot2 4.0.1

## R CMD check results

GitHub Actions (all three platforms): Status OK

win-builder: 1 note on a PubMed link, which has since been replaced by a DOI

R-hub: no errors, warnings or notes on Linux, macOS and Windows, or without suggested packages. Under valgrind the check status is OK. Valgrind reports 1,228 bytes as possibly lost, all allocated in the suggested package clarabel, and nothing in the compiled code of this package.

Local, with --as-cran: 0 errors | 1 warning | 2 notes

* The warning reports that several dependencies were built under R 4.5.2, whereas the local version is R 4.5.1.
* One note lists the ORCID link as possibly invalid (status 403). The site restricts automated requests.
* The other note reports that the current time could not be verified.

## Reverse dependencies

personalized2part is the only reverse dependency on CRAN. Its check results are the same with versions 0.2.8 and 0.3.0.
