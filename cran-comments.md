## New version of 'personalized' -- 0.3.0

* Fixes an error in entropy balancing with WeightIt 2.0.0 or later and in a selection plot with current versions of ggplot2 and plotly
* Adds loss functions and penalties, balancing weights, cross-fitted nuisance models and inference for the value of a treatment rule
* Corrects several calculations. NEWS.md lists the changes that affect existing analyses

## Test environments

* local macOS Sequoia, R 4.5.1, with the CRAN versions of all dependencies as of 2026-12-22
* local macOS Sequoia, R 4.5.1, with WeightIt 1.6.0, glmnet 4.1-10 and ggplot2 4.0.1

## R CMD check results

0 errors | 1 warning | 2 notes

* The warning reports that several dependencies were built under R 4.5.2, whereas the local version is R 4.5.1.
* One note lists URLs for new articles on the package website. These pages will be available when the website is updated for this release.
* The other note reports that the current time could not be verified.
