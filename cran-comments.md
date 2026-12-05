## 2026.12.3 Release

Resubmit to unarchive from CRAN
Fix any issues with migration to JAGS 5.x.y
Minor typographical error corrected.
No new functionality added.


## 2025.3.1 Release

Add new function to generate capture histories from summary statistics.
Update monograph on GitHub site

## 2024.11.1 Release

Fixed example flagged by CRAN

## 2024.6.1 Release

Fixed some typos in the documentation. No new functionality added.
Added foward and reverse example.
Added example of using multimark in user manual.


## Test environments
* local OS X install, R 4.6.2
* devtools::check_win_release()
* devtools::check_win_devel()
* usethis::use_github_action() # after installing JAGS 5.x.y 
  see https://github.com/cschwarz-stat-sfu-ca/Petersen/actions

## R CMD check results
There were no ERRORs or WARNINGs in local OS X install, win_release(), win_devel().
use_github_action() fails unless JAGS 5.x.y are also installed at run time.

## Reverse dependencies

None.
