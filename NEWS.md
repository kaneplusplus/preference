# preference 1.1.7

* Fixed Rd "lost braces" NOTES by using `\describe` for named
  `\item{}{}` lists in the package help and `preference()` documentation.
  This addresses the issue that led to archival on CRAN.
* Replaced PubMed/PMC hyperlinks in Rd files with DOIs.
* Renamed an internal two-sample t-test helper so it is not treated
  as an unregistered S3 method.

# preference 0.1.0

* First version of the package including:
    * The design 2-stage clinical trials incorporating patient preference.
    * Power, effect size, and sample size calculations.
