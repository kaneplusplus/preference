## Resubmission

This is a resubmission of an archived package (archived 2026-10-12
because Rd "lost braces" NOTES were not corrected despite reminders).

The CRAN version was 1.1.6. This submission is 1.1.7.

## Changes

* Replaced `\itemize` with `\describe` for named `\item{}{}` lists in
  `preference-package.Rd` and `preference.Rd` (the archival issue).
* Replaced PubMed/PMC hyperlinks with DOIs.
* Renamed an internal helper that looked like an unregistered S3 method.
* Corrected the Description field so it ends in a complete sentence.

## Test environments
* local OS X, R 4.5.3

## R CMD check results

There were no ERRORs or WARNINGs.

The only package NOTE is the expected CRAN incoming note that this is a
new submission of a previously archived package. A local HTML Tidy NOTE
is an environment issue and will not appear on CRAN.
