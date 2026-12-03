This is a resubmission of CausalMBSTS following archival.

The version has been increased from 0.1.1 to 0.1.2.

The following changes have been made:

* Replaced tests comparing simulated results against stored
  reference output with tests checking known post-intervention
  effect shifts and equivalence of matrix and data.frame inputs.
  
* Corrected mathematical notation in the Rd documentation.

* Updated the arXiv reference in DESCRIPTION to its DOI.

## Test environments

* Windows Server 2022 x64, R-devel
  (2026-11-17 r90926 ucrt), via win-builder.
  
* Ubuntu 26.04.1 LTS, x86_64, R-devel
  (2026-11-30 r91009), via R-hub  
* win-builder windows x86_64-w64-mingw32 (r-release)
* win-builder windows x86_64-w64-mingw32 (r-devel)
* win-builder windows x86_64-w64-mingw32 (r-oldrelease)
* R-hub windows-x86_64-devel (r-devel)
* R-hub ubuntu-gcc-release (r-release)
* R-hub ubuntu-gcc-devel (r-devel)
* R-hub debian-gcc-devel (r-devel)
* R-hub fedora-clang-devel (r-devel)
* R-hub macos-m1-bigsur-release (r-release)
* R-hub macos-highsierra-release-cran (r-release)

## R CMD check results

Win-builder: 0 errors | 0 warnings | 1 note.

The CRAN incoming feasibility NOTE identifies this as a
resubmission of an archived package and flags the words
"Bojinov", "Menchetti", and "MBSTS". These are correctly spelled author
surnames and the model acronym.

R-hub: 0 errors | 0 warnings | 0 note

* This is a patch release.
