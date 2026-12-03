This is a resubmission of CausalMBSTS following archival.

The version has been increased from 0.1.1 to 0.1.2.

The following changes have been made:

* Replaced tests comparing simulated results against stored
  reference output with tests checking known post-intervention
  effect shifts and equivalence of matrix and data.frame inputs.
  
* Corrected mathematical notation in the Rd documentation.

* Updated the arXiv reference in DESCRIPTION to its DOI.

## Test environments

* win-builder, Windows Server 2022 x64, x86_64-w64-mingw32 (r-release)
* win-builder, Windows Server 2022 x64, x86_64-w64-mingw32 (r-devel)
* win-builder, Windows Server 2022 x64, x86_64-w64-mingw32 (r-oldrelease, 4.5.3)
* GitHub Actions, macOS Tahoe 26.7.2 , aarch64-apple-darwin23 (r-release)
* GitHub Actions, Ubuntu 26.04.1 LTS, x86_64-pc-linux-gnu (r-release)
* GitHub Actions, Ubuntu 26.04.1 LTS, x86_64-pc-linux-gnu (r-devel)
* GitHub Actions, Ubuntu 26.04.1 LTS, x86_64-pc-linux-gnu (r-oldrelease, 4.5.3)
* GitHub Actions, Debian GNU/Linux forky/sid, x86_64-pc-linux-gnu (r-devel)
* GitHub Actions, Fedora Linux 44, x86_64-pc-linux-gnu (r-devel)
* GitHub Actions, Fedora Linux 44, R-devel with BLIS.


## R CMD check results

Win-builder: 0 errors | 0 warnings | 1 note.

The CRAN incoming feasibility NOTE identifies this as a
resubmission of an archived package and flags the words
"Bojinov", "Menchetti", and "MBSTS". These are correctly spelled author
surnames and the model acronym.

GitHub Actions: 0 errors | 0 warnings | 0 note.

## Reverse dependencies

There are currently no reverse dependencies on CRAN.
