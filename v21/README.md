# RELEASE NOTES for COMPLY v2.1, 12/10/2026

More information about COMPLY is available at epa.gov/radiation/comply
***
New features, major updates, and bug fixes are described below compared to COMPLY v2.0

### New Features and Major Updates
* Level 3 has been deprecated
* Dose coefficients updated to be consistent with CAP88 v4.1.1
* Decay chains updated to be consistent with CAP88 v4.1.1
* Half-life data updated to be consistent with CAP88 v4.1.1
* COMPLY v2.1 has decay rates and decay chains for 1252 nuclides compared to 826 in COMPLY v2.0
* COMPLY v2.1 has up to 30 progeny in a decay chain compared to 19 in COMPLY v2.0
* Ingestion transfer update information updated to be consistent with CAP88 v4.1.1 where feasible
* Includes an optional diagnostic file that provides gridded predictions
  
### Bug Fixes
* The original v1.7.1 subroutines that calculate downwind distance where the ground-level air concentration becomes maximum for a given release height have been changed to improve efficiency and correct minor bugs
* Bug in wet deposition calculation (from the v1.7.1 code) which only impacts the ingestion dose calculations in simulations using Level 4 with a wind rose
  * Implications: slightly higher dose predictions
* Bug in wet deposition calculation (from the v1.7.1 code) which only impacts the ground surface dose calculations in simulations using Level 4 with no wind rose
  * Implications: slightly higher dose predictions

### Minor changes
* Consistent definition of PI throughout
* More accurate factor converting from years to seconds for emission rate
* Percent calm winds calculated based on user provided sector wind frequencies and no longer an option for user input
  


