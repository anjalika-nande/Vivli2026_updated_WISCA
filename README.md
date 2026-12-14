# Vivli2026_updated_WISCA
This repository contains R code used for analysis in the project titled 'Beyond conventional WISCA: a hierarchical Bayesian framework for personalised and regionally localised empiric antibiotic prescribing' for the 2026 Vivli AMR data challenge.
This project uses the publicly available Pfizer ATLAS antibiotic resistance database. <br>
Team members: Anjalika Nande, Xiaoxiao Ling, Nicolas Armijo Escalona, Esther van Kleef, Koen Pouwels <br>

## Repo structure
Analysis files and code are divided into the following folders: <br>
1. DataProcessing - contains all the code used for data cleaning along with corresponding input and output files. See folder README for details on the file structure.
2. Inference - contains all the code used for inferring pathogen frequencies, antibiotic susceptibility, and non-inferiority analysis. See folder README for details on the file structure.
3. CompiledResults - contains the Supplemental Materials file accompanying the main Vivli AMR 2026 submission.

## Acknowledgements
These results are based on research using data from Pfizer, obtained through https://amr.vivli.org

## Important updates as of December 14th 2026
The results provided in the repository and associated write ups follow the methodology used for the Vivli project. However, the analysis code has been minorly tweaked since
then but results have not been updated so re-run the analysis accordingly. Things changed: <br>
1. AST intermediate (I) results are grouped with susceptible (S) instead of resistant (R) as before.
2. Non-inferiority for combination therapy uses the full joint posterior rather than just the marginal posteriors.