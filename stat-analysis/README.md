# stat-analysis

The outputs of the scripts below go to folders `results/` (plots and .tex files), `models-main/`, `models-gerund-vs-other/`, and `models-with-alt/` (models). These folders are created automatically by the scripts in the folder where they are executed.

- `aux_functions.R`: auxiliary functions for several of the scripts below.

- `1-data-processing.R`: script that takes the referring expression data, typicality data, lexical information, and gerund/alternative data information from folder `../data` and creates file `../data/responses-to-analyze.csv`, with all the information collated for the analyses that follow.

- `2-descriptive-data.Rmd/html`: notebook to create descriptive data (Sections 4.1, 6), paired with its html output.

- `3-models.R`: script to train all the models used in the article. **WARNING**: running it can take days depending on your compute.

- `4-results.Rmd/html`: notebook for the results of the main analysis, paired with its html output.

- `5-post-hoc-analyses.Rmd/html`: notebook for the post-hoc analyses in Section 5, paired with its html output.
