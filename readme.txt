
R scripts description:
The folder “code” contains the R files to replicate the analysis and, specifically:


“00_functions.R” "A" contains several functions used in subsequent scripts

"01_data_prep_CHARLS.R" contains steps for preparing the harmonized CHARLS (latest version) raw data to be used for analysis

"01_data_prep_life_tables.R" contains steps to prepare SILC mortality tables to be used for the SILC-estimated probability correction part of the analysis

"*02_transitions_point_estimates_ADL" contains procedures for estimating transition probabilities between disability and death states, the correction method and estimating expectancies

"03_confidence_intervals_ADL.R" shows the calculation of confidence intervals for expectancies

"04_decomp_periods_ADL.R" contains the steps to break down the DFLE evolution over time

Finally, "05_figures.R" contains the scripts to replicate the figures in the paper







