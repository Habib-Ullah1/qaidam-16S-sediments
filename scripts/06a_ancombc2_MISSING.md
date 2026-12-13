# ANCOM-BC2 model step

`results/ancombc2_results_ASV.csv` (Figure 5, Supplementary Table S3) comes from an
ANCOM-BC2 run (R package ANCOMBC) whose model script was run interactively and was not
saved. The plotting step (`06b_ancombc2_volcano_Figure5.R`) starts from this CSV.

Settings that can be read from the output: ASV level, 13 sediment samples; fixed effect
`Season` with Summer as the reference level; 3,194 ASVs entered the model and 1,529
received estimates (the rest were removed by the prevalence filter); p-values adjusted
with the Benjamini-Hochberg method; pseudo-count sensitivity analysis enabled (column
`passed_ss`). Log fold changes are on the natural-log scale.

The original script will be added here if it is recovered.
