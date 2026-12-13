# 16S rRNA gene amplicon analysis of Qaidam Basin sediments (winter vs. summer)

Code and processed data for the manuscript *[title to be confirmed]*, submitted to
*Frontiers in Microbiology*. Thirteen sediment samples were collected at one site on the
Nuomuhong floodplain, Qaidam Basin, in January 2023 (winter; H1–H6) and July 2023
(summer; C2, C3, C5, C6, C7, C9, C10).

Raw reads: NCBI SRA, BioProject **PRJNA1434138** (BioSamples SAMN56391688–SAMN56391704;
the BioProject also holds four water and rock samples, C1, C4, C8 and C11, that are not
analysed here).

## Layout

```
data/
  metadata/sample_metadata.tsv      13 sediments: campaign, pH, moisture, pore-water ions (mg/L), flags
  metadata/probe_readings.tsv       probe EC/N/P/K readings (Supplementary Table S1; not used in statistics)
  qiime2/feature-table_sediments.tsv  DADA2 ASV counts, 13 sediments, not rarefied (12,542 ASVs)
  qiime2/taxonomy_GTDB.tsv          QIIME2 classify-sklearn taxonomy (GTDB), confidence 0.7
  qiime2/manifest_template.tsv      QIIME2 manifest for the raw FASTQ files (edit paths)
  distance_matrices/dm_*.tsv        QIIME2 Bray-Curtis, Jaccard (rarefied) and weighted UniFrac (unrarefied)
  derived/alpha_diversity.tsv       QIIME2 alpha metrics (Shannon, observed, Pielou rarefied; Faith PD unrarefied)
  derived/network/{summer,winter}/  SpiecEasi network edges, nodes and summary
scripts/                            each script can be run from any folder (paths are set from the script's location)
results/                            tables written by the scripts
figures/main, figures/supplementary 300 dpi figures (180 mm wide; Figure S1 10 x 5.6 in); Figure 1 is 450 dpi, JPEG tracked here (the TIFF is written locally, not tracked)
run_all.sh                          re-creates every figure in one step
environment.yml                     conda environment (Python and R packages) for run_all.sh
```

## Scripts, in order

| Script | Produces | Manuscript |
|---|---|---|
| `00_Figure1_assemble.py` | `figures/main/Figure1` from the DEM map and field photographs (not included in the repository; read from `../../Figure1_QaidamMapandFigures` or `--panels <folder>`) | Figure 1 |
| `original_hpc/` | Original HPC QIIME2 job scripts (paths removed), provenance for step 01 | Methods |
| `01_qiime2_pipeline.sh` | ASV table, taxonomy, tree, diversity metrics | Methods |
| `02_alpha_diversity_Figure2.py` | `figures/main/Figure2` | Figure 2 |
| `02b_alpha_without_H1.py` | Kruskal-Wallis with and without sample H1 (printed) | Results, alpha diversity |
| `03a_permanova_permdisp.R` | `results/permanova_results.tsv` | Results, Figure 3 |
| `03b_envfit_Figure3.py` | `figures/main/Figure3`, `results/envfit_results.tsv` | Figure 3, Table S4 |
| `04_taxonomy_Figure4.py` | `figures/main/Figure4`, `results/season_means_phylum_class.tsv` | Figure 4 |
| `05_indicator_species.R` | `results/indicator_species_multipatt.csv`; Table 2 lists the 32 ASVs with IndVal >= 0.981 and p <= 0.007 from `results/indicator_species_ASV.tsv` | Table 2, Table S2 |
| `05b_indicator_tables_Table2.py` | `results/indicator_species_ASV.tsv`, `results/Table2_indicators.tsv` | Table 2, Table S2 |
| `06a_ancombc2_MISSING.md` | Note on the ANCOM-BC2 model step (script not saved); results in `results/ancombc2_results_ASV.csv` | Table S3 |
| `06b_ancombc2_volcano_Figure5.R` | `figures/main/Figure5` | Figure 5 |
| `07a_network_spieceasi.R` | `data/derived/network/` | Results |
| `07b_network_FigureS1.R` | `figures/supplementary/FigureS1` | Figure S1 |
| `07c_network_modularity_null.R` | `results/network_modularity.tsv` | Results |
| `08_neutral_model_Figure6.R` | `figures/main/Figure6`, `results/NCM_*.csv` | Figure 6 |

## Re-creating the figures

On macOS or Linux, with [Miniconda](https://docs.conda.io/en/latest/miniconda.html) or Anaconda installed:

```bash
cd qaidam-16S-sediments
conda env create -f environment.yml     # first time only, 5-15 minutes
conda activate qaidam16s
bash run_all.sh                         # Figures 1-6 and S1
bash run_all.sh --stats                 # also re-run PERMANOVA/PERMDISP first
```

Figures are written to `figures/main` and `figures/supplementary` (TIFF, PDF and PNG).
Any single script can also be run on its own, e.g. `python scripts/04_taxonomy_Figure4.py`
or `Rscript scripts/08_neutral_model_Figure6.R`.

Optional steps, not run by `run_all.sh` because their outputs are already in the repository:
`01_qiime2_pipeline.sh` (needs QIIME2 and the raw reads), `07a_network_spieceasi.R` (needs
SpiecEasi and phyloseq; long run), `05_indicator_species.R`/`05b_indicator_tables_Table2.py`
and `07c_network_modularity_null.R` (permutation and Louvain results can differ slightly
between package versions).

## Software

QIIME2 2023.5 (DADA2, q2-feature-classifier, q2-phylogeny, q2-diversity).
R 4.4 with vegan, tidyverse, patchwork, minpack.lm, Hmisc, igraph, indicspecies,
ANCOMBC, phyloseq, SpiecEasi, ggraph and ggrepel. Python 3 with numpy, pandas, scipy,
matplotlib and Pillow. `environment.yml` installs everything needed for `run_all.sh`.

## Notes on the data

* Pore-water ions are in mg/L for both campaigns. The summer laboratory report gave g/L;
  values were converted.
* Pore water was obtained directly by centrifugation where moisture allowed
  (`Pore_water_method = Direct`), otherwise as an aqueous extract (`Extract`), which
  underestimates in situ concentrations.
* `NO3_flag`: summer NO3- reads about 2.0 g/L in every sample regardless of chloride, a
  suspected analytical artefact, so NO3- is not used in any test.
* `Na_flag`: the H1 Na+ value was rejected (charge imbalance of -46%).
* H5 pH (5.6) and moisture (28.4%) are the corrected values.
* Probe EC, N, P and K are conductivity-derived estimates (N and P correlate at r = 0.999,
  K reaches the sensor maximum in 7 of 13 samples). They are reported only.
* Faith's phylogenetic diversity and weighted UniFrac were computed by QIIME2 on the
  unrarefied table (recovered from the .qza provenance); the other metrics on the table
  rarefied to 63,236 reads.
* ANCOM-BC2 log fold changes are on the natural-log scale.

## Not included

Raw FASTQ files (in SRA), the GTDB classifier (`gtdb_classifier.qza`, 144 MB) and QIIME2
artifacts (.qza/.qzv). They can be shared on request or archived on Zenodo.

## Licence

Code (`scripts/`): MIT licence, see `LICENSE`. Data, results and figures: CC BY 4.0, see `LICENSE-data.md`.

## Citation

Archived on Zenodo: https://doi.org/10.5281/zenodo.25142936

Ullah, H. (2026). Habib-Ullah1/qaidam-16S-sediments: v1.0.1 - reproducible figure
pipeline. Zenodo. https://doi.org/10.5281/zenodo.25142936

v1.0.1 is the version cited in the manuscript. The earlier release v1.0.0
(https://doi.org/10.5281/zenodo.25141375) holds the same analysis and results.

If you use this code or data, please also cite the article (citation to be added on
publication).
