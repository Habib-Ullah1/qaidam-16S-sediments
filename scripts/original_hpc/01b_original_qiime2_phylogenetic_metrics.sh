#!/bin/bash
#SBATCH --partition=cu
#SBATCH --ntasks-per-node=4
#SBATCH -n 28
#SBATCH --job-name=QIIME_sumvswin
#SBATCH --output=qiime.%x.log
#SBATCH --error=qiime.%x.log
#SBATCH --time=99:00:00
export OMP_NUM_THREADS=28

# Changing to the working directory
cd $WORKDIR

# Activate conda environment
source $CONDA_DIR/etc/profile.d/conda.sh
conda activate qiime2-2023.5

# Add Faith's Phylogenetic Diversity
qiime diversity alpha-phylogenetic \
  --i-table table.qza \
  --i-phylogeny rooted-tree.qza \
  --p-metric faith_pd \
  --o-alpha-diversity faith_pd.qza

# Add Weighted and Unweighted UniFrac
qiime diversity beta-phylogenetic \
  --i-table table.qza \
  --i-phylogeny rooted-tree.qza \
  --p-metric weighted_unifrac \
  --o-distance-matrix weighted_unifrac_distance.qza

qiime diversity beta-phylogenetic \
  --i-table table.qza \
  --i-phylogeny rooted-tree.qza \
  --p-metric unweighted_unifrac \
  --o-distance-matrix unweighted_unifrac_distance.qza

# Add ANCOM for differential abundance
qiime composition ancom \
  --i-table table.qza \
  --m-metadata-file sample-metadata.txt \
  --m-metadata-column season \
  --o-visualization ancom_results.qzv

# Add Core Microbiome Analysis
qiime feature-table core-features \
  --i-table table.qza \
  --p-min-fraction 0.5 \
  --p-max-fraction 1.0 \
  --p-steps 10 \
  --o-visualization core-features.qzv

# Export results for downstream analysis
qiime tools export \
  --input-path table.qza \
  --output-path exported-feature-table

qiime tools export \
  --input-path taxonomy.qza \
  --output-path exported-taxonomy

# ============================================================
# NEW ADDITIONS END HERE
# ============================================================

# Deactivate conda environment
conda deactivate

