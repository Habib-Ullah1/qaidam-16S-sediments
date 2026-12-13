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

# Import paired-end sequences
qiime tools import \
  --type 'SampleData[PairedEndSequencesWithQuality]' \
  --input-path manifest.txt \
  --output-path paired-end-demux.qza \
  --input-format PairedEndFastqManifestPhred33V2

# Summarize demux
qiime demux summarize \
  --i-data paired-end-demux.qza \
  --o-visualization demux.qzv

# Denoise sequences using DADA2
qiime dada2 denoise-paired \
  --i-demultiplexed-seqs paired-end-demux.qza \
  --p-trim-left-f 0 \
  --p-trim-left-r 0 \
  --p-trunc-len-f 225 \
  --p-trunc-len-r 222 \
  --p-n-threads 10 \
  --o-table table.qza \
  --o-representative-sequences rep-seqs.qza \
  --o-denoising-stats denoising-stats.qza

# Summarize feature table
qiime feature-table summarize \
  --i-table table.qza \
  --o-visualization table.qzv \
  --m-sample-metadata-file sample-metadata.txt

# Tabulate denoising stats
qiime metadata tabulate \
  --m-input-file denoising-stats.qza \
  --o-visualization denoising-stats.qzv

# Tabulate sequences
qiime feature-table tabulate-seqs \
  --i-data rep-seqs.qza \
  --o-visualization rep-seqs.qzv

# Classify taxonomy
qiime feature-classifier classify-sklearn \
  --i-classifier gtdb_classifier.qza \
  --i-reads rep-seqs.qza \
  --p-n-jobs 16 \
  --o-classification taxonomy.qza

# Tabulate taxonomy
qiime metadata tabulate \
  --m-input-file taxonomy.qza \
  --o-visualization taxonomy.qzv

# Collapse taxa at level 6
qiime taxa collapse \
  --i-table table.qza \
  --i-taxonomy taxonomy.qza \
  --p-level 6 \
  --o-collapsed-table collapsed-table.qza

# Summarize collapsed table
qiime feature-table summarize \
  --i-table collapsed-table.qza \
  --o-visualization collapsed-table-final.qzv

# Create taxa barplot
qiime taxa barplot \
  --i-table table.qza \
  --i-taxonomy taxonomy.qza \
  --m-metadata-file sample-metadata.txt \
  --o-visualization taxa-barplot.qzv

# Core metrics analysis
qiime diversity core-metrics \
  --i-table table.qza \
  --p-sampling-depth 63236 \
  --m-metadata-file sample-metadata.txt \
  --output-dir core-metrics-results

# Alpha diversity (Simpson index)
qiime diversity alpha \
  --i-table table.qza \
  --p-metric simpson \
  --o-alpha-diversity simpson_index.qza

# Alpha diversity group significance (Simpson index)
qiime diversity alpha-group-significance \
  --i-alpha-diversity simpson_index.qza \
  --m-metadata-file sample-metadata.txt \
  --o-visualization simpson_index_group_significance.qzv

# Alpha diversity (Chao1 index)
qiime diversity alpha \
  --i-table table.qza \
  --p-metric chao1 \
  --o-alpha-diversity chao1_index.qza

# Alpha diversity group significance (Chao1 index)
qiime diversity alpha-group-significance \
  --i-alpha-diversity chao1_index.qza \
  --m-metadata-file sample-metadata.txt \
  --o-visualization chao1_index_group_significance.qzv

# Beta diversity (Bray-Curtis)
qiime diversity beta \
  --i-table table.qza \
  --p-metric braycurtis \
  --o-distance-matrix braycurtis-distance.qza

# PCoA
qiime diversity pcoa \
  --i-distance-matrix braycurtis-distance.qza \
  --o-pcoa braycurtis-pcoa.qza

# Emperor plot
qiime emperor plot \
  --i-pcoa braycurtis-pcoa.qza \
  --m-metadata-file sample-metadata.txt \
  --o-visualization braycurtis-emperor.qzv

# Navigate to the directory containing the core metrics results
cd core-metrics-results

# Export observed OTUs and save as .qzv file
qiime tools export --input-path observed_features_vector.qza --output-path observed_features_qzv
qiime tools export --input-path shannon_vector.qza --output-path shannon_qzv
qiime tools export --input-path evenness_vector.qza --output-path evenness_qzv

# Deactivate conda environment
conda deactivate
