#!/usr/bin/env bash
# QIIME2 2023.5 processing of the 16S rRNA gene (V3-V4, 341F/806R) amplicons.
#
# Cleaned from the original HPC job script (re-analysis/modefied_qiime.sh.txt). HPC
# directives, personal paths and the e-mail address were removed. Steps marked
# [from provenance] were not in the original script; their commands and parameters
# were recovered from the provenance stored inside the .qza outputs.
#
# Inputs (not in this repository):
#   raw FASTQ files from NCBI SRA (BioProject: see README), listed in a QIIME2
#   manifest (data/qiime2/manifest_template.tsv; edit the paths)
#   gtdb_classifier.qza - pre-trained naive Bayes classifier for GTDB (see README)
# The run that produced the published results also included four non-sediment
# samples (C1, C4: water; C8, C11: rock) that are not analysed in the paper.
set -euo pipefail
conda activate qiime2-2023.5 2>/dev/null || true
OUT=qiime2_out; mkdir -p "$OUT"; cd "$OUT"

qiime tools import \
  --type 'SampleData[PairedEndSequencesWithQuality]' \
  --input-path ../data/qiime2/manifest_template.tsv \
  --output-path paired-end-demux.qza \
  --input-format PairedEndFastqManifestPhred33V2
qiime demux summarize --i-data paired-end-demux.qza --o-visualization demux.qzv

# DADA2: no 5' trimming; truncation at 225 (forward) and 222 (reverse)
qiime dada2 denoise-paired \
  --i-demultiplexed-seqs paired-end-demux.qza \
  --p-trim-left-f 0 --p-trim-left-r 0 \
  --p-trunc-len-f 225 --p-trunc-len-r 222 \
  --p-n-threads 10 \
  --o-table table.qza \
  --o-representative-sequences rep-seqs.qza \
  --o-denoising-stats denoising-stats.qza

# Keep the 13 sediment samples (the published run kept all 17 samples until this point;
# pairwise distances and per-sample metrics of the sediments are unaffected)
qiime feature-table filter-samples --i-table table.qza \
  --m-metadata-file ../data/metadata/sample_metadata.tsv --o-filtered-table table_sed.qza
mv table.qza table_all17.qza && mv table_sed.qza table.qza

# Taxonomy: GTDB naive Bayes classifier, confidence 0.7 (default) [confidence from provenance]
qiime feature-classifier classify-sklearn \
  --i-classifier gtdb_classifier.qza --i-reads rep-seqs.qza \
  --p-confidence 0.7 --p-n-jobs 16 \
  --o-classification taxonomy.qza

# Phylogeny [from provenance]: MAFFT alignment, masking, FastTree, midpoint rooting
qiime phylogeny align-to-tree-mafft-fasttree \
  --i-sequences rep-seqs.qza \
  --o-alignment aligned-rep-seqs.qza --o-masked-alignment masked-aligned-rep-seqs.qza \
  --o-tree unrooted-tree.qza --o-rooted-tree rooted-tree.qza

# Rarefied (63,236 reads) diversity: observed features, Shannon, Pielou, Bray-Curtis, Jaccard
qiime diversity core-metrics \
  --i-table table.qza --p-sampling-depth 63236 \
  --m-metadata-file ../data/metadata/sample_metadata.tsv \
  --output-dir core-metrics-results

# Phylogenetic metrics on the UNRAREFIED table [from provenance]
qiime diversity alpha-phylogenetic --i-table table.qza --i-phylogeny rooted-tree.qza \
  --p-metric faith_pd --o-alpha-diversity faith_pd.qza
qiime diversity beta-phylogenetic --i-table table.qza --i-phylogeny rooted-tree.qza \
  --p-metric weighted_unifrac --o-distance-matrix weighted_unifrac_distance.qza

# Export the tables used downstream
qiime tools export --input-path table.qza --output-path exported-feature-table
biom convert -i exported-feature-table/feature-table.biom -o exported-feature-table/feature-table.tsv --to-tsv
qiime tools export --input-path taxonomy.qza --output-path exported-taxonomy
for m in bray_curtis jaccard; do
  qiime tools export --input-path core-metrics-results/${m}_distance_matrix.qza --output-path dm_${m}
done
qiime tools export --input-path weighted_unifrac_distance.qza --output-path dm_weighted_unifrac
# The 13 sediment samples were then subset from these outputs to give data/qiime2/ and
# data/distance_matrices/ in this repository.
