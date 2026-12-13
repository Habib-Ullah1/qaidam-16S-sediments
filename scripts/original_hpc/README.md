Original QIIME2 job scripts as run on the institute HPC (QIIME2 2023.5), kept for provenance.
Only the e-mail line and absolute paths were removed (`$WORKDIR`, `$CONDA_DIR`).
They confirm the parameters used in `../01_qiime2_pipeline.sh`: DADA2 truncation 225/222, GTDB classifier,
core-metrics at 63,236 reads, and Faith PD / UniFrac computed on the unrarefied `table.qza`.
These runs include all 17 samples (water and rock as well as sediments); the paper uses the 13 sediments.
The q2-composition ANCOM run in these scripts is not the ANCOM-BC2 analysis reported in the paper.
