#!/usr/bin/env bash
# Re-create all figures (and the tables they use) from the data in this repository.
#
#   conda activate qaidam16s
#   bash run_all.sh              figures 1-6 and S1 (uses the tables already in results/)
#   bash run_all.sh --stats      also re-run PERMANOVA/PERMDISP (results/permanova_results.tsv,
#                                used by Figure 3) and print the alpha-diversity test without H1
#
# Figure 1 needs the map and field photographs, which are not in the repository. They are
# read from ../../Figure1_QaidamMapandFigures; set FIG1_PANELS=/path/to/folder to change it.
# Outputs: figures/main/Figure1-6, figures/supplementary/FigureS1 (TIFF, PDF, PNG).
set -euo pipefail
cd "$(dirname "$0")"
STATS=0; [[ "${1:-}" == "--stats" ]] && STATS=1

PY=python3; command -v python3 >/dev/null || PY=python
command -v Rscript >/dev/null || { echo "Rscript not found. Run: conda activate qaidam16s"; exit 1; }

step() { echo; echo "=== $1"; }

if [[ $STATS == 1 ]]; then
  step "PERMANOVA / PERMDISP";             Rscript scripts/03a_permanova_permdisp.R
  step "Alpha diversity without H1";       $PY scripts/02b_alpha_without_H1.py
fi

step "Figure 1 (map and photographs)"
if [[ -n "${FIG1_PANELS:-}" ]]; then $PY scripts/00_Figure1_assemble.py --panels "$FIG1_PANELS"
elif [[ -d ../../Figure1_QaidamMapandFigures ]]; then $PY scripts/00_Figure1_assemble.py
else echo "Skipped: ../../Figure1_QaidamMapandFigures not found (set FIG1_PANELS=/path/to/folder)"; fi
step "Figure 2 (alpha diversity)";        $PY scripts/02_alpha_diversity_Figure2.py
step "Figure 3 (PCoA) and Table S4";      $PY scripts/03b_envfit_Figure3.py
step "Figure 4 (taxonomy)";               $PY scripts/04_taxonomy_Figure4.py
step "Figure 5 (ANCOM-BC2 volcano)";      Rscript scripts/06b_ancombc2_volcano_Figure5.R
step "Figure 6 (neutral model)";          Rscript scripts/08_neutral_model_Figure6.R
step "Figure S1 (networks)";              Rscript scripts/07b_network_FigureS1.R

echo; echo "Done. Figures are in figures/main and figures/supplementary."
