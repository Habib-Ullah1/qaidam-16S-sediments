#!/usr/bin/env python3
"""Table 2 and Supplementary Table S2 from the indicspecies multipatt output.

Inputs  results/indicator_species_multipatt.csv (05_indicator_species.R; all ASVs with p < 0.05),
        data/qiime2/feature-table_sediments.tsv, data/qiime2/taxonomy_GTDB.tsv
Outputs results/indicator_species_ASV.tsv  (Supplementary Table S2)
        results/Table2_indicators.tsv      (Table 2: IndVal >= 0.981 and p <= 0.007, n = 32)
Mean relative abundance (%) is the mean, over the samples of each campaign, of the ASV's
share of that sample's reads in the unrarefied table.
Run:  python scripts/05b_indicator_tables_Table2.py  (from any folder)
"""
import os
import pandas as pd
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
SUM = ["C2","C3","C5","C6","C7","C9","C10"]; WIN = ["H1","H2","H3","H4","H5","H6"]
mp  = pd.read_csv("results/indicator_species_multipatt.csv")
ft  = pd.read_csv("data/qiime2/feature-table_sediments.tsv", sep="\t", index_col=0)
tax = pd.read_csv("data/qiime2/taxonomy_GTDB.tsv", sep="\t", index_col=0)["Taxon"]
rel = ft / ft.sum() * 100
out = pd.DataFrame({
    "ASV_ID": mp["Feature.ID"],
    "Campaign": ["Summer" if s == 1 else "Winter" for s in mp["s.Summer"]],
    "IndVal": mp["stat"].round(3), "p_value": mp["p.value"],
})
out["High_fidelity_32"] = ((out.IndVal >= 0.981) & (out.p_value <= 0.007)).map({True: "yes", False: "no"})
out["Phylum"] = mp["Phylum"]; out["Label"] = mp["Label"]
out["Mean_rel_abund_summer_pct"] = rel.loc[out.ASV_ID, SUM].mean(axis=1).round(3).values
out["Mean_rel_abund_winter_pct"] = rel.loc[out.ASV_ID, WIN].mean(axis=1).round(3).values
out["Taxonomy_GTDB"] = tax.reindex(out.ASV_ID).values
out = out.sort_values(["Campaign", "p_value", "IndVal"], ascending=[True, True, False])
out.to_csv("results/indicator_species_ASV.tsv", sep="\t", index=False)
t2 = out[out.High_fidelity_32 == "yes"].copy()
t2["Mean_rel_abund_pct"] = [r.Mean_rel_abund_summer_pct if r.Campaign == "Summer" else r.Mean_rel_abund_winter_pct
                            for r in t2.itertuples()]
t2 = t2.sort_values(["Campaign", "Mean_rel_abund_pct"], ascending=[True, False])
t2[["ASV_ID","Label","Phylum","Campaign","IndVal","p_value","Mean_rel_abund_pct"]].to_csv(
    "results/Table2_indicators.tsv", sep="\t", index=False)
print(len(out), "indicator ASVs with p < 0.05;", len(t2), "in Table 2")
