#!/usr/bin/env python3
"""Sensitivity test for Figure 2: Kruskal-Wallis between campaigns with and without the
low-evenness winter sample H1 (Results: Shannon p = 0.062, Pielou p = 0.042 without H1).
Input data/derived/alpha_diversity.tsv.
Run:  python scripts/02b_alpha_without_H1.py  (from any folder)"""
import os
import pandas as pd
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from scipy.stats import kruskal
a = pd.read_csv("data/derived/alpha_diversity.tsv", sep="\t")
for metric in sorted(a.metric.unique()):
    d = a[a.metric == metric]
    for label, dd in (("all 13", d), ("without H1", d[d.SampleID != "H1"])):
        s = dd[dd.Season == "Summer"].value; w = dd[dd.Season == "Winter"].value
        print(f"{metric:22s} {label:11s} p = {kruskal(s, w).pvalue:.4f}")
