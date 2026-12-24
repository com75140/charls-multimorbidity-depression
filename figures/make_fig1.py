# -*- coding: utf-8 -*-
"""Figure 1: item-response probabilities by latent class (2015 baseline, N=2,399).

Reads outputs/prospective/tab_lca_item_probabilities.csv (written by
05_prospective_wave3.R) and writes fig_lca_item_probabilities.png next to it.
Class labels follow the manuscript (low / mixed cardiometabolic-musculoskeletal /
high multimorbidity). No in-figure title: the title is supplied by the
manuscript caption.

Run from the repository root:  python figures/make_fig1.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "outputs" / "prospective"
p = pd.read_csv(DATA / "tab_lca_item_probabilities.csv")

label = {
    "dyslipidemia": "Dyslipidemia", "diabetes": "Diabetes", "cancer": "Cancer",
    "lung_disease": "Lung disease", "liver_disease": "Liver disease",
    "heart_disease": "Heart disease", "stroke": "Stroke",
    "kidney_disease": "Kidney disease", "digestive_disease": "Digestive disease",
    "arthritis": "Arthritis", "asthma": "Asthma", "memory_disease": "Memory disease",
}
keys = [k for k in p.columns if k not in ("class", "name")]
classes = list(p["class"])
names = ["Low multimorbidity", "Mixed cardiometabolic\u2013musculoskeletal", "High multimorbidity"]
colors = ["#4472C4", "#ED7D31", "#A5A5A5"]

x = np.arange(len(keys))
w = 0.26
fig, ax = plt.subplots(figsize=(13, 6))
for i, c in enumerate(classes):
    vals = [float(p.iloc[i][k]) for k in keys]
    ax.bar(x + (i - 1) * w, vals, w, label=f"{c}: {names[i]}", color=colors[i])
ax.set_xticks(x)
ax.set_xticklabels([label[k] for k in keys], rotation=40, ha="right", fontsize=9)
ax.set_ylabel("P(condition present | class)", fontsize=10)
ax.set_ylim(0, 0.8)
ax.axhline(0.5, ls="--", lw=0.8, color="#888888")
ax.legend(fontsize=9, loc="upper right")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
fig.tight_layout()
out = DATA / "fig_lca_item_probabilities.png"
fig.savefig(out, dpi=200)
print("SAVED:", out)
