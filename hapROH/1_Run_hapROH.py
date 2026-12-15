#!/usr/bin/env python3
# -*- coding: utf-8 -*-
Author: Jiashuo Zhang
"""
Method 5: Inferring kinship relationships using hapROH / ROH results

Dependencies:
  pip install Cython hapROH

Usage:
  1) Modify the CONFIG section: WORKDIR / IND_FILE / TARGETS / SITE information
  2) Run: python ROH.py
"""

import os
import pandas as pd

from hapsburg.PackagesSupport.hapsburg_run import hapsb_ind
from hapsburg.PackagesSupport.pp_individual_roh_csvs import pp_individual_roh
from hapsburg.figures.plot_bars import plot_legend_only, plot_panel_row, prepare_dfs_plot


# =========================
# CONFIG: only modify this section
# =========================
WORKDIR = "10-ROH"

# Read individual IDs from the genotype .ind file (first column)
IND_FILE = "07-genotypes/ZJG.1240k.ind"

# hapROH inputs
TARGETS = "07-genotypes/ZJG.1240k"
H5_1000G_PREFIX = "ROH/1000g1240khdf5/all1240/chr"
META_REF = "ROH/1000g1240khdf5/all1240/meta_df_all.csv"

# Outputs
META_OUT = os.path.join(WORKDIR, "meta_blank01.csv")
COMBINED_OUT = os.path.join(WORKDIR, "combined_roh01.csv")
PLOT_OUT = os.path.join(WORKDIR, "hapROH_bars01.pdf")

# Meta information (modify as needed)
SITE_NAME = "*** site"
AGE = 2000
LAT, LON = 37.87, 112.53

# hapROH running parameters (usually no need to change)
CHS = range(1, 23)
PROCESSES = 8


# =========================
# Step 0: change working directory
# =========================
os.chdir(WORKDIR)
print(f"Workdir: {os.getcwd()}")


# =========================
# Step 0.5: read IIDs from .ind file and print them in copy-friendly format
# =========================
if not os.path.exists(IND_FILE):
    raise FileNotFoundError(f"IND file not found: {IND_FILE}")

IIDS = (
    pd.read_csv(IND_FILE, sep=r"\s+", header=None, usecols=[0])
      .iloc[:, 0]
      .astype(str)
      .tolist()
)

print(f"Loaded {len(IIDS)} individuals from .ind")

# Print quoted IIDs for easy copy-paste
iids_str = [f'"{x}"' for x in IIDS]
print("IIDS = [")
print(", ".join(iids_str))
print("]")


# =========================
# Step 1: run hapROH for each individual
# =========================
for iid in IIDS:
    print(f"Running hapROH for: {iid}")
    hapsb_ind(
        iid=iid,
        chs=CHS,
        processes=PROCESSES,
        path_targets=TARGETS,
        h5_path1000g=H5_1000G_PREFIX,
        meta_path_ref=META_REF,
        folder_out=WORKDIR,
        prefix_out="hapROH",
        e_model="haploid",
        p_model="Eigenstrat",
        random_allele=True,
        readcounts=False,
        delete=False,
        logfile=True,
        combine=True
    )


# =========================
# Step 2: generate meta file (for downstream processing)
# =========================
meta = pd.DataFrame({"iid": IIDS})
meta["age"] = AGE
meta["clst"] = SITE_NAME
meta["lat"] = LAT
meta["lon"] = LON
meta.to_csv(META_OUT, sep=",", index=False)
print(f"Meta saved: {META_OUT}")


# =========================
# Step 3: summarize ROH results and generate plots
# =========================
pp_individual_roh(
    IIDS,
    meta_path=META_OUT,
    base_folder=WORKDIR,
    save_path=COMBINED_OUT,
    output=False,
    min_cm=[4, 8, 12, 20],
    snp_cm=50,
    gap=0.5,
    min_len1=2.0,
    min_len2=4.0
)
print(f"Combined ROH saved: {COMBINED_OUT}")

plot_legend_only(savepath=WORKDIR, figsize=(4, 3.5))

df = pd.read_csv(COMBINED_OUT, sep="\t")
plot_dfs, _ = prepare_dfs_plot(df, cms=[4, 8, 12, 20])

plot_panel_row(
    plot_dfs,
    wspace=0.1,
    r_title=20,
    leg_pos=-2,
    ylim=[0, 750],
    figsize=(8, 3.5),
    savepath=PLOT_OUT
)
print(f"Plot saved: {PLOT_OUT}")
