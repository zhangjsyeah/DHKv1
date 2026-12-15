#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Monte Carlo permutation test for kinship structure (Noble vs. Commoner),
including automatic visualization.

Author: Jiashuo Zhang
"""

import argparse
from math import comb

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


# ------------------------
# Function definitions
# ------------------------

def read_pairs(path):
    """Read an edge list and normalize pair order."""
    df = pd.read_csv(path)
    a = df.iloc[:, 0].astype(str).values
    b = df.iloc[:, 1].astype(str).values
    norm = np.where(a < b, a + "||" + b, b + "||" + a)
    norm = pd.Series(norm).drop_duplicates()
    ids = norm.str.split(r"\|\|", expand=True)
    ids.columns = ["id1", "id2"]
    return ids


def compute_masks(ids_df, group_map):
    """Compute NN/NC/CC masks based on group labels."""
    g1 = ids_df["id1"].map(group_map).values
    g2 = ids_df["id2"].map(group_map).values
    valid = (~pd.isna(g1)) & (~pd.isna(g2))
    g1 = g1[valid]
    g2 = g2[valid]
    NN = (g1 == "N") & (g2 == "N")
    NC = ((g1 == "N") & (g2 == "C")) | ((g1 == "C") & (g2 == "N"))
    CC = (g1 == "C") & (g2 == "C")
    return valid, NN, NC, CC


def summary_stats(obs, arr):
    """Calculate summary statistics (mean, SD, 95% CI, and p-value)."""
    arr = np.asarray(arr, dtype=float)
    mu = np.mean(arr)
    sd = np.std(arr, ddof=1) if len(arr) > 1 else np.nan
    lo, hi = np.percentile(arr, [2.5, 97.5]) if len(arr) > 0 else (np.nan, np.nan)
    ge = np.mean(arr >= obs)
    le = np.mean(arr <= obs)
    p_two = min(2 * min(ge, le), 1.0)
    z = (obs - mu) / sd if sd > 0 else np.nan
    return dict(obs=float(obs), exp=mu, sd=sd, ci95_lo=lo, ci95_hi=hi, z=z, p_two_sided=p_two)


# ------------------------
# Main function
# ------------------------

def main():
    ap = argparse.ArgumentParser(
        description="Monte Carlo permutation test for kinship by group (Noble vs. Commoner)"
    )
    ap.add_argument("--labels", required=True, help="CSV file with columns: id, group (N/C)")
    ap.add_argument("--deg1", required=True, help="CSV edge list for degree 1 (first two columns: individual IDs)")
    ap.add_argument("--deg2", required=True, help="CSV edge list for degree 2 (first two columns: individual IDs)")
    ap.add_argument("--deg3", required=True, help="CSV edge list for degree 3 (first two columns: individual IDs)")
    ap.add_argument("-B", "--iterations", type=int, default=10000, help="Number of permutation iterations")
    ap.add_argument("--seed", type=int, default=42, help="Random seed")
    ap.add_argument("--out_prefix", default="permute_group_kinship", help="Output file prefix")
    ap.add_argument("--plot", action="store_true", help="Generate visualization plots")
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)

    # ---- Load group labels ----
    lab = pd.read_csv(args.labels)
    lab.columns = [c.strip().lower() for c in lab.columns]
    if not {"id", "group"}.issubset(set(lab.columns)):
        raise ValueError("The labels CSV file must contain the columns: id, group")
    lab["id"] = lab["id"].astype(str)
    lab["group"] = lab["group"].str.upper().str[0]
    lab = lab[lab["group"].isin(["N", "C"])].copy()
    nN = np.sum(lab["group"] == "N")
    nC = np.sum(lab["group"] == "C")
    ids_all = lab["id"].tolist()
    group_map = dict(zip(lab["id"], lab["group"]))
    print(f"[INFO] Loaded {len(lab)} individuals: {nN} Nobles (N), {nC} Commoners (C).")

    # ---- Read kinship edges for each degree ----
    deg_paths = [args.deg1, args.deg2, args.deg3]
    deg_edges = []
    for p in deg_paths:
        ids_df = read_pairs(p)
        mask_present = ids_df["id1"].isin(ids_all) & ids_df["id2"].isin(ids_all)
        ids_df = ids_df[mask_present].reset_index(drop=True)
        deg_edges.append(ids_df)

    NN_den = comb(nN, 2)
    NC_den = nN * nC
    CC_den = comb(nC, 2)

    id_arr = lab["id"].values

    def count_for_labels(group_vec):
        gmap = dict(zip(id_arr, group_vec))
        out = {}
        for d, ids_df in enumerate(deg_edges, start=1):
            valid, NN, NC, CC = compute_masks(ids_df, gmap)
            out[d] = (int(np.sum(NN)), int(np.sum(NC)), int(np.sum(CC)))
        return out

    # ---- Calculate observed pair counts ----
    obs_out = count_for_labels(lab["group"].values)
    perm_counts = {d: {"NN": [], "NC": [], "CC": []} for d in (1, 2, 3)}
    perm_rates = {d: {"NN": [], "NC": [], "CC": []} for d in (1, 2, 3)}

    # ---- Run the permutation test ----
    base = lab["group"].values.copy()
    for _ in range(args.iterations):
        perm = base.copy()
        rng.shuffle(perm)
        out = count_for_labels(perm)
        for d in (1, 2, 3):
            cNN, cNC, cCC = out[d]
            perm_counts[d]["NN"].append(cNN)
            perm_counts[d]["NC"].append(cNC)
            perm_counts[d]["CC"].append(cCC)
            perm_rates[d]["NN"].append(cNN / NN_den if NN_den > 0 else np.nan)
            perm_rates[d]["NC"].append(cNC / NC_den if NC_den > 0 else np.nan)
            perm_rates[d]["CC"].append(cCC / CC_den if CC_den > 0 else np.nan)

    # ---- Save permutation results and summary statistics ----
    for d in (1, 2, 3):
        np.save(
            f"{args.out_prefix}_deg{d}_perm_counts.npy",
            np.vstack([perm_counts[d]["NN"], perm_counts[d]["NC"], perm_counts[d]["CC"]])
        )
        np.save(
            f"{args.out_prefix}_deg{d}_perm_rates.npy",
            np.vstack([perm_rates[d]["NN"], perm_rates[d]["NC"], perm_rates[d]["CC"]])
        )

        rows = []
        for label, obs, den in [
            ("NN", obs_out[d][0], NN_den),
            ("NC", obs_out[d][1], NC_den),
            ("CC", obs_out[d][2], CC_den)
        ]:
            stats_rt = summary_stats(
                obs / den if den > 0 else np.nan,
                perm_rates[d][label]
            )
            rows.append({
                "degree": d,
                "pair_type": label,
                "obs_count": obs,
                "denominator": den,
                "obs_rate": obs / den if den > 0 else np.nan,
                "perm_mean_rate": stats_rt["exp"],
                "perm_ci95_lo_rate": stats_rt["ci95_lo"],
                "perm_ci95_hi_rate": stats_rt["ci95_hi"],
                "p_two_sided_rate": stats_rt["p_two_sided"],
                "conclusion_rate": (
                    "Above 95% CI" if stats_rt["obs"] > stats_rt["ci95_hi"] else
                    "Below 95% CI" if stats_rt["obs"] < stats_rt["ci95_lo"] else
                    "Within 95% CI"
                )
            })
        pd.DataFrame(rows).to_csv(
            f"{args.out_prefix}_deg{d}_summary.csv",
            index=False
        )

    print("[DONE] Permutation summaries have been saved.")

    # ---- Visualization (English labels; legend shown only in the first panel) ----
    if args.plot:
        pair_labels = {
            "NN": "Noble–Noble",
            "NC": "Noble–Commoner",
            "CC": "Commoner–Commoner"
        }
        colors = {"NN": "#6baed6", "NC": "#fd8d3c", "CC": "#74c476"}

        fig, axes = plt.subplots(3, 1, figsize=(8, 10), sharex=True)

        for d in (1, 2, 3):
            ax = axes[d - 1]
            data = pd.read_csv(f"{args.out_prefix}_deg{d}_summary.csv")
            perms = np.load(f"{args.out_prefix}_deg{d}_perm_rates.npy")

            for i, pair in enumerate(["NN", "NC", "CC"]):
                obs = data.loc[data["pair_type"] == pair, "obs_rate"].values[0]
                perm_values = perms[i]

                # Plot the permutation distribution
                ax.hist(
                    perm_values,
                    bins=40,
                    color=colors[pair],
                    alpha=0.4,
                    density=True,
                    label=f"{pair_labels[pair]} (permutation distribution)"
                )

                # Add a vertical line for the observed value
                ax.axvline(
                    obs,
                    color=colors[pair],
                    linestyle="--",
                    linewidth=2,
                    label=f"{pair_labels[pair]} observed"
                )

            # Set panel titles and axis labels
            ax.set_title(
                f"Degree {d} kinship: Observed vs. Permutation Distributions",
                fontsize=12,
                weight="bold"
            )
            ax.set_xlabel("Kinship pair rate", fontsize=11)
            ax.set_ylabel("Probability density", fontsize=11)
            ax.grid(alpha=0.3)

            # Display the legend only in the first panel
            if d == 1:
                ax.legend(fontsize=9, loc="upper right")
            else:
                ax.legend().set_visible(False)

        plt.tight_layout()
        output_plot = f"{args.out_prefix}_distribution_english.png"
        plt.savefig(output_plot, dpi=600, bbox_inches="tight", transparent=False)
        plt.show()
        print(f"[PLOT] English visualization saved to {output_plot}")


if __name__ == "__main__":
    main()
