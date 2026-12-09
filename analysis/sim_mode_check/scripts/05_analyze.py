"""Compare simulation modes vs real XR at bin level.

Outputs (analysis/sim_mode_check/):
  report/input_validity_<B>.tsv   input coverage vs CN / RT / GC
  report/mode_stats_<B>.tsv       per sample x mode: spearman, R2, partial R2 per covariate, slopes
  figs/*.png
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import pearsonr, spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

A = Path(os.environ.get("ROOT", "/cta/users/cazgari/pipelines/xr-ds-seq-snakemake")) / "analysis/sim_mode_check"
W, REP, FIG = A / "work", A / "report", A / "figs"
REP.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)
SAMPLES = ["HeLa_CPD_1h_XR", "HeLa_64PP_30min_XR"]
# mode -> (sim label, real label used as numerator)
MODES = {
    "ron (current)": ("sim_ron", "real"),
    "input (current)": ("sim_input", "real"),
    "ron masked": ("sim_ronmask", "real_masked"),
    "input masked": ("sim_inputmask", "real_masked"),
}
COVS = ["cn", "lmap", "gc", "gc2", "rt"]


def covariates(B):
    names = ["chrom", "start", "end"]
    m = pd.read_csv(W / f"map_{B}.tsv", sep="\t", names=names + ["mapbp"])
    g = pd.read_csv(W / f"gc_{B}.tsv", sep="\t", names=names + ["gc", "nfrac"], na_values="NA")
    c = pd.read_csv(W / f"cn_{B}.tsv", sep="\t", names=names + ["cn"], na_values=".")
    r = pd.read_csv(W / f"rt_{B}.tsv", sep="\t", names=names + ["rt"], na_values=".")
    d = m.merge(g, on=names).merge(c, on=names).merge(r, on=names)
    d["mapfrac"] = d.mapbp / (d.end - d.start)
    d["bin"] = d.start // B
    return d


def counts(label, B):
    x = pd.read_csv(W / "counts" / f"{label}.tsv", sep="\t", names=["chrom", "b100k", "n"])
    x["bin"] = x.b100k * 100000 // B
    return x.groupby(["chrom", "bin"]).n.sum().rename(label)


def fit(df, y):
    full = smf.ols(f"{y} ~ " + " + ".join(COVS), df).fit()
    out = {"R2_all": full.rsquared}
    for c in ["cn", "lmap", "rt"]:
        rest = [k for k in COVS if k != c]
        red = smf.ols(f"{y} ~ " + " + ".join(rest), df).fit()
        out[f"pR2_{c}"] = (full.rsquared - red.rsquared) / (1 - red.rsquared)
    red = smf.ols(f"{y} ~ cn + lmap + rt", df).fit()
    out["pR2_gc"] = (full.rsquared - red.rsquared) / (1 - red.rsquared)
    for c in ["cn", "lmap", "rt"]:
        out[f"beta_{c}"] = full.params[c]
    out["resid_sd"] = np.sqrt(full.scale)
    return out


def run(B):
    d = covariates(B)
    labels = ["input_raw", "input_masked"] + [f"{s}__{k}" for s in SAMPLES for k in
              ["real", "real_masked", "sim_input", "sim_ron", "sim_ronmask", "sim_inputmask"]]
    for lab in labels:
        d = d.merge(counts(lab, B), left_on=["chrom", "bin"], right_index=True, how="left")
    d[labels] = d[labels].fillna(0)
    keep = (d.mapfrac >= 0.5) & (d.nfrac < 0.1) & d.cn.notna() & d.rt.notna() & d.gc.notna()
    d = d[keep].copy()
    d["lmap"] = np.log2(d.mapfrac)
    d["gc2"] = (d.gc - d.gc.mean()) ** 2
    print(f"[{B}] bins kept: {len(d)}", file=sys.stderr)

    # --- Test 1: is input a valid HeLa-S3 CN proxy? density per mappable bp
    rows = []
    for lab in ["input_raw", "input_masked"]:
        dens = d[lab] / d[lab].sum() / (d.mapbp / d.mapbp.sum())
        d[f"y_{lab}"] = np.log2(dens.clip(lower=1e-3))
        rho_cn = spearmanr(d[f"y_{lab}"], d.cn).correlation
        rho_rt = spearmanr(d[f"y_{lab}"], d.rt).correlation
        # Pearson is pulled down by a few near-empty bins (log2 density < -3); report with and without them
        ok = d[f"y_{lab}"] >= -3
        r_cn = pearsonr(d[f"y_{lab}"], d.cn)[0]
        r_cn_trim = pearsonr(d.loc[ok, f"y_{lab}"], d.loc[ok, "cn"])[0]
        f = fit(d, f"y_{lab}")
        rows.append({"track": lab, "spearman_vs_CN": rho_cn, "spearman_vs_RT": rho_rt,
                     "pearson_vs_CN": r_cn, "pearson_vs_CN_trim": r_cn_trim,
                     "n_bins": len(d), "n_dropped_trim": int((~ok).sum()), **f})
    pd.DataFrame(rows).to_csv(REP / f"input_validity_{B}.tsv", sep="\t", index=False, float_format="%.4f")

    # --- Test 2: real/sim residual structure per mode
    rows = []
    for s in SAMPLES:
        for mode, (sim, real) in MODES.items():
            r, m = d[f"{s}__{real}"], d[f"{s}__{sim}"]
            if m.sum() == 0:
                continue
            y = np.log2(((r + 1) / r.sum()) / ((m + 1) / m.sum()))
            col = f"y_{s}_{sim}"
            d[col] = y
            f = fit(d, col)
            rows.append({
                "sample": s, "mode": mode,
                "spearman_real_sim": spearmanr(r, m).correlation,
                "spearman_ratio_CN": spearmanr(y, d.cn).correlation,
                "spearman_ratio_RT": spearmanr(y, d.rt).correlation,
                "spearman_ratio_GC": spearmanr(y, d.gc).correlation,
                "spearman_ratio_map": spearmanr(y, d.mapfrac).correlation,
                **f})
    stats = pd.DataFrame(rows)
    stats.to_csv(REP / f"mode_stats_{B}.tsv", sep="\t", index=False, float_format="%.4f")
    print(stats.to_string(index=False, float_format=lambda v: f"{v:.3f}"))

    # --- figures: log2(real/sim) vs CN / RT / GC / mapfrac per mode
    for s in SAMPLES:
        fig, ax = plt.subplots(len(MODES), 4, figsize=(16, 3.2 * len(MODES)), sharey="row")
        for i, (mode, (sim, _)) in enumerate(MODES.items()):
            col = f"y_{s}_{sim}"
            if col not in d:
                continue
            for j, (cov, lab) in enumerate([("cn", "CN logR (ENCODE array)"), ("rt", "RT wave (ENCODE)"),
                                            ("gc", "GC fraction"), ("mapfrac", "Umap k24 mappable fraction")]):
                a = ax[i, j]
                a.scatter(d[cov], d[col], s=2, alpha=0.3, color="#3b6ea5", rasterized=True)
                rho = spearmanr(d[cov], d[col]).correlation
                a.set_title(f"{mode}  rho={rho:.2f}", fontsize=9)
                a.axhline(0, color="grey", lw=0.5)
                if i == len(MODES) - 1:
                    a.set_xlabel(lab)
            ax[i, 0].set_ylabel("log2(real/sim)")
        fig.suptitle(f"{s} — {B // 1000} kb bins")
        fig.tight_layout()
        fig.savefig(FIG / f"{s}_ratio_vs_covariates_{B}.png", dpi=110)
        plt.close(fig)

    # input validity figure
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.6))
    for a, cov, lab in zip(ax, ["cn", "rt", "gc"], ["CN logR", "RT wave", "GC"]):
        a.scatter(d[cov], d["y_input_raw"], s=2, alpha=0.3, color="#a5533b", rasterized=True)
        a.set_title(f"input density vs {lab}  rho={spearmanr(d[cov], d['y_input_raw']).correlation:.2f}", fontsize=9)
        a.set_xlabel(lab)
    ax[0].set_ylabel("log2 input density / mappable bp")
    fig.tight_layout(); fig.savefig(FIG / f"input_validity_{B}.png", dpi=110); plt.close(fig)

    # genome track: input density + CN along chromosomes (1 Mb only)
    if B == 1000000:
        order = {c: i for i, c in enumerate([f"chr{i}" for i in range(1, 23)] + ["chrX"])}
        t = d.assign(o=d.chrom.map(order)).sort_values(["o", "bin"]).reset_index(drop=True)
        fig, ax = plt.subplots(figsize=(18, 4))
        ax.plot(t.index, t.y_input_raw - t.y_input_raw.median(), lw=0.6, label="input log2 density (centered)")
        ax.plot(t.index, t.cn, lw=0.8, label="ENCODE HeLa-S3 CN logR")
        for c, g in t.groupby("chrom", sort=False):
            ax.axvline(g.index.min(), color="grey", lw=0.3)
            ax.text(float(np.mean(g.index)), ax.get_ylim()[1] * 0.9, c.replace("chr", ""), ha="center", fontsize=7)
        ax.legend(fontsize=8); ax.set_xlabel("1 Mb bins (genome order)")
        fig.tight_layout(); fig.savefig(FIG / "input_vs_cn_genome.png", dpi=110); plt.close(fig)


if __name__ == "__main__":
    for B in (1000000, 100000):
        run(B)
