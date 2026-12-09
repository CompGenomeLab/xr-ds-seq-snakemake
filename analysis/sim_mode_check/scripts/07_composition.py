"""Composition fidelity: per-position mono/dinucleotide frequencies of 26-nt reads, sim vs its template.
Reports total-variation distance summed over positions, and pyrimidine-dimer (TT,TC,CT,CC) freq at peak positions."""
import itertools
import os
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(os.environ.get("ROOT", "/cta/users/cazgari/pipelines/xr-ds-seq-snakemake"))
W = ROOT / "analysis/sim_mode_check/work"
L, NMAX = 26, 3_000_000
DIN = ["".join(p) for p in itertools.product("ACGT", repeat=2)]
DI = {d: i for i, d in enumerate(DIN)}


def profile(fa):
    di = np.zeros((L - 1, 16)); mono = np.zeros((L, 4)); n = 0
    with open(fa) as f:
        for line in f:
            if line[0] == ">":
                continue
            s = line.strip().upper()
            if len(s) != L or "N" in s:
                continue
            for i, c in enumerate(s):
                mono[i, "ACGT".index(c)] += 1
            for i in range(L - 1):
                di[i, DI[s[i:i + 2]]] += 1
            n += 1
            if n >= NMAX:
                break
    return mono / n, di / n, n


rows = []
for s in ["HeLa_CPD_1h_XR", "HeLa_64PP_30min_XR"]:
    R = ROOT / "results/XR" / s
    tracks = {
        "template_masked": W / f"{s}_template.fa",
        "ron masked": W / f"{s}_sim_ronmask.fa",
        "input masked": W / f"{s}_sim_inputmask.fa",
        "ron (current)": R / f"{s}_hg38_xr_sim_noinput.fa",
        "input (current)": R / f"{s}_hg38_xr_sim.fa",
    }
    prof = {k: profile(v) for k, v in tracks.items()}
    m0, d0, _ = prof["template_masked"]
    pyr = [DI[x] for x in ("TT", "TC", "CT", "CC")]
    peak = int(np.argmax(d0[:, pyr].sum(1)))
    for k, (m, d, n) in prof.items():
        rows.append({"sample": s, "track": k, "n26": n,
                     "TVD_mono_sum": 0.5 * np.abs(m - m0).sum(),
                     "TVD_di_sum": 0.5 * np.abs(d - d0).sum(),
                     f"pyrdimer_at_peak_pos": d[peak, pyr].sum(),
                     "peak_pos(1-based)": peak + 1})
    print(s, "done", file=sys.stderr)
df = pd.DataFrame(rows)
df.to_csv(ROOT / "analysis/sim_mode_check/report/composition.tsv", sep="\t", index=False, float_format="%.4f")
print(df.to_string(index=False, float_format=lambda v: f"{v:.4f}"))
