#!/usr/bin/env python3
# from https://gitlab.com/vtilloy/m-rex
# Parsing and analysis helpers for Kraken2/Bracken reports

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform

RANKS = ["D", "K", "P", "C", "O", "F", "G", "S"]
RANK_LABELS = {"D": "Domain", "K": "Kingdom", "P": "Phylum", "C": "Class",
               "O": "Order", "F": "Family", "G": "Genus", "S": "Species"}

def parse_report(text: str) -> pd.DataFrame:
    lines = [l.rstrip("\n\r") for l in text.splitlines()
             if l.strip() and not l.startswith("#")]
    if not lines:
        raise ValueError("The file is empty.")
    if "new_est_reads" in lines[0]:
        return _parse_bracken_table(lines)

    rows, stack = [], []
    for i, line in enumerate(lines, 1):
        f = line.split("\t")
        if len(f) == 8:
            f = f[:3] + f[5:]
        if len(f) != 6:
            raise ValueError(f"Line {i}: expected 6 tab-separated columns, found {len(f)}. "
                             "Is this a Kraken2 report (--report) file?")
        _, clade, direct, rank, taxid, raw = f
        name = raw.lstrip(" ")
        depth = (len(raw) - len(name)) // 2
        stack = stack[:depth]
        parent = stack[-1] if stack else ""
        taxid = taxid.strip()
        rows.append((taxid, name.strip(), rank.strip(), parent, int(clade), int(direct)))
        stack.append(taxid)
    return pd.DataFrame(rows, columns=["taxid", "name", "rank", "parent",
                                       "clade_reads", "direct_reads"])

def _parse_bracken_table(lines):
    from io import StringIO
    df = pd.read_csv(StringIO("\n".join(lines)), sep="\t")
    return pd.DataFrame({
        "taxid": df["taxonomy_id"].astype(str), "name": df["name"],
        "rank": df["taxonomy_lvl"], "parent": "",
        "clade_reads": df["new_est_reads"].astype(int),
        "direct_reads": df["new_est_reads"].astype(int),
    })

def sunburst_frame(df, max_rank="S", min_reads=0, include_unclassified=False):
    allowed = set(RANKS[: RANKS.index(max_rank) + 1]) | {"R"}
    if include_unclassified:
        allowed.add("U")
    keep = df["rank"].isin(allowed) & (df["clade_reads"] >= min_reads)
    parent_of = dict(zip(df["taxid"], df["parent"]))
    kept_ids = set(df.loc[keep, "taxid"])

    def nearest(pid):
        while pid and pid not in kept_ids:
            pid = parent_of.get(pid, "")
        return pid

    out = df[keep].copy()
    out["parent"] = out["parent"].map(nearest)
    return out

def abundance_table(samples: dict, rank: str) -> pd.DataFrame:
    cols = {}
    for name, df in samples.items():
        sub = df[df["rank"] == rank]
        cols[name] = sub.groupby("name")["clade_reads"].sum()
    return pd.DataFrame(cols).fillna(0).astype(int)

def diversity(counts: pd.Series) -> dict:
    c = counts[counts > 0].astype(float)
    n = c.sum()
    if n == 0:
        return dict(Reads=0, Richness=0, Shannon=np.nan, Simpson=np.nan,
                    InvSimpson=np.nan, Evenness=np.nan)
    p = c / n
    shannon = float(-(p * np.log(p)).sum())
    d = float((p ** 2).sum())
    s = len(c)
    return dict(Reads=int(n), Richness=s, Shannon=shannon, Simpson=1 - d,
                InvSimpson=1 / d, Evenness=shannon / np.log(s) if s > 1 else np.nan)

def pcoa(table: pd.DataFrame, metric="braycurtis"):
    X = table.T.values.astype(float)
    X = X / np.where(X.sum(axis=1, keepdims=True) == 0, 1, X.sum(axis=1, keepdims=True))
    if metric == "jaccard":
        X = X > 0
    D = squareform(pdist(X, metric=metric))
    D = np.nan_to_num(D)
    n = len(D)
    J = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * J @ (D ** 2) @ J
    vals, vecs = np.linalg.eigh(B)
    order = np.argsort(vals)[::-1]
    vals, vecs = vals[order], vecs[:, order]
    pos = vals > 1e-10
    coords = vecs[:, pos] * np.sqrt(vals[pos])
    explained = vals[pos] / vals[pos].sum()
    cdf = pd.DataFrame(coords, index=table.columns,
                       columns=[f"PC{i + 1}" for i in range(coords.shape[1])])
    return cdf, explained, pd.DataFrame(D, index=table.columns, columns=table.columns)