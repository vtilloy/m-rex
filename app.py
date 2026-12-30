#!/usr/bin/env python3
# from https://gitlab.com/vtilloy/m-rex
# Metagenome Report EXplorer (M-REX), displaying views from kraken2 or bracken results

import base64
import pathlib
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
from kraken_utils import (RANKS, RANK_LABELS, abundance_table, diversity, parse_report, pcoa, sunburst_frame)

ROOT = pathlib.Path(__file__).parent
EXAMPLE_DIR = ROOT / "example_data"
ASSETS = ROOT / "assets"
INSTITUTION_LOGO = ASSETS / "logo_chu.gif"
LOGO_HEIGHT = 64
WEBSITE_URL = "https://gitlab.com/vtilloy/m-rex"
st.set_page_config(page_title="M-REX · Metagenome Report EXplorer", page_icon=str(ASSETS / "logo_mrex.svg"), layout="wide")

def _data_uri(path: pathlib.Path) -> str:
    mime = "image/svg+xml" if path.suffix == ".svg" else "image/png"
    return f"data:{mime};base64," + base64.b64encode(path.read_bytes()).decode()

def _version() -> str:
    f = ROOT / "VERSION"
    return f.read_text().strip() if f.exists() else "dev"

def sidebar_header():
    st.sidebar.markdown(
        '<div style="line-height:1.1;margin-bottom:10px"><div style="font-size:1.9rem;font-weight:800">M-REX</div>'
        '<div style="opacity:.7">Metagenome Report EXplorer</div></div>', unsafe_allow_html=True)
    imgs = "".join(
        f'<img src="{_data_uri(p)}" style="height:{LOGO_HEIGHT}px;width:auto;max-width:48%;object-fit:contain">'
        for p in (ASSETS / "logo_mrex.svg", INSTITUTION_LOGO) if p.exists())
    st.sidebar.markdown(f'<div style="display:flex;align-items:center;gap:16px;margin-bottom:6px">{imgs}</div>',
                        unsafe_allow_html=True)

def sidebar_footer():
    st.sidebar.divider()
    st.sidebar.caption(f"Metagenome Report EXplorer · v{_version()}")
    st.sidebar.caption(f"[https://gitlab.com/vtilloy/m-rex]({WEBSITE_URL})")

@st.cache_data
def load(text: str) -> pd.DataFrame:
    return parse_report(text)

# Sidebar: data input
sidebar_header()
if "raw" not in st.session_state:
    st.session_state.raw = {}

uploads = st.sidebar.file_uploader(
    "Kraken2 or Bracken reports", accept_multiple_files=True,
    help="Kraken2 --report output, Bracken -w report, or Bracken abundance table.")
for f in uploads or []:
    st.session_state.raw[pathlib.Path(f.name).stem] = f.getvalue().decode("utf-8", "replace")

EXAMPLE_SETS = {p.name.replace("_", " ").capitalize(): p
                for p in sorted(EXAMPLE_DIR.iterdir()) if p.is_dir()}
example = st.sidebar.selectbox("Example dataset", list(EXAMPLE_SETS))
c1, c2 = st.sidebar.columns(2)
if c1.button("Load example", width="stretch"):
    for p in sorted(EXAMPLE_SETS[example].iterdir()):
        if p.suffix in (".kreport", ".bracken"):
            st.session_state.raw[p.stem] = p.read_text()
if c2.button("Clear", width="stretch"):
    st.session_state.raw = {}
    st.rerun()

samples, errors = {}, []
for name, text in st.session_state.raw.items():
    try:
        samples[name] = load(text)
    except Exception as e:
        errors.append(f"**{name}**: {e}")
for e in errors:
    st.sidebar.error(e)

if not samples:
    sidebar_footer()
    st.markdown(
        "Upload one or more **Kraken2** or **Bracken** reports in the sidebar, "
        "or pick an **example dataset** and click **Load example** (gut or respiratory metagenome, each with a healthy and a disease-like group).\n\n"
        "You get a Krona-style sunburst, top-taxa bar plots, Shannon and Simpson diversity, "
        "and a PCoA to compare samples.")
    st.stop()

st.sidebar.divider()
rank = st.sidebar.selectbox("Rank for comparisons", RANKS, index=RANKS.index("S"),
                            format_func=RANK_LABELS.get)
table = abundance_table(samples, rank)
rel = table / table.sum().replace(0, 1) * 100

tab_tax, tab_bar, tab_div, tab_pcoa, tab_data = st.tabs(
    ["Taxonomy", "Top taxa", "Diversity", "Compare samples", "Table"])

# Taxonomy sunburst / treemap
with tab_tax:
    a, b, c, d = st.columns([2, 1, 1, 1])
    sample = a.selectbox("Sample", list(samples))
    depth = b.selectbox("Deepest rank", RANKS, index=len(RANKS) - 1, format_func=RANK_LABELS.get)
    style = c.radio("Chart", ["Sunburst", "Treemap"], horizontal=True)
    show_u = d.checkbox("Show unclassified")
    df = samples[sample]
    total = int(df["clade_reads"][df["parent"] == ""].sum())
    min_pct = st.slider("Hide taxa below (% of reads)", 0.0, 5.0, 0.1, 0.05)
    sb = sunburst_frame(df, depth, min_reads=total * min_pct / 100, include_unclassified=show_u)
    labels = sb["name"] + sb["rank"].map(lambda r: f" ({RANK_LABELS.get(r, r)})" if r in RANK_LABELS else "")
    trace = go.Sunburst if style == "Sunburst" else go.Treemap
    fig = go.Figure(trace(
        ids=sb["taxid"], parents=sb["parent"], values=sb["clade_reads"], labels=sb["name"],
        hovertext=labels, branchvalues="total", maxdepth=4 if style == "Sunburst" else -1,
        hovertemplate="%{hovertext}<br>%{value:,} reads<br>%{percentRoot:.2%} of total<extra></extra>"))
    fig.update_layout(height=700, margin=dict(t=10, l=10, r=10, b=10))
    st.plotly_chart(fig, width="stretch")
    st.caption("Click a segment to zoom in, click the centre to zoom out.")

# Top taxa
with tab_bar:
    n = st.slider("Number of taxa", 5, 30, 12)
    top = rel.mean(axis=1).sort_values(ascending=False).index[:n]
    plot = rel.loc[top].copy()
    plot.loc["Other"] = 100 - plot.sum()
    long = plot.reset_index(names="Taxon").melt(id_vars="Taxon", var_name="Sample", value_name="Percent")
    fig = px.bar(long, x="Sample", y="Percent", color="Taxon",
                 color_discrete_sequence=px.colors.qualitative.Safe + px.colors.qualitative.Pastel,
                 labels={"Percent": f"% of reads classified at {RANK_LABELS[rank].lower()} level"})
    fig.update_traces(hovertemplate="%{fullData.name}<br>%{y:.2f}%<extra></extra>")
    fig.update_layout(height=600, legend_traceorder="reversed")
    st.plotly_chart(fig, width="stretch")

# Diversity
with tab_div:
    div = pd.DataFrame({s: diversity(table[s]) for s in table.columns}).T
    st.dataframe(div.style.format({"Reads": "{:,.0f}", "Richness": "{:.0f}", "Shannon": "{:.3f}",
                                   "Simpson": "{:.3f}", "InvSimpson": "{:.2f}", "Evenness": "{:.3f}"}),
                 width="stretch")
    metric = st.radio("Plot", ["Shannon", "Simpson", "InvSimpson", "Richness", "Evenness"], horizontal=True)
    st.plotly_chart(px.bar(div.reset_index(names="Sample"), x="Sample", y=metric),
                    width="stretch")
    st.caption("Computed on read counts at the selected rank, without rarefaction. "
               "Shannon uses the natural log; Simpson is 1 − Σp².")

# PCoA
with tab_pcoa:
    if table.shape[1] < 3:
        st.info("Load at least three samples to run a PCoA.")
    else:
        dist = st.radio("Distance", ["braycurtis", "jaccard"], horizontal=True,
                        format_func={"braycurtis": "Bray–Curtis", "jaccard": "Jaccard (presence/absence)"}.get)
        coords, expl, D = pcoa(table, dist)
        if coords.shape[1] < 2:
            st.warning("The samples are too similar to separate on two axes.")
        else:
            left, right = st.columns([3, 2])
            fig = px.scatter(coords.reset_index(names="Sample"), x="PC1", y="PC2", text="Sample",
                             labels={"PC1": f"PC1 ({expl[0]:.1%})", "PC2": f"PC2 ({expl[1]:.1%})"})
            fig.update_traces(marker_size=14, textposition="top center")
            fig.update_layout(height=550)
            left.plotly_chart(fig, width="stretch")
            right.plotly_chart(px.imshow(D.round(3), text_auto=True, color_continuous_scale="Teal",
                                         title="Distance matrix"), width="stretch")

# Data
with tab_data:
    show = st.radio("Values", ["Read counts", "Relative abundance (%)"], horizontal=True)
    out = table if show == "Read counts" else rel.round(4)
    out = out.loc[out.sum(axis=1).sort_values(ascending=False).index]
    st.dataframe(out, width="stretch", height=500)
    st.download_button("Download CSV", out.to_csv().encode(),
                       f"abundance_{RANK_LABELS[rank].lower()}.csv", "text/csv")

sidebar_footer()