# Metagenome Report EXplorer (M-REX)

<img src="assets/logo_mrex.svg" width="120" align="right" alt="M-REX logo">

![M-REX version](https://img.shields.io/badge/mrex%20version-1.0.0-blue)
[![The GNU General Public License, Version 3.0](https://img.shields.io/badge/license-GPL3-yellow.svg)](http://www.gnu.org/licenses/gpl-3.0.txt)

---

## Introduction

M-REX is an interactive explorer tool for metagenome reports from **Kraken2** and **Bracken**.
Drop in one or more reports and look at your samples:

| Tab | What it shows |
|---|---|
| **Taxonomy** | Krona-style sunburst (or treemap) of one sample. Click to zoom. Choose the deepest rank, hide taxa below a % of reads, show or hide unclassified. |
| **Top taxa** | Stacked bars of the top 5-30 taxa across all samples, with everything else grouped as "Other". |
| **Diversity** | Reads, richness, Shannon, Simpson, inverse Simpson and Pielou evenness per sample, as a table and a bar chart. |
| **Compare samples** | PCoA (Bray-Curtis or Jaccard) with the explained variance on each axis, and the full distance matrix as a heatmap. |
| **Table** | Taxa x samples abundance table at the chosen rank (counts or %), downloadable as CSV. |

The rank used for the last four tabs (domain to species) is set in the sidebar.

---

## Quick Start

* Online version:
[M-REX app](https://metagenomereportexplorer.streamlit.app/)


* Local version:

Local M-REX requires [Python 3.10](https://www.python.org/downloads/release/python-3100/) or newer and [Streamlit](https://github.com/streamlit/streamlit).

```bash
git clone https://gitlab.com/vtilloy/m-rex.git
cd m-rex
pip install -r requirements.txt
chmod u+x app.py
streamlit run app.py
```
The app will be displayed at `http://localhost:8501`

---

## License

GNU General Public License v3.0 - see [LICENSE](LICENSE).

---

## Contributions

We welcome contributions to the tool. If such case you can do one of the following:
* Use issues to submit your questions 
* Fork the project, do your developments and submit a pull request
* Contact us (see email below) 

---

## Credits and support

M-REX (Metagenome Report EXplorer) is a tool developed by [Valentin Tilloy](https://gitlab.com/vtilloy) (CHU Limoges: Centre National de Référence des Herpèsvirus / UF8843 Séquençage / UMR INSERM 1092).

For further information or help: **valentin.tilloy@unilim.fr**