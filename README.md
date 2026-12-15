# Androgen Receptor Ligand Analysis

**Receptor Ligand Clustering and Scaffold Analysis | Computer-Aided Drug Design (CADD)**

![Python](https://img.shields.io/badge/Python-3776AB?logo=python&logoColor=white) ![RDKit](https://img.shields.io/badge/RDKit-Cheminformatics-247BA0) ![ChEMBL](https://img.shields.io/badge/Data-ChEMBL-16865C) ![Jupyter](https://img.shields.io/badge/Jupyter-Notebook-F37626?logo=jupyter&logoColor=white) ![Ligands](https://img.shields.io/badge/Curated_ligands-941-blue) ![Scaffolds](https://img.shields.io/badge/Scaffolds-292-blue)

[View project report](Group13_report.pdf) · [Explore notebook](Group13_code.ipynb) · [Results summary](figures_group13/Group13_Report_Summary.txt) · [Open in Colab](https://colab.research.google.com/github/satyajeet-byte/Androgen-Receptor-Ligand-Analysis/blob/main/Group13_code.ipynb)

## Project overview

This academic cheminformatics project investigates the chemical diversity and binding affinity of known androgen receptor ligands using experimentally reported inhibition constants (Ki) from ChEMBL. It combines molecular descriptor analysis, structural fingerprints, similarity-based clustering and Bemis–Murcko scaffold extraction to characterize chemical series and explore structure–activity relationships (SAR).

> **Research question:** Which chemical scaffolds does the receptor's chemistry rest on, and which of them carry the potency?

The analysis identifies dominant chemical series, compares potent and weak ligands, examines the structural neighbourhood of an approved reference drug, and identifies an activity cliff within a major cluster. This is an exploratory analysis of existing bioactivity data, not a molecular docking, predictive QSAR or experimental validation study.

## Target and reference drug

| Parameter | Details |
| --- | --- |
| Biological target | Androgen receptor (AR) |
| Target identifier | [CHEMBL1871](https://www.ebi.ac.uk/chembl/api/data/target/CHEMBL1871.json) |
| Reference drug | Enzalutamide, an androgen receptor antagonist |
| Drug identifier | [CHEMBL1082407](https://www.ebi.ac.uk/chembl/api/data/molecule/CHEMBL1082407.json) |
| Bioactivity endpoint | Ki (nM), converted to pKi |
| Activity threshold | pKi ≥ 7 (Ki ≤ 100 nM) |
| Random seed | 13 |

## Dataset and curation

Data were obtained from the [ChEMBL activity API](https://www.ebi.ac.uk/chembl/api/data/activity.json). Only Ki measurements with standard units of nM and an equality relation (`=`) were retained. The notebook uses the bundled raw CSV as a cache and downloads data if it is absent.

| Curation stage | Remaining records / compounds |
| --- | ---: |
| Raw Ki records | 1,203 |
| Valid positive Ki and parseable SMILES; largest fragment retained | 1,202 |
| Replicate measurements aggregated by ChEMBL compound ID using median pKi | 941 |
| Activity labels assigned | 941 |
| Final dataset (sampling cap: 1,500; seed: 13) | 941 |

No random subsampling was necessary because fewer than 1,500 compounds remained.

Potency was calculated as `pKi = 9 − log10(Ki in nM)`. Higher pKi indicates lower Ki and stronger measured binding affinity. The terms active and inactive refer to the assignment's operational cutoff, not proven agonism or antagonism.

| Activity class | Count | Share |
| --- | ---: | ---: |
| Active (pKi ≥ 7) | 525 | 55.8% |
| Inactive (pKi < 7) | 416 | 44.2% |
| **Total** | **941** | **100%** |

Datasets: [Raw Ki records](CHEMBL1871_raw_Ki.csv) · [Curated ligands](CHEMBL1871_curated_1500_seed13.csv)

## Technologies used

| Technology | Purpose |
| --- | --- |
| Python / Jupyter Notebook | End-to-end computational workflow |
| ChEMBL / Requests / urllib3 | Bioactivity retrieval, pagination and retries |
| RDKit | SMILES processing, molecular descriptors, fingerprints, similarity, clustering, scaffolds and molecular drawings |
| NumPy / pandas | Numerical operations and data manipulation |
| SciPy | Mann–Whitney U tests and Spearman correlation |
| scikit-learn | t-SNE dimensionality reduction |
| Matplotlib / seaborn | Scientific visualization |
| LaTeX | Academic report preparation |

## Methodology

```mermaid
flowchart LR
    A[ChEMBL Ki records] --> B[SMILES validation and desalting]
    B --> C[pKi conversion and replicate aggregation]
    C --> D[Activity classification]
    D --> E[Physicochemical profiling]
    E --> F[Morgan and MACCS fingerprints]
    F --> G[Pairwise Tanimoto similarity]
    G --> H[Butina clustering]
    H --> I[Bemis-Murcko scaffolds and cluster representatives]
    I --> J[Enzalutamide comparison and activity cliff analysis]
    J --> K[Results and report]
```

The workflow follows the seven assignment tasks: data curation, physicochemical profiling, Tanimoto similarity, clustering, representative scaffolds, scaffold–activity analysis, and reporting with reproducibility and group contributions.

## Results and visualizations

### 1. Ligand potency distribution

![pKi distribution](figures_group13/Plot_1_pKi_Histogram.png)

The curated dataset spans pKi 4.25–9.70, with a median of 7.17 and an interquartile range of 6.19–7.92. The 525 active and 416 inactive compounds provide both stronger and weaker binders for comparative analysis.

### 2. Physicochemical profiling

Six descriptors were computed using RDKit and compared across activity classes, with Lipinski and Veber guidelines used as reference thresholds.

| Descriptor | Active median | Inactive median | Reference limit |
| --- | ---: | ---: | ---: |
| Molecular weight (Da) | 354.28 | 396.88 | ≤ 500 |
| cLogP | 3.59 | 4.37 | ≤ 5 |
| Hydrogen bond donors | 1 | 2 | ≤ 5 |
| Hydrogen bond acceptors | 3 | 3 | ≤ 10 |
| TPSA (Å²) | 65.56 | 71.19 | ≤ 140 |
| Rotatable bonds | 2 | 4 | ≤ 10 |

![Physicochemical violin plots](figures_group13/Plot_2a_Physicochemical_Violins.jpg)

Active ligands were smaller and less lipophilic by median values (Mann–Whitney U p = 2.941 × 10⁻¹⁴ and 1.015 × 10⁻¹³, respectively). Overall, 52 of 941 compounds (5.53%) exceeded more than one Lipinski rule-of-five threshold. These are dataset-level associations, not proof that changing either property alone improves binding.

### 3. Molecular fingerprints and Tanimoto similarity

Morgan fingerprints (radius 2, 2,048 bits) and MACCS structural keys (166 keys) were used to compute 442,270 unique unordered ligand-pair comparisons per fingerprint representation. For binary fingerprints, Tanimoto similarity is `T = c / (a + b − c)`, where a and b count set bits and c counts shared set bits.

| Fingerprint | Mean T | Median T |
| --- | ---: | ---: |
| Morgan | 0.146 | 0.114 |
| MACCS | 0.436 | 0.422 |

![Tanimoto similarity densities](figures_group13/Plot_3_Tanimoto_Density.png)

MACCS gives higher baseline similarity in this dataset because its predefined structural keys are commonly shared across molecules; Morgan fingerprints describe more specific local environments.

#### Enzalutamide's nearest neighbours

![Enzalutamide nearest neighbours](figures_group13/Plot_3b_Enzalutamide_Neighbours.jpg)

| Rank | ChEMBL ID | Morgan T | MACCS T | pKi |
| ---: | --- | ---: | ---: | ---: |
| 1 | CHEMBL3588965 | 0.815 | 0.803 | 7.36 |
| 2 | CHEMBL3588960 | 0.779 | 0.831 | 7.17 |
| 3 | CHEMBL3588962 | 0.779 | 0.831 | 6.10 |
| 4 | CHEMBL3588961 | 0.779 | 0.831 | 7.39 |
| 5 | CHEMBL3588967 | 0.765 | 0.794 | 6.23 |

Three of the five nearest neighbours meet the activity threshold. Structural similarity to the reference drug does not monotonically predict binding affinity in this small set.

### 4. Butina clustering and chemical space

Clustering was performed using Morgan Tanimoto distance (`1 − T`) at three distance cutoffs.

| Distance cutoff | Clusters | Singletons | Largest cluster | Top-five coverage |
| ---: | ---: | ---: | ---: | ---: |
| 0.5 | 131 | 54 | 84 | 31.7% |
| **0.6 (selected)** | **74** | **24** | **103** | **45.9%** |
| 0.7 | 52 | 17 | 179 | 56.0% |

The selected cutoff of 0.6 balances excessive fragmentation against merging structurally distinct series. It corresponds to similarity T ≥ 0.4 to a cluster centre, not necessarily between every pair of members.

![Butina cluster sizes](figures_group13/Plot_4a_Cluster_Sizes.png)

The five largest clusters contain 103, 93, 91, 85 and 60 compounds, respectively (432 of 941 total).

![Cluster-ordered similarity heatmap](figures_group13/Plot_4b_Similarity_Heatmap.jpg)

The ordered similarity matrix exhibits block-diagonal structure. The reported mean intra-cluster similarity is 0.48 compared with 0.13 between clusters.

![t-SNE chemical space](figures_group13/Plot_4c_2D_Fingerprint_Map.jpg)

The t-SNE embedding visualizes local fingerprint neighbourhoods coloured by cluster and activity class. Several regions show activity enrichment; global distances in this projection should not be treated as quantitative similarity measurements.

### 5. Representative scaffolds

Bemis–Murcko scaffolds retain molecular ring systems and their connecting linkers while removing peripheral substituents. For each major cluster, the first member returned by Butina (the cluster centroid) was compared with the most frequent scaffold.

![Cluster centroids and dominant scaffolds](figures_group13/Plot_5_Cluster_Representatives.jpg)

| Cluster | Size | Active share | Median pKi | Centroid |
| --- | ---: | ---: | ---: | --- |
| 1 | 103 | 18.4% | 6.37 | CHEMBL5395016 |
| 2 | 93 | 74.2% | 7.54 | CHEMBL227030 |
| 3 | 91 | 84.6% | 7.77 | CHEMBL403669 |
| 4 | 85 | 80.0% | 7.55 | CHEMBL6874 |
| 5 | 60 | 98.3% | 8.51 | CHEMBL5184779 |

The analysis identifies 292 distinct scaffolds, including 182 singleton scaffolds (62.3% of distinct scaffolds). The scaffold-to-compound ratio is 0.310, indicating a diverse tail alongside several concentrated chemical series.

### 6. Scaffold potency, reference drug and activity cliff

#### Most frequent scaffolds

![Five most frequent Bemis–Murcko scaffolds](figures_group13/Figure_6_Top5_Murcko_Scaffolds.jpg)

| Scaffold rank by frequency | Count | Median pKi | Active share |
| --- | ---: | ---: | ---: |
| 1 | 63 | 7.54 | 74.6% |
| 2 | 60 | 7.54 | 78.3% |
| 3 | 35 | 7.82 | 88.6% |
| 4 | 28 | 7.57 | 67.9% |
| 5 | 22 | 6.59 | 36.4% |

These five scaffolds cover 208 ligands (22.1%). Scaffold #3 has the highest median pKi among the five, whereas scaffold #5 has the lowest.

#### Enzalutamide scaffold placement

![Enzalutamide and its Murcko scaffold](figures_group13/Plot_6b_Enzalutamide_Scaffold.png)

The reference drug's scaffold occurs in 10 dataset compounds, including Enzalutamide. The drug is assigned to Cluster 3, but Cluster 23 has the highest reported centroid similarity (0.667) and mean member similarity (0.728), illustrating that a greedy clustering assignment need not coincide with the closest cluster by aggregate similarity.

#### Activity cliff

![Activity cliff structural comparison](figures_group13/Plot_6c_Activity_Cliff_Pair.png)

| Compound | pKi | Ki (nM) |
| --- | ---: | ---: |
| CHEMBL227088 | 8.64 | 3.3 |
| CHEMBL257988 | 6.55 | 281.0 |

The selected pair in Cluster 2 has Morgan T = 0.788 and reported ΔpKi = 2.09, satisfying the assignment's activity-cliff criteria (T ≥ 0.7 and ΔpKi ≥ 2). The structural comparison highlights a methyl-to-trifluoromethyl substitution on the shared tricyclic core. The association suggests sensitivity to local substitution, but the binding mechanism is not experimentally established here.

**Numerical note:** The report gives an approximately 124-fold difference from ΔpKi = 2.09; the displayed Ki values give approximately 85-fold. These quantities are reported as supplied and should be reconciled against the underlying measurements before further quantitative use.

## Key findings

- 941 curated ligands from 1,203 raw records; median pKi of 7.17.
- Active compounds have lower median molecular weight and cLogP than inactive compounds.
- Morgan fingerprints reveal low baseline similarity relative to MACCS keys.
- The chosen Butina cutoff identifies 74 clusters, with the top five containing 45.9% of ligands.
- 292 unique scaffolds show both dominant congeneric series and a diverse chemical tail.
- Cluster 5 is the most activity-enriched of the five largest clusters (98.3% active, median pKi 8.51).
- Structural similarity alone does not guarantee comparable binding affinity, as illustrated by the selected activity cliff.

## Repository structure

```text
Androgen-Receptor-Ligand-Analysis/
├── README.md
├── .gitignore
├── requirements.txt
├── Group13_code.ipynb
├── Group13_report.pdf
├── CHEMBL1871_raw_Ki.csv
├── CHEMBL1871_curated_1500_seed13.csv
└── figures_group13/
    ├── Group13_Report_Summary.txt
    ├── Plot_1_pKi_Histogram.png
    ├── Plot_2a_Physicochemical_Violins.jpg
    ├── Plot_3_Tanimoto_Density.png
    ├── Plot_3b_Enzalutamide_Neighbours.jpg
    ├── Plot_4a_Cluster_Sizes.png
    ├── Plot_4b_Similarity_Heatmap.jpg
    ├── Plot_4c_2D_Fingerprint_Map.jpg
    ├── Plot_5_Cluster_Representatives.jpg
    ├── Figure_6_Top5_Murcko_Scaffolds.jpg
    ├── Plot_6b_Enzalutamide_Scaffold.png
    └── Plot_6c_Activity_Cliff_Pair.png
```

The LaTeX report source (`CADD_Assignment2_Group13_Report.tex`), if included, belongs in the root directory alongside the PDF. The original submission archive is not needed to run the analysis.

## Installation and setup

### Option A — Run locally (Windows PowerShell / VS Code)

Prerequisites: Python 3 (3.11 or 3.12 recommended), Git and VS Code with Python and Jupyter extensions, or a Jupyter installation.

```powershell
git clone https://github.com/satyajeet-byte/Androgen-Receptor-Ligand-Analysis.git
cd Androgen-Receptor-Ligand-Analysis
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m jupyter notebook
```

Open `Group13_code.ipynb`, select the environment's Python kernel and run all cells from top to bottom. Alternatively, open the folder in VS Code and choose `.venv` as the notebook kernel. Run the notebook from the repository root so the relative CSV and figure paths resolve correctly.

### Option B — Run on Google Colab

Open the [notebook in Colab](https://colab.research.google.com/github/satyajeet-byte/Androgen-Receptor-Ligand-Analysis/blob/main/Group13_code.ipynb). Insert and run a setup cell before the existing cells:

```python
!git clone https://github.com/satyajeet-byte/Androgen-Receptor-Ligand-Analysis.git
%cd /content/Androgen-Receptor-Ligand-Analysis
%pip install -r requirements.txt
```

Then run all original notebook cells in order. If the repository is private, use an authorized checkout or upload the notebook and raw CSV manually. Download desired outputs before the Colab runtime is reset.

## Reproducibility

| Setting | Value |
| --- | --- |
| Raw data cache | `CHEMBL1871_raw_Ki.csv` |
| Target / reference | CHEMBL1871 / CHEMBL1082407 |
| Activity threshold | pKi ≥ 7 |
| Seed / sample cap | 13 / 1,500 |
| Morgan fingerprint | Radius 2, 2,048 bits |
| Butina distance cutoff | 0.6 |
| t-SNE | 2 dimensions, perplexity 30, PCA initialization, seed 13 |
| Output directory | `figures_group13/` |

Keep the original raw CSV for reproduction; a fresh ChEMBL download can change counts as the database evolves. The notebook regenerates the curated dataset and figures, and may output PNG versions of figures stored here as JPG. The dependencies are not version-pinned, so exact numerical and visual reproduction across environments is not guaranteed. The workflow has not been independently rerun for this README.

## Project report

The [full academic report (PDF)](Group13_report.pdf) documents the methods, tables, visualizations, scientific interpretations and group contributions. A compact [plain-text results summary](figures_group13/Group13_Report_Summary.txt) is also available.

## Contributors

This project was completed collaboratively by Group 13. All five members contributed equally to implementation, analysis and report preparation, as stated in the report.

| Contributor | Primary contributions |
| --- | --- |
| Deepak Meena | ChEMBL Ki retrieval, curation, desalting, potency distributions and descriptor calculations |
| Vikas Meena | Lipinski analysis, violin plots, statistical testing and fingerprint generation |
| **[Rishi Sharma](https://github.com/Rishi-258)** | Tanimoto matrices, nearest-neighbour analysis, similarity plots and Butina clustering |
| **[Ritanshu Sharma](https://github.com/RS7143)** | Cluster-size analysis, heatmaps, t-SNE mapping, scaffold extraction and diversity metrics |
| **[Satyajeet Singh](https://github.com/satyajeet-byte)** | **Cluster-centroid versus modal-scaffold comparison, scaffold potency ranking, Enzalutamide cluster placement, and activity cliff detection and structural comparison** |

Satyajeet Singh maintains this repository on his personal GitHub profile; the project is credited to the entire group.

## References

### Data and scientific methods

1. [ChEMBL database](https://www.ebi.ac.uk/chembl/) — EMBL-EBI bioactivity data.
2. Davies et al. (2015). *ChEMBL web services: streamlining access to drug discovery data and utilities.* [DOI](https://doi.org/10.1093/nar/gkv352).
3. Lipinski et al. (1997). *Experimental and computational approaches to estimate solubility and permeability in drug discovery and development settings.* [DOI](https://doi.org/10.1016/S0169-409X(96)00423-1).
4. Veber et al. (2002). *Molecular properties that influence the oral bioavailability of drug candidates.* [DOI](https://doi.org/10.1021/jm020017n).
5. Rogers and Hahn (2010). *Extended-connectivity fingerprints.* [DOI](https://doi.org/10.1021/ci100050t).
6. Butina (1999). *Unsupervised data base clustering based on daylight's fingerprint and Tanimoto similarity.* [DOI](https://doi.org/10.1021/ci9803381).
7. van der Maaten and Hinton (2008). *Visualizing data using t-SNE.* [Article](https://jmlr.org/papers/v9/vandermaaten08a.html).
8. Bemis and Murcko (1996). *The properties of known drugs. 1. Molecular frameworks.* [DOI](https://doi.org/10.1021/jm9602928).
9. Stumpfe and Bajorath (2012). *Exploring activity cliffs in medicinal chemistry.* [DOI](https://doi.org/10.1021/jm201706b).

### Software documentation

[RDKit](https://www.rdkit.org/docs/) · [MACCS keys](https://www.rdkit.org/docs/source/rdkit.Chem.MACCSkeys.html) · [Tanimoto similarity](https://www.rdkit.org/docs/source/rdkit.DataStructs.cDataStructs.html) · [Butina implementation](https://www.rdkit.org/docs/source/rdkit.ML.Cluster.Butina.html) · [NumPy](https://numpy.org/doc/) · [pandas](https://pandas.pydata.org/docs/) · [SciPy](https://docs.scipy.org/doc/scipy/reference/stats.html) · [scikit-learn](https://scikit-learn.org/stable/) · [Matplotlib](https://matplotlib.org/stable/) · [seaborn](https://seaborn.pydata.org/) · [Requests](https://requests.readthedocs.io/).

These references document the data source and methodological background; they do not imply that every paper was consulted during the original assignment.

## Academic acknowledgement

Developed as Assignment 2 of the Computer-Aided Drug Design (CADD) course at IIIT Delhi by Group 13. This repository documents an educational computational study and is not intended for clinical decision-making. ChEMBL data and third-party software remain subject to their respective terms and licenses. No additional project license is asserted here.
