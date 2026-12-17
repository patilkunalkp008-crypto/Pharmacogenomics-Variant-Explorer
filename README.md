# Pharmacogenomics-Variant-Explorer

Python project exploring pharmacogenomic gene-drug relationships using CPIC data, with statistical summaries, visualisations and an interactive Streamlit dashboard.

## Research question

Which genes influence how patients respond to which medicines, and how strong is the evidence behind each gene-drug relationship?

## Data source

- *CPIC* (Clinical Pharmacogenetics Implementation Consortium) public API: https://api.cpicpgx.org/v1
- Tables used: pair (gene-drug pairs and CPIC levels) and drug (drug names and ATC codes)
- Data retrieved in December 2026

## Methodology

1. Downloaded gene-drug pairs and drug metadata from the CPIC API (src/fetch_cpic.py).
2. Cleaned the data (src/analyze_cpic.py):
   - Raw pairs: 635
   - Removed pairs excluded: 61
   - Retired-level pairs excluded: 4
   - *Pairs used for analysis: 570*
3. Added drug names and drug classes (first letter of the ATC code).
4. Grouped CPIC levels (this grouping is a choice made in this project):
   - *Actionable:* A, A/B, B
   - *Borderline:* B/C, C/D
   - *Not actionable:* C, D
5. Built summary tables, figures and an interactive dashboard (src/app.py).

## Key findings

- *119 genes* and *300 drugs* across 570 gene-drug pairs.
- Pairs per CPIC level: A 96, A/B 7, B 32, B/C 56, C 272, C/D 5, D 102.
- *135 pairs are actionable* (A, A/B, B), 61 are borderline (B/C, C/D) and 374 are not actionable (C, D).
- *CYP2D6* has the most drug pairs (79, of which 26 actionable), followed by G6PD (49), CYP2C19 (27) and CYP2C9 (25).
- Some genes have many drug pairs but none actionable (for example COMT with 17 drugs and OPRM1 with 15 drugs), so the number of drugs alone does not show clinical importance.
- *Atorvastatin* is linked to the most genes (10). Warfarin, paroxetine and several statins are linked to 7 genes each.
- Nervous system drugs make up the largest group of gene-drug pairs.

## Figures

![Pairs per CPIC level](results/figures/pairs_per_cpic_level.png)

![Top genes by number of drugs](results/figures/top_genes_by_drugs.png)

![Actionable pairs by drug class](results/figures/actionable_pairs_by_drug_class.png)

## Interactive dashboard

Built with Streamlit. Features: evidence group and drug class filters, gene search, gene lookup, drug lookup, and CSV download of filtered data.

To open it locally: python -m streamlit run src/app.py

## Installation and usage

1. Clone the repository:

   
   git clone https://github.com/patilkunalkp008-crypto/Pharmacogenomics-Variant-Explorer.git
   

2. Install the libraries:

   
   pip install requests pandas matplotlib streamlit
   

3. In each script in src, change PROJECT_DIR to the path of the project folder on your computer.

4. Run in this order:

   
   python src/fetch_cpic.py
   python src/analyze_cpic.py
   python -m streamlit run src/app.py
   

## Project structure


Pharmacogenomics-Variant-Explorer/
├── data/
│   ├── raw/          (CPIC tables downloaded from the API)
│   └── processed/    (cleaned gene-drug pairs)
├── src/
│   ├── fetch_cpic.py
│   ├── analyze_cpic.py
│   └── app.py
├── results/
│   ├── figures/
│   └── csv(summary tables)
├── README.md
├── LICENSE
└── .gitignore


## Limitations

- CPIC data describes *guidelines and evidence levels, not individual patients. This project does not predict drug response for any person and is **not clinical advice*.
- The Actionable / Borderline / Not actionable grouping is this project's own simplification of CPIC levels.
- Drug class uses only the first ATC code of each drug; drugs without an ATC code appear as "Unknown".
- This version uses gene-drug level data only. Variant-level and allele-level analysis (for example ClinVar or CPIC allele tables) is future work.
- Data is a snapshot from December 2026; CPIC updates its guidelines over time.

## Future work

- Add allele and phenotype data from CPIC.
- Add variant-level data from ClinVar for the genes found here.
- Deploy the dashboard online.

## License

MIT License
