# Dementia miRNA Machine Learning Classification

Code and processed datasets for miRNA-based machine learning classification of Alzheimer's disease, Lewy body dementia, and frontotemporal dementia.

This repository accompanies the manuscript:

**Comparative Screening of Alzheimer's Disease, Lewy Body Dementia, and Frontotemporal Dementia Using miRNA and Machine Learning**

## Repository contents

- `data/processed/`: WEKA-compatible processed training and independent testing datasets for AD, LBD, and FTD.
- `data/raw/`: Optional input miRNA label files used to regenerate feature matrices.
- `data/external/`: Notes on external miRBase and miRDB files required to regenerate features from scratch.
- `scripts/`: Python code used for sequence descriptor generation, miRDB target extraction, KEGG pathway feature construction, and feature matrix preparation.
- `docs/`: Data dictionary describing major columns and labels.

## Processed datasets

The processed datasets include:

- `AD_training_set.csv`
- `AD_test_set.csv`
- `LBD_training_set.csv`
- `LBD_test_set.csv`
- `FTD_training_set.csv`
- `FTD_test_set.csv`

Training sets contain balanced disease-associated and randomly selected control miRNAs. Independent test sets contain literature-derived disease-associated miRNAs not included in training and were used for external positive-class validation.

## Requirements

Install Python dependencies using:

```bash
pip install -r requirements.txt
```

## Regenerating feature matrices

To regenerate an Excel and CSV feature matrix from an input miRNA list:

```bash
python scripts/generate_mirna_features.py \
  --input data/raw/AD_training_mirnas.csv \
  --mature-fasta data/external/mature.fa \
  --mirdb-predictions data/external/miRDB_v6.0_prediction_result.txt \
  --output data/processed/AD_training_set.xlsx \
  --include-kegg
```

The script saves both:

- an Excel file (`.xlsx`)
- a CSV file (`.csv`) for easier WEKA import

## Data and code availability statement

The curated miRNA lists, processed feature matrices, WEKA-compatible datasets, and source code used for sequence descriptor generation, miRDB target extraction, KEGG pathway feature construction, and performance analysis are available in this repository.
