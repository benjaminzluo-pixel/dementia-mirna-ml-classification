# External database files

This workflow uses mature miRNA sequences from miRBase v22.1 and predicted miRNA target data from miRDB v6.0.

Because these are external databases, they are not included directly in this repository. To regenerate the full feature matrices from scratch, download the corresponding files from miRBase and miRDB and place them in this folder.

Expected files:

- `mature.fa`
- `miRDB_v6.0_prediction_result.txt`

The processed WEKA-compatible files are already provided in `data/processed/`.
