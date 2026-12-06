# PDAC resistance

Research data, processed result tables, figures and analysis scripts for the PDAC resistance study. The collection covers bulk expression, differential expression, co-expression networks and genetic association analyses. Because of file-size limits, the repository contains a selection of the files used in the analyses.

Browse the analysis directories under [data](data) or use the [file index](file-index.csv) to locate files and verify their SHA-256 checksums. Index paths are relative to the data directory.

## Experimental images and downstream analyses

The EdU, WB, transwell and wound directories contain experimental images. The WB directory includes instrument-native SCN and MSCN files.

The seurat1 and seurat2 directories contain irGSEA scripts, scores and plots. The seurat1 directory also includes Monocle and CytoTRACE trajectory analyses and CellCall communication analysis (cellchat.R). The seu_re directory contains donor-level summaries and validation figures. The scripts expect previously annotated input objects at the paths indicated in the code. These inputs are required to rerun the analyses from the beginning.
