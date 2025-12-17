# liver_snRNAseq_preg_mice

Single-nucleus RNA-sequencing (snRNA-seq) analysis of liver tissue from **three pregnant mice** and **three control mice**.

This repository contains quality control, integration, differential expression, cell–cell communication, and downstream analyses comparing pregnant versus control mouse liver at single-nucleus resolution.

---

## Repository Structure

### Notebooks

- **`cellBendedAnalysis.ipynb`**  
  Initial quality control, Scrublet doublet detection, dataset integration, and manual removal of doublets and low-quality nuclei using **CellBender-corrected count matrices**.

- **`nonCellBendedAnalysis.ipynb`**  
  Initial quality control, Scrublet doublet detection, and dataset integration using **non-CellBender (raw) count matrices**.

- **`plots.ipynb`**  
  Visualization of results across all cell types, including quality control metrics and evidence supporting CellBender correction.

- **`{celltype}Analysis.ipynb`**  
  Cell-type-specific analyses, including:
  - Pseudobulk differential expression
  - Cell-type proportion comparisons
  - Additional downstream analyses for the specified cell type

- **`cellphonedb.ipynb`**  
  Cell–cell communication analysis using **CellPhoneDB**, including result and interpretation.

---

### Scripts

- **`helpers.py`**  
  Python helper functions used across analysis notebooks for preprocessing and analysis.

---

## Analysis Overview

The analysis workflow includes:
- Single-nucleus RNA-seq quality control
- Doublet detection with **Scrublet**
- Background RNA removal with **CellBender**
- Dataset integration across biological conditions
- Cell-type-specific differential expression
- Proportion analysis across conditions
- Cell–cell communication inference using **CellPhoneDB**
