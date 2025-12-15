# CRISPR Pooled Screen Analysis Pipeline

[![Python 3.7+](https://img.shields.io/badge/python-3.7+-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Maintenance](https://img.shields.io/badge/Maintained%3F-yes-green.svg)](https://github.com/alejimgon/CRISPR_screen)

A comprehensive, **config-driven** Python pipeline for analyzing CRISPR pooled knockout/knockdown screens with **automatic quality control**, **hit identification**, and **functional enrichment analysis**.

## 🎯 Overview

This project provides a complete workflow for analyzing CRISPR pooled screens without requiring code modifications. All analysis parameters are controlled through a single **YAML configuration file**, making it:

- **Reusable** across different cell lines, libraries, and treatments
- **Transparent** with detailed QC reports and visualizations
- **Reproducible** with all parameters documented and version-controlled
- **Professional** with publication-quality plots and comprehensive statistics

### Key Features

✅ **Phase 1: Quality Control (QC)**
- Data completeness validation
- Read count distribution analysis
- Guide & gene coverage statistics
- Correlation analysis between conditions
- Outlier detection

✅ **Phase 2: Hit Identification**
- Ratio of Ratios (RoR) normalization
- Pooled control-based batch correction
- Gene-level statistical analysis
- FDR correction (Benjamini-Hochberg)
- Hit ranking with multiple thresholds

✅ **Phase 3: Visualization**
- Volcano plots with labeled hits
- Manhattan plots (genome-wide response)
- Bar plots (top hit genes)
- Publication-ready PNG/PDF outputs

✅ **Optional: Functional Enrichment**
- Gene Ontology (GO) enrichment
- KEGG pathway analysis
- STRING protein-protein interaction networks
- Hierarchical clustering heatmaps

## 📋 Table of Contents

- [Quick Start](#quick-start)
- [Installation](#installation)
- [Project Structure](#project-structure)
- [Configuration Guide](#configuration-guide)
- [Usage](#usage)
- [Input Data Format](#input-data-format)
- [Output Files](#output-files)
- [Examples](#examples)
- [Troubleshooting](#troubleshooting)
- [Citation](#citation)
- [License](#license)

---

## 🚀 Quick Start

### 1. Clone or Download the Project

```bash
git clone https://github.com/alejimgon/CRISPR_screen.git
cd CRISPR_screen
```

### 2. Install Dependencies

```bash
pip install -r requirements.txt
```

### 3. Prepare Your Data

Create a CSV file with your read counts:

```csv
sgRNA_ID,Gene_Symbol,Day0,DMSO_48h,Treatment_48h
sg001,BRCA1,150,120,45
sg002,BRCA1,160,140,50
sg003,TP53,200,180,95
...
```

### 4. Configure the Analysis

Edit `config.yaml` to match your experiment:

```yaml
project:
  name: "My CRISPR Screen"
  cell_line: "K562"
  treatment: "Drug-X 100nM"

paths:
  input_file: "data/my_screen_data.csv"
  output_base_dir: "outputs"

columns:
  guide_id: "sgRNA_ID"
  gene: "Gene_Symbol"
  conditions:
    reference: "Day0"
    vehicle: "DMSO_48h"
    treatment: "Treatment_48h"
```

### 5. Run the Analysis

```bash
python run_pipeline.py
```

✓ Done! Check `outputs/` folder for results.

---

## 💾 Installation

### Requirements

- **Python 3.7+**
- **pip** (Python package manager)

### Step 1: Clone Repository

```bash
git clone https://github.com/alejimgon/CRISPR_screen.git
cd CRISPR_screen
```

### Step 2: Create Virtual Environment (Recommended)

```bash
# macOS/Linux
python3 -m venv env
source env/bin/activate

# Windows
python -m venv env
env\Scripts\activate
```

### Step 3: Install Dependencies

```bash
pip install -r requirements.txt
```

### Step 4: Verify Installation

```bash
python run_pipeline.py --dry-run
```

If successful, you'll see: ✓ DRY RUN VALIDATION SUCCESSFUL

---

## 📁 Project Structure

```
CRISPR_screen/
├── README.md                      # This file
├── requirements.txt               # Python dependencies
├── config.yaml                    # Main configuration file
├── run_pipeline.py               # Master orchestration script
│
├── scripts/
│   ├── analysis.py               # Main analysis (QC + hits)
│   └── functional_analysis.py    # Functional enrichment
│
├── data/
│   └── input_file.csv            # Your read count data
│
└── outputs/                       # Generated results
    ├── reports/
    │   ├── QC_Report.txt
    │   └── analysis_summary.txt
    ├── images/
    │   ├── 01_read_distributions.png
    │   ├── 02_box_violin_plots.png
    │   ├── 03_correlation_scatter.png
    │   ├── 04_volcano_plot.png
    │   ├── 05_manhattan_plot.png
    │   └── 06_top_hits_barplot.png
    ├── tables/
    │   ├── CRISPR_Data_with_LFC.csv
    │   ├── hit_genes_ranked.csv
    │   ├── drug_sensitivity_hits.csv
    │   └── drug_resistance_hits.csv
    └── enrichr/                   # Functional analysis results
        ├── images/
        ├── tables/
        └── reports/
```

---

## ⚙️ Configuration Guide

### Main Configuration File: `config.yaml`

The `config.yaml` file controls **ALL** analysis parameters. No code editing required!

### Required Sections

#### 1. Project Information

```yaml
project:
  name: "Your Project Name"        # Display name
  description: "Brief description"
  cell_line: "K562"                # Cell type/model system
  treatment: "Drug-X 100nM"        # Treatment condition
```

#### 2. File Paths

```yaml
paths:
  input_file: "data/screen_data.csv"  # Path to input CSV
  output_base_dir: "outputs"          # Where to save results
  output_subdirs:
    reports: "reports"
    images: "images"
    tables: "tables"
```

#### 3. Column Names

Map your CSV column names to the analysis:

```yaml
columns:
  guide_id: "sgRNA_ID"              # Guide/sgRNA identifier column
  gene: "Gene_Symbol"               # Gene name column
  conditions:
    reference: "Day0"               # Baseline timepoint
    vehicle: "DMSO_48h"             # Vehicle control
    treatment: "Treatment_48h"      # Treatment condition
```

#### 4. Control Guide Detection

```yaml
controls:
  enabled: true
  patterns: ["CTRL", "control", "scramble", "negative"]  # Patterns to identify controls
  case_sensitive: false
  use_pooled_controls: true  # Use pooled control ratios for normalization
```

#### 5. Normalization Parameters

```yaml
analysis:
  pseudocount: 1                    # Avoid division by zero
  
  thresholds:
    log2fc: 1.0                     # Fold-change threshold (±1.0 = 2x)
    padj: 0.05                      # Adjusted p-value cutoff
    consistency: 1.0                # Guide consistency (std dev)
  
  hit_classification:
    sensitivity:
      name: "Drug Sensitivity"      # Name for depleted genes
      color: "#4472C4"              # Blue
    resistance:
      name: "Drug Resistance"       # Name for enriched genes
      color: "#ED7D31"              # Orange
```

#### 6. Plotting Parameters

```yaml
plotting:
  dpi: 300                          # Resolution (300 for publication)
  figure_format: "png"              # Format: png, pdf, svg
  figure_sizes:
    small: [8, 6]
    medium: [12, 8]
    large: [16, 10]
  
  colors:
    sensitivity: "#4472C4"
    resistance: "#ED7D31"
  
  barplot:
    top_hits_to_show: 15
```

#### 7. Functional Enrichment (Optional)

```yaml
functional_analysis:
  enabled: true                     # Set to true to run enrichment
  
  go_enrichment:
    enabled: true
    min_overlap: 2
  
  kegg_enrichment:
    enabled: true
  
  string_network:
    enabled: true
    score_threshold: 400            # Confidence cutoff
  
  heatmaps:
    enabled: true
```

### Example Configurations

#### Example 1: K562 TKI Screen

```yaml
project:
  name: "K562 TKI Sensitivity"
  cell_line: "K562"
  treatment: "TKI-1 500nM 48h"

paths:
  input_file: "data/K562_TKI_screen.csv"
  output_base_dir: "outputs_K562_TKI"

columns:
  guide_id: "sgRNA"
  gene: "Gene"
  conditions:
    reference: "T0"
    vehicle: "DMSO"
    treatment: "TKI"

analysis:
  thresholds:
    log2fc: 1.0
    padj: 0.05
```

#### Example 2: Minimal Configuration

```yaml
project:
  name: "Basic Screen"
  cell_line: "HEK293T"
  treatment: "Test Drug"

paths:
  input_file: "data/input.csv"
  output_base_dir: "results"

columns:
  guide_id: "guide_id"
  gene: "gene"
  conditions:
    reference: "ref"
    vehicle: "vehicle"
    treatment: "treatment"
```

---

## 🔧 Usage

### Basic Usage

```bash
# Run with default config.yaml
python run_pipeline.py

# Run with custom config
python run_pipeline.py --config my_experiment.yaml

# Validate without running
python run_pipeline.py --dry-run

# Skip functional enrichment
python run_pipeline.py --skip-functional

# Run only functional enrichment (skip main analysis)
python run_pipeline.py --skip-main
```

### Command-Line Options

| Option | Description |
|--------|-------------|
| `--config FILE` | Path to config file (default: `config.yaml`) |
| `--dry-run` | Validate configuration without running analysis |
| `--skip-main` | Skip main analysis, run enrichment only |
| `--skip-functional` | Skip functional enrichment, run main only |
| `--verbose` | Enable detailed logging output |
| `--help` | Show help message |

### Interpreting Output

The pipeline creates three main report files:

1. **QC_Report.txt** - Quality control summary
   - Data structure & completeness
   - Read distribution statistics
   - Correlation analysis
   - Potential issues flagged

2. **analysis_summary.txt** - Hit identification results
   - Normalization details
   - Hit gene statistics
   - Top sensitivity & resistance genes
   - Recommended next steps

3. **functional_analysis_report.txt** - Enrichment results
   - GO terms per category (BP, MF, CC)
   - Top KEGG pathways
   - Network hub genes
   - Heatmap descriptions

---

## 📊 Input Data Format

### Required CSV Format

Your input CSV must contain:
1. **Guide/sgRNA ID column** - Unique identifier for each guide
2. **Gene column** - Gene symbol or name
3. **Three condition columns** - Read counts for reference, vehicle, treatment

### Example Input

```csv
sgRNA_ID,Gene_Symbol,Day0,DMSO_48h,Drug_48h
sg_BRCA1_001,BRCA1,156,128,42
sg_BRCA1_002,BRCA1,164,145,48
sg_BRCA1_003,BRCA1,172,152,45
sg_TP53_001,TP53,201,189,95
sg_TP53_002,TP53,198,201,98
sg_TP53_003,TP53,210,185,92
sg_CTRL_001,CONTROL,180,172,165
sg_CTRL_002,CONTROL,185,178,170
```

### Column Requirements

- **No missing values** allowed in count columns
- **Numeric values only** in condition columns
- **Unique guide IDs** (no duplicates)
- **Valid gene names** (matching your reference)
- **Read counts ≥ 0**

### Data Validation

The pipeline automatically checks:
- ✓ All required columns present
- ✓ No missing values
- ✓ Numeric data in count columns
- ✓ Sufficient guides per gene (optional)
- ✓ Reasonable read count distributions

---

## 📁 Output Files

### Main Analysis Outputs

#### Reports (Text Files)
| File | Contents |
|------|----------|
| `QC_Report.txt` | Quality control analysis & statistics |
| `analysis_summary.txt` | Hit identification & top genes |
| `pipeline_execution_*.log` | Complete execution log |

#### Tables (CSV Files)
| File | Description |
|------|-------------|
| `CRISPR_Data_with_LFC.csv` | All guides with calculated log2FC |
| `hit_genes_ranked.csv` | All genes ranked by log2FC with stats |
| `drug_sensitivity_hits.csv` | Depleted genes (hits) |
| `drug_resistance_hits.csv` | Enriched genes (hits) |

#### Images (Publication-Quality Plots)
| File | Content |
|------|---------|
| `01_read_distributions.png` | Read count distributions (linear & log scale) |
| `02_box_violin_plots.png` | Box and violin plots by condition |
| `03_correlation_scatter.png` | Scatter plots showing correlations |
| `04_volcano_plot.png` | Volcano plot with labeled hits |
| `05_manhattan_plot.png` | Manhattan plot (genome-wide ranking) |
| `06_top_hits_barplot.png` | Bar plots of top N hits per category |

### Functional Enrichment Outputs

#### GO Enrichment (`enrichr/tables/`)
- `go_bp_enrichment_*.csv` - Biological Process terms
- `go_mf_enrichment_*.csv` - Molecular Function terms
- `go_cc_enrichment_*.csv` - Cellular Component terms

#### KEGG Pathway (`enrichr/tables/`)
- `kegg_pathway_enrichment_*.csv` - Pathway analysis results

#### Network Analysis (`enrichr/images/`)
- `11_string_network_*.png` - PPI network visualization
- `13_sensitivity_heatmap.png` - Sensitivity gene heatmap
- `14_resistance_heatmap.png` - Resistance gene heatmap
- `15_combined_heatmap.png` - Top genes from both categories

---

## 📚 Examples

### Example 1: Complete Analysis

```bash
# Setup
cd CRISPR_screen
python -m venv env
source env/bin/activate
pip install -r requirements.txt

# Configure
cp config.yaml config_myscreen.yaml
# Edit config_myscreen.yaml with your parameters

# Validate
python run_pipeline.py --config config_myscreen.yaml --dry-run

# Run
python run_pipeline.py --config config_myscreen.yaml

# Check results
ls outputs/
cat outputs/reports/analysis_summary.txt
```

### Example 2: Re-running with Different Thresholds

```bash
# Edit config.yaml
# Change thresholds:
# analysis:
#   thresholds:
#     log2fc: 0.5  # More permissive
#     padj: 0.1

python run_pipeline.py

# Compare results
diff outputs/tables/hit_genes_ranked.csv outputs_v2/tables/hit_genes_ranked.csv
```

### Example 3: Functional Analysis Only

If you've already run main analysis and want to try different enrichment settings:

```bash
# Modify config.yaml functional_analysis section
# Then run:
python run_pipeline.py --skip-main
```

---

## 🐛 Troubleshooting

### Issue: "Config file not found"

**Solution:** Specify full path to config
```bash
python run_pipeline.py --config /full/path/to/config.yaml
```

### Issue: "Input file not found: data/input_file.csv"

**Solution:** Update `input_file` path in config.yaml
```yaml
paths:
  input_file: "/full/path/to/your/data.csv"
```

### Issue: "Missing required columns in data"

**Solution:** Update column names in config.yaml to match your CSV
```bash
# Check your CSV column names
head -1 data/yourfile.csv

# Update config.yaml accordingly
columns:
  guide_id: "your_sgRNA_column"
  gene: "your_gene_column"
  conditions:
    reference: "your_day0_column"
    vehicle: "your_control_column"
    treatment: "your_treatment_column"
```

### Issue: "Missing required packages"

**Solution:** Install all dependencies
```bash
pip install -r requirements.txt --upgrade
```

### Issue: Functional enrichment not running

**Solution:** Enable it in config.yaml
```yaml
functional_analysis:
  enabled: true
```

### Issue: Memory error with large datasets

**Solution:** The pipeline processes data in chunks. No action needed, but you can monitor progress in logs.

### Issue: Plots have small text

**Solution:** Increase DPI in config.yaml
```yaml
plotting:
  dpi: 600  # Higher resolution
```

---

## 📖 Scientific Background

### Ratio of Ratios (RoR) Normalization

The pipeline uses RoR normalization to account for:
- Library representation differences
- Sequencing depth variation
- Cell growth/viability changes

**Formula:**
```
log2FC = log2[(Treatment/Reference) / (Vehicle/Reference)]
```

With optional pooled control correction:
```
log2FC = log2[(Treatment_normalized/Vehicle_normalized)]
```

### Statistical Analysis

- **Gene-level aggregation:** Median and mean log2FC across guides
- **P-value calculation:** One-sample t-test against null (log2FC = 0)
- **FDR correction:** Benjamini-Hochberg method
- **Hit selection:** Genes meeting all three thresholds

### Functional Enrichment

- **GO Terms:** Gene Ontology via Enrichr
- **KEGG Pathways:** Metabolic pathway analysis via KEGG
- **STRING Networks:** Physical PPI networks with confidence scoring
- **Clustering:** Hierarchical clustering with Ward linkage

---

## 📝 Citation

If you use this pipeline in your research, please cite:

```
Jiménez-González, A. (2025). CRISPR Pooled Screen Analysis Pipeline. 
GitHub: https://github.com/alejimgon/CRISPR_screen
```

### Related Methods

- **Ratio of Ratios:** Hart et al., Nat Methods 2014
- **MAGeCK:** Li et al., Genome Biol 2014
- **Enrichr:** Kuleshov et al., NAR 2016
- **STRING:** Szklarczyk et al., NAR 2021

---

## 📄 License

This project is licensed under the **MIT License** - see [LICENSE](LICENSE) file for details.

### License Summary

✓ Free for academic & commercial use  
✓ Can modify & redistribute  
✓ Must include license & attribution  

---

## 🤝 Contributing

Contributions are welcome! Please:

1. Fork the repository
2. Create a feature branch (`git checkout -b feature/amazing-feature`)
3. Commit changes (`git commit -m 'Add amazing feature'`)
4. Push to branch (`git push origin feature/amazing-feature`)
5. Open a Pull Request

---

## ❓ FAQ

**Q: Can I analyze multiple conditions (not just reference/vehicle/treatment)?**
A: Currently, the pipeline supports 3 conditions. Extending to more requires code modification. Submit an issue if interested!

**Q: What's the minimum number of guides per gene?**
A: The pipeline works with any number, but ≥3 is recommended for statistics.

**Q: Can I use this for CRISPR activation (CRISPRa) screens?**
A: Yes! Just swap "sensitivity" ↔ "resistance" in the configuration, or use custom naming.

**Q: How long does the analysis take?**
A: Main analysis: 5-30 min (depending on dataset size)  
Functional enrichment: 5-15 min (depends on internet/API speed)

**Q: Can I customize the plots?**
A: Yes, edit the plotting parameters in `config.yaml` or modify the visualization code directly.

**Q: What if my input file has a different format?**
A: As long as it's CSV with the required columns, you can configure it. See [Input Data Format](#input-data-format).

---

## 📧 Support

- **Issues:** Open an issue on GitHub
- **Questions:** Check FAQ or README first
- **Bug Reports:** Include config.yaml & error message

---

## 🔗 Related Projects

- [MAGeCK](https://mageck.readthedocs.io/) - Alternative CRISPR analysis method
- [CRISPRess](https://crispresso.rocks/) - CRISPR editing analysis
- [Enrichr](https://maayanlab.cloud/Enrichr/) - Functional enrichment
- [STRING](https://string-db.org/) - Protein interaction networks

---

## 📋 FAIR Principles Compliance

This project follows the **FAIR** (Findable, Accessible, Interoperable, Reusable) data management principles:

### Findable ✓
- Clear documentation & README
- Descriptive file naming
- Structured output organization
- Version-controlled code

### Accessible ✓
- Open-source on GitHub
- Simple installation via pip
- No proprietary dependencies
- MIT License

### Interoperable ✓
- Standard CSV input format
- Config-based parameter control
- Compatible with standard tools (GO, KEGG, STRING)
- Standard Python packages

### Reusable ✓
- Config file enables easy reconfiguration
- Works with any CRISPR library
- Comprehensive documentation
- Clear code structure

---

**Last Updated:** December 2025  
**Version:** 1.0.0  
**Python:** 3.7+  
**Status:** Production Ready ✓
