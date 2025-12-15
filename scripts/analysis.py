"""
================================================================================
CRISPR SCREEN: COMPLETE ANALYSIS PIPELINE
Quality Control + Hit Identification + Functional Analysis
================================================================================

This integrated script performs complete analysis of CRISPR pooled screens
with flexible configuration via config.yaml file.

FEATURES:
    - PHASE 1: Quality Control (QC) - Data validation and distribution analysis
    - PHASE 2: Hit Identification - Statistical analysis and hit gene ranking
    - PHASE 3: Visualization - Volcano plots, Manhattan plots, bar charts

CONFIGURATION:
    All analysis parameters are controlled via config.yaml
    No code editing required for different experiments

INPUTS:
    - config.yaml (configuration file)
    - CSV file with read counts (path specified in config)

OUTPUTS:
    - QC reports and visualizations
    - Hit gene rankings and statistics
    - Publication-quality plots

DEPENDENCIES:
    - pandas >= 1.3.0
    - numpy >= 1.21.0
    - matplotlib >= 3.4.0
    - scipy >= 1.7.0
    - pyyaml >= 5.4.0

USAGE:
    $ python scripts/analysis.py
    $ python scripts/analysis.py --config path/to/custom_config.yaml

AUTHOR:
    Alejandro Jiménez-González
    Date: 2025-12-15

================================================================================
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import ttest_ind, rankdata, zscore
import sys
import os
import argparse
import yaml
import warnings
from datetime import datetime

warnings.filterwarnings('ignore')

# ============================================================================
# CONFIGURATION LOADING
# ============================================================================

def load_config(config_path='config.yaml'):
    """Load configuration from YAML file"""
    if not os.path.exists(config_path):
        print(f"Error: Config file '{config_path}' not found")
        sys.exit(1)
    
    with open(config_path, 'r') as f:
        config = yaml.safe_load(f)
    
    return config

def validate_config(config):
    """Validate required configuration parameters"""
    required_keys = ['paths', 'columns', 'analysis']
    
    for key in required_keys:
        if key not in config:
            print(f"Error: Missing required config section: {key}")
            sys.exit(1)
    
    # Validate columns
    columns = config['columns']
    required_cols = ['guide_id', 'gene', 'conditions']
    for col in required_cols:
        if col not in columns:
            print(f"Error: Missing required column specification: {col}")
            sys.exit(1)
    
    conditions = columns['conditions']
    required_conditions = ['reference', 'vehicle', 'treatment']
    for cond in required_conditions:
        if cond not in conditions:
            print(f"Error: Missing required condition: {cond}")
            sys.exit(1)

# ============================================================================
# UTILITY CLASSES
# ============================================================================

class DualWriter:
    """Write to both console and file simultaneously"""
    def __init__(self, file_handle, terminal):
        self.file = file_handle
        self.terminal = terminal
    
    def write(self, message):
        self.file.write(message)
        self.terminal.write(message)
        self.file.flush()
    
    def flush(self):
        self.file.flush()
        self.terminal.flush()

# ============================================================================
# SETUP & INITIALIZATION
# ============================================================================

def setup_output_directories(config):
    """Create output directory structure"""
    output_dirs = {}
    base_dir = config['paths']['output_base_dir']
    
    for folder_name, subfolder in config['paths']['output_subdirs'].items():
        folder_path = os.path.join(base_dir, subfolder)
        os.makedirs(folder_path, exist_ok=True)
        output_dirs[folder_name] = folder_path
    
    return output_dirs

def load_and_validate_data(config):
    """Load input data and validate structure"""
    input_file = config['paths']['input_file']
    
    if not os.path.exists(input_file):
        print(f"Error: Input file not found: {input_file}")
        sys.exit(1)
    
    print(f"\nLoading data from: {input_file}")
    df = pd.read_csv(input_file)
    
    # Get column names from config
    cols = config['columns']
    guide_col = cols['guide_id']
    gene_col = cols['gene']
    ref_col = cols['conditions']['reference']
    vehicle_col = cols['conditions']['vehicle']
    treat_col = cols['conditions']['treatment']
    
    # Validate required columns exist
    required_cols = [guide_col, gene_col, ref_col, vehicle_col, treat_col]
    missing_cols = [col for col in required_cols if col not in df.columns]
    
    if missing_cols:
        print(f"Error: Missing columns in data: {missing_cols}")
        print(f"Available columns: {df.columns.tolist()}")
        sys.exit(1)
    
    # Standardize column names for internal use
    df_standardized = df.copy()
    df_standardized.columns = df_standardized.columns.str.replace(
        guide_col, 'sgRNA', regex=False
    ).str.replace(
        gene_col, 'Gene', regex=False
    ).str.replace(
        ref_col, 'Reference', regex=False
    ).str.replace(
        vehicle_col, 'Vehicle', regex=False
    ).str.replace(
        treat_col, 'Treatment', regex=False
    )
    
    return df_standardized, {
        'sgRNA': guide_col,
        'Gene': gene_col,
        'Reference': ref_col,
        'Vehicle': vehicle_col,
        'Treatment': treat_col
    }

# ============================================================================
# PHASE 1: QUALITY CONTROL ANALYSIS
# ============================================================================

def phase1_quality_control(df, config, output_dirs, original_stdout):
    """Perform quality control analysis"""
    
    qc_report_path = os.path.join(output_dirs['reports'], 'QC_Report.txt')
    qc_report = open(qc_report_path, 'w')
    sys.stdout = DualWriter(qc_report, original_stdout)
    
    print("\n" + "=" * 80)
    print("PHASE 1: QUALITY CONTROL ANALYSIS")
    print("=" * 80)
    print(f"\nStart Time: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
    
    # ====================================================================
    # QC: DATA STRUCTURE & COMPLETENESS
    # ====================================================================
    print("\n1. DATA STRUCTURE & COMPLETENESS")
    print("-" * 80)
    
    print(f"\nDataset shape: {df.shape}")
    print(f"Columns: {list(df.columns)}")
    print(f"\nFirst few rows:")
    print(df.head(10))
    
    print(f"\n\nMissing values per column:")
    print(df.isnull().sum())
    
    print(f"\nData types:")
    print(df.dtypes)
    
    # ====================================================================
    # QC: GUIDE & GENE DISTRIBUTION
    # ====================================================================
    print("\n\n2. GUIDE & GENE DISTRIBUTION")
    print("-" * 80)
    
    num_guides = len(df)
    num_genes = df['Gene'].nunique()
    guides_per_gene = df.groupby('Gene').size()
    
    print(f"\nTotal number of guides: {num_guides}")
    print(f"Total number of genes: {num_genes}")
    print(f"\nGuides per gene distribution:")
    print(guides_per_gene.value_counts().sort_index())
    print(f"  Mean: {guides_per_gene.mean():.2f}")
    print(f"  Median: {guides_per_gene.median():.2f}")
    print(f"  Min: {guides_per_gene.min()}")
    print(f"  Max: {guides_per_gene.max()}")
    
    # ====================================================================
    # QC: READ COUNT DISTRIBUTION & SEQUENCING DEPTH
    # ====================================================================
    print("\n\n3. READ COUNT DISTRIBUTION & SEQUENCING DEPTH")
    print("-" * 80)
    
    for col in ['Reference', 'Vehicle', 'Treatment']:
        reads = df[col]
        total_reads = reads.sum()
        
        print(f"\n{col} Condition:")
        print(f"  Total reads: {total_reads:,}")
        print(f"  Mean reads/guide: {reads.mean():.1f}")
        print(f"  Median reads/guide: {reads.median():.1f}")
        print(f"  Std dev: {reads.std():.1f}")
        print(f"  Min: {reads.min()}")
        print(f"  Max: {reads.max()}")
        print(f"  Guides with 0 reads: {(reads == 0).sum()}")
        print(f"  Guides with <10 reads: {(reads < 10).sum()}")
        print(f"  Guides with <50 reads: {(reads < 50).sum()}")
        
        # Percentiles
        percentiles = reads.quantile([0.25, 0.5, 0.75, 0.95, 0.99])
        print(f"  Percentiles (25%, 50%, 75%, 95%, 99%):")
        for q, val in percentiles.items():
            print(f"    {q*100:.0f}%: {val:.0f}")
    
    # ====================================================================
    # QC: VISUALIZATION - READ COUNT DISTRIBUTIONS
    # ====================================================================
    print("\n\n4. GENERATING VISUALIZATIONS...")
    
    fig, axes = plt.subplots(2, 3, figsize=(15, 10))
    fig.suptitle('Read Count Distributions Across Conditions', 
                fontsize=16, fontweight='bold')
    
    for idx, col in enumerate(['Reference', 'Vehicle', 'Treatment']):
        ax = axes[0, idx]
        ax.hist(df[col], bins=50, color='steelblue', edgecolor='black', alpha=0.7)
        ax.set_xlabel('Read Count')
        ax.set_ylabel('Frequency')
        ax.set_title(f'{col} - Linear Scale')
        ax.set_yscale('log')
    
    for idx, col in enumerate(['Reference', 'Vehicle', 'Treatment']):
        ax = axes[1, idx]
        data = df[col][df[col] > 0]
        ax.hist(np.log10(data), bins=50, color='coral', edgecolor='black', alpha=0.7)
        ax.set_xlabel('log10(Read Count)')
        ax.set_ylabel('Frequency')
        ax.set_title(f'{col} - Log10 Scale')
    
    plt.tight_layout()
    plot_path = os.path.join(output_dirs['images'], '01_read_distributions.png')
    plt.savefig(plot_path, dpi=config['plotting']['dpi'], bbox_inches='tight')
    print("  ✓ Saved: 01_read_distributions.png")
    plt.close()
    
    # ====================================================================
    # QC: BOX PLOTS & VIOLIN PLOTS
    # ====================================================================
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    fig.suptitle('Read Count Distributions (Box & Violin Plots)', 
                fontsize=16, fontweight='bold')
    
    data_for_box = [df['Reference'], df['Vehicle'], df['Treatment']]
    bp = axes[0].boxplot(data_for_box, 
                         labels=['Reference', 'Vehicle', 'Treatment'], 
                         patch_artist=True)
    for patch, color in zip(bp['boxes'], ['lightblue', 'lightgreen', 'salmon']):
        patch.set_facecolor(color)
    axes[0].set_ylabel('Read Count')
    axes[0].set_title('Box Plot (Linear Scale)')
    axes[0].grid(True, alpha=0.3)
    
    df_log = df[['Reference', 'Vehicle', 'Treatment']].copy()
    for col in df_log.columns:
        df_log[col] = np.log10(df_log[col] + 1)
    
    data_for_violin = [df_log['Reference'], df_log['Vehicle'], df_log['Treatment']]
    axes[1].violinplot(data_for_violin, positions=[1, 2, 3], showmeans=True)
    axes[1].set_xticks([1, 2, 3])
    axes[1].set_xticklabels(['Reference', 'Vehicle', 'Treatment'])
    axes[1].set_ylabel('log10(Read Count + 1)')
    axes[1].set_title('Violin Plot (Log10 Scale)')
    axes[1].grid(True, alpha=0.3)
    
    plt.tight_layout()
    plot_path = os.path.join(output_dirs['images'], '02_box_violin_plots.png')
    plt.savefig(plot_path, dpi=config['plotting']['dpi'], bbox_inches='tight')
    print("  ✓ Saved: 02_box_violin_plots.png")
    plt.close()
    
    # ====================================================================
    # QC: CALCULATE LOG2 RATIOS
    # ====================================================================
    print("\n\n5. TOP & BOTTOM GUIDES ANALYSIS")
    print("-" * 80)
    
    print("\nTop 20 guides by Reference read count:")
    top_guides = df.nlargest(20, 'Reference')[['sgRNA', 'Gene', 'Reference', 
                                                 'Vehicle', 'Treatment']]
    print(top_guides.to_string())
    
    print("\n\nBottom 20 guides by Reference read count (potential dropouts):")
    bottom_guides = df.nsmallest(20, 'Reference')[['sgRNA', 'Gene', 'Reference', 
                                                     'Vehicle', 'Treatment']]
    print(bottom_guides.to_string())
    
    # ====================================================================
    # QC: GENE-LEVEL CONSISTENCY CHECK
    # ====================================================================
    print("\n\n6. GENE-LEVEL CONSISTENCY CHECK")
    print("-" * 80)
    
    gene_level = df.groupby('Gene').agg({
        'Reference': ['mean', 'std', 'count'],
        'Vehicle': ['mean', 'std'],
        'Treatment': ['mean', 'std']
    }).round(2)
    
    print(f"\nGene-level statistics (first 10 genes):")
    print(gene_level.head(10))
    
    # Calculate log2 ratios
    df['log2_Vehicle_Ref'] = np.log2((df['Vehicle'] + 1) / (df['Reference'] + 1))
    df['log2_Treatment_Ref'] = np.log2((df['Treatment'] + 1) / (df['Reference'] + 1))
    
    gene_variance = df.groupby('Gene').agg({
        'log2_Vehicle_Ref': 'std',
        'log2_Treatment_Ref': 'std'
    }).fillna(0)
    
    high_var_genes = gene_variance[
        (gene_variance['log2_Vehicle_Ref'] > 1.0) | 
        (gene_variance['log2_Treatment_Ref'] > 1.0)
    ]
    print(f"\n\nGenes with high guide-to-guide variance (std > 1.0):")
    print(f"Found {len(high_var_genes)} genes with high variance")
    if len(high_var_genes) > 0:
        print(high_var_genes.head(15))
    
    # ====================================================================
    # QC: CORRELATION ANALYSIS
    # ====================================================================
    print("\n\n7. CORRELATION BETWEEN CONDITIONS")
    print("-" * 80)
    
    correlation_matrix = df[['Reference', 'Vehicle', 'Treatment']].corr()
    print("\nPearson Correlation Matrix:")
    print(correlation_matrix.round(3))
    
    spearman_corr = df[['Reference', 'Vehicle', 'Treatment']].corr(method='spearman')
    print("\nSpearman Correlation Matrix:")
    print(spearman_corr.round(3))
    
    # ====================================================================
    # QC: VISUALIZATION - SCATTER PLOTS
    # ====================================================================
    fig, axes = plt.subplots(1, 3, figsize=(16, 5))
    fig.suptitle('Correlation Between Conditions (All Guides)', 
                fontsize=16, fontweight='bold')
    
    condition_pairs = [
        ('Reference', 'Vehicle', 'steelblue'),
        ('Reference', 'Treatment', 'coral'),
        ('Vehicle', 'Treatment', 'green')
    ]
    
    for idx, (cond1, cond2, color) in enumerate(condition_pairs):
        ax = axes[idx]
        ax.scatter(df[cond1], df[cond2], alpha=0.5, s=20, color=color)
        ax.set_xlabel(f'{cond1} (log scale)', fontsize=11)
        ax.set_ylabel(f'{cond2} (log scale)', fontsize=11)
        ax.set_xscale('log')
        ax.set_yscale('log')
        corr_val = correlation_matrix.loc[cond1, cond2]
        ax.set_title(f'{cond1} vs {cond2}\nr = {corr_val:.3f}')
        ax.grid(True, alpha=0.3)
    
    plt.tight_layout()
    plot_path = os.path.join(output_dirs['images'], '03_correlation_scatter.png')
    plt.savefig(plot_path, dpi=config['plotting']['dpi'], bbox_inches='tight')
    print("  ✓ Saved: 03_correlation_scatter.png")
    plt.close()
    
    # ====================================================================
    # QC: OUTLIER DETECTION
    # ====================================================================
    print("\n\n8. OUTLIER GUIDE DETECTION")
    print("-" * 80)
    
    df['z_score_Vehicle'] = np.abs(zscore(df['log2_Vehicle_Ref']))
    df['z_score_Treatment'] = np.abs(zscore(df['log2_Treatment_Ref']))
    
    outliers_vehicle = df[df['z_score_Vehicle'] > 3]
    outliers_treatment = df[df['z_score_Treatment'] > 3]
    
    print(f"\nGuides with extreme changes (|z-score| > 3):")
    print(f"  Vehicle comparison: {len(outliers_vehicle)} guides")
    print(f"  Treatment comparison: {len(outliers_treatment)} guides")
    
    if len(outliers_vehicle) > 0:
        print(f"\nTop outliers in Vehicle comparison:")
        print(outliers_vehicle.nlargest(10, 'z_score_Vehicle')[
            ['sgRNA', 'Gene', 'Reference', 'Vehicle', 'Treatment', 
             'log2_Vehicle_Ref', 'z_score_Vehicle']].to_string())
    
    if len(outliers_treatment) > 0:
        print(f"\nTop outliers in Treatment comparison:")
        print(outliers_treatment.nlargest(10, 'z_score_Treatment')[
            ['sgRNA', 'Gene', 'Reference', 'Treatment', 'log2_Treatment_Ref', 
             'z_score_Treatment']].to_string())
    
    # ====================================================================
    # QC: SUMMARY REPORT
    # ====================================================================
    print("\n\n" + "=" * 80)
    print("QC SUMMARY REPORT")
    print("=" * 80)
    
    qc_checks = {
        'Total reads Reference': f"{df['Reference'].sum():,}",
        'Total reads Vehicle': f"{df['Vehicle'].sum():,}",
        'Total reads Treatment': f"{df['Treatment'].sum():,}",
        'Total guides': f"{len(df):,}",
        'Total genes': f"{df['Gene'].nunique()}",
        'Guides per gene': f"{guides_per_gene.mean():.2f} ± {guides_per_gene.std():.2f}",
        'Ref-Vehicle correlation': f"{correlation_matrix.loc['Reference', 'Vehicle']:.3f}",
        'Ref-Treatment correlation': f"{correlation_matrix.loc['Reference', 'Treatment']:.3f}",
        'Vehicle-Treatment correlation': f"{correlation_matrix.loc['Vehicle', 'Treatment']:.3f}",
        'Guides with <50 Ref reads': f"{(df['Reference'] < 50).sum()} ({(df['Reference'] < 50).sum()/len(df)*100:.1f}%)",
    }
    
    for check, value in qc_checks.items():
        print(f"\n{check:.<50} {value:>25}")
    
    # Save preprocessed data
    df.to_csv(os.path.join(output_dirs['tables'], 'CRISPR_Data_with_LFC.csv'), index=False)
    print("\n\n✓ Saved: CRISPR_Data_with_LFC.csv")
    
    print("\n" + "=" * 80)
    print("QC ANALYSIS COMPLETE")
    print("=" * 80)
    
    qc_report.close()
    sys.stdout = original_stdout
    
    print(f"\n✓ QC Report saved to: {qc_report_path}")
    
    return df

# ============================================================================
# PHASE 2 & 3: HIT IDENTIFICATION & ANALYSIS
# ============================================================================

def phase2_3_hit_identification(df, config, output_dirs, original_stdout):
    """Perform hit identification and create visualizations"""
    
    analysis_report_path = os.path.join(output_dirs['reports'], 'analysis_summary.txt')
    analysis_report = open(analysis_report_path, 'w')
    sys.stdout = DualWriter(analysis_report, original_stdout)
    
    print("\n" + "=" * 80)
    print("PHASE 2 & 3: HIT IDENTIFICATION & FUNCTIONAL ANALYSIS")
    print("=" * 80)
    print(f"\nAnalysis Date: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
    
    print("\n1. DATA OVERVIEW")
    print("-" * 80)
    print(f"\nDataset shape: {df.shape}")
    print(f"Total guides: {len(df):,}")
    print(f"Total genes: {df['Gene'].nunique():,}")
    
    # ====================================================================
    # NORMALIZATION & STATISTICAL ANALYSIS
    # ====================================================================
    print("\n\n2. NORMALIZATION & STATISTICAL ANALYSIS")
    print("-" * 80)
    
    # Identify control guides
    control_patterns = config['controls']['patterns']
    pattern_string = '|'.join(control_patterns)
    case_sensitive = config['controls']['case_sensitive']
    control_mask = df['Gene'].str.contains(pattern_string, case=case_sensitive, na=False)
    control_guides = df[control_mask]
    experimental_guides = df[~control_mask]
    
    print(f"\nControl guide identification:")
    print(f"  Total control guides: {len(control_guides)}")
    print(f"  Total experimental guides: {len(experimental_guides)}")
    
    if len(control_guides) == 0:
        print("\n  ⚠️  WARNING: No control guides identified!")
        print("  Using standard RoR normalization (guide-level only)")
        use_pooled_controls = False
    else:
        use_pooled_controls = config['controls']['use_pooled_controls']
    
    # Pseudocount
    pseudocount = config['analysis']['pseudocount']
    
    # Calculate per-guide ratios
    df['Vehicle_Ref_ratio'] = (df['Vehicle'] + pseudocount) / (df['Reference'] + pseudocount)
    df['Treatment_Ref_ratio'] = (df['Treatment'] + pseudocount) / (df['Reference'] + pseudocount)
    
    print(f"\nApplying Ratio of Ratios (RoR) normalization:")
    print(f"  Formula: log2[(Treatment/Reference) / (Vehicle/Reference)]")
    print(f"  Pseudocount: {pseudocount}")
    
    if use_pooled_controls and len(control_guides) > 0:
        control_vehicle_ref = (control_guides['Vehicle'].sum() + pseudocount) / \
                             (control_guides['Reference'].sum() + pseudocount)
        control_treatment_ref = (control_guides['Treatment'].sum() + pseudocount) / \
                              (control_guides['Reference'].sum() + pseudocount)
        
        print(f"\nNormalization factors from pooled control guides:")
        print(f"  Control Vehicle/Reference ratio: {control_vehicle_ref:.4f}")
        print(f"  Control Treatment/Reference ratio: {control_treatment_ref:.4f}")
        
        df['Vehicle_RoR_normalized'] = df['Vehicle_Ref_ratio'] / control_vehicle_ref
        df['Treatment_RoR_normalized'] = df['Treatment_Ref_ratio'] / control_treatment_ref
        df['log2FC_Treatment_Vehicle'] = np.log2(df['Treatment_RoR_normalized'] / 
                                                  df['Vehicle_RoR_normalized'])
        
        print(f"  Applied control-based batch correction")
    else:
        df['log2FC_Treatment_Vehicle'] = np.log2(df['Treatment_Ref_ratio'] / 
                                                  df['Vehicle_Ref_ratio'])
        print(f"  No control-based batch correction applied")
    
    print(f"\nNormalization complete:")
    print(f"  Log2-FC range: {df['log2FC_Treatment_Vehicle'].min():.2f} to {df['log2FC_Treatment_Vehicle'].max():.2f}")
    print(f"  Median log2-FC: {df['log2FC_Treatment_Vehicle'].median():.2f}")
    print(f"  Mean log2-FC: {df['log2FC_Treatment_Vehicle'].mean():.2f}")
    print(f"  Std dev log2-FC: {df['log2FC_Treatment_Vehicle'].std():.2f}")
    
    # ====================================================================
    # GENE-LEVEL AGGREGATION
    # ====================================================================
    print("\n\n3. GENE-LEVEL AGGREGATION")
    print("-" * 80)
    
    gene_stats = df.groupby('Gene').agg({
        'log2FC_Treatment_Vehicle': ['median', 'mean', 'std', 'count'],
        'Reference': 'mean',
        'Vehicle': 'mean',
        'Treatment': 'mean',
        'log2_Vehicle_Ref': 'median'
    }).round(3)
    
    gene_stats.columns = ['log2FC_median', 'log2FC_mean', 'log2FC_std', 'num_guides',
                         'Reference_mean', 'Vehicle_mean', 'Treatment_mean', 
                         'log2_Vehicle_Ref']
    
    # Calculate p-values
    gene_pvalues = []
    gene_names = []
    
    for gene in df['Gene'].unique():
        gene_data = df[df['Gene'] == gene]['log2FC_Treatment_Vehicle'].values
        
        if len(gene_data) >= 2:
            t_stat, p_val = ttest_ind(gene_data, [0] * len(gene_data))
        else:
            p_val = 1.0
        
        gene_pvalues.append(p_val)
        gene_names.append(gene)
    
    results_df = pd.DataFrame({
        'Gene': gene_names,
        'p_value': gene_pvalues
    })
    
    results_df = results_df.set_index('Gene').join(gene_stats)
    results_df = results_df.reset_index()
    
    # FDR correction (Benjamini-Hochberg)
    m = len(results_df)
    results_df['p_adjusted'] = results_df['p_value'] * m / rankdata(results_df['p_value'])
    results_df['p_adjusted'] = np.minimum(results_df['p_adjusted'], 1.0)
    results_df['neg_log10_padj'] = -np.log10(results_df['p_adjusted'] + 1e-300)
    
    results_df = results_df.sort_values('log2FC_median', ascending=False)
    
    print(f"\nGene-level statistics calculated for {len(results_df)} genes")
    print(f"Genes with p_adjusted < 0.05: {(results_df['p_adjusted'] < 0.05).sum()}")
    print(f"Genes with |log2FC| > 1.0: {(abs(results_df['log2FC_median']) > 1.0).sum()}")
    
    # ====================================================================
    # IDENTIFY HIT GENES
    # ====================================================================
    print("\n\n4. HIT GENE IDENTIFICATION")
    print("-" * 80)
    
    thresholds = config['analysis']['thresholds']
    FC_THRESHOLD = thresholds['log2fc']
    PADJ_THRESHOLD = thresholds['padj']
    CONSISTENCY_THRESHOLD = thresholds['consistency']
    
    print(f"\nThresholds:")
    print(f"  Log2-FC threshold: ±{FC_THRESHOLD} (fold change: {2**FC_THRESHOLD:.1f}x)")
    print(f"  Adjusted p-value: < {PADJ_THRESHOLD}")
    print(f"  Guide consistency (std): < {CONSISTENCY_THRESHOLD}")
    
    # Sensitivity hits: depleted in treatment
    sensitivity_hits = results_df[
        (results_df['log2FC_median'] < -FC_THRESHOLD) &
        (results_df['p_adjusted'] < PADJ_THRESHOLD) &
        (results_df['log2FC_std'] < CONSISTENCY_THRESHOLD)
    ].copy()
    sensitivity_hits = sensitivity_hits.sort_values('log2FC_median')
    
    # Resistance hits: enriched in treatment
    resistance_hits = results_df[
        (results_df['log2FC_median'] > FC_THRESHOLD) &
        (results_df['p_adjusted'] < PADJ_THRESHOLD) &
        (results_df['log2FC_std'] < CONSISTENCY_THRESHOLD)
    ].copy()
    resistance_hits = resistance_hits.sort_values('log2FC_median', ascending=False)
    
    hit_classification = config['hit_classification']
    sensitivity_name = hit_classification['sensitivity']['name']
    resistance_name = hit_classification['resistance']['name']
    
    print(f"\n{sensitivity_name} genes (depleted in treatment):")
    print(f"  Count: {len(sensitivity_hits)}")
    if len(sensitivity_hits) > 0:
        print(f"  Log2FC range: {sensitivity_hits['log2FC_median'].min():.2f} to {sensitivity_hits['log2FC_median'].max():.2f}")
    
    print(f"\n{resistance_name} genes (enriched in treatment):")
    print(f"  Count: {len(resistance_hits)}")
    if len(resistance_hits) > 0:
        print(f"  Log2FC range: {resistance_hits['log2FC_median'].min():.2f} to {resistance_hits['log2FC_median'].max():.2f}")
    
    print(f"\nTotal high-confidence hits: {len(sensitivity_hits) + len(resistance_hits)}")
    
    # ====================================================================
    # TOP HIT GENES
    # ====================================================================
    print("\n\n5. TOP HIT GENES")
    print("-" * 80)
    
    print(f"\nTop 20 {sensitivity_name.lower()} genes (most depleted in treatment):")
    print(sensitivity_hits.head(20)[['Gene', 'log2FC_median', 'p_adjusted', 
                                      'num_guides']].to_string(index=False))
    
    print(f"\n\nTop 20 {resistance_name.lower()} genes (most enriched in treatment):")
    print(resistance_hits.head(20)[['Gene', 'log2FC_median', 'p_adjusted', 
                                     'num_guides']].to_string(index=False))
    
    # ====================================================================
    # OUTLIER INVESTIGATION
    # ====================================================================
    print("\n\n6. OUTLIER INVESTIGATION & NOTABLE FINDINGS")
    print("-" * 80)
    
    # Check for genes severely depleted in vehicle control
    essential_in_vehicle = results_df[results_df['log2_Vehicle_Ref'] < -1.5].copy()
    print(f"\nGenes severely depleted in vehicle (likely essential): {len(essential_in_vehicle)}")
    if len(essential_in_vehicle) > 0:
        print("   Status: EXCLUDE from treatment-specific analysis")
        print("   Top examples:", ', '.join(essential_in_vehicle.head(5)['Gene'].values))
    
    # ====================================================================
    # VISUALIZATION - VOLCANO PLOT
    # ====================================================================
    print("\n\n7. GENERATING VISUALIZATIONS...")
    
    fig, ax = plt.subplots(figsize=(12, 8))
    
    # Plot all genes in background
    ax.scatter(results_df['log2FC_median'], results_df['neg_log10_padj'],
              alpha=0.5, s=30, c='lightgray', label='Not significant')
    
    # Plot hits
    sens_color = config['plotting']['colors']['sensitivity']
    res_color = config['plotting']['colors']['resistance']
    
    ax.scatter(sensitivity_hits['log2FC_median'], sensitivity_hits['neg_log10_padj'],
              alpha=0.7, s=80, c=sens_color, label=sensitivity_name, 
              edgecolors='navy', linewidth=1.5)
    
    ax.scatter(resistance_hits['log2FC_median'], resistance_hits['neg_log10_padj'],
              alpha=0.7, s=80, c=res_color, label=resistance_name, 
              edgecolors='darkred', linewidth=1.5)
    
    # Add threshold lines
    ax.axvline(-FC_THRESHOLD, color='gray', linestyle='--', alpha=0.5, linewidth=1)
    ax.axvline(FC_THRESHOLD, color='gray', linestyle='--', alpha=0.5, linewidth=1)
    ax.axhline(-np.log10(PADJ_THRESHOLD), color='gray', linestyle='--', 
              alpha=0.5, linewidth=1)
    
    # Label top hits
    top_sensitivity = sensitivity_hits.head(8)
    top_resistance = resistance_hits.head(8)
    all_top = pd.concat([top_sensitivity, top_resistance])
    
    for idx, row in all_top.iterrows():
        ax.annotate(row['Gene'], (row['log2FC_median'], row['neg_log10_padj']),
                   fontsize=9, ha='center', va='bottom',
                   bbox=dict(boxstyle='round,pad=0.3', facecolor='yellow', alpha=0.3))
    
    ax.set_xlabel('log2(Fold Change): Treatment vs Vehicle', fontsize=12, fontweight='bold')
    ax.set_ylabel('-log10(adjusted p-value)', fontsize=12, fontweight='bold')
    ax.set_title(f'CRISPR Screen: {config["project"]["name"]}', 
                fontsize=14, fontweight='bold')
    ax.legend(loc='upper right', fontsize=11)
    ax.grid(True, alpha=0.3)
    
    plt.tight_layout()
    plot_path = os.path.join(output_dirs['images'], '04_volcano_plot.png')
    plt.savefig(plot_path, dpi=config['plotting']['dpi'], bbox_inches='tight')
    print("  ✓ Saved: 04_volcano_plot.png")
    plt.close()
    
    # ====================================================================
    # VISUALIZATION - MANHATTAN PLOT
    # ====================================================================
    results_sorted = results_df.sort_values('log2FC_median')
    results_sorted['gene_index'] = range(len(results_sorted))
    
    fig, ax = plt.subplots(figsize=(16, 6))
    
    ax.scatter(results_sorted['gene_index'], results_sorted['log2FC_median'],
              alpha=0.6, s=20, c='lightgray', label='Not significant')
    
    if len(sensitivity_hits) > 0:
        sens_idx = [results_sorted[results_sorted['Gene'] == g].index[0] 
                   if g in results_sorted['Gene'].values else None 
                   for g in sensitivity_hits['Gene']]
        sens_idx = [results_sorted.loc[i, 'gene_index'] for i in sens_idx if i is not None]
        sens_fc = [results_sorted.loc[i, 'log2FC_median'] for i in sens_idx]
        ax.scatter(sens_idx, sens_fc, alpha=0.7, s=60, c=sens_color, 
                  label=sensitivity_name, edgecolors='navy', linewidth=1.5)
    
    if len(resistance_hits) > 0:
        res_idx = [results_sorted[results_sorted['Gene'] == g].index[0] 
                  if g in results_sorted['Gene'].values else None 
                  for g in resistance_hits['Gene']]
        res_idx = [results_sorted.loc[i, 'gene_index'] for i in res_idx if i is not None]
        res_fc = [results_sorted.loc[i, 'log2FC_median'] for i in res_idx]
        ax.scatter(res_idx, res_fc, alpha=0.7, s=60, c=res_color, 
                  label=resistance_name, edgecolors='darkred', linewidth=1.5)
    
    ax.axhline(0, color='black', linewidth=1)
    ax.axhline(-FC_THRESHOLD, color=sens_color, linestyle='--', alpha=0.5, linewidth=1)
    ax.axhline(FC_THRESHOLD, color=res_color, linestyle='--', alpha=0.5, linewidth=1)
    
    ax.set_xlabel('Gene Index (sorted by log2FC)', fontsize=12, fontweight='bold')
    ax.set_ylabel('log2(Fold Change): Treatment vs Vehicle', fontsize=12, fontweight='bold')
    ax.set_title('Genome-Wide Response Profile (All genes ranked by fold change)', 
                fontsize=14, fontweight='bold')
    ax.legend(loc='upper left', fontsize=11)
    ax.grid(True, alpha=0.3, axis='y')
    
    plt.tight_layout()
    plot_path = os.path.join(output_dirs['images'], '05_manhattan_plot.png')
    plt.savefig(plot_path, dpi=config['plotting']['dpi'], bbox_inches='tight')
    print("  ✓ Saved: 05_manhattan_plot.png")
    plt.close()
    
    # ====================================================================
    # VISUALIZATION - TOP HITS BAR PLOT
    # ====================================================================
    fig, axes = plt.subplots(1, 2, figsize=(16, 8))
    fig.suptitle('Top Response Genes', fontsize=16, fontweight='bold')
    
    top_n = config['plotting']['barplot']['top_hits_to_show']
    
    top_sens = sensitivity_hits.head(top_n).sort_values('log2FC_median')
    ax = axes[0]
    ax.barh(top_sens['Gene'], top_sens['log2FC_median'], 
           color=sens_color, edgecolor='navy')
    ax.set_xlabel('log2(FC): Treatment vs Vehicle', fontsize=11, fontweight='bold')
    ax.set_title(f'Top {top_n} {sensitivity_name} Genes\n(Depleted in treatment)', 
                fontsize=12, fontweight='bold')
    ax.axvline(0, color='black', linewidth=1)
    ax.grid(True, alpha=0.3, axis='x')
    
    top_res = resistance_hits.head(top_n).sort_values('log2FC_median', ascending=False)
    ax = axes[1]
    ax.barh(top_res['Gene'], top_res['log2FC_median'], 
           color=res_color, edgecolor='darkred')
    ax.set_xlabel('log2(FC): Treatment vs Vehicle', fontsize=11, fontweight='bold')
    ax.set_title(f'Top {top_n} {resistance_name} Genes\n(Enriched in treatment)', 
                fontsize=12, fontweight='bold')
    ax.axvline(0, color='black', linewidth=1)
    ax.grid(True, alpha=0.3, axis='x')
    
    plt.tight_layout()
    plot_path = os.path.join(output_dirs['images'], '06_top_hits_barplot.png')
    plt.savefig(plot_path, dpi=config['plotting']['dpi'], bbox_inches='tight')
    print("  ✓ Saved: 06_top_hits_barplot.png")
    plt.close()
    
    # ====================================================================
    # SAVE HIT GENE FILES
    # ====================================================================
    results_df_sorted = results_df.sort_values('log2FC_median', ascending=False)
    results_df_sorted.to_csv(os.path.join(output_dirs['tables'], 'hit_genes_ranked.csv'), 
                            index=False)
    print("  ✓ Saved: hit_genes_ranked.csv")
    
    sensitivity_hits.to_csv(os.path.join(output_dirs['tables'], 
                                        f'{sensitivity_name.lower().replace(" ", "_")}_hits.csv'), 
                           index=False)
    print(f"  ✓ Saved: {sensitivity_name.lower().replace(' ', '_')}_hits.csv")
    
    resistance_hits.to_csv(os.path.join(output_dirs['tables'], 
                                       f'{resistance_name.lower().replace(" ", "_")}_hits.csv'), 
                          index=False)
    print(f"  ✓ Saved: {resistance_name.lower().replace(' ', '_')}_hits.csv")
    
    # ====================================================================
    # SUMMARY & RECOMMENDATIONS
    # ====================================================================
    print("\n\n8. SUMMARY & RECOMMENDATIONS")
    print("-" * 80)
    
    print(f"\nAnalysis Summary:")
    print(f"  {sensitivity_name} genes identified: {len(sensitivity_hits)}")
    print(f"  {resistance_name} genes identified: {len(resistance_hits)}")
    print(f"  Total high-confidence hits: {len(sensitivity_hits) + len(resistance_hits)}")
    
    print(f"\nTop 3 {sensitivity_name.lower()} genes:")
    for idx, (_, row) in enumerate(sensitivity_hits.head(3).iterrows(), 1):
        print(f"  {idx}. {row['Gene']}: log2FC={row['log2FC_median']:.2f}, p={row['p_adjusted']:.2e}")
    
    print(f"\nTop 3 {resistance_name.lower()} genes:")
    for idx, (_, row) in enumerate(resistance_hits.head(3).iterrows(), 1):
        print(f"  {idx}. {row['Gene']}: log2FC={row['log2FC_median']:.2f}, p={row['p_adjusted']:.2e}")
    
    print(f"\nNext Steps:")
    print(f"  1. Review functional annotation (if functional_analysis.py runs)")
    print(f"  2. Validate top hits with independent methods (qPCR, Western blot)")
    print(f"  3. Check gene ontology enrichment for biological themes")
    print(f"  4. Consider follow-up experiments on high-confidence hits")
    
    # Close report
    analysis_report.close()
    sys.stdout = original_stdout
    
    print(f"\n✓ Analysis Report saved to: {analysis_report_path}")
    
    return results_df, sensitivity_hits, resistance_hits

# ============================================================================
# MAIN EXECUTION
# ============================================================================

def main():
    """Main execution function"""
    
    # Parse command-line arguments
    parser = argparse.ArgumentParser(description='CRISPR Screen Analysis Pipeline')
    parser.add_argument('--config', '-c', default='config.yaml', 
                       help='Path to configuration file (default: config.yaml)')
    args = parser.parse_args()
    
    # Load and validate configuration
    config = load_config(args.config)
    validate_config(config)
    
    print("\n" + "=" * 80)
    print("CRISPR SCREEN: COMPLETE ANALYSIS PIPELINE")
    print("=" * 80)
    print(f"\nProject: {config['project']['name']}")
    print(f"Cell Line: {config['project']['cell_line']}")
    print(f"Treatment: {config['project']['treatment']}")
    print(f"Start Time: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
    
    # Setup output directories
    output_dirs = setup_output_directories(config)
    print(f"Output directories created:")
    for folder_type, folder_path in output_dirs.items():
        print(f"  • {folder_type}: {folder_path}")
    
    # Load and validate data
    df, column_mapping = load_and_validate_data(config)
    
    print(f"\n✓ Data loaded successfully: {len(df)} guides, {df['Gene'].nunique()} genes")
    print(f"\nColumn mapping:")
    for internal, original in column_mapping.items():
        print(f"  {internal} ← {original}")
    
    # Preserve original stdout
    original_stdout = sys.__stdout__
    
    # Phase 1: Quality Control
    df = phase1_quality_control(df, config, output_dirs, original_stdout)
    
    # Phase 2 & 3: Hit Identification
    results_df, sensitivity_hits, resistance_hits = phase2_3_hit_identification(
        df, config, output_dirs, original_stdout
    )
    
    # Final summary
    print("\n" + "=" * 80)
    print("ANALYSIS COMPLETE")
    print("=" * 80)
    
    print(f"\n✓ All outputs saved to: {config['paths']['output_base_dir']}/")
    print(f"\nOutput structure:")
    print(f"  outputs/")
    print(f"  ├── reports/")
    print(f"  │   ├── QC_Report.txt")
    print(f"  │   └── analysis_summary.txt")
    print(f"  ├── images/")
    print(f"  │   ├── 01_read_distributions.png")
    print(f"  │   ├── 02_box_violin_plots.png")
    print(f"  │   ├── 03_correlation_scatter.png")
    print(f"  │   ├── 04_volcano_plot.png")
    print(f"  │   ├── 05_manhattan_plot.png")
    print(f"  │   └── 06_top_hits_barplot.png")
    print(f"  └── tables/")
    print(f"      ├── CRISPR_Data_with_LFC.csv")
    print(f"      ├── hit_genes_ranked.csv")
    print(f"      ├── drug_sensitivity_hits.csv")
    print(f"      └── drug_resistance_hits.csv")
    
    print(f"\nEnd Time: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print("=" * 80 + "\n")

if __name__ == '__main__':
    main()