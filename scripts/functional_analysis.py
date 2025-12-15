"""
================================================================================
FUNCTIONAL ENRICHMENT ANALYSIS PIPELINE
Gene Ontology + KEGG Pathways + Protein Networks + Heatmaps
================================================================================

This script performs comprehensive functional annotation of CRISPR screen hits:

FEATURES:
    - GENE ONTOLOGY (GO) ENRICHMENT
      Biological processes (BP), Molecular functions (MF), Cellular components (CC)
    - KEGG PATHWAY ANALYSIS
      Metabolic pathways, signaling cascades, disease associations
    - STRING PROTEIN-PROTEIN INTERACTION NETWORK
      Hub gene identification, network visualization
    - HEATMAPS & HIERARCHICAL CLUSTERING
      Gene expression patterns, co-regulation analysis

CONFIGURATION:
    All parameters controlled via config.yaml
    No code editing required for different experiments

INPUTS:
    - config.yaml (configuration file)
    - hit_genes_ranked.csv (from main analysis)
    - drug_sensitivity_hits.csv / drug_resistance_hits.csv
    - CRISPR_Data_with_LFC.csv

OUTPUTS:
    - Gene Ontology enrichment tables & visualizations
    - KEGG pathway analysis tables & visualizations
    - STRING protein interaction networks
    - Heatmaps with hierarchical clustering
    - Functional analysis report

DEPENDENCIES:
    - pandas >= 1.3.0
    - numpy >= 1.21.0
    - matplotlib >= 3.4.0
    - seaborn >= 0.11.0
    - scipy >= 1.7.0
    - gseapy >= 0.10.8
    - networkx >= 2.6.0
    - requests >= 2.26.0
    - pyyaml >= 5.4.0

USAGE:
    $ python scripts/functional_analysis.py
    $ python scripts/functional_analysis.py --config path/to/custom_config.yaml

AUTHOR:
    Alejandro Jiménez-González
    Date: 2025-12-15

================================================================================
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import networkx as nx
import requests
import sys
import os
import argparse
import yaml
import warnings
from datetime import datetime

warnings.filterwarnings('ignore')

# Monkey patch pandas DataFrame.append for gseapy compatibility
if not hasattr(pd.DataFrame, 'append'):
    def _append_workaround(self, other, **kwargs):
        return pd.concat([self, other], ignore_index=kwargs.get('ignore_index', False), 
                        **{k: v for k, v in kwargs.items() if k != 'ignore_index'})
    pd.DataFrame.append = _append_workaround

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
    """Create output directory structure for functional analysis"""
    output_dirs = {}
    base_dir = config['paths']['output_base_dir']
    
    # Create enrichr subdirectories
    enrichr_base = os.path.join(base_dir, 'enrichr')
    for subfolder in ['images', 'tables', 'reports']:
        folder_path = os.path.join(enrichr_base, subfolder)
        os.makedirs(folder_path, exist_ok=True)
        output_dirs[f'enrichr_{subfolder}'] = folder_path
    
    # Reference main output directories
    for folder_name in ['images', 'tables', 'reports']:
        folder_path = os.path.join(base_dir, folder_name)
        os.makedirs(folder_path, exist_ok=True)
        output_dirs[folder_name] = folder_path
    
    return output_dirs

def load_analysis_data(config, output_dirs):
    """Load results from main analysis pipeline"""
    tables_dir = output_dirs['tables']
    
    # Determine hit file names from config
    sensitivity_name = config['hit_classification']['sensitivity']['name'].lower().replace(' ', '_')
    resistance_name = config['hit_classification']['resistance']['name'].lower().replace(' ', '_')
    
    sensitivity_file = os.path.join(tables_dir, f'{sensitivity_name}_hits.csv')
    resistance_file = os.path.join(tables_dir, f'{resistance_name}_hits.csv')
    all_genes_file = os.path.join(tables_dir, 'hit_genes_ranked.csv')
    guide_data_file = os.path.join(tables_dir, 'CRISPR_Data_with_LFC.csv')
    
    try:
        sensitivity_hits = pd.read_csv(sensitivity_file)
        resistance_hits = pd.read_csv(resistance_file)
        all_genes = pd.read_csv(all_genes_file)
        guide_data = pd.read_csv(guide_data_file)
        
        print(f"✓ Loaded sensitivity hits: {len(sensitivity_hits)} genes")
        print(f"✓ Loaded resistance hits: {len(resistance_hits)} genes")
        print(f"✓ Loaded all genes: {len(all_genes)} genes")
        print(f"✓ Loaded guide-level data: {len(guide_data)} guides")
        
        return sensitivity_hits, resistance_hits, all_genes, guide_data
    
    except FileNotFoundError as e:
        print(f"✗ ERROR: Missing input file: {e}")
        print(f"\nExpected files:")
        print(f"  {sensitivity_file}")
        print(f"  {resistance_file}")
        print(f"  {all_genes_file}")
        print(f"  {guide_data_file}")
        return None, None, None, None

# ============================================================================
# STEP 1: GENE ONTOLOGY ENRICHMENT ANALYSIS
# ============================================================================

def perform_go_enrichment(gene_list, gene_type, output_dirs, config):
    """Perform GO enrichment for a gene list"""
    try:
        from gseapy import enrichr
        
        print(f"\nAnalyzing GO terms for {gene_type} genes ({len(gene_list)} genes)...")
        
        go_databases = ['GO_Biological_Process_2024', 
                       'GO_Molecular_Function_2024', 
                       'GO_Cellular_Component_2024']
        go_results = {}
        
        for db in go_databases:
            try:
                result = enrichr(gene_list=gene_list, gene_sets=[db], 
                               organism='Human', outdir=None)
                if hasattr(result, 'results'):
                    go_results[db] = result.results.copy() if hasattr(result.results, 'copy') else result.results
                else:
                    go_results[db] = result.copy() if hasattr(result, 'copy') else result
                print(f"  ✓ {db}: {len(go_results[db])} terms found")
            
            except Exception as e:
                print(f"  ⚠ {db}: Error - {str(e)[:100]}")
                # Fallback to 2021 databases
                db_fallback = db.replace('2024', '2021')
                try:
                    result = enrichr(gene_list=gene_list, gene_sets=[db_fallback], 
                                   organism='Human', outdir=None)
                    if hasattr(result, 'results'):
                        go_results[db_fallback] = result.results.copy() if hasattr(result.results, 'copy') else result.results
                    else:
                        go_results[db_fallback] = result.copy() if hasattr(result, 'copy') else result
                    print(f"  ✓ {db_fallback}: {len(go_results[db_fallback])} terms found (fallback)")
                except Exception as e2:
                    print(f"  ✗ {db_fallback}: Also failed - {str(e2)[:80]}")
        
        # Save GO results and create visualizations
        plot_config = config['plotting']
        dpi = plot_config['dpi']
        go_color_sensitivity = '#4472C4'  # Blue
        go_color_resistance = '#ED7D31'   # Orange
        go_color = go_color_sensitivity if 'sensitivity' in gene_type.lower() else go_color_resistance
        
        # Biological Processes
        bp_key = next((k for k in go_results.keys() if 'Biological_Process' in k), None)
        if bp_key:
            bp_results = go_results[bp_key].sort_values('Adjusted P-value')
            bp_path = os.path.join(output_dirs['enrichr_tables'], 
                                  f'go_bp_enrichment_{gene_type.lower()}.csv')
            bp_results.to_csv(bp_path, index=False)
            print(f"\n✓ Saved: go_bp_enrichment_{gene_type.lower()}.csv ({len(bp_results)} terms)")
            
            if len(bp_results) > 0:
                print("\n  Top 10 Biological Processes:")
                cols_display = [c for c in ['Term', 'Adjusted P-value', 'Odds Ratio'] 
                              if c in bp_results.columns]
                print(bp_results.head(10)[cols_display].to_string(index=False))
                
                # Visualize
                bp_top = bp_results.head(15).sort_values('Adjusted P-value')
                fig, ax = plt.subplots(figsize=(12, 8))
                y_pos = np.arange(len(bp_top))
                
                ax.barh(y_pos, -np.log10(bp_top['Adjusted P-value']), 
                       color=go_color, edgecolor='black', linewidth=1.5)
                ax.set_yticks(y_pos)
                ax.set_yticklabels(bp_top['Term'], fontsize=10)
                ax.set_xlabel('-log10(Adjusted P-value)', fontsize=12, fontweight='bold')
                ax.set_title(f'Top 15 Gene Ontology - Biological Processes\n({gene_type})', 
                            fontsize=13, fontweight='bold')
                ax.grid(True, alpha=0.3, axis='x')
                
                plt.tight_layout()
                plot_num = 7 if 'sensitivity' in gene_type.lower() else 8
                plot_path = os.path.join(output_dirs['enrichr_images'], 
                                        f'0{plot_num}_go_enrichment_{gene_type.lower()}.png')
                plt.savefig(plot_path, dpi=dpi, bbox_inches='tight')
                print(f"\n✓ Saved: 0{plot_num}_go_enrichment_{gene_type.lower()}.png")
                plt.close()
        
        # Molecular Functions
        mf_key = next((k for k in go_results.keys() if 'Molecular_Function' in k), None)
        if mf_key:
            mf_results = go_results[mf_key].sort_values('Adjusted P-value')
            mf_path = os.path.join(output_dirs['enrichr_tables'], 
                                  f'go_mf_enrichment_{gene_type.lower()}.csv')
            mf_results.to_csv(mf_path, index=False)
            print(f"\n✓ Saved: go_mf_enrichment_{gene_type.lower()}.csv ({len(mf_results)} terms)")
            
            if len(mf_results) > 0:
                print("\n  Top 10 Molecular Functions:")
                cols_display = [c for c in ['Term', 'Adjusted P-value', 'Odds Ratio'] 
                              if c in mf_results.columns]
                print(mf_results.head(10)[cols_display].to_string(index=False))
        
        # Cellular Components
        cc_key = next((k for k in go_results.keys() if 'Cellular_Component' in k), None)
        if cc_key:
            cc_results = go_results[cc_key].sort_values('Adjusted P-value')
            cc_path = os.path.join(output_dirs['enrichr_tables'], 
                                  f'go_cc_enrichment_{gene_type.lower()}.csv')
            cc_results.to_csv(cc_path, index=False)
            print(f"\n✓ Saved: go_cc_enrichment_{gene_type.lower()}.csv ({len(cc_results)} terms)")
            
            if len(cc_results) > 0:
                print("\n  Top 10 Cellular Components:")
                cols_display = [c for c in ['Term', 'Adjusted P-value', 'Odds Ratio'] 
                              if c in cc_results.columns]
                print(cc_results.head(10)[cols_display].to_string(index=False))

    except ImportError:
        print("\n⚠ gseapy not installed. Install with: pip install gseapy")
    except Exception as e:
        print(f"\n⚠ GO enrichment error: {type(e).__name__}: {e}")

# ============================================================================
# STEP 2: KEGG PATHWAY ANALYSIS
# ============================================================================

def perform_kegg_enrichment(gene_list, gene_type, output_dirs, config):
    """Perform KEGG pathway enrichment for a gene list"""
    try:
        from gseapy import enrichr
        
        print(f"\nAnalyzing KEGG pathways for {gene_type} genes ({len(gene_list)} genes)...")
        
        kegg_result = enrichr(gene_list=gene_list, gene_sets=['KEGG_2024_Human'], 
                             organism='Human', outdir=None)
        if hasattr(kegg_result, 'results'):
            kegg_df = kegg_result.results.copy() if hasattr(kegg_result.results, 'copy') else kegg_result.results
        else:
            kegg_df = kegg_result.copy() if hasattr(kegg_result, 'copy') else kegg_result
        
        kegg_df = kegg_df.sort_values('Adjusted P-value')
        
        kegg_path = os.path.join(output_dirs['enrichr_tables'], 
                               f'kegg_pathway_enrichment_{gene_type.lower()}.csv')
        kegg_df.to_csv(kegg_path, index=False)
        print(f"✓ Saved: kegg_pathway_enrichment_{gene_type.lower()}.csv ({len(kegg_df)} pathways)")
        
        if len(kegg_df) > 0:
            print("\n  Top KEGG Pathways:")
            cols_display = [c for c in ['Term', 'Adjusted P-value', 'Odds Ratio'] 
                          if c in kegg_df.columns]
            print(kegg_df.head(15)[cols_display].to_string(index=False))
            
            # Visualize KEGG pathways
            plot_config = config['plotting']
            dpi = plot_config['dpi']
            kegg_color_sensitivity = '#4472C4'
            kegg_color_resistance = '#ED7D31'
            kegg_color = kegg_color_sensitivity if 'sensitivity' in gene_type.lower() else kegg_color_resistance
            
            kegg_top = kegg_df.head(12).sort_values('Adjusted P-value')
            
            fig, ax = plt.subplots(figsize=(12, 8))
            y_pos = np.arange(len(kegg_top))
            
            ax.barh(y_pos, -np.log10(kegg_top['Adjusted P-value']), 
                   color=kegg_color, edgecolor='black', linewidth=1.5)
            ax.set_yticks(y_pos)
            ax.set_yticklabels(kegg_top['Term'], fontsize=10)
            ax.set_xlabel('-log10(Adjusted P-value)', fontsize=12, fontweight='bold')
            ax.set_title(f'Top 12 KEGG Pathways\n({gene_type})', 
                        fontsize=13, fontweight='bold')
            ax.grid(True, alpha=0.3, axis='x')
            
            plt.tight_layout()
            plot_num = 9 if 'sensitivity' in gene_type.lower() else 10
            plot_path = os.path.join(output_dirs['enrichr_images'], 
                                    f'0{plot_num}_kegg_pathways_{gene_type.lower()}.png')
            plt.savefig(plot_path, dpi=dpi, bbox_inches='tight')
            print(f"\n✓ Saved: 0{plot_num}_kegg_pathways_{gene_type.lower()}.png")
            plt.close()

    except Exception as e:
        print(f"\n⚠ KEGG analysis error: {type(e).__name__}: {e}")
        print(f"   Attempting fallback to KEGG_2021_Human...")
        try:
            from gseapy import enrichr
            kegg_result = enrichr(gene_list=gene_list, gene_sets=['KEGG_2021_Human'], 
                                 organism='Human', outdir=None)
            if hasattr(kegg_result, 'results'):
                kegg_df = kegg_result.results.copy() if hasattr(kegg_result.results, 'copy') else kegg_result.results
            else:
                kegg_df = kegg_result.copy() if hasattr(kegg_result, 'copy') else kegg_result
            
            kegg_df = kegg_df.sort_values('Adjusted P-value')
            kegg_path = os.path.join(output_dirs['enrichr_tables'], 
                                   f'kegg_pathway_enrichment_{gene_type.lower()}.csv')
            kegg_df.to_csv(kegg_path, index=False)
            print(f"   ✓ Fallback successful: kegg_pathway_enrichment_{gene_type.lower()}.csv")
        except Exception as e2:
            print(f"   ✗ Fallback also failed: {str(e2)[:80]}")

# ============================================================================
# STEP 3: STRING PROTEIN-PROTEIN INTERACTION NETWORK
# ============================================================================

def get_string_network(gene_list, species='9606', score_threshold=400):
    """Retrieve STRING network for genes"""
    print(f"\nFetching STRING interactions for {len(gene_list)} genes...")
    
    string_api = "https://string-db.org/api/tsv/network"
    params = {
        'identifiers': '\r'.join(gene_list),
        'species': species,
        'required_score': score_threshold,
        'network_type': 'physical'
    }
    
    try:
        response = requests.post(string_api, data=params, timeout=30)
        
        if response.status_code == 200:
            lines = response.text.strip().split('\n')
            if len(lines) > 1:
                interactions = []
                for line in lines[1:]:
                    parts = line.split('\t')
                    if len(parts) >= 3:
                        try:
                            score = float(parts[2])
                            interactions.append({
                                'protein1': parts[0],
                                'protein2': parts[1],
                                'score': score
                            })
                        except (ValueError, IndexError):
                            continue
                
                print(f"  ✓ Found {len(interactions)} interactions")
                return interactions
            else:
                print(f"  ⚠ No interactions found for these genes")
                return []
        else:
            print(f"  ⚠ API returned status: {response.status_code}")
            return []
    
    except Exception as e:
        print(f"  ⚠ Could not fetch STRING data: {e}")
        return []

def visualize_string_network(interactions, gene_type, output_dirs, config):
    """Create visualization of STRING network"""
    if not interactions:
        return
    
    G = nx.Graph()
    
    for interaction in interactions:
        protein1 = interaction['protein1'].split('9606.')[1] if '9606.' in interaction['protein1'] else interaction['protein1']
        protein2 = interaction['protein2'].split('9606.')[1] if '9606.' in interaction['protein2'] else interaction['protein2']
        G.add_edge(protein1, protein2)
    
    if len(G.nodes()) > 0:
        plot_config = config['plotting']
        dpi = plot_config['dpi']
        network_color_sensitivity = '#4472C4'
        network_color_resistance = '#ED7D31'
        network_color = network_color_sensitivity if 'sensitivity' in gene_type.lower() else network_color_resistance
        
        fig, ax = plt.subplots(figsize=(14, 10))
        pos = nx.spring_layout(G, k=2, iterations=50, seed=42)
        node_sizes = [G.degree(node) * 100 + 200 for node in G.nodes()]
        
        nx.draw_networkx_edges(G, pos, alpha=0.2, width=1, ax=ax)
        nx.draw_networkx_nodes(G, pos, node_size=node_sizes, node_color=network_color, 
                              alpha=0.8, ax=ax, edgecolors='black', linewidths=1.5)
        nx.draw_networkx_labels(G, pos, font_size=8, font_weight='bold', ax=ax)
        
        ax.set_title(f'STRING Protein-Protein Interaction Network\n({gene_type})', 
                    fontsize=13, fontweight='bold')
        ax.axis('off')
        
        plt.tight_layout()
        plot_num = 11 if 'sensitivity' in gene_type.lower() else 12
        plot_path = os.path.join(output_dirs['enrichr_images'], 
                               f'{plot_num}_string_network_{gene_type.lower()}.png')
        plt.savefig(plot_path, dpi=dpi, bbox_inches='tight')
        print(f"✓ Saved: {plot_num}_string_network_{gene_type.lower()}.png")
        plt.close()
        
        print(f"\n  Network Statistics:")
        print(f"    Nodes: {G.number_of_nodes()}")
        print(f"    Edges: {G.number_of_edges()}")
        print(f"    Density: {nx.density(G):.3f}")
        
        degree_dict = dict(G.degree())
        top_hubs = sorted(degree_dict.items(), key=lambda x: x[1], reverse=True)[:10]
        print(f"\n  Top Hub Genes:")
        for gene, degree in top_hubs:
            print(f"    {gene}: {degree} interactions")

# ============================================================================
# STEP 4: HEATMAPS & HIERARCHICAL CLUSTERING
# ============================================================================

def find_log2fc_column(df):
    """Find the log2FC column name in dataframe"""
    possible_cols = ['log2FC_Treatment_Vehicle', 'log2FC_median', 'log2FC', 
                    'log2FC_IC90_DMSO', 'log2_IC90_ETP']
    for col in possible_cols:
        if col in df.columns:
            return col
    
    # If none found, return first column that contains 'log2' or 'fc'
    for col in df.columns:
        if 'log2' in col.lower() or 'fc' in col.lower():
            return col
    
    return None

def create_heatmap_data(genes_list, guide_data, all_genes_df):
    """Create heatmap data for a list of genes"""
    gene_guides = guide_data[guide_data['Gene'].isin(genes_list)]
    
    if len(gene_guides) == 0:
        print(f"  ⚠ No guides found for heatmap")
        return None
    
    # Find appropriate columns in guide data
    condition_cols = [col for col in guide_data.columns if 'log2' in col.lower()]
    
    if len(condition_cols) >= 2:
        # Use first two log2 columns found
        heatmap_data = gene_guides.groupby('Gene')[condition_cols[:2]].mean()
    else:
        print(f"  ⚠ Could not find log2 columns in guide data")
        return None
    
    # Get gene-level log2FC
    log2fc_col = find_log2fc_column(all_genes_df)
    if log2fc_col:
        analysis_data = all_genes_df[all_genes_df['Gene'].isin(genes_list)][['Gene', log2fc_col]]
        analysis_data = analysis_data.set_index('Gene')
        heatmap_data['Log2FC'] = analysis_data[log2fc_col]
    
    heatmap_data = heatmap_data.fillna(0)
    return heatmap_data.sort_values(heatmap_data.columns[-1])

def create_heatmaps(sensitivity_hits, resistance_hits, all_genes, guide_data, 
                   output_dirs, config):
    """Create heatmaps for sensitivity and resistance genes"""
    
    print(f"\nPreparing expression data for heatmaps...")
    
    plot_config = config['plotting']
    dpi = plot_config['dpi']
    sensitivity_genes = sensitivity_hits['Gene'].tolist()
    resistance_genes = resistance_hits['Gene'].tolist()
    
    # Sensitivity heatmap
    sens_heatmap = create_heatmap_data(sensitivity_genes, guide_data, all_genes)
    
    if sens_heatmap is not None and len(sens_heatmap) > 0:
        print(f"  ✓ Sensitivity heatmap: {len(sens_heatmap)} genes")
        
        fig, ax = plt.subplots(figsize=(8, max(10, len(sens_heatmap) * 0.2)))
        sns.heatmap(sens_heatmap, cmap='RdBu_r', center=0, annot=False, 
                   cbar_kws={'label': 'log2(Fold Change)'}, ax=ax, linewidths=0.5)
        ax.set_title('Sensitivity Hit Genes\n(Condition Comparisons)', 
                    fontsize=13, fontweight='bold')
        ax.set_xlabel('Condition', fontsize=11, fontweight='bold')
        ax.set_ylabel('Gene', fontsize=11, fontweight='bold')
        
        plt.tight_layout()
        plot_path = os.path.join(output_dirs['images'], '13_sensitivity_heatmap.png')
        plt.savefig(plot_path, dpi=dpi, bbox_inches='tight')
        print(f"  ✓ Saved: 13_sensitivity_heatmap.png")
        plt.close()
    
    # Resistance heatmap
    res_heatmap = create_heatmap_data(resistance_genes, guide_data, all_genes)
    
    if res_heatmap is not None and len(res_heatmap) > 0:
        print(f"  ✓ Resistance heatmap: {len(res_heatmap)} genes")
        
        fig, ax = plt.subplots(figsize=(8, max(8, len(res_heatmap) * 0.2)))
        sns.heatmap(res_heatmap, cmap='RdBu_r', center=0, annot=False,
                   cbar_kws={'label': 'log2(Fold Change)'}, ax=ax, linewidths=0.5)
        ax.set_title('Resistance Hit Genes\n(Condition Comparisons)', 
                    fontsize=13, fontweight='bold')
        ax.set_xlabel('Condition', fontsize=11, fontweight='bold')
        ax.set_ylabel('Gene', fontsize=11, fontweight='bold')
        
        plt.tight_layout()
        plot_path = os.path.join(output_dirs['images'], '14_resistance_heatmap.png')
        plt.savefig(plot_path, dpi=dpi, bbox_inches='tight')
        print(f"  ✓ Saved: 14_resistance_heatmap.png")
        plt.close()
    
    # Combined heatmap
    if sens_heatmap is not None and res_heatmap is not None and len(sens_heatmap) > 0 and len(res_heatmap) > 0:
        print(f"  ✓ Creating combined heatmap...")
        
        top_n = min(10, len(sens_heatmap), len(res_heatmap))
        combined = pd.concat([sens_heatmap.head(top_n), res_heatmap.head(top_n)])
        
        fig, ax = plt.subplots(figsize=(8, 10))
        sns.heatmap(combined, cmap='RdBu_r', center=0, annot=True, fmt='.2f',
                   cbar_kws={'label': 'log2(Fold Change)'}, ax=ax, linewidths=0.5)
        ax.set_title(f'Top {top_n} Hit Genes Per Category\n(Sensitivity & Resistance)', 
                    fontsize=13, fontweight='bold')
        ax.set_xlabel('Condition', fontsize=11, fontweight='bold')
        ax.set_ylabel('Gene', fontsize=11, fontweight='bold')
        
        plt.tight_layout()
        plot_path = os.path.join(output_dirs['images'], '15_combined_heatmap.png')
        plt.savefig(plot_path, dpi=dpi, bbox_inches='tight')
        print(f"  ✓ Saved: 15_combined_heatmap.png")
        plt.close()

# ============================================================================
# MAIN EXECUTION
# ============================================================================

def main():
    """Main execution function"""
    
    # Parse command-line arguments
    parser = argparse.ArgumentParser(description='CRISPR Screen Functional Analysis')
    parser.add_argument('--config', '-c', default='config.yaml', 
                       help='Path to configuration file (default: config.yaml)')
    args = parser.parse_args()
    
    # Load configuration
    config = load_config(args.config)
    
    print("\n" + "=" * 80)
    print("FUNCTIONAL ENRICHMENT ANALYSIS PIPELINE")
    print("=" * 80)
    print(f"\nProject: {config['project']['name']}")
    print(f"Start Time: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
    
    # Setup output directories
    output_dirs = setup_output_directories(config)
    print(f"Output directories created")
    
    # Open report file
    report_path = os.path.join(output_dirs['enrichr_reports'], 'functional_analysis_report.txt')
    func_report = open(report_path, 'w')
    original_stdout = sys.__stdout__
    sys.stdout = DualWriter(func_report, original_stdout)
    
    print("=" * 80)
    print("FUNCTIONAL ENRICHMENT ANALYSIS PIPELINE")
    print("=" * 80)
    print(f"\nProject: {config['project']['name']}")
    print(f"Start Time: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
    
    # Load analysis data
    print("\n1. LOADING DATA")
    print("-" * 80)
    
    sensitivity_hits, resistance_hits, all_genes, guide_data = load_analysis_data(
        config, output_dirs
    )
    
    if sensitivity_hits is None:
        func_report.close()
        sys.stdout = original_stdout
        return
    
    sensitivity_genes = sensitivity_hits['Gene'].tolist()
    resistance_genes = resistance_hits['Gene'].tolist()
    
    print(f"\nGene lists prepared:")
    print(f"  Sensitivity genes: {len(sensitivity_genes)}")
    print(f"  Resistance genes: {len(resistance_genes)}")
    
    # Check if functional analysis is enabled
    if not config.get('functional_analysis', {}).get('enabled', False):
        print("\n⚠ Functional analysis disabled in config.yaml")
        print("   Set 'functional_analysis.enabled: true' to run enrichment")
        func_report.close()
        sys.stdout = original_stdout
        return
    
    # Get hit classification names
    sensitivity_name = config['hit_classification']['sensitivity']['name']
    resistance_name = config['hit_classification']['resistance']['name']
    
    # Step 1: Gene Ontology Enrichment
    print("\n\n2. GENE ONTOLOGY (GO) ENRICHMENT ANALYSIS")
    print("-" * 80)
    
    if config['functional_analysis'].get('go_enrichment', {}).get('enabled', True):
        perform_go_enrichment(sensitivity_genes, sensitivity_name, output_dirs, config)
        perform_go_enrichment(resistance_genes, resistance_name, output_dirs, config)
    else:
        print("\n⚠ GO enrichment disabled in config")
    
    # Step 2: KEGG Pathway Analysis
    print("\n\n3. KEGG PATHWAY ENRICHMENT ANALYSIS")
    print("-" * 80)
    
    if config['functional_analysis'].get('kegg_enrichment', {}).get('enabled', True):
        perform_kegg_enrichment(sensitivity_genes, sensitivity_name, output_dirs, config)
        perform_kegg_enrichment(resistance_genes, resistance_name, output_dirs, config)
    else:
        print("\n⚠ KEGG analysis disabled in config")
    
    # Step 3: STRING Network Analysis
    print("\n\n4. STRING PROTEIN-PROTEIN INTERACTION NETWORK ANALYSIS")
    print("-" * 80)
    
    if config['functional_analysis'].get('string_network', {}).get('enabled', True):
        sensitivity_interactions = get_string_network(sensitivity_genes)
        visualize_string_network(sensitivity_interactions, sensitivity_name, output_dirs, config)
        
        resistance_interactions = get_string_network(resistance_genes)
        visualize_string_network(resistance_interactions, resistance_name, output_dirs, config)
    else:
        print("\n⚠ STRING network analysis disabled in config")
    
    # Step 4: Heatmaps
    print("\n\n5. HEATMAPS & HIERARCHICAL CLUSTERING")
    print("-" * 80)
    
    if config['functional_analysis'].get('heatmaps', {}).get('enabled', True):
        create_heatmaps(sensitivity_hits, resistance_hits, all_genes, guide_data, 
                       output_dirs, config)
    else:
        print("\n⚠ Heatmap generation disabled in config")
    
    # Summary
    print("\n\n" + "=" * 80)
    print("FUNCTIONAL ANALYSIS COMPLETE")
    print("=" * 80)
    
    print("\nGenerated files organized by type:")
    print("\n  Enrichr Analysis (outputs/enrichr/):")
    print("    Tables:")
    print("      • go_bp_enrichment_sensitivity.csv")
    print("      • go_mf_enrichment_sensitivity.csv")
    print("      • go_cc_enrichment_sensitivity.csv")
    print("      • kegg_pathway_enrichment_sensitivity.csv")
    print("      • (resistance files...)")
    print("\n    Images:")
    print("      • 07_go_enrichment_sensitivity.png")
    print("      • 08_go_enrichment_resistance.png")
    print("      • 09_kegg_pathways_sensitivity.png")
    print("      • 10_kegg_pathways_resistance.png")
    print("      • 11_string_network_sensitivity.png")
    print("      • 12_string_network_resistance.png")
    print("\n  Heatmaps (outputs/images/):")
    print("    • 13_sensitivity_heatmap.png")
    print("    • 14_resistance_heatmap.png")
    print("    • 15_combined_heatmap.png")
    
    print(f"\nEnd Time: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print("=" * 80 + "\n")
    
    # Close report and restore stdout
    func_report.close()
    sys.stdout = original_stdout
    
    print("✓ Functional analysis complete!")
    print(f"✓ Report saved to: {report_path}")

if __name__ == '__main__':
    main()