"""
================================================================================
CRISPR SCREEN ANALYSIS PIPELINE - MAIN ENTRY POINT
================================================================================

Master script that orchestrates the complete CRISPR screen analysis workflow:
    1. Main analysis (QC + Hit identification)
    2. Functional enrichment analysis

USAGE:
    $ python run_pipeline.py                              # Uses config.yaml
    $ python run_pipeline.py --config config_custom.yaml  # Custom config
    $ python run_pipeline.py --config config/myscreen.yaml
    $ python run_pipeline.py --dry-run                    # Validate only

CONFIG SEARCH PATHS (in order):
    1. Specified path (--config flag)
    2. Current working directory
    3. Script directory (same folder as run_pipeline.py)
    4. Parent directory of script
    5. config/ subdirectory

AUTHOR:
    Alejandro Jiménez-González
    Date: 2025-12-15

================================================================================
"""

import sys
import os
import argparse
import yaml
import subprocess
import logging
from datetime import datetime
from pathlib import Path

# ============================================================================
# CONFIG FILE RESOLUTION
# ============================================================================

def find_config_file(config_filename='config.yaml'):
    """
    Find config file with smart path resolution.
    Returns absolute path if found, None otherwise.
    """
    
    # Define search paths in priority order
    search_paths = [
        config_filename,  # Explicit full path or filename in CWD
        os.path.join(os.getcwd(), config_filename),  # Current working directory
        os.path.join(os.path.dirname(__file__), config_filename),  # Script directory
        os.path.join(os.path.dirname(__file__), '..', config_filename),  # Parent of script
        os.path.join(os.path.dirname(__file__), 'config', config_filename),  # config/ subfolder
    ]
    
    for path in search_paths:
        abs_path = os.path.abspath(path)
        if os.path.exists(abs_path) and os.path.isfile(abs_path):
            return abs_path
    
    return None

def get_config_suggestions(config_filename='config.yaml'):
    """Get list of paths checked for error message"""
    search_paths = [
        config_filename,
        os.path.join(os.getcwd(), config_filename),
        os.path.join(os.path.dirname(__file__), config_filename),
        os.path.join(os.path.dirname(__file__), '..', config_filename),
        os.path.join(os.path.dirname(__file__), 'config', config_filename),
    ]
    return [os.path.abspath(p) for p in search_paths]

# ============================================================================
# LOGGING SETUP
# ============================================================================

def setup_logging(output_dir=None):
    """Configure logging to both console and file"""
    
    if output_dir is None:
        output_dir = os.getcwd()
    
    os.makedirs(output_dir, exist_ok=True)
    
    log_filename = f"pipeline_execution_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"
    log_path = os.path.join(output_dir, log_filename)
    
    # Create logger
    logger = logging.getLogger('CRISPR_Pipeline')
    logger.setLevel(logging.DEBUG)
    
    # Clear existing handlers
    logger.handlers = []
    
    # File handler
    file_handler = logging.FileHandler(log_path)
    file_handler.setLevel(logging.DEBUG)
    
    # Console handler
    console_handler = logging.StreamHandler(sys.stdout)
    console_handler.setLevel(logging.INFO)
    
    # Formatter
    formatter = logging.Formatter(
        '%(asctime)s - %(name)s - %(levelname)s - %(message)s',
        datefmt='%Y-%m-%d %H:%M:%S'
    )
    file_handler.setFormatter(formatter)
    console_handler.setFormatter(formatter)
    
    # Add handlers
    logger.addHandler(file_handler)
    logger.addHandler(console_handler)
    
    return logger, log_path

# ============================================================================
# CONFIGURATION VALIDATION
# ============================================================================

def validate_config_file(config_path):
    """Validate configuration file exists and is readable"""
    
    if not os.path.exists(config_path):
        print(f"✗ ERROR: Config file not found: {config_path}")
        return False
    
    if not os.path.isfile(config_path):
        print(f"✗ ERROR: Config path is not a file: {config_path}")
        return False
    
    try:
        with open(config_path, 'r') as f:
            config = yaml.safe_load(f)
        
        if not isinstance(config, dict):
            print(f"✗ ERROR: Config file is not valid YAML")
            return False
        
        # Check required sections
        required_sections = ['project', 'paths', 'columns', 'analysis']
        for section in required_sections:
            if section not in config:
                print(f"✗ ERROR: Missing required config section: {section}")
                return False
        
        return True
    
    except yaml.YAMLError as e:
        print(f"✗ ERROR: Invalid YAML syntax in config: {e}")
        return False
    except Exception as e:
        print(f"✗ ERROR: Could not read config file: {e}")
        return False

def validate_input_file(config_path):
    """Validate input data file specified in config exists"""
    
    try:
        with open(config_path, 'r') as f:
            config = yaml.safe_load(f)
        
        input_file = config['paths']['input_file']
        
        if not os.path.exists(input_file):
            print(f"✗ ERROR: Input file not found: {input_file}")
            return False
        
        if not os.path.isfile(input_file):
            print(f"✗ ERROR: Input path is not a file: {input_file}")
            return False
        
        # Check file is readable and has some data
        try:
            with open(input_file, 'r') as f:
                lines = f.readlines()
            
            if len(lines) < 2:
                print(f"✗ ERROR: Input file has no data (less than 2 lines)")
                return False
            
            return True
        
        except Exception as e:
            print(f"✗ ERROR: Could not read input file: {e}")
            return False
    
    except Exception as e:
        print(f"✗ ERROR: Could not validate input file: {e}")
        return False

def check_dependencies():
    """Check if required Python packages are installed"""
    
    required_packages = {
        'pandas': 'Data manipulation',
        'numpy': 'Numerical computing',
        'matplotlib': 'Plotting',
        'scipy': 'Scientific computing',
        'yaml': 'YAML parsing'
    }
    
    optional_packages = {
        'seaborn': 'Enhanced plotting',
        'networkx': 'Network analysis',
        'requests': 'HTTP requests',
        'gseapy': 'Functional enrichment'
    }
    
    missing_required = []
    missing_optional = []
    
    for package, description in required_packages.items():
        try:
            __import__(package)
        except ImportError:
            missing_required.append((package, description))
    
    for package, description in optional_packages.items():
        try:
            __import__(package)
        except ImportError:
            missing_optional.append((package, description))
    
    if missing_required:
        print("\n✗ MISSING REQUIRED PACKAGES:")
        for package, description in missing_required:
            print(f"    • {package}: {description}")
        print("\nInstall with: pip install -r requirements.txt")
        return False
    
    if missing_optional:
        print("\n⚠ WARNING: Missing optional packages (some features may not work):")
        for package, description in missing_optional:
            print(f"    • {package}: {description}")
        print("\nInstall with: pip install -r requirements.txt")
    
    return True

# ============================================================================
# SCRIPT EXECUTION
# ============================================================================

def run_main_analysis(config_path, logger):
    """Execute main analysis pipeline (QC + Hit identification)"""
    
    logger.info("=" * 80)
    logger.info("PHASE 1: MAIN ANALYSIS PIPELINE")
    logger.info("=" * 80)
    
    script_path = os.path.join(os.path.dirname(__file__), 'scripts', 'analysis.py')
    
    if not os.path.exists(script_path):
        logger.error(f"Main analysis script not found: {script_path}")
        return False
    
    logger.info(f"Executing: {script_path}")
    logger.info(f"Config: {config_path}")
    
    try:
        result = subprocess.run(
            [sys.executable, script_path, '--config', config_path],
            capture_output=False,
            text=True,
            timeout=3600  # 1 hour timeout
        )
        
        if result.returncode == 0:
            logger.info("✓ Main analysis completed successfully")
            return True
        else:
            logger.error(f"Main analysis failed with return code: {result.returncode}")
            return False
    
    except subprocess.TimeoutExpired:
        logger.error("Main analysis timed out (exceeded 1 hour)")
        return False
    except Exception as e:
        logger.error(f"Error running main analysis: {e}")
        return False

def run_functional_analysis(config_path, logger):
    """Execute functional enrichment analysis"""
    
    logger.info("\n" + "=" * 80)
    logger.info("PHASE 2: FUNCTIONAL ENRICHMENT ANALYSIS")
    logger.info("=" * 80)
    
    script_path = os.path.join(os.path.dirname(__file__), 'scripts', 'functional_analysis.py')
    
    if not os.path.exists(script_path):
        logger.error(f"Functional analysis script not found: {script_path}")
        return False
    
    logger.info(f"Executing: {script_path}")
    logger.info(f"Config: {config_path}")
    
    try:
        result = subprocess.run(
            [sys.executable, script_path, '--config', config_path],
            capture_output=False,
            text=True,
            timeout=1800  # 30 minute timeout
        )
        
        if result.returncode == 0:
            logger.info("✓ Functional analysis completed successfully")
            return True
        else:
            logger.error(f"Functional analysis failed with return code: {result.returncode}")
            return False
    
    except subprocess.TimeoutExpired:
        logger.error("Functional analysis timed out (exceeded 30 minutes)")
        return False
    except Exception as e:
        logger.error(f"Error running functional analysis: {e}")
        return False

# ============================================================================
# DRY RUN MODE
# ============================================================================

def dry_run(config_path, logger):
    """Perform validation checks without running analysis"""
    
    logger.info("\n" + "=" * 80)
    logger.info("DRY RUN MODE - VALIDATION ONLY")
    logger.info("=" * 80)
    
    logger.info(f"\nConfig file: {config_path}")
    logger.info("Checking configuration file...")
    if not validate_config_file(config_path):
        return False
    logger.info("✓ Config file valid")
    
    logger.info("\nChecking input file...")
    if not validate_input_file(config_path):
        return False
    logger.info("✓ Input file valid")
    
    logger.info("\nChecking dependencies...")
    if not check_dependencies():
        return False
    logger.info("✓ All dependencies available")
    
    # Load and display config
    try:
        with open(config_path, 'r') as f:
            config = yaml.safe_load(f)
        
        logger.info("\nProject Configuration:")
        logger.info(f"  Project: {config['project']['name']}")
        logger.info(f"  Cell Line: {config['project']['cell_line']}")
        logger.info(f"  Treatment: {config['project']['treatment']}")
        logger.info(f"  Input File: {config['paths']['input_file']}")
        logger.info(f"  Output Dir: {config['paths']['output_base_dir']}")
        
        logger.info("\nColumn Mapping:")
        cols = config['columns']
        logger.info(f"  Guide ID: {cols['guide_id']}")
        logger.info(f"  Gene: {cols['gene']}")
        logger.info(f"  Reference: {cols['conditions']['reference']}")
        logger.info(f"  Vehicle: {cols['conditions']['vehicle']}")
        logger.info(f"  Treatment: {cols['conditions']['treatment']}")
        
        logger.info("\nAnalysis Thresholds:")
        thresholds = config['analysis']['thresholds']
        logger.info(f"  Log2-FC: {thresholds['log2fc']}")
        logger.info(f"  Adjusted p-value: {thresholds['padj']}")
        logger.info(f"  Consistency: {thresholds['consistency']}")
        
        logger.info("\n✓ DRY RUN COMPLETE - All checks passed!")
        logger.info("  To run analysis, execute: python run_pipeline.py --config " + config_path)
        
        return True
    
    except Exception as e:
        logger.error(f"Error during dry run validation: {e}")
        return False

# ============================================================================
# MAIN EXECUTION
# ============================================================================

def main():
    """Main pipeline orchestration"""
    
    # Parse command-line arguments
    parser = argparse.ArgumentParser(
        description='CRISPR Screen Analysis Pipeline - Master Script',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python run_pipeline.py                                   # Uses config.yaml in root
  python run_pipeline.py --config custom_config.yaml      # Custom config in any folder
  python run_pipeline.py --config config/myscreen.yaml    # Config in subfolder
  python run_pipeline.py --skip-functional                # Skip enrichment only
  python run_pipeline.py --dry-run                        # Validate only
        """
    )
    
    parser.add_argument('--config', '-c', 
                       default='config.yaml',
                       help='Path to configuration file (default: config.yaml)')
    
    parser.add_argument('--skip-main',
                       action='store_true',
                       help='Skip main analysis pipeline')
    
    parser.add_argument('--skip-functional',
                       action='store_true',
                       help='Skip functional enrichment analysis')
    
    parser.add_argument('--dry-run',
                       action='store_true',
                       help='Validate configuration without running analysis')
    
    parser.add_argument('--verbose', '-v',
                       action='store_true',
                       help='Enable verbose logging')
    
    args = parser.parse_args()
    
    # Find config file
    print("\n" + "=" * 80)
    print("CRISPR SCREEN ANALYSIS PIPELINE")
    print("=" * 80)
    print(f"\nStart Time: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
    
    config_path = find_config_file(args.config)
    
    if config_path is None:
        print(f"✗ ERROR: Config file '{args.config}' not found!")
        print(f"\nSearched in:")
        for path in get_config_suggestions(args.config):
            print(f"  • {path}")
        print(f"\nUsage:")
        print(f"  python run_pipeline.py --config config.yaml")
        print(f"  python run_pipeline.py --config /path/to/config.yaml")
        print(f"  python run_pipeline.py --config config/myscreen.yaml")
        return 1
    
    print(f"✓ Found config: {config_path}\n")
    
    # Determine output base directory from config (for logging)
    try:
        with open(config_path, 'r') as f:
            config = yaml.safe_load(f)
        output_base_dir = config['paths']['output_base_dir']
        os.makedirs(output_base_dir, exist_ok=True)
    except:
        output_base_dir = os.getcwd()
    
    # Setup logging
    logger, log_path = setup_logging(output_base_dir)
    
    logger.info("=" * 80)
    logger.info("CRISPR SCREEN ANALYSIS PIPELINE - INITIALIZATION")
    logger.info("=" * 80)
    logger.info(f"\nStart Time: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    logger.info(f"Config File: {config_path}")
    
    # Check dependencies first
    logger.info("\nChecking dependencies...")
    if not check_dependencies():
        logger.error("Dependency check failed")
        print("\n✗ PIPELINE FAILED: Missing dependencies")
        return 1
    logger.info("✓ All required dependencies available")
    
    # Validate configuration
    logger.info("\nValidating configuration...")
    if not validate_config_file(config_path):
        logger.error("Configuration validation failed")
        print("\n✗ PIPELINE FAILED: Invalid configuration")
        return 1
    logger.info("✓ Configuration file valid")
    
    # Validate input file
    logger.info("Validating input file...")
    if not validate_input_file(config_path):
        logger.error("Input file validation failed")
        print("\n✗ PIPELINE FAILED: Invalid input file")
        return 1
    logger.info("✓ Input file valid")
    
    # Dry run mode
    if args.dry_run:
        logger.info("\nRunning in DRY RUN mode (validation only)")
        success = dry_run(config_path, logger)
        if success:
            print("\n✓ DRY RUN VALIDATION SUCCESSFUL")
            return 0
        else:
            print("\n✗ DRY RUN VALIDATION FAILED")
            return 1
    
    # Execute pipelines
    pipeline_success = True
    
    if not args.skip_main:
        logger.info("\n" + "=" * 80)
        logger.info("EXECUTING MAIN ANALYSIS PIPELINE")
        logger.info("=" * 80)
        
        if not run_main_analysis(config_path, logger):
            pipeline_success = False
            logger.error("Main analysis pipeline failed")
    else:
        logger.info("\n⊘ Skipping main analysis (--skip-main)")
    
    if not args.skip_functional:
        if pipeline_success or args.skip_main:
            logger.info("\n" + "=" * 80)
            logger.info("EXECUTING FUNCTIONAL ENRICHMENT ANALYSIS")
            logger.info("=" * 80)
            
            if not run_functional_analysis(config_path, logger):
                pipeline_success = False
                logger.error("Functional analysis pipeline failed")
        else:
            logger.warning("\nSkipping functional analysis due to main pipeline failure")
    else:
        logger.info("\n⊘ Skipping functional analysis (--skip-functional)")
    
    # Final summary
    logger.info("\n" + "=" * 80)
    logger.info("PIPELINE EXECUTION SUMMARY")
    logger.info("=" * 80)
    
    end_time = datetime.now().strftime('%Y-%m-%d %H:%M:%S')
    logger.info(f"End Time: {end_time}")
    logger.info(f"Log File: {log_path}")
    
    if pipeline_success:
        logger.info("\n✓ PIPELINE COMPLETED SUCCESSFULLY")
        print("\n" + "=" * 80)
        print("✓ PIPELINE COMPLETED SUCCESSFULLY")
        print("=" * 80)
        print(f"\nEnd Time: {end_time}")
        print(f"Log File: {log_path}\n")
        return 0
    else:
        logger.error("\n✗ PIPELINE COMPLETED WITH ERRORS")
        print("\n" + "=" * 80)
        print("✗ PIPELINE COMPLETED WITH ERRORS")
        print("=" * 80)
        print(f"\nEnd Time: {end_time}")
        print(f"Log File: {log_path}\n")
        return 1

if __name__ == '__main__':
    exit_code = main()
    sys.exit(exit_code)