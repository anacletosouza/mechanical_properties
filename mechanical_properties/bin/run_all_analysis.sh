#!/bin/bash
#===============================================================================
# Mechanical Properties Analysis Pipeline
# 
# Executes all analysis modules on MD trajectories:
#   1. RMSD Analysis
#   2. RMSF Analysis  
#   3. DCCM Analysis
#   4. PCA/FEL Analysis
#   5. Rotational Properties Analysis
#   6. Vector Angle Analysis (if selections provided)
#
# Usage:
#   ./run_all_analysis.sh --tpr_files file.tpr --xtc_files file.xtc
#===============================================================================

set -e  # Exit on error

#===============================================================================
# DEFAULT CONFIGURATIONS (all optional, can be overridden)
#===============================================================================

# Default parameters for each module
DEFAULT_START_TIME_PS=10000
DEFAULT_END_TIME_PS=500000
DEFAULT_TEMPERATURE=310
DEFAULT_PCA_BINS=50
DEFAULT_DCCM_THRESHOLD=0.7
DEFAULT_TOP_CORRELATIONS=100
DEFAULT_DF_ROT=6  # Default: 3 DOF (scaling factor 6)

# Default residue selections (user must provide these)
CHAIN_LENGTHS=""
RESIDUE_SELECTION=""
START_NUMBER_RES=""

# Vector analysis specific (optional)
CHAINS_VECTOR_V1=""
CHAINS_VECTOR_V2=""
PIVOT_V1=""
PIVOT_V2=""
COMPLEMENT_THETA=false

# Output base directory
BASE_OUTPUT_DIR="mechanical_properties_analysis"
TIMESTAMP=$(date +"%Y%m%d_%H%M%S")

#===============================================================================
# HELPER FUNCTIONS
#===============================================================================

print_usage() {
    cat << EOF
Usage: $0 --tpr_files FILE.tpr --xtc_files FILE.xtc [OPTIONS]

REQUIRED:
    --tpr_files FILE.tpr          GROMACS topology file
    --xtc_files FILE.xtc          GROMACS trajectory file
    --chain_lengths STR           Chain lengths (e.g., "fix=A:1273,B:1273,C:1273")
    --residue_selection STR       Per-chain domains (e.g., "A:RBD=319:541,NTD=13:303;B:FP=788:806")
    --start_number_res STR        Start numbers for PyMOL (e.g., "fix=A:1,B:34,C:1")

OPTIONS:
    --start_time_ps NUM           Start time for analysis (default: ${DEFAULT_START_TIME_PS})
    --end_time_ps NUM             End time for analysis (default: ${DEFAULT_END_TIME_PS})
    --temperature NUM             Temperature in K for FEL (default: ${DEFAULT_TEMPERATURE})
    --pca_bins NUM                Bins for PCA histogram (default: ${DEFAULT_PCA_BINS})
    --dccm_threshold NUM          Correlation threshold (default: ${DEFAULT_DCCM_THRESHOLD})
    --top_correlations NUM        Top N correlations to show (default: ${DEFAULT_TOP_CORRELATIONS})
    --df_rot NUM                  Degrees of freedom for rotational diffusion (1, 2, or 3)
                                  Default 6 refers to scaling factor (2, 4, or 6 respectively)
                                  ⟨θ²⟩ = 2·D_rot·t (1 DOF, df_rot=1)
                                  ⟨θ²⟩ = 4·D_rot·t (2 DOF, df_rot=2)
                                  ⟨θ²⟩ = 6·D_rot·t (3 DOF, df_rot=3)
    
    --chains_vector_v1 STR        Chain:residue for vector v1 (e.g., "A:319:541,B:319:541")
    --chains_vector_v2 STR        Chain:residue for vector v2 (e.g., "A:819:900,B:900:1541")
    --pivot_v1 STR                Pivot for v1 (e.g., "A:319,B:320")
    --pivot_v2 STR                Pivot for v2 (e.g., "A:820,B:834")
    --complement_theta             Use 180 - theta as angle
    
    --output_dir DIR              Base output directory (default: ${BASE_OUTPUT_DIR}_${TIMESTAMP})
    --skip_rmsd                    Skip RMSD analysis
    --skip_rmsf                    Skip RMSF analysis
    --skip_dccm                    Skip DCCM analysis
    --skip_pca                     Skip PCA analysis
    --skip_rotation                Skip rotational properties analysis
    --skip_angle                   Skip vector angle analysis
    --no_pymol                     Disable PyMOL display for DCCM
    --help, -h                     Show this help message

EXAMPLES:
    # Basic usage with all defaults
    $0 --tpr_files sim.tpr --xtc_files sim.xtc \\
       --chain_lengths "fix=A:1273,B:1273,C:1273" \\
       --residue_selection "A:RBD=319:541,NTD=13:303" \\
       --start_number_res "fix=A:1,B:34,C:1"
    
    # With rotational analysis using 1 DOF (⟨θ²⟩ = 2·D_rot·t)
    $0 --tpr_files sim.tpr --xtc_files sim.xtc \\
       --chain_lengths "fix=A:1273" \\
       --residue_selection "A:RBD=319:541" \\
       --start_number_res "fix=A:1" \\
       --df_rot 1
    
    # With vector angle analysis
    $0 --tpr_files sim.tpr --xtc_files sim.xtc \\
       --chain_lengths "fix=A:1273,B:1273,C:1273" \\
       --residue_selection "A:RBD=319:541" \\
       --start_number_res "fix=A:1" \\
       --chains_vector_v1 "A:319:541" \\
       --chains_vector_v2 "A:788:806"
    
    # Skip heavy analyses
    $0 --tpr_files sim.tpr --xtc_files sim.xtc \\
       --chain_lengths "fix=A:1273,B:1273,C:1273" \\
       --residue_selection "A:RBD=319:541" \\
       --start_number_res "fix=A:1" \\
       --skip_dccm --skip_pca
EOF
}

log_message() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"
}

log_error() {
    echo "[ERROR] $1" >&2
}

check_dependencies() {
    local missing_deps=()
    
    for cmd in python3; do
        if ! command -v $cmd &> /dev/null; then
            missing_deps+=($cmd)
        fi
    done
    
    if [ ${#missing_deps[@]} -ne 0 ]; then
        log_error "Missing dependencies: ${missing_deps[*]}"
        log_error "Please install: pip install numpy pandas matplotlib scikit-learn scipy MDAnalysis tqdm"
        exit 1
    fi
    
    log_message "All dependencies found"
}

get_script_dir() {
    local script_path="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
    echo "$(dirname "$script_path")"
}

#===============================================================================
# PARSE COMMAND LINE ARGUMENTS
#===============================================================================

# Parse long options
TEMP=$(getopt -o h --long tpr_files:,xtc_files:,chain_lengths:,residue_selection:,start_number_res:,start_time_ps:,end_time_ps:,temperature:,pca_bins:,dccm_threshold:,top_correlations:,df_rot:,chains_vector_v1:,chains_vector_v2:,pivot_v1:,pivot_v2:,complement_theta,output_dir:,skip_rmsd,skip_rmsf,skip_dccm,skip_pca,skip_rotation,skip_angle,no_pymol,help -n "$0" -- "$@")

if [ $? -ne 0 ]; then
    print_usage
    exit 1
fi

eval set -- "$TEMP"

# Parse arguments
while true; do
    case "$1" in
        --tpr_files)
            TPR_FILES="$2"
            shift 2
            ;;
        --xtc_files)
            XTC_FILES="$2"
            shift 2
            ;;
        --chain_lengths)
            CHAIN_LENGTHS="$2"
            shift 2
            ;;
        --residue_selection)
            RESIDUE_SELECTION="$2"
            shift 2
            ;;
        --start_number_res)
            START_NUMBER_RES="$2"
            shift 2
            ;;
        --start_time_ps)
            START_TIME_PS="$2"
            shift 2
            ;;
        --end_time_ps)
            END_TIME_PS="$2"
            shift 2
            ;;
        --temperature)
            TEMPERATURE="$2"
            shift 2
            ;;
        --pca_bins)
            PCA_BINS="$2"
            shift 2
            ;;
        --dccm_threshold)
            DCCM_THRESHOLD="$2"
            shift 2
            ;;
        --top_correlations)
            TOP_CORRELATIONS="$2"
            shift 2
            ;;
        --df_rot)
            DF_ROT="$2"
            shift 2
            ;;
        --chains_vector_v1)
            CHAINS_VECTOR_V1="$2"
            shift 2
            ;;
        --chains_vector_v2)
            CHAINS_VECTOR_V2="$2"
            shift 2
            ;;
        --pivot_v1)
            PIVOT_V1="$2"
            shift 2
            ;;
        --pivot_v2)
            PIVOT_V2="$2"
            shift 2
            ;;
        --complement_theta)
            COMPLEMENT_THETA=true
            shift
            ;;
        --output_dir)
            BASE_OUTPUT_DIR="$2"
            shift 2
            ;;
        --skip_rmsd)
            SKIP_RMSD=true
            shift
            ;;
        --skip_rmsf)
            SKIP_RMSF=true
            shift
            ;;
        --skip_dccm)
            SKIP_DCCM=true
            shift
            ;;
        --skip_pca)
            SKIP_PCA=true
            shift
            ;;
        --skip_rotation)
            SKIP_ROTATION=true
            shift
            ;;
        --skip_angle)
            SKIP_ANGLE=true
            shift
            ;;
        --no_pymol)
            NO_PYMOL="--no_display_pymol"
            shift
            ;;
        -h|--help)
            print_usage
            exit 0
            ;;
        --)
            shift
            break
            ;;
        *)
            log_error "Unknown option: $1"
            print_usage
            exit 1
            ;;
    esac
done

#===============================================================================
# VALIDATE REQUIRED PARAMETERS
#===============================================================================

if [ -z "$TPR_FILES" ] || [ -z "$XTC_FILES" ]; then
    log_error "--tpr_files and --xtc_files are required"
    print_usage
    exit 1
fi

if [ -n "$RESIDUE_SELECTION" ] && [ -z "$CHAIN_LENGTHS" ]; then
    log_error "--chain_lengths is required when --residue_selection is provided"
    exit 1
fi

if [ -n "$RESIDUE_SELECTION" ] && [ -z "$START_NUMBER_RES" ]; then
    log_error "--start_number_res is required when --residue_selection is provided"
    exit 1
fi

# Set defaults for optional parameters
START_TIME_PS=${START_TIME_PS:-$DEFAULT_START_TIME_PS}
END_TIME_PS=${END_TIME_PS:-$DEFAULT_END_TIME_PS}
TEMPERATURE=${TEMPERATURE:-$DEFAULT_TEMPERATURE}
PCA_BINS=${PCA_BINS:-$DEFAULT_PCA_BINS}
DCCM_THRESHOLD=${DCCM_THRESHOLD:-$DEFAULT_DCCM_THRESHOLD}
TOP_CORRELATIONS=${TOP_CORRELATIONS:-$DEFAULT_TOP_CORRELATIONS}
DF_ROT=${DF_ROT:-$DEFAULT_DF_ROT}

# Validate df_rot
if [[ ! "$DF_ROT" =~ ^[1-3]$ ]]; then
    log_error "df_rot must be 1, 2, or 3. Got: $DF_ROT"
    exit 1
fi

# Create timestamped output directory if not specified
if [[ "$BASE_OUTPUT_DIR" == "mechanical_properties_analysis" ]]; then
    BASE_OUTPUT_DIR="${BASE_OUTPUT_DIR}_${TIMESTAMP}"
fi

#===============================================================================
# CREATE OUTPUT STRUCTURE
#===============================================================================

log_message "=========================================="
log_message "Mechanical Properties Analysis Pipeline"
log_message "=========================================="
log_message "Output directory: $BASE_OUTPUT_DIR"
log_message "Start time: ${START_TIME_PS} ps"
log_message "End time: ${END_TIME_PS} ps"
log_message "Temperature: ${TEMPERATURE} K"
log_message "Rotational DOF: ${DF_ROT} (⟨θ²⟩ = $((2*DF_ROT))·D_rot·t)"
log_message ""

# Create analysis directories
declare -A ANALYSIS_DIRS=(
    [rmsd]="${BASE_OUTPUT_DIR}/01_rmsd"
    [rmsf]="${BASE_OUTPUT_DIR}/02_rmsf"
    [dccm]="${BASE_OUTPUT_DIR}/03_dccm"
    [pca]="${BASE_OUTPUT_DIR}/04_pca_fel"
    [rotation]="${BASE_OUTPUT_DIR}/05_rotational"
    [angle]="${BASE_OUTPUT_DIR}/06_vector_angle"
)

for dir in "${ANALYSIS_DIRS[@]}"; do
    mkdir -p "$dir"
done

# Create summary directory
SUMMARY_DIR="${BASE_OUTPUT_DIR}/00_summary"
mkdir -p "$SUMMARY_DIR"

#===============================================================================
# FIND SCRIPT PATHS
#===============================================================================

SCRIPT_DIR=$(get_script_dir)
SCRIPTS_DIR="${SCRIPT_DIR}/mechanical_properties/scripts"

if [ ! -d "$SCRIPTS_DIR" ]; then
    # Try alternative location
    SCRIPTS_DIR="${SCRIPT_DIR}/scripts"
fi

if [ ! -d "$SCRIPTS_DIR" ]; then
    log_error "Could not find scripts directory"
    exit 1
fi

log_message "Using scripts from: $SCRIPTS_DIR"

#===============================================================================
# FUNCTION TO RUN EACH MODULE
#===============================================================================

run_rmsd_analysis() {
    log_message ""
    log_message "=========================================="
    log_message "1. Running RMSD Analysis"
    log_message "=========================================="
    
    local output_dir="${ANALYSIS_DIRS[rmsd]}"
    
    if [ -z "$RESIDUE_SELECTION" ]; then
        log_message "Skipping RMSD: No residue selection provided"
        return 0
    fi
    
    local cmd="python3 ${SCRIPTS_DIR}/rmsd_analysis.py"
    cmd="$cmd --tpr_files $TPR_FILES"
    cmd="$cmd --xtc_files $XTC_FILES"
    cmd="$cmd --input_len_chain \"$CHAIN_LENGTHS\""
    cmd="$cmd --residue_selection \"$RESIDUE_SELECTION\""
    cmd="$cmd --start_time_ps $START_TIME_PS"
    cmd="$cmd --output \"$output_dir\""
    
    log_message "Command: $cmd"
    eval $cmd
    
    if [ $? -eq 0 ]; then
        log_message "RMSD analysis completed successfully"
        # Copy summary files to main summary directory
        cp "${output_dir}/TSV/"*.tsv "$SUMMARY_DIR/" 2>/dev/null || true
    else
        log_error "RMSD analysis failed"
        return 1
    fi
}

run_rmsf_analysis() {
    log_message ""
    log_message "=========================================="
    log_message "2. Running RMSF Analysis"
    log_message "=========================================="
    
    local output_dir="${ANALYSIS_DIRS[rmsf]}"
    
    if [ -z "$RESIDUE_SELECTION" ]; then
        log_message "Skipping RMSF: No residue selection provided"
        return 0
    fi
    
    local cmd="python3 ${SCRIPTS_DIR}/rmsf.py"
    cmd="$cmd --tpr_files $TPR_FILES"
    cmd="$cmd --xtc_files $XTC_FILES"
    cmd="$cmd --input_len_chain \"$CHAIN_LENGTHS\""
    cmd="$cmd --residue_selection \"$RESIDUE_SELECTION\""
    cmd="$cmd --start_time_ps $START_TIME_PS"
    cmd="$cmd --output \"$output_dir\""
    
    log_message "Command: $cmd"
    eval $cmd
    
    if [ $? -eq 0 ]; then
        log_message "RMSF analysis completed successfully"
        cp "${output_dir}/TSV/"*.tsv "$SUMMARY_DIR/" 2>/dev/null || true
    else
        log_error "RMSF analysis failed"
        return 1
    fi
}

run_dccm_analysis() {
    log_message ""
    log_message "=========================================="
    log_message "3. Running DCCM Analysis"
    log_message "=========================================="
    
    local output_dir="${ANALYSIS_DIRS[dccm]}"
    
    if [ -z "$RESIDUE_SELECTION" ]; then
        log_message "Skipping DCCM: No residue selection provided"
        return 0
    fi
    
    local cmd="python3 ${SCRIPTS_DIR}/dccm.py"
    cmd="$cmd --tpr_files $TPR_FILES"
    cmd="$cmd --xtc_files $XTC_FILES"
    cmd="$cmd --input_len_chain \"$CHAIN_LENGTHS\""
    cmd="$cmd --start_number_res \"$START_NUMBER_RES\""
    cmd="$cmd --residue_selection \"$RESIDUE_SELECTION\""
    cmd="$cmd --start_time_ps $START_TIME_PS"
    cmd="$cmd --end_time_ps $END_TIME_PS"
    cmd="$cmd --pymol_threshold $DCCM_THRESHOLD"
    cmd="$cmd --top_projected_corr_max $TOP_CORRELATIONS"
    cmd="$cmd --output \"$output_dir\""
    cmd="$cmd $NO_PYMOL"
    
    log_message "Command: $cmd"
    eval $cmd
    
    if [ $? -eq 0 ]; then
        log_message "DCCM analysis completed successfully"
        cp "${output_dir}/TSV/"*.tsv "$SUMMARY_DIR/" 2>/dev/null || true
    else
        log_error "DCCM analysis failed"
        return 1
    fi
}

run_pca_analysis() {
    log_message ""
    log_message "=========================================="
    log_message "4. Running PCA/FEL Analysis"
    log_message "=========================================="
    
    local output_dir="${ANALYSIS_DIRS[pca]}"
    
    if [ -z "$RESIDUE_SELECTION" ]; then
        log_message "Skipping PCA: No residue selection provided"
        return 0
    fi
    
    local cmd="python3 ${SCRIPTS_DIR}/pca_fel.py"
    cmd="$cmd --tpr_files $TPR_FILES"
    cmd="$cmd --xtc_files $XTC_FILES"
    cmd="$cmd --input_len_chain \"$CHAIN_LENGTHS\""
    cmd="$cmd --residue_selection \"$RESIDUE_SELECTION\""
    cmd="$cmd --start_time_ps $START_TIME_PS"
    cmd="$cmd --temperature $TEMPERATURE"
    cmd="$cmd --bins $PCA_BINS"
    cmd="$cmd --output \"$output_dir\""
    
    log_message "Command: $cmd"
    eval $cmd
    
    if [ $? -eq 0 ]; then
        log_message "PCA analysis completed successfully"
        cp "${output_dir}/TSV/"*.tsv "$SUMMARY_DIR/" 2>/dev/null || true
    else
        log_error "PCA analysis failed"
        return 1
    fi
}

run_rotational_analysis() {
    log_message ""
    log_message "=========================================="
    log_message "5. Running Rotational Properties Analysis"
    log_message "=========================================="
    
    local output_dir="${ANALYSIS_DIRS[rotation]}"
    
    # Map df_rot to description
    if [ "$DF_ROT" -eq 1 ]; then
        local dof_desc="1 DOF: ⟨θ²⟩ = 2·D_rot·t"
    elif [ "$DF_ROT" -eq 2 ]; then
        local dof_desc="2 DOF: ⟨θ²⟩ = 4·D_rot·t"
    else
        local dof_desc="3 DOF: ⟨θ²⟩ = 6·D_rot·t"
    fi
    
    log_message "Using rotational diffusion model: $dof_desc"
    
    # Use o script correto - primeiro tenta rotational_analysis.py, depois rotational_properties.py
    local script_path=""
    
    # Try the new script name first
    if [ -f "${SCRIPTS_DIR}/rotational_analysis.py" ]; then
        script_path="${SCRIPTS_DIR}/rotational_analysis.py"
        log_message "Using script: rotational_analysis.py"
    elif [ -f "${SCRIPTS_DIR}/rotational_properties.py" ]; then
        script_path="${SCRIPTS_DIR}/rotational_properties.py"
        log_message "Using script: rotational_properties.py"
    else
        log_error "Could not find rotational analysis script (rotational_analysis.py or rotational_properties.py)"
        return 1
    fi
    
    local cmd="python3 $script_path"
    cmd="$cmd --tpr_files $TPR_FILES"
    cmd="$cmd --xtc_files $XTC_FILES"
    cmd="$cmd --start_time_ps $START_TIME_PS"
    cmd="$cmd --end_time_ps $END_TIME_PS"
    cmd="$cmd --df_rot $DF_ROT"
    cmd="$cmd --output_dir \"$output_dir\""
    
    log_message "Command: $cmd"
    eval $cmd
    
    if [ $? -eq 0 ]; then
        log_message "Rotational analysis completed successfully"
        cp "${output_dir}/TSV/"*.tsv "$SUMMARY_DIR/" 2>/dev/null || true
    else
        log_error "Rotational analysis failed"
        return 1
    fi
}

run_vector_angle_analysis() {
    log_message ""
    log_message "=========================================="
    log_message "6. Running Vector Angle Analysis"
    log_message "=========================================="
    
    local output_dir="${ANALYSIS_DIRS[angle]}"
    
    if [ -z "$CHAINS_VECTOR_V1" ] || [ -z "$CHAINS_VECTOR_V2" ]; then
        log_message "Skipping vector angle analysis: No vector selections provided"
        log_message "  Use --chains_vector_v1 and --chains_vector_v2 to enable"
        return 0
    fi
    
    local cmd="python3 ${SCRIPTS_DIR}/v1_v2_angles.py"
    cmd="$cmd --tpr_files $TPR_FILES"
    cmd="$cmd --xtc_files $XTC_FILES"
    cmd="$cmd --time_start_ps $START_TIME_PS"
    cmd="$cmd --time_end_ps $END_TIME_PS"
    cmd="$cmd --chains_vector_v1 \"$CHAINS_VECTOR_V1\""
    cmd="$cmd --chains_vector_v2 \"$CHAINS_VECTOR_V2\""
    
    if [ -n "$PIVOT_V1" ]; then
        cmd="$cmd --pivot_v1 \"$PIVOT_V1\""
    fi
    if [ -n "$PIVOT_V2" ]; then
        cmd="$cmd --pivot_v2 \"$PIVOT_V2\""
    fi
    if [ "$COMPLEMENT_THETA" = true ]; then
        cmd="$cmd --complement_theta"
    fi
    
    cmd="$cmd --output_dir \"$output_dir\""
    
    log_message "Command: $cmd"
    eval $cmd
    
    if [ $? -eq 0 ]; then
        log_message "Vector angle analysis completed successfully"
        cp "${output_dir}/TSV/"*.tsv "$SUMMARY_DIR/" 2>/dev/null || true
    else
        log_error "Vector angle analysis failed"
        return 1
    fi
}

#===============================================================================
# GENERATE SUMMARY REPORT
#===============================================================================

generate_summary_report() {
    local report_file="$SUMMARY_DIR/analysis_summary.txt"
    
    # Map df_rot to description
    if [ "$DF_ROT" -eq 1 ]; then
        local dof_desc="1 DOF: ⟨θ²⟩ = 2·D_rot·t"
    elif [ "$DF_ROT" -eq 2 ]; then
        local dof_desc="2 DOF: ⟨θ²⟩ = 4·D_rot·t"
    else
        local dof_desc="3 DOF: ⟨θ²⟩ = 6·D_rot·t"
    fi
    
    cat > "$report_file" << EOF
================================================================================
MECHANICAL PROPERTIES ANALYSIS SUMMARY
================================================================================

Analysis Date: $(date)
Output Directory: $BASE_OUTPUT_DIR

INPUT PARAMETERS
================================================================================
TPR Files: $TPR_FILES
XTC Files: $XTC_FILES
Time Range: $START_TIME_PS - $END_TIME_PS ps
Temperature: $TEMPERATURE K
Rotational Diffusion Model: $dof_desc (df_rot=$DF_ROT)

CHAIN CONFIGURATION
================================================================================
Chain Lengths: $CHAIN_LENGTHS
Start Numbers: $START_NUMBER_RES

MODULE STATUS
================================================================================
EOF

    # Add module status
    [ -z "$SKIP_RMSD" ] && [ -n "$RESIDUE_SELECTION" ] && echo "RMSD Analysis: COMPLETED" >> "$report_file" || echo "RMSD Analysis: SKIPPED" >> "$report_file"
    [ -z "$SKIP_RMSF" ] && [ -n "$RESIDUE_SELECTION" ] && echo "RMSF Analysis: COMPLETED" >> "$report_file" || echo "RMSF Analysis: SKIPPED" >> "$report_file"
    [ -z "$SKIP_DCCM" ] && [ -n "$RESIDUE_SELECTION" ] && echo "DCCM Analysis: COMPLETED" >> "$report_file" || echo "DCCM Analysis: SKIPPED" >> "$report_file"
    [ -z "$SKIP_PCA" ] && [ -n "$RESIDUE_SELECTION" ] && echo "PCA/FEL Analysis: COMPLETED" >> "$report_file" || echo "PCA/FEL Analysis: SKIPPED" >> "$report_file"
    [ -z "$SKIP_ROTATION" ] && echo "Rotational Analysis: COMPLETED ($dof_desc)" >> "$report_file" || echo "Rotational Analysis: SKIPPED" >> "$report_file"
    [ -z "$SKIP_ANGLE" ] && [ -n "$CHAINS_VECTOR_V1" ] && echo "Vector Angle Analysis: COMPLETED" >> "$report_file" || echo "Vector Angle Analysis: SKIPPED" >> "$report_file"
    
    cat >> "$report_file" << EOF

OUTPUT DIRECTORIES
================================================================================
$BASE_OUTPUT_DIR/
├── 00_summary/          # This summary and merged results
├── 01_rmsd/             # RMSD analysis results
│   ├── TSV/             # Tab-separated values
│   ├── FIGURES/         # Plots (PNG, SVG)
│   └── report.txt       # Analysis report
├── 02_rmsf/             # RMSF analysis results
├── 03_dccm/             # DCCM results
├── 04_pca_fel/          # PCA/FEL results
├── 05_rotational/       # Rotational properties
└── 06_vector_angle/     # Vector angle results (if run)

VIEWING RESULTS
================================================================================
# Check summary
cat $SUMMARY_DIR/analysis_summary.txt

# View rotational diffusion results
cat ${ANALYSIS_DIRS[rotation]}/TSV/diffusion_summary.tsv
cat ${ANALYSIS_DIRS[rotation]}/report.txt

# View RMSD plots
ls ${ANALYSIS_DIRS[rmsd]}/FIGURES/

# View DCCM correlation network
pymol ${ANALYSIS_DIRS[dccm]}/PYMOL/*.pse

# View PCA projections
ls ${ANALYSIS_DIRS[pca]}/FIGURES/GLOBAL/

================================================================================
EOF
    
    log_message "Summary report saved to: $report_file"
}

#===============================================================================
# MAIN EXECUTION
#===============================================================================

main() {
    # Check dependencies
    check_dependencies
    
    # Record start time
    START_TOTAL=$(date +%s)
    
    # Run analyses
    [ -z "$SKIP_RMSD" ] && run_rmsd_analysis
    [ -z "$SKIP_RMSF" ] && run_rmsf_analysis
    [ -z "$SKIP_DCCM" ] && run_dccm_analysis
    [ -z "$SKIP_PCA" ] && run_pca_analysis
    [ -z "$SKIP_ROTATION" ] && run_rotational_analysis
    [ -z "$SKIP_ANGLE" ] && run_vector_angle_analysis
    
    # Generate summary
    generate_summary_report
    
    # Calculate total time
    END_TOTAL=$(date +%s)
    TOTAL_TIME=$((END_TOTAL - START_TOTAL))
    
    log_message ""
    log_message "=========================================="
    log_message "PIPELINE COMPLETED SUCCESSFULLY"
    log_message "=========================================="
    log_message "Total execution time: ${TOTAL_TIME} seconds"
    log_message "Results saved to: $BASE_OUTPUT_DIR"
    log_message ""
    log_message "Quick links:"
    log_message "  Summary:    $SUMMARY_DIR/analysis_summary.txt"
    log_message "  RMSD:       ${ANALYSIS_DIRS[rmsd]}"
    log_message "  RMSF:       ${ANALYSIS_DIRS[rmsf]}"
    log_message "  DCCM:       ${ANALYSIS_DIRS[dccm]}"
    log_message "  PCA:        ${ANALYSIS_DIRS[pca]}"
    log_message "  Rotation:   ${ANALYSIS_DIRS[rotation]}"
    log_message "  Angle:      ${ANALYSIS_DIRS[angle]}"
    log_message "=========================================="
}

# Run main function
main
