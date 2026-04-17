#!/bin/bash -l
#SBATCH --time=71:59:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --account=lp_h_vsc33502
#SBATCH --cluster=genius
#SBATCH --job-name=MultiPathSims
# Array range is set dynamically by start-vsc.sh based on scenarios.csv row count.

# --- Environment Setup ---

module purge
module use /apps/leuven/rocky8/skylake/2021a/modules/all
module load R/4.3.2-gfbf-2023a

# Set the base directory for your software and move there
SOFT_DIR="/data/leuven/367/vsc36783/Multi_Path"
cd "${SOFT_DIR}"

# Extract the correct row from scenarios.csv using awk
scenario=$(awk -v id=$SLURM_ARRAY_TASK_ID 'NR == id + 1' scenarios.csv)
export scenario

# Optional: confirm for debug
echo "Running scenario: $scenario"

# Set personal R library path
export R_LIBS_USER="/data/leuven/367/vsc36783/R_libs/R_4.3.2"
mkdir -p "${R_LIBS_USER}"

# --- Execute wrapper (generates network + calibration if needed, then simulates) ---
Rscript "${SOFT_DIR}/wrapper.R"

# --- Copy results from scratch (temporary) to data (permanent) ---
scenario_id=$(echo "$scenario" | cut -d',' -f2)
src="${VSC_SCRATCH}/MultiPath/${scenario_id}"
dst="${VSC_DATA}/MultiPath/${scenario_id}"
mkdir -p "${dst}"
rsync -a "${src}/" "${dst}/"
echo "Results copied to: ${dst}"