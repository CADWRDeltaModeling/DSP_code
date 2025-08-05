#!/bin/bash
#SBATCH --job-name=s-s_salinity_batch       # Job name
#SBATCH --partition=work        # Partition name to submit the job
#SBATCH --mail-type=END,FAIL            # Mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=lily.tomkovic@water.ca.gov       # Where to send mail
#SBATCH --array=1-438
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/_slurm_log_%A_%a.log
 
source ~/miniconda3/etc/profile.d/conda.sh
conda activate itp_suxarray

# Set your working directory
cd /scratch/tomkovic/DSP_code/model/schism/roundtrip/suisun-suisun/outputs

cp ../../../../../scripts/x2/*.bp .

TASK_ID=${SLURM_ARRAY_TASK_ID}

# bash ../../../../../scripts/post-processing/process_x2.sh salinity_${TASK_ID}.nc
# Can't do x2 for now because it relies on symlinking the station.bp file.
python ../../../../../scripts/post-processing/calc_da_daily.py --nc_filename salinity_${TASK_ID}.nc
