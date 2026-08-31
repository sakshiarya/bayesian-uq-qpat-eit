#!/bin/bash
#SBATCH --job-name=eit_uq
#SBATCH --output=eit_uq_%j.out
#SBATCH --error=eit_uq_%j.err
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G

module purge
module load matlab/R2023a

cd "$SLURM_SUBMIT_DIR"

matlab -nodisplay -nosplash -nodesktop -singleCompThread -r "try, final_publication_save_posterior; catch ME, disp(getReport(ME,'extended')); exit(1); end; exit(0);"