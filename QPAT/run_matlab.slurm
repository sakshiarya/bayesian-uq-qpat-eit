#!/bin/bash
#SBATCH --job-name=eb_gamma
#SBATCH --output=eb_gamma_%j.out
#SBATCH --error=eb_gamma_%j.err
#SBATCH --time=08:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G

module purge
module load matlab/R2023a

cd $SLURM_SUBMIT_DIR

matlab -nodisplay -nosplash -nodesktop -singleCompThread -r "try, 	april2_commented_eb_fit_m_l_eps; catch ME, disp(getReport(ME,'extended')); end; quit force"