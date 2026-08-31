#!/bin/bash
#SBATCH --job-name=ooeit_post
#SBATCH --output=ooeit_post_%j.out
#SBATCH --error=ooeit_post_%j.err
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G

module purge
module load matlab/R2023a

cd "$SLURM_SUBMIT_DIR"

mkdir -p figures

matlab -nodisplay -nosplash -nodesktop -r \
"try, run_eit_ooeit; \
catch ME, disp(getReport(ME,'extended')); exit(1); \
end; exit(0);"