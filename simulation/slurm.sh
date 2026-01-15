#!/bin/bash
#SBATCH --job-name=aemr_chr1_all_regions
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=28
#SBATCH -p mrcieu
#SBATCH --account=SSCM013902
#SBATCH --mem=50GB
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=genevieve.leyden@bristol.ac.uk



module load languages/R/4.4.3

Rscript alspac_example_v2_loop.R
