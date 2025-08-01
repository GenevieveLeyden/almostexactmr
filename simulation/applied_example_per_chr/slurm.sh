#!/bin/bash
#SBATCH --job-name=aemr_all_chrs
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH -p mrcieu
#SBATCH --account=SSCM013902
#SBATCH --mem=50GB
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=genevieve.leyden@bristol.ac.uk



module load languages/R/4.4.3

Rscript alspac_example_per_chr.R 1
Rscript alspac_example_per_chr.R 2
Rscript alspac_example_per_chr.R 3
Rscript alspac_example_per_chr.R 4
Rscript alspac_example_per_chr.R 5
Rscript alspac_example_per_chr.R 6
Rscript alspac_example_per_chr.R 7
Rscript alspac_example_per_chr.R 8
