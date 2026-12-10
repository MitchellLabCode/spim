#!/bin/bash

#SBATCH --job-name=decontest	
#SBATCH --partition=amd
#SBATCH --time=5:00:00
#SBATCH --mem=0G
#SBATCH --cpus-per-task=64
#SBATCH --account=pi-npmitchell
#SBATCH --array=0-57 # range of timepoints for job array
#SBATCH --mail-type=END
#SBATCH --mail-user=your_CNETID@uchicago.edu


bash deconvolve_timepoints.sh 
