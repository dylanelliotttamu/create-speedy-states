#!/bin/bash
##ENVIRONMENT SETTINGS; CHANGE WITH CAUTION
# --export=NONE                #Do not propagate environment
#--get-user-env=L             #Replicate login environment

##NECESSARY JOB SPECIFICATIONS
#SBATCH --job-name=SPEEDY_States_Multi       #Set the job name to "JobExample3"
#SBATCH --time=4-15:58:00            #Set the wall clock limit to 1 Day and 12hr
#SBATCH --ntasks=1                   #Request 8 tasks
#SBATCH --ntasks-per-node=1          #Request 2 tasks/cores per node
#SBATCH --mem-per-cpu=2700                  #
#SBATCH --output=speedy_states_multi.%j      #Send stdout/err to "Example3Out.[jobID]"

##OPTIONAL JOB SPECIFICATIONS
#SBATCH --account=132826047949             #Set billing account to 123456
#SBATCH --mail-type=ALL              #Send email on all job events
#SBATCH --mail-user=troyarcomano@tamu.edu    #Send all emails to email_address 

ml Anaconda3/2021.05

source /sw/eb/sw/Anaconda3/2021.05/etc/profile.d/conda.sh

conda activate paper_env

ml gomkl/2021a
ml arpack-ng
ml netCDF-Fortran

ulimit -s unlimited
ulimit -a

cd /home/troyarcomano/FortranReservoir/speedyintegration

echo $SLURM_NPROCS

./multi_processor_speedy_states.sh $SLURM_NPROCS 1990 2012

echo "Job is done"

