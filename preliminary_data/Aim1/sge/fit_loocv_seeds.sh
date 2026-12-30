#!/bin/bash

#Set the name of the job.
#$ -N fit_phecode_models

#Set the shell that should be used to run the job.
#$ -S /bin/bash

#Set the current working directory as the location for the error and output files.
#(Will show up as .e and .o files)
#$ -cwd

#Select the queue to run in
#$ -q all.q
#$ -r y

#Select the number of slots the job will use
#$ -pe smp 80

#Print information from the job into the output file
/bin/echo Running on host: `hostname`.
/bin/echo In directory: `pwd`
/bin/echo Starting on: `date`

# submit the job with:
# qsub -t 1-$(wc -l < ~/grants/2027/ninds-r01-feb5/preliminary_data/Aim1/discovery/schrag_2022_50pct_loocv.txt) fit_loocv_seeds.sh

# set up open mp to allow fixest to use >1 core
export OMP_NUM_THREADS=$NSLOTS
export OPENBLAS_NUM_THREADS=1

read phecode < <(sed -n "${SGE_TASK_ID}p" ~/grants/2027/ninds-r01-feb5/preliminary_data/Aim1/discovery/schrag_2022_50pct_loocv.txt)
echo "task ${SGE_TASK_ID}: phecode=${phecode}"

cd ~/grants/2027/ninds-r01-feb5/preliminary_data/Aim1/discovery/
apptainer exec "$HOME/r.sif" Rscript fit_loocv_model.R "$phecode"
