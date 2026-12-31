#!/bin/bash

#Set the name of the job.
#$ -N fit_feature_models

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
# qsub -t 1-10 fit_loocv_reduced.sh

# set up open mp to allow fixest to use >1 core
export OMP_NUM_THREADS=$NSLOTS
export OPENBLAS_NUM_THREADS=1

echo "task ${SGE_TASK_ID}"

cd ~/grants/2027/ninds-r01-feb5/preliminary_data/Aim1/discovery/loocv/feature/
apptainer exec "$HOME/r.sif" Rscript fit_features_selected.R "$SGE_TASK_ID"
