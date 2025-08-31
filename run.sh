#!/bin/bash
#=======================================================================
#   Runs run.py in parallel to make getting speedy states from ERA5 or LETKF
#   analysis faster
#=======================================================================

proc=$1
startyear=$2
endyear=$3

cd temp_$proc

sed -i "s/STARTYEAR/$startyear/g" run_sed.py
sed -i "s/ENDYEAR/$endyear/g" run_sed.py

echo "running python"

srun --exclusive --ntasks 1 python run_sed.py
 
echo "python finished"




