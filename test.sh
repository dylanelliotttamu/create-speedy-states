#!/bin/bash
#=======================================================================
#   Runs run.py in parallel to make getting speedy states from ERA5 or LETKF
#   analysis faster
#=======================================================================

NUM_PROCS=$1
startyear=$2
endyear=$3

FAIL=0
COUNTER=1

years_per_process=$(((endyear-startyear)/NUM_PROCS))

echo $years_per_process

for i in $(seq -f "%02g" 1 $NUM_PROCS)
do
  localstartyear=$((years_per_process*(COUNTER-1)+startyear))
  localendyear=$((localstartyear+years_per_process-1))
  echo $i $COUNTER $localstartyear $localendyear
  ((COUNTER+=1))
done
