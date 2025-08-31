#!/bin/bash
#=======================================================================
#   Runs run.py in parallel to make getting speedy states from ERA5 or LETKF 
#   analysis faster  
#=======================================================================

NUM_PROCS=$1
startyear=$2
endyear=$3

FAIL=0

years_per_process=$(((endyear-startyear)/NUM_PROCS))

echo $years_per_process

for i in $(seq -f "%02g" 1 $NUM_PROCS) 
do
  mkdir temp_$i
  localstartyear=$((years_per_process*(i-1)+startyear))
  localendyear=$((localstartyear+years_per_process-1))
  echo $i $localstartyear $localendyear
  cp run_sed.py temp_$i
  cp *.h temp_$i
  cp test.exe temp_$i
  cp fort.* temp_$i
   
  cd temp_$i

  sed -i "s/STARTYEAR/$localstartyear/g" run_sed.py
  sed -i "s/ENDYEAR/$localendyear/g" run_sed.py

  echo "running python"

  python run_sed.py &
  #(srun --exclusive --ntasks 1 sh run.sh $i $localstartyear $localendyear &)
  cd ..
done

wait 
