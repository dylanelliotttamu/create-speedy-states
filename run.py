import numpy as np
#import matplotlib.pyplot as plt
from netCDF4 import Dataset
import re
import subprocess
import numpy as np
from datetime import datetime, timedelta
import time
import re
import glob
import os

def file_exist(filename):
    boolean = os.path.exists(filename)
    return boolean

def get_date_from_file(file_name,keyword):
    before, key, after = file_name.partition(keyword)
    date = after[0:-3]  
    date = datetime.strptime(date,'%m_%d_%Y_%H') 
    return date

def get_files(path,pattern):
    files = glob.glob(path+pattern) 
    return files

def write_fort_file(experiment_type,era_type,era_file,trial_file_name,era_hour,era_hour_plus_one,startyear,startmonth,startday,starthour):
    filename = 'fort.2'

    targetfile = open(filename,"w").close()

    targetfile = open(filename,"a")

    targetfile.write(f'{experiment_type}\n')
    targetfile.write(f'{era_type}\n')
    targetfile.write(f'{era_file}\n')
    targetfile.write(f'{trial_file_name}\n')
    targetfile.write(f'{era_hour}\n')
    targetfile.write(f'{era_hour_plus_one}\n')
    targetfile.write(f'{startyear}\n')
    targetfile.write(f'{startmonth:02}\n')
    targetfile.write(f'{startday:02}\n')
    targetfile.write(f'{starthour:02}\n')

    targetfile.close()    

def run_speedy_hour():    
    start = time.time()
    try:
       subprocess.run(["mpirun","-np","1","./test.exe"])#,timeout=60) #TODO change back to imp.exe
    except subprocess.TimeoutExpired:
       print('time out')
    end = time.time()
    processtime = end - start
 
def clean_cores():
    files = glob.glob("/home/troyarcomano/FortranReservoir/speedyintegration/core.*")
    for file_name in files:
        os.remove(file_name) 

def cycle_speedy(startyear,startmonth,startday,starthour,numcycles): 
    experiment_type = 2
    startdate = datetime(startyear,startmonth,startday,starthour)   

    #Start experiment 
    write_fort_file(experiment_type,startyear,startmonth,startday,starthour)
    run_speedy_hour()
    current_time = startdate
    #Now cycle numcycle times
    for i in range(numcycles):
        newtime = current_time + timedelta(hours=1)
        write_fort_file(experiment_type,newtime.year,newtime.month,newtime.day,newtime.hour)     
        run_speedy_hour()
        
        current_time = newtime

def nature_run(startyear,startmonth,startday,starthour):
    experiment_type = 0
    
    startdate = datetime(startyear,startmonth,startday,starthour)

    #Start experiment
    write_fort_file(experiment_type,startyear,startmonth,startday,starthour)
    run_speedy_hour()     

def era_5_start(startyear,startmonth,startday,starthour):
    startdate = datetime(startyear,startmonth,startday,starthour)

    experiment_type = 2
    era_type = 1

    #era_file = f'/scratch/user/troyarcomano/ERA_5/{startdate.year}/era_5_m{startdate.month}_y{startdate.year}_regridded_spectral_mpi.nc'
    era_file = f'/scratch/user/troyarcomano/ERA_5/{startdate.year}/era_5_y{startdate.year}_regridded_mpi_fixed_var_gcc.nc'
    beginning_of_month = datetime(startdate.year,startdate.month,1,0)
    delta_time = startdate - beginning_of_month + timedelta(hours=1)
    era_hour = int(delta_time.seconds/(60*60)) + delta_time.days*24

    write_fort_file(experiment_type,era_type,era_file,'/scratch/user/troyarcomano/temp_storage/speedy_1981_2020_era5_ics_6hourly_output.nc',era_hour,1,startdate.year,startdate.month,startdate.day,startdate.hour)
    run_speedy_hour()

def hybrid_run(startyear,startmonth,startday,starthour,endyear,endmonth,endday,endhour):
    timestep = 6
    experiment_type = 2
    era_type = 1
    startdate = datetime(startyear,startmonth,startday,starthour)
    enddate = datetime(endyear,endmonth,endday,endhour)

    current_time = startdate

    while current_time < enddate:
        #beginning_of_month = datetime(current_time.year,current_time.month,1,0)
        beginning_of_year = datetime(current_time.year,1,1,0)
        #delta_time = current_time - beginning_of_month + timedelta(hours=1)
        delta_time = current_time - beginning_of_year + timedelta(hours=1) #This is here because year starts with hour=1 instead of 0 
        era_hour = int(delta_time.seconds/(60*60)) + delta_time.days*24

        next_time = current_time + timedelta(hours=timestep) #Again this because years start with hour = 1
        #era_next_beginning_of_month = datetime(next_time.year,next_time.month,1,0)
        era_next_beginning_of_year = datetime(next_time.year,1,1,0)
        #era_next_hour_delta = next_time - era_next_beginning_of_month + timedelta(hours=1)
        era_next_hour_delta = next_time - era_next_beginning_of_year + timedelta(hours=1)
        era_next_hour = int(era_next_hour_delta.seconds/(60*60)) + era_next_hour_delta.days*24

        #era_file = f'/scratch/user/troyarcomano/ERA_5/{current_time.year}/era_5_m{current_time.month}_y{current_time.year}_regridded_spectral_mpi.nc' 
        era_file = f'/scratch/user/troyarcomano/ERA_5/{current_time.year}/era_5_y{current_time.year}_regridded_mpi_fixed_var_gcc.nc'
        write_fort_file(experiment_type,era_type,era_file,f'/scratch/user/troyarcomano/SPEEDY_STATES/restart_qcon_6hr_y{next_time.year}.nc',era_hour,era_next_hour,current_time.year,current_time.month,current_time.day,current_time.hour)
        run_speedy_hour()
        clean_cores()
        print(f'era file: {era_file} \n start hour: {era_hour} \n write hour : {era_next_hour} \n current time {current_time.year}-{current_time.month}-{current_time.day}:{current_time.hour}')
        current_time = current_time + timedelta(hours=1)

'''
def hybrid_run(startyear,startmonth,startday,starthour,endyear,endmonth,endday,endhour):
    experiment_type = 2
    era_type = 1
    startdate = datetime(startyear,startmonth,startday,starthour)
    enddate = datetime(endyear,endmonth,endday,endhour)

    current_time = startdate
    
    while current_time < enddate: 
        #beginning_of_month = datetime(current_time.year,current_time.month,1,0)
        beginning_of_year = datetime(current_time.year,1,1,0)
        #delta_time = current_time - beginning_of_month + timedelta(hours=1)
        delta_time = current_time - beginning_of_year + timedelta(hours=1)
        era_hour = int(delta_time.seconds/(60*60)) + delta_time.days*24

        next_time = current_time + timedelta(hours=1)
        #era_next_beginning_of_month = datetime(next_time.year,next_time.month,1,0)
        era_next_beginning_of_year = datetime(next_time.year,1,1,0)
        #era_next_hour_delta = next_time - era_next_beginning_of_month + timedelta(hours=1)
        era_next_hour_delta = next_time - era_next_beginning_of_year + timedelta(hours=1)
        era_next_hour = int(era_next_hour_delta.seconds/(60*60)) + era_next_hour_delta.days*24

        #era_file = f'/scratch/user/troyarcomano/ERA_5/{current_time.year}/era_5_m{current_time.month}_y{current_time.year}_regridded_spectral_mpi.nc'
        era_file = f'/scratch/user/troyarcomano/ERA_5/{current_time.year}/era_5_y{current_time.year}_regridded_mpi_fixed_var_gcc.nc'
        write_fort_file(experiment_type,era_type,era_file,f'/scratch/user/troyarcomano/SPEEDY_STATES/restart_qcon_6hr_y{next_time.year}.nc',era_hour,era_next_hour,current_time.year,current_time.month,current_time.day,current_time.hour)
        run_speedy_hour() 
        clean_cores()
        print(f'era file: {era_file} \n start hour: {era_hour} \n write hour : {era_next_hour} \n current time {current_time.year}-{current_time.month}-{current_time.day}:{current_time.hour}')

'''

def hybrid_run_letkf(startyear,startmonth,startday,starthour,endyear,endmonth,endday,endhour):
    experiment_type = 2
    era_type = 1
    startdate = datetime(startyear,startmonth,startday,starthour)
    enddate = datetime(endyear,endmonth,endday,endhour)

    current_time = startdate

    era_hour = 1
    while current_time < enddate:
        #beginning_of_month = datetime(current_time.year,current_time.month,1,0)
        #delta_time = current_time - beginning_of_month + timedelta(hours=1)
        #era_hour = int(delta_time.seconds/(60*60)) + delta_time.days*24

        #next_time = current_time + timedelta(hours=6)
        #era_next_beginning_of_month = datetime(next_time.year,next_time.month,1,0)
        #era_next_hour_delta = next_time - era_next_beginning_of_month + timedelta(hours=1)
        #era_next_hour = int(era_next_hour_delta.seconds/(60*60)) + era_next_hour_delta.days*24

        era_next_hour = era_hour + 1
        
        #era_file = '/scratch/user/troyarcomano/LETKF_SPEEDY_GFORTRAN/letkf-speedy/DATA/ensemble_archive/anal/mean/letkf_random_obs_analysis_mpi.nc'
        era_file = 'nature_run_analysis.nc'
        write_fort_file(experiment_type,era_type,era_file,'nature_run_restart_sst_bias2.nc',era_hour,era_next_hour,current_time.year,current_time.month,current_time.day,current_time.hour)
        run_speedy_hour()
        print(f'era file: {era_file} \n start hour: {era_hour} \n write hour : {era_next_hour} \n current time {current_time.year}-{current_time.month}-{current_time.day}:{current_time.hour}')
        current_time = current_time + timedelta(hours=1)
        era_hour += 1

def trial_run(files,trial):
    root_dir = '/scratch/user/troyarcomano/temp_storage/'
    for file_name in files:
        experiment_type = 2
        era_type = 1

        era_file = file_name

        era_hour = 1
        startdate = get_date_from_file(file_name,'trial_') 
        startdate_string = startdate.strftime('%m_%d_%Y_%H')
        trial_file_name = f'/scratch/user/troyarcomano/temp_storage/speedy_era_start_2kbias_10years_plateau_{startdate_string}.nc'

        write_fort_file(experiment_type,era_type,era_file,trial_file_name,era_hour,1,startdate.year,startdate.month,startdate.day,startdate.hour)
      
        already_exits = file_exist(f'{root_dir}{trial_file_name}')

        if not already_exits:
           run_speedy_hour()   

def single_trial_run(file_name,trial):
    root_dir = '/scratch/user/troyarcomano/temp_storage/'
    experiment_type = 2
    era_type = 1

    era_file = file_name

    era_hour = 1
    startdate = get_date_from_file(file_name,'trial_')
    startdate_string = startdate.strftime('%m_%d_%Y_%H')
    trial_file_name = f'/scratch/user/troyarcomano/temp_storage/speedy_era_start_2kbias_10years_plateau_{startdate_string}.nc'

    write_fort_file(experiment_type,era_type,era_file,trial_file_name,era_hour,1,startdate.year,startdate.month,startdate.day,startdate.hour)

    already_exits = file_exist(f'{root_dir}{trial_file_name}')

    if not already_exits:
       run_speedy_hour()

def lektf_ic_runs(indices):
    file_name = '/scratch/user/troyarcomano/LETKF_SPEEDY_GFORTRAN/letkf-speedy/DATA/ensemble_archive/anal/mean/letkf_random_obs_analysis_mpi.nc'
    start_experiment = datetime(1982,1,1,0) 
    for i in indices:
        experiment_type = 2
        era_type = 1

        era_file = file_name

        era_hour = i 
        num_hours = 3*i
        num_hours = int(num_hours)
        print(num_hours)
        startdate = start_experiment + timedelta(hours=num_hours)
        startdate_string = startdate.strftime('%m_%d_%Y_%H')
        trial_file_name = f'speedy_letkf_start{startdate_string}.nc'

        write_fort_file(experiment_type,era_type,era_file,trial_file_name,era_hour,1,startdate.year,startdate.month,startdate.day,startdate.hour)

        already_exits = file_exist(f'{trial_file_name}')

        #if not already_exits:
        print(trial_file_name)
        run_speedy_hour()

def letkf_hybrid_ic():
    files = ['hybrid_prediction_era6000_20_20_20_beta_res0.001_beta_model_0.1_prior_0_overlap1_letkf_speedy_datatrial_06_21_1985_12.nc','hybrid_prediction_era6000_20_20_20_beta_res0.001_beta_model_0.1_prior_0_overlap1_letkf_speedy_datatrial_06_27_1985_12.nc','hybrid_prediction_era6000_20_20_20_beta_res0.001_beta_model_0.1_prior_0_overlap1_letkf_speedy_datatrial_07_09_1985_12.nc','hybrid_prediction_era6000_20_20_20_beta_res0.001_beta_model_0.1_prior_0_overlap1_letkf_speedy_datatrial_07_03_1985_12.nc','hybrid_prediction_era6000_20_20_20_beta_res0.001_beta_model_0.1_prior_0_overlap1_letkf_speedy_datatrial_07_15_1985_12.nc']
    for file_name in files: 
        experiment_type = 2
        era_type = 1

        era_file = file_name

        era_hour = 1
        startdate = get_date_from_file(file_name,'trial_')
        startdate_string = startdate.strftime('%m_%d_%Y_%H')
        trial_file_name = f'speedy_letkf_hybrid_start{startdate_string}.nc' 

        write_fort_file(experiment_type,era_type,era_file,trial_file_name,era_hour,1,startdate.year,startdate.month,startdate.day,startdate.hour)

        already_exits = file_exist(f'{trial_file_name}')

        if not already_exits:
           print(trial_file_name)
           run_speedy_hour()

def test_one_time_step(startyear,startmonth,startday,starthour,numcycles):
    trial = 'restart_test'
    startdate = datetime(startyear,startmonth,startday,starthour)
    for i in range(numcycles):
        if i==0:
           era_5_start(startyear,startmonth,startday,starthour)
        else:
           experiment_type = 2
           era_type = 0

           era_file = f'/scratch/user/troyarcomano/ERA_5/{startdate.year}/era_5_m{startdate.month}_y{startdate.year}_regridded_spectral_mpi.nc'
           beginning_of_month = datetime(startdate.year,startdate.month,1,0)
           delta_time = startdate - beginning_of_month + timedelta(hours=1)
           era_hour = int(delta_time.seconds/(60*60)) + delta_time.days*24

           write_fort_file(experiment_type,era_type,era_file,trial,era_hour,1,startdate.year,startdate.month,startdate.day,startdate.hour)
           run_speedy_hour()
           
#####NOTE TODO If you are making speedy states you need to start -timesteps into the past 
##E.g. if you want a time series of speedy states for 6 hour forecasts starting on jan 1st 1981
#startyear = 1980, startmonth=12, startday=31, starthour=18        
startyear = 1981
startmonth = 1
startday = 1
starthour = 0
endyear = 2000
endmonth = 1
endday = 2
endhour = 22
numcycles = 200

#hybrid_run(startyear,startmonth,startday,starthour,endyear,endmonth,endday,endhour)
trial = '6000_20_20_20_sigma0.5_beta_res0.001_beta_model_1.0_prior_0.0_overlap1_vertlevel_1_preciptrial'
#trial = '6000_20_20_20_beta_res0.1_beta_model_1_prior_0.0_overlap1_era5_6hrtimestep_tisr_climo_speedy_prediction_observed_train'
pattern = f'era_truth{trial}*.nc' 
#path = '/scratch/user/troyarcomano/FortranReservoir/speedyintegration/'#parallel_prediction_data/'
#pattern = f'hybrid_prediction_era{trial}*.nc'
path = '/scratch/user/troyarcomano/Predictions/Hybrid/'

files = get_files(path,pattern)
files = sorted(files)
print(files)
print('number of files:',len(files))
#single_trial_run(files[0],trial)
#trial_run(files,trial)
#runs = np.random.randint(1,12445,1)
#runs = np.array([10])
#lektf_ic_runs(runs)
#letkf_hybrid_ic()
#hybrid_run_letkf(startyear,startmonth,startday,starthour,endyear,endmonth,endday,endhour)
#test_one_time_step(startyear,startmonth,startday,starthour,numcycles)
#era_5_start(startyear,startmonth,startday,starthour)
#hybrid_run(startyear,startmonth,startday,starthour,endyear,endmonth,endday,endhour)
#nature_run(startyear,startmonth,startday,starthour)
era_5_start(startyear,startmonth,startday,starthour)
#cycle_speedy(startyear,startmonth,startday,starthour,numcycles)
