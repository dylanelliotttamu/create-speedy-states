import numpy as np
import numpy.ma as ma
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
from netCDF4 import Dataset
import cartopy.crs as ccrs
from cartopy.util import add_cyclic_point
import xarray as xr
import glob 

def get_files(path,pattern):
    files = glob.glob(path+pattern)
    return files

def get_speedy_files(truthfiles):
    speedy_data_dir = '/scratch/user/troyarcomano/FortranReservoir/speedyintegration/parallel_prediction_data/speedy_data/'
    speedyfiles = list()
    for i in range(len(truthfiles)):
        truthfile = truthfiles[i]
        print(truthfile[-16:-3])
        endfile = truthfile[-16:-3] 
        pattern = "*"+endfile+"*.nc"
        speedyfiles.append(get_files(speedy_data_dir,pattern)[0])
      
    return speedyfiles 

def rms(true,prediction):
    return np.sqrt(np.nanmean((prediction-true)**2))

def rmse_average(var,backup_var,truth_files,speedy_files,reservoir_files,region):
    numlevels = 8
    endtime = 24*4 + 1

    all_era_presistence_error = np.zeros((len(truth_files),numlevels,endtime))
    all_speedy_error = np.zeros((len(speedy_files),numlevels,endtime))
    all_res_error = np.zeros((len(reservoir_files),numlevels,endtime))

    i = 0
    for truth_file,speedy_file,reservoir_file in zip(truth_files,speedy_files,reservoir_files):
        print(truth_file,speedy_file,reservoir_file)
        ds_era = xr.open_dataset(truth_file)
        ds_speedy = xr.open_dataset(speedy_file)
        ds_reservoir = xr.open_dataset(reservoir_file) 
        try:
           all_era_presistence_error[i,:,:],all_speedy_error[i,:,:],all_res_error[i,:,:] = rmse(var,backup_var,ds_era,ds_speedy,ds_reservoir,plot_times,region)
        except:
           print('problem with file',reservoir_file)
           pass
        i += 1 
   
    #all_res_error = ma.masked_where(all_res_error >= np.amax(all_era_presistence_error)*1.5, all_res_error)

    average_era_presistence_error = np.average(all_era_presistence_error,axis=0)
    average_speedy_error = np.average(all_speedy_error,axis=0)
    average_res_error = np.average(all_res_error,axis=0)

    return average_era_presistence_error,average_speedy_error,average_res_error

def rmse(var,backup_var,ds_era,ds_speedy,ds_reservoir,times,region):
    level = slice(0,8)
    numlevels = 8
    endtime = 24*4 + 3
    time_slice = slice(1,endtime)
    mid_lat_NH_slice = slice(30,70)
    mid_lat_SH_slice = slice(-70,-30)
    trop_lat_slice = slice(-20,20)
    lon_slice = slice(0,360)

    if region == 'NH':
       region_slice = mid_lat_NH_slice
    elif region == 'SH':
       region_slice = mid_lat_SH_slice
    elif region == 'Tropics':
       region_slice = trop_lat_slice
    else:
       print('Wrong use of rmse only regions are NH,SH,Tropic')

    try:
        data_era = ds_era[var].sel(Timestep=time_slice, Sigma_Level=level,Lon=lon_slice,Lat=region_slice)
        data_speedy = ds_speedy[var].sel(Timestep=time_slice, Sigma_Level=level,Lon=lon_slice,Lat=region_slice)
        data_res = ds_reservoir[var].sel(Timestep=time_slice, Sigma_Level=level,Lon=lon_slice,Lat=region_slice)
    except:
        data_era = ds_era[var].sel(Timestep=time_slice, Sigma_Level=level,Lon=lon_slice,Lat=region_slice)
        data_speedy = ds_speedy[backup_var].sel(Timestep=time_slice, Sigma_Level=level,Lon=lon_slice,Lat=region_slice)
        data_res = ds_reservoir[var].sel(Timestep=time_slice, Sigma_Level=level,Lon=lon_slice,Lat=region_slice)

    print(np.shape(data_era)[0])
    if np.shape(data_era)[0] < endtime-3 or np.shape(data_speedy)[0] < endtime-3 or np.shape(data_res)[0] < endtime-3:
       print('Data length is less than endtime') 
       raise 

    era_presistence_error = np.zeros((numlevels,np.shape(data_era)[0]-1))
    speedy_error = np.zeros((numlevels,np.shape(data_era)[0]-1))
    res_error = np.zeros((numlevels,np.shape(data_era)[0]-1))

    for i in times:
        for j in range(numlevels):
            era_presistence_error[j,i] = rms(data_era[i-1,j,:,:],data_era[0,j,:,:])
            speedy_error[j,i] = rms(data_era[i-1,j,:,:],data_speedy[i-1,j,:,:])
            res_error[j,i] = rms(data_era[i-1,j,:,:],data_res[i-1,j,:,:])

    return era_presistence_error,speedy_error,res_error
     
def panel_3by3_region(speedy_file,truth_file,reservoir_file,region,variables,backup_vars,units,plot_times,trialname,xlimit_array):

    ds_era = xr.open_dataset(truth_file)
    ds_speedy = xr.open_dataset(speedy_file)
    ds_reservoir = xr.open_dataset(reservoir_file) 
 
    pressure_levels = [25,95,200,350,500,680,850,950]
    plotdir = '/scratch/user/troyarcomano/FortranReservoir/speedyintegration/plots/' 

    panel_aug1 = 3
    panel_aug2 = 3
    panel_num = 1

    fig, axs = plt.subplots(3,3,figsize=(15,15))

    for var,backup_var,unit,xlim in zip(variables,backup_vars,units,xlimit_array):
        era_presistence_error,speedy_error,res_error = rmse(var,backup_var,ds_era,ds_speedy,ds_reservoir,plot_times,region)
   
        for time in plot_times:
            ax = plt.subplot(f'{panel_aug1}{panel_aug2}{panel_num}')
          
            #Set y-scale to be log since pressure decreases exponentially with height
            ax.set_yscale('log')
            ax.tick_params(axis='both', which='major', labelsize=8)

            # Set limits, tickmarks, and ticklabels for y-axis
            ax.set_ylim([1000, 25])
            ax.set_yticks(list(range(1000, 20, -200))+list(range(50,20,-25)))
            ax.set_yticklabels(list(range(1000, 20, -200))+list(range(50,20,-25)),fontsize=8) 
           
            ax.plot(era_presistence_error[:,time],pressure_levels,color='red',ls='-',linewidth=2.0,label='ERA Persistance')
            ax.plot(res_error[:,time],pressure_levels,color='navy',ls='-',linewidth=2.0,label='Parallel Reservoir')
            ax.plot(speedy_error[:,time],pressure_levels,color='g',ls='-',linewidth=2.0,label='SPEEDY') 
              
            ax.set_xlim(xlim)
            ax.set_title(f"{region} {var} {time}H",fontsize=12,fontweight="bold")
            ax.legend(fontsize=8)
            ax.set_ylabel('hPa',fontsize=10)
            ax.set_xlabel(f'RMSE ({unit})',fontsize=8) 

            panel_num += 1

    plt.gca().yaxis.set_minor_formatter(NullFormatter())
    plt.subplots_adjust(top=0.92, bottom=0.08, left=0.10, right=0.95, hspace=0.45, wspace=0.25)
    #plt.savefig(f'{plotdir}{region}_three_panel_{trialname}.png')
    plt.show()

def panel_3by3_region_average(speedy_files,truth_files,reservoir_files,region,variables,backup_vars,units,plot_times,trialname,xlimit_array):
    pressure_levels = [25,95,200,350,500,680,850,950]
    plotdir = '/scratch/user/troyarcomano/FortranReservoir/speedyintegration/plots/'

    panel_aug1 = 3
    panel_aug2 = 3
    panel_num = 1

    fig, axs = plt.subplots(3,3,figsize=(15,15))

    for var,backup_var,unit,xlim in zip(variables,backup_vars,units,xlimit_array):
        if len(truth_files) > 1:
           era_presistence_error,speedy_error,res_error = rmse_average(var,backup_var,truth_files,speedy_files,reservoir_files,region)
        else:
           ds_era = xr.open_dataset(truth_files[0])
           ds_speedy = xr.open_dataset(speedy_files[0])
           ds_reservoir = xr.open_dataset(reservoir_files[0])
           era_presistence_error,speedy_error,res_error = rmse(var,backup_var,ds_era,ds_speedy,ds_reservoir,plot_times,region) 

        for time in plot_times:
            ax = plt.subplot(f'{panel_aug1}{panel_aug2}{panel_num}')

            #Set y-scale to be log since pressure decreases exponentially with height
            ax.set_yscale('log')
            ax.tick_params(axis='both', which='major', labelsize=8)

            # Set limits, tickmarks, and ticklabels for y-axis
            ax.set_ylim([1000, 25])
            ax.set_yticks(list(range(1000, 20, -200))+list(range(50,20,-25)))
            ax.set_yticklabels(list(range(1000, 20, -200))+list(range(50,20,-25)),fontsize=8)

            ax.plot(era_presistence_error[:,time],pressure_levels,color='red',ls='-',linewidth=2.0,label='ERA Persistance')
            ax.plot(res_error[:,time],pressure_levels,color='navy',ls='-',linewidth=2.0,label='Parallel Reservoir')
            ax.plot(speedy_error[:,time],pressure_levels,color='g',ls='-',linewidth=2.0,label='SPEEDY')

            ax.set_xlim(xlim)
            ax.set_title(f"{region} {var} {time}H",fontsize=12,fontweight="bold")
            ax.legend(fontsize=8)
            ax.set_ylabel('hPa',fontsize=10)
            ax.set_xlabel(f'RMSE ({unit})',fontsize=8)

            panel_num += 1

    plt.gca().yaxis.set_minor_formatter(NullFormatter())
    plt.subplots_adjust(top=0.92, bottom=0.08, left=0.10, right=0.95, hspace=0.45, wspace=0.25)
    #plt.show()
    plt.savefig(f'{plotdir}{region}_three_panel_{trialname}_badremoved.png')
    plt.close("all")

variables = ['Temperature','V-wind','Specific-Humidity']
backup_vars = ['Temperature','V-wind','Specific_Humidity']
units = ['Kelvin','m/s','g/kg']

trialname = '9000node_25_25_20_noise_beta_0.0001_degree6_cylcing12hr_sigma0.5_yes_regional_stand_yes_regional_radius0.3_0.7_training_84000_nologp_noise_in_forecasttrial'
xlimit_array = [[0,10.0],[0,25.0],[0,2.0]]

trialname = '9000node_25_25_20_noise_beta_0.0001_degree6_cylcing12hr_sigma0.5_yes_regional_stand_yes_regional_radius0.3_0.7_training_84000_nologp_2monthtrial'
truth_pattern = f'era_truth{trialname}*.nc'
#trialname = '6000node_20_20_20_noise_beta_0.001_degree6_radius0.3_cylcing12hr_sigma1_matlab_divide'

trialname = '9000node_25_25_20_noise_beta_0.0001_degree6_cylcing12hr_sigma0.5_yes_regional_stand_yes_regional_radius0.3_0.7_training_84000_nologp_noise_in_forecasttrial'
res_pattern = f'res_prediction_era{trialname}*.nc'
#speedy_pattern = f'speedy_{trialname}*.nc'

#speedy_pattern = f'speedy_{speedyname}*.nc'

path = '/scratch/user/troyarcomano/FortranReservoir/speedyintegration/parallel_prediction_data/'

truth_files = get_files(path,truth_pattern)
res_files = get_files(path,res_pattern)
speedy_files = get_speedy_files(sorted(truth_files)[0:12])
print(speedy_files)

truth_files = sorted(truth_files)
res_files = sorted(res_files)
speedy_files = sorted(speedy_files)

plot_times = np.array([24,48,72])
region = 'NH'

panel_3by3_region_average(speedy_files,truth_files[0:12],res_files,region,variables,backup_vars,units,plot_times,trialname,xlimit_array)
#for i in range(len(truth_files)):
#    panel_3by3_region(speedy_files[i],truth_files[i],res_files[i],region,variables,backup_vars,units,plot_times,trialname,xlimit_array) 
#panel_3by3_region('/scratch/user/troyarcomano/FortranReservoir/speedyintegration/parallel_prediction_data/speedy_9000node_20_10_10_noise_beta_0.000001_radius_0.6_degree6_cylcing_regional_standardization_yeslogqtrial11_27_1989_00.nc','era_truth9000node_25_20_15_noise_beta_0.0001_degree9_cylcing12hr_sigma0.5_regional_standardization_regional_varying_radiustrial_11_27_1989_00.nc','res_prediction_era9000node_25_20_15_noise_beta_0.0001_degree9_cylcing12hr_sigma0.5_regional_standardization_regional_varying_radiustrial_11_27_1989_00.nc',region,variables,backup_vars,units,plot_times,trialname,xlimit_array)

region = 'SH'
panel_3by3_region_average(speedy_files,truth_files,res_files,region,variables,backup_vars,units,plot_times,trialname,xlimit_array)

region = 'Tropics'
panel_3by3_region_average(speedy_files,truth_files,res_files,region,variables,backup_vars,units,plot_times,trialname,xlimit_array)


