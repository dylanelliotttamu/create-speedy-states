from netCDF4 import Dataset
import numpy as np
import matplotlib.pyplot as plt
import cartopy.crs as ccrs

def rms(true,prediction):
    return np.sqrt(((prediction.flatten()-true.flatten())**2).mean())

plotdir = '/scratch/user/troyarcomano/MachineLearning/Troytest/fortranreservoir/speedyintegration/animation/'
lon = np.arange(0,96*3.75,3.75)
#predictlons = lon[59:80]
predictlons = lon[69:73]
lat = np.array([-87.159, -83.479, -79.777,  -76.070, -72.362, -68.652, \
               -64.942, -61.232, -57.521, -53.810, -50.099, -46.389, -42.678, -38.967, \
               -35.256, -31.545 , 27.833, -24.122, -20.411, -16.700, -12.989, -9.278, \
               -5.567, -1.856, 1.856, 5.567, 9.278, 12.989, 16.700, 20.411, \
               24.122, 27.833, 31.545, 35.256, 38.967, 42.678, 46.389, 50.099, \
               53.810, 57.521, 61.232, 64.942, 68.652, 72.362, 76.070, 79.777, \
               83.479, 87.159])

#predictlats = lat[29:40]
predictlats=lat[31:35]
extent = [245,285,20,45]
lons2d,lats2d = np.meshgrid(predictlons,predictlats)

nc = Dataset('truthtemp.nc')
truthvals = nc['Array'][:]
truthvals = np.transpose(truthvals)

truthtemp = truthvals[0:-1:3,:].reshape(4,4,500)
truthuwind = truthvals[1:-1:3,:].reshape(4,4,500)
truthvwind = truthvals[2::3,:].reshape(4,4,500)

nc = Dataset('respredictionks_proc00.nc')
predictvals = nc['Array'][:]
predictvals = np.transpose(predictvals)

predicttemp = predictvals[0:-1:3,:].reshape(4,4,500)
predictuwind = predictvals[1:-1:3,:].reshape(4,4,500)
predictvwind = predictvals[2::3,:].reshape(4,4,500)

difftemp = truthtemp - predicttemp
meanrms = np.zeros((np.shape(predicttemp)[2]))

for i in range(np.shape(predicttemp)[2]):
    meanrms[i] = rms(truthuwind[:,:,i],predictuwind[:,:,i]) 

presistance = np.zeros((4,4))
presistance = truthuwind[:,:,0]
presistancerms = np.zeros((np.shape(predicttemp)[2]))

for i in range(np.shape(predicttemp)[2]):
    presistancerms[i] = rms(truthuwind[:,:,i],presistance)

plt.title('Normalized RMSE')
plt.xlabel('Timestep')
plt.plot(meanrms/np.max(meanrms),label='Reservoir') 
plt.plot(presistancerms/np.max(meanrms),label='presistance')
plt.legend()
plt.show()
plt.close("all")

step = 5
ax = plt.axes(projection=ccrs.PlateCarree())
plt.quiver(lons2d,lats2d,truthuwind[:,:,step],truthvwind[:,:,step],transform=ccrs.PlateCarree())
ax.coastlines()
ax.set_extent(extent)
plt.show()
'''
step = 5
ax = plt.axes(projection=ccrs.PlateCarree())
plt.contourf(lons2d,lats2d,predictva[:,:,step],levels=np.arange(260,290,1),extend='both',transform=ccrs.PlateCarree())
ax.coastlines()
ax.set_extent(extent)
plt.title(f'2nd Pressure Level Temp from SPEEDY\nTime Step {step:03}')
plt.colorbar(extend='both')
plt.savefig('step5predict.png')

for step in range(200):
    plt.figure()
    ax = plt.axes(projection=ccrs.PlateCarree())
    plt.contourf(lons2d,lats2d,truthvals[:,:,step],levels=np.arange(260,290,1),extend='both',transform=ccrs.PlateCarree())
    ax.coastlines()
    ax.set_extent(extent)
    plt.title(f'2nd Pressure Level Temp from SPEEDY\nTime Step {step:03}')
    plt.colorbar(extend='both')
    plt.savefig(f'{plotdir}truth2ndleveltemplonger_{step:03}step.png')
    plt.close("all")

    plt.figure()
    ax = plt.axes(projection=ccrs.PlateCarree())
    plt.contourf(lons2d,lats2d,predictvals[:,:,step],levels=np.arange(260,290,1),extend='both',transform=ccrs.PlateCarree())
    plt.colorbar(extend='both')
    ax.coastlines()
    ax.set_extent(extent)
    plt.title(f'2nd Pressure Level Temp Predicted By Reservoir\nTime Step {step:03}')
    plt.savefig(f'{plotdir}respredict2ndleveltemplonger_{step:03}step.png')
    plt.close("all")

    plt.figure()
    ax = plt.axes(projection=ccrs.PlateCarree())
    plt.contourf(lons2d,lats2d,diff[:,:,step],cmap='seismic',levels=np.arange(-5,5,0.5),extend='both',transform=ccrs.PlateCarree())
    plt.colorbar()
    ax.coastlines()
    ax.set_extent(extent)
    plt.title(f'7rd Pressure Level GPH Difference (Truth-Res)\nTime Step {step:03}')
    plt.savefig(f'{plotdir}difference_truth-res7thlevelgph_{step:03}step.png')
    plt.close("all")
'''
