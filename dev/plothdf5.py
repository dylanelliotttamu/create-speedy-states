import h5py
import numpy as np
import matplotlib.pyplot as plt
import cartopy.crs as ccrs

def stitchnetcdf(rootdir,numprocs,fileroot ='speedygrid_for_proc',truth=False):
    xgrid = 96
    ygrid = 48
    shape = querydatashape(readhdf5('speedygrid_for_proc00.h5'))
    fullset = np.zeros((shape[0],xgrid,ygrid,shape[3],shape[4]))
    print('fullset',np.shape(fullset),shape) 
    for i in range(numprocs):
        predictvals = np.zeros((shape))
        predictvals = np.transpose(readhdf5(f'{rootdir}{fileroot}{i:02}.h5'))
        row,col = getbottomleftcorner(i,shape[2],ygrid)
        print(np.shape(predictvals)) 
        if truth:
           fullset[:,int(row):int(row*shape[1]),int(col):int(col*shape[2]),:,:] = predictvals
        else:
           print(int(row*shape[1]),int((row+1)*shape[1]),int(col*shape[2]),int((col+1)*shape[2]))
           fullset[:,int(row*shape[1]):int((row+1)*shape[1]),int(col*shape[2]):int((col+1)*shape[2]),:,:] = predictvals
    return fullset

def readhdf5(filename):
    f = h5py.File(filename, 'r')

    # List all groups
    print("Keys: %s" % f.keys())
    a_group_key = list(f.keys())[0]

    # Get the data
    data = list(f[a_group_key])
    return data

def querydatashape(data):
    data = np.transpose(data)
    shape = np.shape(data)      
    return shape

def getbottomleftcorner(worker,factory,ygrid):
    col = worker%(ygrid/factory)
    row = np.floor(worker/(ygrid/factory))
    return row,col
rootdir = '/scratch/user/troyarcomano/MachineLearning/Troytest/fortranreservoir/speedyintegration/dev/'

numprocs = 48


fullset = stitchnetcdf(rootdir,numprocs)

temp = fullset[0,:,:,7,:]

lon = np.arange(0,96*3.75,3.75)
predictlons = lon
lat = np.array([-87.159, -83.479, -79.777,  -76.070, -72.362, -68.652, \
               -64.942, -61.232, -57.521, -53.810, -50.099, -46.389, -42.678, -38.967, \
               -35.256, -31.545 , 27.833, -24.122, -20.411, -16.700, -12.989, -9.278, \
               -5.567, -1.856, 1.856, 5.567, 9.278, 12.989, 16.700, 20.411, \
               24.122, 27.833, 31.545, 35.256, 38.967, 42.678, 46.389, 50.099, \
               53.810, 57.521, 61.232, 64.942, 68.652, 72.362, 76.070, 79.777, \
               83.479, 87.159])

predictlats=lat
lons2d,lats2d = np.meshgrid(predictlons,predictlats)

step = 125

print('lat2d',np.shape(lons2d),np.shape(lats2d))
ax = plt.axes(projection=ccrs.PlateCarree())
plt.contourf(lons2d,lats2d,np.transpose(temp[:,:,step]),transform=ccrs.PlateCarree())
ax.coastlines()
plt.colorbar()
plt.savefig('stitchedhdf5file.png')

print('success')
