module mod_io
   use netcdf
   use mod_utilities, only : dp

   implicit none
   
   integer :: error  
   
   interface write_netcdf
     module procedure write_netcdf_4d
     module procedure write_netcdf_4d_logp
   end interface

   contains 
     
     function file_exists(filename) result(result_bool)
       character(len=*), intent(in) :: filename
       logical                      :: result_bool

       !Very basic way to check if a file exists
       inquire(file=trim(filename),exist=result_bool)
       
     end function
    
     !-----------NETCDF SECTION ------------------!
     subroutine write_netcdf_4d(res,dat,timestep,filename)
       use netcdf

       use stringtype, only : string 
       use mod_utilities, only : unstandardize_data, reservoir_type
       use resdomain, only : grid

       real(kind=dp), intent(in)    :: dat(:,:,:,:)
       integer, intent(in)          :: timestep
       character(len=*), intent(in) :: filename
       type(reservoir_type)         :: res

       integer, parameter :: numdims=4
       integer :: dimsx,dimsy,dimsz    
       
       integer :: file_id, xdim_id, ydim_id, zdim_id, timedim_id
       integer :: array_id, xvar_id, yvar_id
       integer :: start(numdims),varcount(numdims)
       integer, dimension(numdims) :: arrdims

       integer :: i, counter

       real(kind=dp) :: lon(grid%xgrid), lat(grid%ygrid)

       real(kind=dp), allocatable :: copy(:,:,:,:)

       type(string) :: units(res%predictvars)
       type(string) :: varname(res%predictvars)

       units(1)%str = 'Kelvin'
       varname(1)%str = 'Temperature'

       units(2)%str = 'm/s'
       varname(2)%str = 'U-wind'
       
       units(3)%str = 'm/s'
       varname(3)%str = 'V-wind'

       !units(4)%str = 'log(surfacepressure)'
       !varname(4)%str = 'logp'

       !copy data
       allocate(copy,source=dat)

       !unstandarize the data
       !call unstandardize_data(res,copy,res%mean,res%std)
       
       dimsx = size(dat,2)
       dimsy = size(dat,3)
       dimsz = size(dat,4)

       varcount = (/ dimsx, dimsy, dimsz, 1 /)
       start = (/ 1, 1, 1, timestep /)

       lon = (/(real(counter)*3.75,counter=0,95)/)
       lat = (/-87.159, -83.479, -79.777,  -76.070, -72.362, -68.652, &
               -64.942, -61.232, -57.521, -53.810, -50.099, -46.389, -42.678, -38.967, &
               -35.256, -31.545 , -27.833, -24.122, -20.411, -16.700, -12.989, -9.278, &
               -5.567, -1.856, 1.856, 5.567, 9.278, 12.989, 16.700, 20.411, &
               24.122, 27.833, 31.545, 35.256, 38.967, 42.678, 46.389, 50.099, &
               53.810, 57.521, 61.232, 64.942, 68.652, 72.362, 76.070, 79.777, &
               83.479, 87.159/)

       if(timestep.eq.1) then
           call nc_check(nf90_create(path=filename,cmode=NF90_CLOBBER, ncid=file_id)) 

             ! define the dimensions
           call nc_check(nf90_def_dim(file_id, 'Lon', dimsx, xdim_id))
           call nc_check(nf90_def_dim(file_id, 'Lat', dimsy, ydim_id))
           call nc_check(nf90_def_dim(file_id, 'Sigma_Level', dimsz, zdim_id))
           call nc_check(nf90_def_dim(file_id, 'Timestep', NF90_UNLIMITED, timedim_id))

           !Assign lat and lon ids and units
           call nc_check(nf90_def_var(file_id,'Lon',NF90_REAL,xdim_id,xvar_id))
           call nc_check(nf90_def_var(file_id,'Lat',NF90_REAL,ydim_id,yvar_id))
 
           call nc_check(nf90_put_att(file_id,xvar_id,"units",'degrees_north'))
           call nc_check(nf90_put_att(file_id,yvar_id,"units",'degrees_east'))
           ! now that the dimensions are defined, we can define variables on
           ! them,...
           arrdims = (/ xdim_id, ydim_id, zdim_id, timedim_id /) 
           do i=1, res%predictvars
 
              call nc_check(nf90_def_var(file_id,varname(i)%str,NF90_REAL,arrdims,array_id))
              ! ...and assign units to them as an attribute

              call nc_check(nf90_put_att(file_id, array_id, "units", units(i)%str))

              call nc_check(nf90_enddef(file_id))

              !Write out the values
              call nc_check(nf90_put_var(file_id, array_id, copy(i,:,:,:),start=start, count=varcount))

              call nc_check(nf90_put_var(file_id, xvar_id, lon))

              call nc_check(nf90_put_var(file_id, yvar_id, lat))
              
              call nc_check(nf90_redef(file_id))
           enddo 
           ! close; done
           call nc_check(nf90_close(file_id))
        else
           call nc_check(nf90_open(filename,nf90_write,file_id))
           do i=1,res%predictvars
              call nc_check(nf90_inq_varid(file_id,varname(i)%str,array_id))
              call nc_check(nf90_put_var(file_id, array_id, copy(i,:,:,:),start=start,count=varcount))
           enddo 
           call nc_check(nf90_close(file_id))
        endif
        return
     end subroutine write_netcdf_4d
      
     subroutine write_netcdf_4d_logp(res,grid4d,grid3d,timestep,filename)
       use, intrinsic :: ieee_arithmetic

       use stringtype, only : string 
       use mod_utilities, only : unstandardize_data, reservoir_type, e_constant
       use resdomain, only : grid

       real(kind=dp), intent(in)    :: grid4d(:,:,:,:)
       real(kind=dp), intent(in)    :: grid3d(:,:) !Yes I know bad name sorry
       integer, intent(in)          :: timestep
       character(len=*), intent(in) :: filename
       type(reservoir_type)         :: res

       integer, parameter :: numdims4d=4, numdims3d=3
       integer :: dimsx,dimsy,dimsz    
       
       integer :: file_id, xdim_id, ydim_id, zdim_id, timedim_id
       integer :: array_id, xvar_id, yvar_id
       integer :: start4d(numdims4d),varcount4d(numdims4d),start3d(numdims3d),varcount3d(numdims3d)
       integer :: arrdims4d(numdims4d),arrdims3d(numdims3d)

       integer :: i, counter

       real(kind=dp) :: lon(grid%xgrid), lat(grid%ygrid)

       real(kind=dp), allocatable :: copy(:,:,:,:)

       type(string) :: units(5)
       type(string) :: varname(5)

       units(1)%str = 'Kelvin'
       varname(1)%str = 'Temperature'

       units(2)%str = 'm/s'
       varname(2)%str = 'U-wind'
       
       units(3)%str = 'm/s'
       varname(3)%str = 'V-wind'

       units(4)%str = 'g/kg'
       varname(4)%str = 'Specific-Humidity'
      
       units(5)%str = 'log(surfacepressure)'
       varname(5)%str = 'logp'

       !copy data
       allocate(copy,source=grid4d)

       !unstandarize the data
       !call unstandardize_data(res,copy,res%mean,res%std)
      
       !if(res%specific_humidity_log_bool) then    
       !  copy(4,:,:,:) = e_constant**copy(4,:,:,:) - res%specific_humidity_epsilon
       !endif 

       dimsx = size(grid4d,2)
       dimsy = size(grid4d,3)
       dimsz = size(grid4d,4)

       varcount4d = (/ dimsx, dimsy, dimsz, 1 /)
       start4d = (/ 1, 1, 1, timestep /)
    
       varcount3d = (/ dimsx, dimsy, 1 /)
       start3d = (/ 1, 1, timestep /)

       lon = (/(real(counter)*3.75,counter=0,95)/)
       lat = (/-87.159, -83.479, -79.777,  -76.070, -72.362, -68.652, &
               -64.942, -61.232, -57.521, -53.810, -50.099, -46.389, -42.678, -38.967, &
               -35.256, -31.545 , -27.833, -24.122, -20.411, -16.700, -12.989, -9.278, &
               -5.567, -1.856, 1.856, 5.567, 9.278, 12.989, 16.700, 20.411, &
               24.122, 27.833, 31.545, 35.256, 38.967, 42.678, 46.389, 50.099, &
               53.810, 57.521, 61.232, 64.942, 68.652, 72.362, 76.070, 79.777, &
               83.479, 87.159/)

       if(timestep.eq.1) then
           call nc_check(nf90_create(path=filename,cmode=NF90_CLOBBER, ncid=file_id)) 

             ! define the dimensions
           call nc_check(nf90_def_dim(file_id, 'Lon', dimsx, xdim_id))
           call nc_check(nf90_def_dim(file_id, 'Lat', dimsy, ydim_id))
           call nc_check(nf90_def_dim(file_id, 'Sigma_Level', dimsz, zdim_id))
           call nc_check(nf90_def_dim(file_id, 'Timestep', NF90_UNLIMITED, timedim_id))

           !Assign lat and lon ids and units
           call nc_check(nf90_def_var(file_id,'Lon',NF90_REAL,xdim_id,xvar_id))
           call nc_check(nf90_def_var(file_id,'Lat',NF90_REAL,ydim_id,yvar_id))
 
           call nc_check(nf90_put_att(file_id,xvar_id,"units",'degrees_north'))
           call nc_check(nf90_put_att(file_id,yvar_id,"units",'degrees_east'))
           ! now that the dimensions are defined, we can define variables on
           ! them,...
           arrdims4d = (/ xdim_id, ydim_id, zdim_id, timedim_id /) 
           arrdims3d = (/ xdim_id, ydim_id, timedim_id /)

           do i=1, res%predictvars
              call nc_check(nf90_def_var(file_id,varname(i)%str,NF90_REAL,arrdims4d,array_id))
              ! ...and assign units to them as an attribute

              call nc_check(nf90_put_att(file_id, array_id, "units", units(i)%str))

              call nc_check(nf90_enddef(file_id))

              !Write out the values
              call nc_check(nf90_put_var(file_id, array_id, copy(i,:,:,:),start=start4d, count=varcount4d))

              call nc_check(nf90_put_var(file_id, xvar_id, lon))

              call nc_check(nf90_put_var(file_id, yvar_id, lat))
              
              call nc_check(nf90_redef(file_id))
           enddo 
           !Lets do logp
           call nc_check(nf90_def_var(file_id,varname(5)%str,NF90_REAL,arrdims3d,array_id))
           
           call nc_check(nf90_put_att(file_id, array_id, "units", units(5)%str))

           call nc_check(nf90_enddef(file_id))

           !Write out the values
           call nc_check(nf90_put_var(file_id, array_id, grid3d,start=start3d, count=varcount3d))

           call nc_check(nf90_put_var(file_id, xvar_id, lon))

           call nc_check(nf90_put_var(file_id, yvar_id, lat))
           ! close; done
           call nc_check(nf90_close(file_id))
        else
           call nc_check(nf90_open(filename,nf90_write,file_id))
           do i=1,res%predictvars
              call nc_check(nf90_inq_varid(file_id,varname(i)%str,array_id))
              call nc_check(nf90_put_var(file_id, array_id, copy(i,:,:,:),start=start4d,count=varcount4d))
           enddo 

           call nc_check(nf90_inq_varid(file_id,varname(5)%str,array_id))
           call nc_check(nf90_put_var(file_id, array_id, grid3d,start=start3d,count=varcount3d))

           call nc_check(nf90_close(file_id))
        endif
        return
     end subroutine write_netcdf_4d_logp

     subroutine write_netcdf_speedy_full_mpi(grid4d,grid3d,timestep,filename,mpi_res,time_length)
       use mpi
   
       use mod_utilities, only : mpi_type
       use stringtype, only : string
       use resdomain, only : grid

       real(kind=dp), intent(in)    :: grid4d(:,:,:,:)
       real(kind=dp), intent(in)    :: grid3d(:,:) !Yes I know bad name sorry
       integer, intent(in)          :: timestep
       character(len=*), intent(in) :: filename
       type(mpi_type), intent(in)   :: mpi_res

       integer, optional, intent(in) :: time_length

       !local netcdf stuff
       integer, parameter :: numdims4d=4, numdims3d=3, numspeedyvars=5
       integer :: dimsx,dimsy,dimsz

       integer :: file_id, xdim_id, ydim_id, zdim_id, timedim_id
       integer :: array_id, xvar_id, yvar_id
       integer :: start4d(numdims4d),varcount4d(numdims4d),start3d(numdims3d),varcount3d(numdims3d)
       integer :: arrdims4d(numdims4d),arrdims3d(numdims3d)

       integer :: i, counter

       real(kind=dp) :: lon(grid%xgrid), lat(grid%ygrid)

       real(kind=dp), allocatable :: copy(:,:,:,:)

       type(string) :: units(numspeedyvars)
       type(string) :: varname(numspeedyvars)

       units(1)%str = 'Kelvin'
       varname(1)%str = 'Temperature'

       units(2)%str = 'm/s'
       varname(2)%str = 'U-wind'

       units(3)%str = 'm/s'
       varname(3)%str = 'V-wind'

       units(4)%str = 'g/kg'
       varname(4)%str = 'Specific_Humidity'

       units(5)%str = 'log(surfacepressure)'
       varname(5)%str = 'logp'

       !copy data
       allocate(copy,source=grid4d)
       
       dimsx = size(grid4d,2)
       dimsy = size(grid4d,3)
       dimsz = size(grid4d,4)

       varcount4d = (/ dimsx, dimsy, dimsz, 1 /)
       start4d = (/ 1, 1, 1, timestep /)

       varcount3d = (/ dimsx, dimsy, 1 /)
       start3d = (/ 1, 1, timestep /)

       lon = (/(real(counter)*3.75,counter=0,95)/)
       lat = (/-87.159, -83.479, -79.777,  -76.070, -72.362, -68.652, &
               -64.942, -61.232, -57.521, -53.810, -50.099, -46.389, -42.678,-38.967, &
               -35.256, -31.545 , -27.833, -24.122, -20.411, -16.700, -12.989, -9.278, &
               -5.567, -1.856, 1.856, 5.567, 9.278, 12.989, 16.700, 20.411, &
               24.122, 27.833, 31.545, 35.256, 38.967, 42.678, 46.389, 50.099, &
               53.810, 57.521, 61.232, 64.942, 68.652, 72.362, 76.070, 79.777, &
               83.479, 87.159/)

       if(.not.file_exists(filename)) then
           call nc_check(nf90_create(filename,IOR(NF90_NETCDF4,NF90_MPIIO),file_id,comm=mpi_res%mpi_world, info=MPI_INFO_NULL))

             ! define the dimensions
           call nc_check(nf90_def_dim(file_id, 'Lon', dimsx, xdim_id))
           call nc_check(nf90_def_dim(file_id, 'Lat', dimsy, ydim_id))
           call nc_check(nf90_def_dim(file_id, 'Sigma_Level', dimsz, zdim_id))
  
           if(present(time_length)) then
              call nc_check(nf90_def_dim(file_id, 'Timestep', time_length, timedim_id))
           else
              call nc_check(nf90_def_dim(file_id, 'Timestep', NF90_UNLIMITED, timedim_id))
           endif 

           !Assign lat and lon ids and units
           call nc_check(nf90_def_var(file_id,'Lon',NF90_REAL,xdim_id,xvar_id))
           call nc_check(nf90_def_var(file_id,'Lat',NF90_REAL,ydim_id,yvar_id))

           call nc_check(nf90_put_att(file_id,xvar_id,"units",'degrees_north'))
           call nc_check(nf90_put_att(file_id,yvar_id,"units",'degrees_east'))
           ! now that the dimensions are defined, we can define variables on
           ! them,...
           arrdims4d = (/ xdim_id, ydim_id, zdim_id, timedim_id /)
           arrdims3d = (/ xdim_id, ydim_id, timedim_id /)

           do i=1, numspeedyvars-1
              call nc_check(nf90_def_var(file_id,varname(i)%str,NF90_REAL,arrdims4d,array_id))
              ! ...and assign units to them as an attribute

              call nc_check(nf90_put_att(file_id, array_id, "units", units(i)%str))

              call nc_check(nf90_enddef(file_id)) 
   
              !parallel io is more complicated
              ! Unlimited dimensions require collective writes
              call nc_check(nf90_var_par_access(file_id, array_id, nf90_collective)) 

              !Write out the values
              call nc_check(nf90_put_var(file_id, array_id, copy(i,:,:,:),start=start4d, count=varcount4d))

              call nc_check(nf90_put_var(file_id, xvar_id, lon))

              call nc_check(nf90_put_var(file_id, yvar_id, lat))

              call nc_check(nf90_redef(file_id))
           enddo
           !Lets do logp
           call nc_check(nf90_def_var(file_id,varname(5)%str,NF90_REAL,arrdims3d,array_id))

           call nc_check(nf90_put_att(file_id, array_id, "units", units(5)%str))

           call nc_check(nf90_enddef(file_id))

           call nc_check(nf90_var_par_access(file_id,array_id,nf90_collective))
           !Write out the values
           call nc_check(nf90_put_var(file_id, array_id, grid3d,start=start3d, count=varcount3d))

           call nc_check(nf90_put_var(file_id, xvar_id, lon))

           call nc_check(nf90_put_var(file_id, yvar_id, lat))
           ! close; done
           call nc_check(nf90_close(file_id))
        else
           call nc_check(nf90_open(filename,IOR(NF90_WRITE,NF90_MPIIO),file_id,comm=mpi_res%mpi_world,info=MPI_INFO_NULL))
 
           do i=1, numspeedyvars-1
              call nc_check(nf90_inq_varid(file_id,varname(i)%str,array_id))
              call nc_check(nf90_var_par_access(file_id,array_id,nf90_collective))
              call nc_check(nf90_put_var(file_id, array_id, copy(i,:,:,:),start=start4d,count=varcount4d))
           enddo

           call nc_check(nf90_inq_varid(file_id,varname(5)%str,array_id))

           call nc_check(nf90_var_par_access(file_id,array_id,nf90_collective))
           
           call nc_check(nf90_put_var(file_id, array_id, grid3d,start=start3d,count=varcount3d))

           call nc_check(nf90_close(file_id))
        endif

        deallocate(copy)
        return
     end subroutine

     subroutine write_netcdf_speedy_full(grid4d,grid3d,timestep,filename)
       use stringtype, only : string
       use resdomain, only : grid

       real(kind=dp), intent(in)    :: grid4d(:,:,:,:)
       real(kind=dp), intent(in)    :: grid3d(:,:) !Yes I know bad name sorry
       integer, intent(in)          :: timestep
       character(len=*), intent(in) :: filename

       integer, parameter :: numdims4d=4, numdims3d=3, numspeedyvars=5
       integer :: dimsx,dimsy,dimsz

       integer :: file_id, xdim_id, ydim_id, zdim_id, timedim_id
       integer :: array_id, xvar_id, yvar_id
       integer :: start4d(numdims4d),varcount4d(numdims4d),start3d(numdims3d),varcount3d(numdims3d)
       integer :: arrdims4d(numdims4d),arrdims3d(numdims3d)

       integer :: i, counter

       real(kind=dp) :: lon(grid%xgrid), lat(grid%ygrid)

       real(kind=dp), allocatable :: copy(:,:,:,:)

       type(string) :: units(numspeedyvars)
       type(string) :: varname(numspeedyvars)

       units(1)%str = 'Kelvin'
       varname(1)%str = 'Temperature'

       units(2)%str = 'm/s'
       varname(2)%str = 'U-wind'

       units(3)%str = 'm/s'
       varname(3)%str = 'V-wind'
       
       units(4)%str = 'g/kg'
       varname(4)%str = 'Specific_Humidity'

       units(5)%str = 'log(surfacepressure)'
       varname(5)%str = 'logp'

       !copy data
       allocate(copy,source=grid4d)

       dimsx = size(grid4d,2)
       dimsy = size(grid4d,3)
       dimsz = size(grid4d,4)

       varcount4d = (/ dimsx, dimsy, dimsz, 1 /)
       start4d = (/ 1, 1, 1, timestep /)

       varcount3d = (/ dimsx, dimsy, 1 /)
       start3d = (/ 1, 1, timestep /)

       lon = (/(real(counter)*3.75,counter=0,95)/)
       lat = (/-87.159, -83.479, -79.777,  -76.070, -72.362, -68.652, &
               -64.942, -61.232, -57.521, -53.810, -50.099, -46.389, -42.678, -38.967, &
               -35.256, -31.545 , -27.833, -24.122, -20.411, -16.700, -12.989, -9.278, &
               -5.567, -1.856, 1.856, 5.567, 9.278, 12.989, 16.700, 20.411, &
               24.122, 27.833, 31.545, 35.256, 38.967, 42.678, 46.389, 50.099, &
               53.810, 57.521, 61.232, 64.942, 68.652, 72.362, 76.070, 79.777, &
               83.479, 87.159/)

       if(timestep.eq.1) then
           call nc_check(nf90_create(path=filename,cmode=NF90_CLOBBER, ncid=file_id))

             ! define the dimensions
           call nc_check(nf90_def_dim(file_id, 'Lon', dimsx, xdim_id))
           call nc_check(nf90_def_dim(file_id, 'Lat', dimsy, ydim_id))
           call nc_check(nf90_def_dim(file_id, 'Sigma_Level', dimsz, zdim_id))
           call nc_check(nf90_def_dim(file_id, 'Timestep', NF90_UNLIMITED, timedim_id))

           !Assign lat and lon ids and units
           call nc_check(nf90_def_var(file_id,'Lon',NF90_REAL,xdim_id,xvar_id))
           call nc_check(nf90_def_var(file_id,'Lat',NF90_REAL,ydim_id,yvar_id))

           call nc_check(nf90_put_att(file_id,xvar_id,"units",'degrees_north'))
           call nc_check(nf90_put_att(file_id,yvar_id,"units",'degrees_east'))
           ! now that the dimensions are defined, we can define variables on
           ! them,...
           arrdims4d = (/ xdim_id, ydim_id, zdim_id, timedim_id /)
           arrdims3d = (/ xdim_id, ydim_id, timedim_id /)

           do i=1, numspeedyvars-1
              call nc_check(nf90_def_var(file_id,varname(i)%str,NF90_REAL,arrdims4d,array_id))
              ! ...and assign units to them as an attribute

              call nc_check(nf90_put_att(file_id, array_id, "units", units(i)%str))

              call nc_check(nf90_enddef(file_id))
  
              !Write out the values
              call nc_check(nf90_put_var(file_id, array_id, copy(i,:,:,:),start=start4d, count=varcount4d))

              call nc_check(nf90_put_var(file_id, xvar_id, lon))

              call nc_check(nf90_put_var(file_id, yvar_id, lat))

              call nc_check(nf90_redef(file_id))
           enddo
           !Lets do logp
           call nc_check(nf90_def_var(file_id,varname(5)%str,NF90_REAL,arrdims3d,array_id))

           call nc_check(nf90_put_att(file_id, array_id, "units", units(5)%str))

           call nc_check(nf90_enddef(file_id))

           !Write out the values
           call nc_check(nf90_put_var(file_id, array_id, grid3d,start=start3d, count=varcount3d))

           call nc_check(nf90_put_var(file_id, xvar_id, lon))

           call nc_check(nf90_put_var(file_id, yvar_id, lat))
           ! close; done
           call nc_check(nf90_close(file_id))
        else
           call nc_check(nf90_open(filename,nf90_write,file_id))
           do i=1, numspeedyvars-1
              call nc_check(nf90_inq_varid(file_id,varname(i)%str,array_id))
              call nc_check(nf90_put_var(file_id, array_id, copy(i,:,:,:),start=start4d,count=varcount4d))
           enddo

           call nc_check(nf90_inq_varid(file_id,varname(5)%str,array_id))
           call nc_check(nf90_put_var(file_id, array_id, grid3d,start=start3d,count=varcount3d))

           call nc_check(nf90_close(file_id))
        endif
        
        deallocate(copy)
        return
     end subroutine 

     subroutine read_netcdf_4d(varname,filename,var)
        character(len=*), intent(in) :: varname
        character(len=*), intent(in) :: filename
      
        real(kind=dp), allocatable, intent(out) :: var(:,:,:,:) 
        
        !Parmeter
        integer, parameter :: numofdims = 4 !We can assume its a 4d variable

        !Local netcdf variables
        integer :: ncid
        integer :: varid
 
        integer :: dimids(numofdims), dim_length(numofdims)
    
        integer :: i
 
        call nc_check(nf90_open(filename, nf90_nowrite, ncid))

        call nc_check(nf90_inq_varid(ncid,varname,varid))

        call nc_check(nf90_inquire_variable(ncid,varid,dimids=dimids))
        
        do i=1,numofdims
           call nc_check(nf90_inquire_dimension(ncid,dimids(i),len=dim_length(i)))
        enddo 
      
        allocate(var(dim_length(1),dim_length(2),dim_length(3),dim_length(4)))
        call nc_check(nf90_get_var(ncid,varid,var))

        return 
     end subroutine 

     subroutine read_netcdf_4d_verbose(varname,filename,var,hour)
        character(len=*), intent(in) :: varname
        character(len=*), intent(in) :: filename

        integer, intent(in)          :: hour

        real(kind=dp), allocatable, intent(out) :: var(:,:,:,:)

        !Parmeter
        integer, parameter :: numofdims = 4 !We can assume its a 4d variable

        !Local netcdf variables
        integer :: ncid
        integer :: varid

        integer :: dimids(numofdims), dim_length(numofdims)

        integer :: i

        integer :: start(numofdims), varcount(numofdims)

        call nc_check(nf90_open(filename, nf90_nowrite, ncid))

        call nc_check(nf90_inq_varid(ncid,varname,varid))

        call nc_check(nf90_inquire_variable(ncid,varid,dimids=dimids))

        do i=1,numofdims
           call nc_check(nf90_inquire_dimension(ncid,dimids(i),len=dim_length(i)))
        enddo

        start = [1,1,1,hour]
        varcount = [dim_length(1),dim_length(2),dim_length(3),1]

        allocate(var(dim_length(1),dim_length(2),dim_length(3),1))
  
        call nc_check(nf90_get_var(ncid,varid,var,start=start, count=varcount))

        return
     end subroutine

     subroutine read_netcdf_3d(varname,filename,var)
        character(len=*), intent(in) :: varname
        character(len=*), intent(in) :: filename

        real(kind=dp), allocatable, intent(out) :: var(:,:,:)

        !Parmeter
        integer, parameter :: numofdims = 3 !We can assume its a 3d variable

        !Local netcdf variables
        integer :: ncid
        integer :: varid

        integer :: dimids(numofdims), dim_length(numofdims)

        integer :: i

        call nc_check(nf90_open(filename, nf90_nowrite, ncid))

        call nc_check(nf90_inq_varid(ncid,varname,varid))

        call nc_check(nf90_inquire_variable(ncid,varid,dimids=dimids))

        do i=1,numofdims
           call nc_check(nf90_inquire_dimension(ncid,dimids(i),len=dim_length(i)))
        enddo

        allocate(var(dim_length(1),dim_length(2),dim_length(3)))

        call nc_check(nf90_get_var(ncid,varid,var))

        return
     end subroutine

     subroutine read_netcdf_3d_verbose(varname,filename,var,hour)
        character(len=*), intent(in) :: varname
        character(len=*), intent(in) :: filename

        integer, intent(in)          :: hour

        real(kind=dp), allocatable, intent(out) :: var(:,:,:)
        
        !Parmeter
        integer, parameter :: numofdims = 3 !We can assume its a 3d variable

        !Local netcdf variables
        integer :: ncid
        integer :: varid

        integer :: dimids(numofdims), dim_length(numofdims)

        integer :: i
   
        integer :: start(numofdims), varcount(numofdims) 

        call nc_check(nf90_open(filename, nf90_nowrite, ncid))

        call nc_check(nf90_inq_varid(ncid,varname,varid))

        call nc_check(nf90_inquire_variable(ncid,varid,dimids=dimids))

        do i=1,numofdims
           call nc_check(nf90_inquire_dimension(ncid,dimids(i),len=dim_length(i)))
        enddo

        start = [1,1,hour]
        varcount = [dim_length(1),dim_length(2),1]

        allocate(var(dim_length(1),dim_length(2),1))

        call nc_check(nf90_get_var(ncid,varid,var,start=start, count=varcount))

        return
     end subroutine

     subroutine write_netcdf_2d(var,varname,filename,units)
       use netcdf

       real(kind=dp), intent(in)    :: var(:,:)
       character(len=*), intent(in) :: varname
       character(len=*), intent(in) :: filename
       character(len=*), intent(in) :: units
       

       integer, parameter :: numdims=2
       integer :: dimsx,dimsy

       integer :: file_id, xdim_id, ydim_id, timedim_id
       integer :: array_id, xvar_id, yvar_id
       integer :: start(numdims),varcount(numdims)
       integer, dimension(numdims) :: arrdims

       integer :: i, counter

       real(kind=dp) :: lon(96), lat(48)

       dimsx = size(var,1)
       dimsy = size(var,2)

       varcount = (/ dimsx, dimsy /)
       start = (/ 1, 1/)

       lon = (/(real(counter)*3.75,counter=0,95)/)
       lat = (/-87.159, -83.479, -79.777,  -76.070, -72.362, -68.652, &
               -64.942, -61.232, -57.521, -53.810, -50.099, -46.389, -42.678, -38.967, &
               -35.256, -31.545 , -27.833, -24.122, -20.411, -16.700, -12.989,-9.278, &
               -5.567, -1.856, 1.856, 5.567, 9.278, 12.989, 16.700, 20.411, &
               24.122, 27.833, 31.545, 35.256, 38.967, 42.678, 46.389, 50.099, &
               53.810, 57.521, 61.232, 64.942, 68.652, 72.362, 76.070, 79.777, &
               83.479, 87.159/)

      call nc_check(nf90_create(path=filename,cmode=NF90_CLOBBER,ncid=file_id))

             ! define the dimensions
      call nc_check(nf90_def_dim(file_id, 'Lon', dimsx, xdim_id))
      call nc_check(nf90_def_dim(file_id, 'Lat', dimsy, ydim_id))

           !Assign lat and lon ids and units
      call nc_check(nf90_def_var(file_id,'Lon',NF90_REAL,xdim_id,xvar_id))
      call nc_check(nf90_def_var(file_id,'Lat',NF90_REAL,ydim_id,yvar_id))

      call nc_check(nf90_put_att(file_id,xvar_id,"units",'degrees_north'))
      call nc_check(nf90_put_att(file_id,yvar_id,"units",'degrees_east'))
           ! now that the dimensions are defined, we can define variables on
           ! them,...
      arrdims = (/ xdim_id, ydim_id/)

      call nc_check(nf90_def_var(file_id,varname,NF90_REAL,arrdims,array_id))

      call nc_check(nf90_put_att(file_id, array_id, "units", units))

      call nc_check(nf90_enddef(file_id))

      !Write out the values
      call nc_check(nf90_put_var(file_id, array_id, var,start=start, count=varcount))

      call nc_check(nf90_put_var(file_id, xvar_id, lon))

      call nc_check(nf90_put_var(file_id, yvar_id, lat))
      ! close; done
      call nc_check(nf90_close(file_id))
     end subroutine 

     subroutine write_netcdf_2d_non_met_data(var,varname,filename,units)
       real(kind=dp), intent(in)    :: var(:,:)
       character(len=*), intent(in) :: varname
       character(len=*), intent(in) :: filename
       character(len=*), intent(in) :: units

       integer, parameter :: numdims=2
       integer :: dimsx,dimsy

       integer :: file_id, xdim_id, ydim_id, timedim_id
       integer :: array_id, xvar_id, yvar_id
       integer :: start(numdims),varcount(numdims)
       integer, dimension(numdims) :: arrdims

       integer :: i, counter

       dimsx = size(var,1)
       dimsy = size(var,2)

       varcount = (/ dimsx, dimsy /)
       start = (/ 1, 1/)

       call nc_check(nf90_create(path=filename,cmode=NF90_CLOBBER,ncid=file_id))

       call nc_check(nf90_def_dim(file_id, 'X', dimsx, xdim_id))
       call nc_check(nf90_def_dim(file_id, 'Y', dimsy, ydim_id))

       arrdims = (/ xdim_id, ydim_id/)

       call nc_check(nf90_def_var(file_id,varname,NF90_REAL,arrdims,array_id))

       call nc_check(nf90_put_att(file_id, array_id, "units", units))

       call nc_check(nf90_enddef(file_id))

       !Write out the values
       call nc_check(nf90_put_var(file_id, array_id, var,start=start, count=varcount))

       call nc_check(nf90_close(file_id))
     end subroutine

     subroutine write_netcdf_2d_andrew_stuff(var,varname,filename,units)
       use netcdf

       real(kind=dp), intent(in)    :: var(:,:)
       character(len=*), intent(in) :: varname
       character(len=*), intent(in) :: filename
       character(len=*), intent(in) :: units


       integer, parameter :: numdims=2
       integer :: dimsx,dimsy

       integer :: file_id, xdim_id, ydim_id, timedim_id
       integer :: array_id, xvar_id, yvar_id
       integer :: start(numdims),varcount(numdims)
       integer, dimension(numdims) :: arrdims

       integer :: i, counter

       dimsx = size(var,1)
       dimsy = size(var,2)

       varcount = (/ dimsx, dimsy /)
       start = (/ 1, 1/)

      call nc_check(nf90_create(path=filename,cmode=NF90_CLOBBER,ncid=file_id))

      ! define the dimensions
      call nc_check(nf90_def_dim(file_id, 'Input', dimsx, xdim_id))
      call nc_check(nf90_def_dim(file_id, 'Time', dimsy, ydim_id))


          ! now that the dimensions are defined, we can define variables on
           ! them,...
      arrdims = (/ xdim_id, ydim_id/)

      call nc_check(nf90_def_var(file_id,varname,NF90_REAL,arrdims,array_id))

      call nc_check(nf90_put_att(file_id, array_id, "units", units))

      call nc_check(nf90_enddef(file_id))

      !Write out the values
      call nc_check(nf90_put_var(file_id, array_id, var,start=start, count=varcount))

      ! close; done
      call nc_check(nf90_close(file_id))
     end subroutine 

     subroutine read_netcdf_2d_dp(varname,filename,var)
        character(len=*), intent(in) :: varname
        character(len=*), intent(in) :: filename

        real(kind=dp), allocatable, intent(out) :: var(:,:)

        !Parmeter
        integer, parameter :: numofdims = 2 !We can assume its a 2d variable

        !Local netcdf variables
        integer :: ncid
        integer :: varid

        integer :: dimids(numofdims), dim_length(numofdims)

        integer :: i

        call nc_check(nf90_open(filename, nf90_nowrite, ncid))

        call nc_check(nf90_inq_varid(ncid,varname,varid))

        call nc_check(nf90_inquire_variable(ncid,varid,dimids=dimids))

        do i=1,numofdims
           call nc_check(nf90_inquire_dimension(ncid,dimids(i),len=dim_length(i)))
        enddo

        allocate(var(dim_length(1),dim_length(2)))

        call nc_check(nf90_get_var(ncid,varid,var))
        call nc_check(nf90_close(ncid))
        return
     end subroutine

     subroutine nc_check(status,worker,message)
         use netcdf
         
         integer, intent (in) :: status
         integer, intent(in), optional :: worker
         character(len=*), intent(in), optional :: message

         if(status /= nf90_noerr) then
            print *, trim(nf90_strerror(status))
            if(present(worker)) print *, 'processor',worker
            if(present(message)) print *, message
            stop "Stopped"
         end if
     end subroutine nc_check 

    subroutine read_era_data_full(filename,grid,era_data)
      use netcdf

      use mod_utilities, only : era_data_type, grid_type
      use stringtype, only    : string
      
      type(grid_type), intent(in)         :: grid

      character(len=*), intent(in)        :: filename

      type(era_data_type), intent(out) :: era_data

      !Local stuff
      real(kind=dp), allocatable :: tgrid(:,:,:,:),ugrid(:,:,:,:),vgrid(:,:,:,:),qgrid(:,:,:,:)
      real(kind=dp), allocatable :: psgrid(:,:,:)

      call read_netcdf_4d('Temperature',filename,tgrid)

      call read_netcdf_4d('U-wind',filename,ugrid)

      call read_netcdf_4d('V-wind',filename,vgrid)

      call read_netcdf_4d('Specific_Humidity',filename,qgrid)

      call read_netcdf_3d('logp',filename,psgrid)

      allocate(era_data%eravariables(4,grid%xgrid,grid%ygrid,size(tgrid,3),size(tgrid,4)))
      allocate(era_data%era_logp(grid%xgrid,grid%ygrid,size(tgrid,4)))

      era_data%eravariables(1,:,:,:,:) = tgrid
      era_data%eravariables(2,:,:,:,:) = ugrid
      era_data%eravariables(3,:,:,:,:) = vgrid
      era_data%eravariables(4,:,:,:,:) = qgrid
      era_data%era_logp = psgrid
     
    end subroutine  

    !-----------Pnetcdf Routines----------!

    subroutine read_era_data_parallel(filename,res,mpi_res,grid,era_data)
      use mpi
      use netcdf

      use mod_utilities, only : era_data_type, mpi_type, grid_type, reservoir_type
      use stringtype, only    : string

      type(mpi_type), intent(in)          :: mpi_res
      type(grid_type), intent(in)         :: grid
      type(reservoir_type), intent(in)    :: res
       
      character(len=*), intent(in)        :: filename

      type(era_data_type), intent(out) :: era_data
   
      !Local netcdf stuff
      integer :: start4d(4), start3d(3)
      integer :: count4d(4), count3d(3)
      integer :: ncid, varid
      integer :: dimids(4), dim_length(4)
      integer :: i,j

      integer, parameter :: maxnum_of_dims=4
      integer, parameter :: num_of_era_vars=5

      type(string) :: era_var_names(num_of_era_vars)

      era_var_names(1)%str = 'Temperature'
      era_var_names(2)%str = 'U-wind'
      era_var_names(3)%str = 'V-wind'
      era_var_names(4)%str = 'Specific_Humidity'
      era_var_names(5)%str = 'logp'

      call nc_check(nf90_open(filename, IOR(NF90_NOWRITE, NF90_MPIIO), ncid,comm=mpi_res%mpi_world, info=MPI_INFO_NULL)) 

      do i=1, num_of_era_vars-1
         call nc_check(nf90_inq_varid(ncid,era_var_names(i)%str,varid))
     
         call nc_check(nf90_inquire_variable(ncid,varid,dimids=dimids)) 

         do j=1,maxnum_of_dims
            call nc_check(nf90_inquire_dimension(ncid,dimids(j),len=dim_length(j)))
         enddo     
     
         if(i == 1) then
           !lets allocate era data
           allocate(era_data%eravariables(num_of_era_vars-1,grid%inputxchunk,grid%inputychunk,dim_length(3),dim_length(4)))
         endif 
         
         !check if its a periodicboundary or not 
         if(grid%periodicboundary) then 
           !Do stuff
           start4d = [grid%input_xstart,grid%input_ystart,1,1]
           count4d = [grid%xgrid-grid%input_xstart+1,grid%inputychunk,dim_length(3),dim_length(4)]

           call nc_check(nf90_get_var(ncid,varid,era_data%eravariables(i,1:(grid%xgrid-(grid%input_xstart-1)),:,:,:),start=start4d,count=count4d),mpi_res%proc_num,'first')

           start4d = [1,grid%input_ystart,1,1]
           count4d = [grid%input_xend,grid%inputychunk,dim_length(3),dim_length(4)]

           call nc_check(nf90_get_var(ncid,varid,era_data%eravariables(i,(grid%xgrid-(grid%input_xstart-1))+1:grid%inputxchunk,:,:,:),start=start4d,count=count4d),mpi_res%proc_num,'second')    
         else
           start4d = [grid%input_xstart,grid%input_ystart,1,1]
           count4d = [grid%inputxchunk,grid%inputychunk,dim_length(3),dim_length(4)]

           call nc_check(nf90_get_var(ncid,varid,era_data%eravariables(i,:,:,:,:),start=start4d,count=count4d))      
        endif 
      enddo 
     
      !Time to do logp
      call nc_check(nf90_inq_varid(ncid,era_var_names(num_of_era_vars)%str,varid)) 
      
      allocate(era_data%era_logp(grid%inputxchunk,grid%inputychunk,dim_length(4)))
 
      if(grid%periodicboundary) then
 
        start3d = [grid%input_xstart,grid%input_ystart,1]
        count3d = [grid%xgrid-grid%input_xstart+1,grid%inputychunk,dim_length(4)]

        call nc_check(nf90_get_var(ncid,varid,era_data%era_logp(1:(grid%xgrid-(grid%input_xstart-1)),:,:),start=start3d,count=count3d))

        start3d = [1,grid%input_ystart,1]
        count3d = [grid%input_xend,grid%inputychunk,dim_length(4)]

        call nc_check(nf90_get_var(ncid,varid,era_data%era_logp((grid%xgrid-(grid%input_xstart-1))+1:grid%inputxchunk,:,:),start=start3d,count=count3d))

      else
        start3d = [grid%input_xstart,grid%input_ystart,1]
        count3d = [grid%inputxchunk,grid%inputychunk,dim_length(4)] 

        call nc_check(nf90_get_var(ncid,varid,era_data%era_logp,start=start3d,count=count3d))
      endif 

      if(res%toa_isr_bool) then
        call nc_check(nf90_inq_varid(ncid,'tisr',varid))

        allocate(era_data%era_tisr(grid%inputxchunk,grid%inputychunk,dim_length(4)))

        if(grid%periodicboundary) then

           start3d = [grid%input_xstart,grid%input_ystart,1]
           count3d = [grid%xgrid-grid%input_xstart+1,grid%inputychunk,dim_length(4)]

           call nc_check(nf90_get_var(ncid,varid,era_data%era_tisr(1:(grid%xgrid-(grid%input_xstart-1)),:,:),start=start3d,count=count3d))

           start3d = [1,grid%input_ystart,1]
           count3d = [grid%input_xend,grid%inputychunk,dim_length(4)]

           call nc_check(nf90_get_var(ncid,varid,era_data%era_tisr((grid%xgrid-(grid%input_xstart-1))+1:grid%inputxchunk,:,:),start=start3d,count=count3d))

        else
           start3d = [grid%input_xstart,grid%input_ystart,1]
           count3d = [grid%inputxchunk,grid%inputychunk,dim_length(4)]

           call nc_check(nf90_get_var(ncid,varid,era_data%era_tisr,start=start3d,count=count3d))
        endif
      endif

      call nc_check(nf90_close(ncid))
    end subroutine  
    
    subroutine read_speedy_data_parallel(filename,mpi_res,grid,speedy_data)
      use mpi
      use netcdf

      use mod_utilities, only : speedy_data_type, mpi_type, grid_type
      use stringtype, only    : string

      type(mpi_type), intent(in)          :: mpi_res
      type(grid_type), intent(in)         :: grid
       
      character(len=*), intent(in)        :: filename

      type(speedy_data_type), intent(out) :: speedy_data
   
      !Local netcdf stuff
      integer :: start4d(4), start3d(3)
      integer :: count4d(4), count3d(3)
      integer :: ncid, varid
      integer :: dimids(4), dim_length(4)
      integer :: i,j

      integer, parameter :: maxnum_of_dims=4
      integer, parameter :: num_of_speedy_vars=5

      type(string) :: speedy_var_names(num_of_speedy_vars)

      speedy_var_names(1)%str = 'Temperature'
      speedy_var_names(2)%str = 'U-wind'
      speedy_var_names(3)%str = 'V-wind'
      speedy_var_names(4)%str = 'Specific_Humidity'
      speedy_var_names(5)%str = 'logp'

      call nc_check(nf90_open(filename, IOR(NF90_NOWRITE, NF90_MPIIO), ncid,comm=mpi_res%mpi_world, info=MPI_INFO_NULL)) 
    
      do i=1, num_of_speedy_vars-1
         call nc_check(nf90_inq_varid(ncid,speedy_var_names(i)%str,varid))
     
         call nc_check(nf90_inquire_variable(ncid,varid,dimids=dimids)) 

         do j=1,maxnum_of_dims
            call nc_check(nf90_inquire_dimension(ncid,dimids(j),len=dim_length(j)))
         enddo     
     
         if(i == 1) then
           !lets allocate speedy data
           allocate(speedy_data%speedyvariables(num_of_speedy_vars-1,grid%inputxchunk,grid%inputychunk,dim_length(3),dim_length(4)))
         endif 
         
         !check if its a periodicboundary or not 
         if(grid%periodicboundary) then 
           !Do stuff

           start4d = [grid%input_xstart,grid%input_ystart,1,1]
           count4d = [grid%xgrid-grid%input_xstart+1,grid%inputychunk,dim_length(3),dim_length(4)] 
           call nc_check(nf90_get_var(ncid,varid,speedy_data%speedyvariables(i,1:(grid%xgrid-(grid%input_xstart-1)),:,:,:),start=start4d,count=count4d))

   
           start4d = [1,grid%input_ystart,1,1]
           count4d = [grid%input_xend,grid%inputychunk,dim_length(3),dim_length(4)]

           call nc_check(nf90_get_var(ncid,varid,speedy_data%speedyvariables(i,(grid%xgrid-(grid%input_xstart-1))+1:grid%inputxchunk,:,:,:),start=start4d,count=count4d))
         else
           start4d = [grid%input_xstart,grid%input_ystart,1,1]
           count4d = [grid%inputxchunk,grid%inputychunk,dim_length(3),dim_length(4)]

           call nc_check(nf90_get_var(ncid,varid,speedy_data%speedyvariables(i,:,:,:,:),start=start4d,count=count4d))      
        endif 
      enddo 
     
      !Time to do logp
      call nc_check(nf90_inq_varid(ncid,speedy_var_names(num_of_speedy_vars)%str,varid)) 
      
      allocate(speedy_data%speedy_logp(grid%inputxchunk,grid%inputychunk,dim_length(4)))
 
      if(grid%periodicboundary) then
 
        start3d = [grid%input_xstart,grid%input_ystart,1]
        count3d = [grid%xgrid-grid%input_xstart+1,grid%inputychunk,dim_length(4)]

        call nc_check(nf90_get_var(ncid,varid,speedy_data%speedy_logp(1:(grid%xgrid-(grid%input_xstart-1)),:,:),start=start3d,count=count3d))

        start3d = [1,grid%input_ystart,1]
        count3d = [grid%input_xend,grid%inputychunk,dim_length(4)]

        call nc_check(nf90_get_var(ncid,varid,speedy_data%speedy_logp((grid%xgrid-(grid%input_xstart-1))+1:grid%inputxchunk,:,:),start=start3d,count=count3d))

      else
        start3d = [grid%input_xstart,grid%input_ystart,1]
        count3d = [grid%inputxchunk,grid%inputychunk,dim_length(4)] 

        call nc_check(nf90_get_var(ncid,varid,speedy_data%speedy_logp,start=start3d,count=count3d))
      endif 

      call nc_check(nf90_close(ncid))
    end subroutine
end module mod_io
