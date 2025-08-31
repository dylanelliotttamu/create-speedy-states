module mod_io
   use HDF5
   use mod_utilities, only : dp

   implicit none
   
   integer :: error  
   
   !hdf write var interface 
   !writes a new file if its not created
   interface hdf5_write_var
     module procedure hdf5_write_var3d
     module procedure hdf5_write_var5d
   end interface

   !Interface to hdf5_read_var
   !reads hdf5 file for a var user 
   !asked for 
   interface hdf5_read_var
     module procedure hdf5_read_var3d
     module procedure hdf5_read_var5d
   end interface

   interface write_netcdf
     module procedure write_netcdf_4d
     module procedure write_netcdf_4d_logp
   end interface

   contains 
     
     !---------------HDF5 SECTION-----------!
     subroutine writespeedygridhdf5(speedygrid,res)
        !Writes speedygrid for each processor
        use resdomain, only : getoverlapindices, tileoverlapgrid
        use mod_utilities, only : speedy_data_type, reservoir_type
        use stringtype, only : string

        type(speedy_data_type), intent(in) :: speedygrid
        type(reservoir_type), intent(in)   :: res

        real(kind=dp), allocatable :: localgrid5d(:,:,:,:,:)
        real(kind=dp), allocatable :: localgrid3d(:,:,:)

        character(len=:), allocatable :: filename
        character(len=3), parameter   :: fileend='.h5'
        character(len=19), parameter  :: filebegin='speedygrid_for_proc'
        character(len=4)              :: proc_char
        character(len=:), allocatable :: file_path
       
        type(string)   :: dsetname(2)

        integer,dimension(5) :: speedydims, dims
        integer              :: i
      
        integer :: localinput_xstart, localinput_xend, localinput_ystart, localinput_yend, localinput_xchunk, localinput_ychunk

        logical :: localpole,localperiodicboundary 
       
        dsetname(1)%str = 'grid' 
        dsetname(2)%str = 'logp'

        file_path = '/scratch/user/troyarcomano/FortranReservoir/speedy_data/'
        
        CALL h5open_f(error)
        
        do i=0, res%numprocs-1
           call getoverlapindices(res%numprocs,i,res%overlap,localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinput_xchunk,localinput_ychunk,localpole,localperiodicboundary)
           
           speedydims=shape(speedygrid%speedyvariables)
           dims(1) = speedydims(1)
           dims(2) = localinput_xchunk
           dims(3) = localinput_ychunk
           dims(4) = speedydims(4)
           dims(5) = speedydims(5)
         
           write(proc_char,'(I4.4)') i
           filename = file_path//filebegin//proc_char//fileend

           !Creates hdf file 
           !Warning this will destory a old file if its named the same  
           call create_hdf5_file(filename)
 
           allocate(localgrid5d(dims(1),dims(2),dims(3),dims(4),dims(5)))
           call tileoverlapgrid(speedygrid%speedyvariables,res%numprocs,i,res%overlap,localgrid5d)
          
           call hdf5_write_var(filename,dsetname(1)%str,localgrid5d)
           deallocate(localgrid5d)
           
           allocate(localgrid3d(dims(2),dims(3),dims(5)))
           call tileoverlapgrid(speedygrid%speedy_logp,res%numprocs,i,res%overlap,localgrid3d)
 
           call hdf5_write_var(filename,dsetname(2)%str,localgrid3d)
           deallocate(localgrid3d)
        enddo 
        CALL h5close_f(error)
        call hdf5_checker(error)
        return 
     end subroutine writespeedygridhdf5 

     subroutine readhdf5(speedygrid,res)
        !Parallel read each processors data independently (see writehdf5
        !section)
        use mod_utilities, only : speedy_data_type, reservoir_type
        use stringtype, only    : string

        type(speedy_data_type), intent(inout)  :: speedygrid
        type(reservoir_type), intent(in)       :: res

        character(len=:), allocatable :: filename
        character(len=:), allocatable :: file_path
        character(len=3), parameter   :: fileend='.h5'
        character(len=19), parameter  :: filebegin='speedygrid_for_proc'
        character(len=4)              :: proc_char

        type(string)                  :: dsetname(2)
       
        dsetname(1)%str = 'grid'
        dsetname(2)%str = 'logp'

        file_path = '/scratch/user/troyarcomano/FortranReservoir/speedy_data/test_6workers_overlap1/'
        write(proc_char,'(I4.4)') res%irank

        filename = file_path//filebegin//proc_char//fileend
 
        call hdf5_read_var(filename,dsetname(1)%str,speedygrid%speedyvariables)

        call hdf5_read_var(filename,dsetname(2)%str,speedygrid%speedy_logp)

        return 
     end subroutine

     subroutine hdf5_checker(error)
       !Checks hdf5 errors
       integer, intent(in) :: error
       
       if(error.ne.0) then
         print *, 'HDF5 error',error
       endif

     end subroutine
     
     subroutine hdf5_read_var3d(filename,varname,var)
        character(len=*), intent(in) :: filename
        character(len=*), intent(in) :: varname
 
        real(kind=dp), intent(out)   :: var(:,:,:) 

        integer(HID_T) :: file_id
        integer(HID_T) :: dset_id       ! Dataset identifier
        integer(HID_T) :: dspace_id     ! Dataspace identifier

        integer(HSIZE_T), dimension(3) :: dims
        integer(HSIZE_T), dimension(3) :: max_dims

        call h5open_f(error)

        call h5fopen_f(filename, H5F_ACC_RDWR_F, file_id, error)

        call h5dopen_f(file_id, varname, dset_id, error)

        call h5dget_space_f(dset_id, dspace_id,error)

        call h5sget_simple_extent_dims_f(dspace_id,dims, max_dims, error)

        call h5dread_f(dset_id, H5T_NATIVE_DOUBLE, var, dims, error)

        call h5close_f(error)

        return
     end subroutine 
     
     subroutine hdf5_read_var5d(filename,varname,var)
        character(len=*), intent(in) :: filename
        character(len=*), intent(in) :: varname

        real(kind=dp), intent(out)   :: var(:,:,:,:,:)

        integer(HID_T) :: file_id
        integer(HID_T) :: dset_id       ! Dataset identifier
        integer(HID_T) :: dspace_id     ! Dataspace identifier

        integer(HSIZE_T), dimension(5) :: dims
        integer(HSIZE_T), dimension(5) :: max_dims

        call h5open_f(error)

        call h5fopen_f(filename, H5F_ACC_RDWR_F, file_id, error)

        call h5dopen_f(file_id, varname, dset_id, error)

        call h5dget_space_f(dset_id, dspace_id,error)

        call h5sget_simple_extent_dims_f(dspace_id,dims, max_dims, error)

        call h5dread_f(dset_id, H5T_NATIVE_DOUBLE, var, dims, error)

        call h5close_f(error)

        return
     end subroutine

     subroutine hdf5_write_var3d(filename,varname,var)
       character(len=*), intent(in) :: filename
       character(len=*), intent(in) :: varname

       real(kind=dp), intent(in)    :: var(:,:,:)

       integer(HID_T) :: file_id
       integer(HID_T) :: dset_id       ! Dataset identifier
       integer(HID_T) :: dspace_id     ! Dataspace identifier

       integer(HSIZE_T), dimension(3) :: dims
       
       integer, parameter :: rank=3
       
       
       dims = shape(var)

       if(.not.file_exists(filename)) then
          !If file doesnt exist create file
           call h5fcreate_f(filename, H5F_ACC_TRUNC_F, file_id,error)
           call hdf5_checker(error)

           !Make 5d grid
           call h5screate_simple_f(rank, dims, dspace_id, error)
           call hdf5_checker(error)

           !Set stuff up for writing
           call h5dcreate_f(file_id, varname, H5T_NATIVE_DOUBLE, dspace_id, &
                            dset_id, error)
           call hdf5_checker(error)

           !write stuff
           call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, var, dims,error)
           call hdf5_checker(error)

           !close set space
           call h5dclose_f(dset_id, error)
           call hdf5_checker(error)

           !close 5d data space
           call h5sclose_f(dspace_id, error)
           call hdf5_checker(error)

           !close file
           call h5fclose_f(file_id, error)
           call hdf5_checker(error)
       else
           call h5open_f(error)

           call h5fopen_f(filename, H5F_ACC_RDWR_F, file_id, error)
           
           !Make 3d grid
           call h5screate_simple_f(rank, dims, dspace_id, error)
           call hdf5_checker(error)

           !Set stuff up for writing
           call h5dcreate_f(file_id, varname, H5T_NATIVE_DOUBLE, dspace_id, &
                            dset_id, error)
           call hdf5_checker(error)

           !write stuff
           call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, var, dims,error)
           call hdf5_checker(error)

           !close set space
           call h5dclose_f(dset_id, error)
           call hdf5_checker(error)

           !close 3d data space
           call h5sclose_f(dspace_id, error)
           call hdf5_checker(error)

           !close file
           call h5fclose_f(file_id, error)
           call hdf5_checker(error)
       endif 
     
       return 
     end subroutine 
       

     subroutine hdf5_write_var5d(filename,varname,var)
       character(len=*), intent(in) :: filename
       character(len=*), intent(in) :: varname

       real(kind=dp), intent(in)    :: var(:,:,:,:,:)

       integer(HID_T) :: file_id
       integer(HID_T) :: dset_id       ! Dataset identifier
       integer(HID_T) :: dspace_id     ! Dataspace identifier

       integer(HSIZE_T), dimension(5) :: dims

       integer, parameter :: rank=5

       dims = shape(var)

       if(.not.file_exists(filename)) then
          !If file doesnt exist create file
           call h5fcreate_f(filename, H5F_ACC_TRUNC_F, file_id,error)
           call hdf5_checker(error)

           !Make 5d grid
           call h5screate_simple_f(rank, dims, dspace_id, error)
           call hdf5_checker(error)

           !Set stuff up for writing
           call h5dcreate_f(file_id, varname, H5T_NATIVE_DOUBLE, dspace_id, &
                            dset_id, error)
           call hdf5_checker(error)

           !write stuff
           call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, var, dims,error)
           call hdf5_checker(error)

           !close set space
           call h5dclose_f(dset_id, error)
           call hdf5_checker(error)

           !close 5d data space
           call h5sclose_f(dspace_id, error)
           call hdf5_checker(error)

           !close file
           call h5fclose_f(file_id, error)
           call hdf5_checker(error)
      else
           call h5open_f(error)

           call h5fopen_f(filename, H5F_ACC_RDWR_F, file_id, error)

           !Make 5d grid
           call h5screate_simple_f(rank, dims, dspace_id, error)
           call hdf5_checker(error)

           !Set stuff up for writing
           call h5dcreate_f(file_id, varname, H5T_NATIVE_DOUBLE, dspace_id, &
                            dset_id, error)
           call hdf5_checker(error)

           !write stuff
           call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, var, dims,error)
           call hdf5_checker(error)

           !close set space
           call h5dclose_f(dset_id, error)
           call hdf5_checker(error)

           !close 5d data space
           call h5sclose_f(dspace_id, error)
           call hdf5_checker(error)

           !close file
           call h5fclose_f(file_id, error)
           call hdf5_checker(error)
       endif

       return
     end subroutine 
    
     subroutine create_hdf5_file(filename)
       character(len=*), intent(in) :: filename

       integer(HID_T) :: file_id

       !Create file
       call h5fcreate_f(filename, H5F_ACC_TRUNC_F, file_id,error)
       call hdf5_checker(error)
   
       !close file
       call h5fclose_f(file_id, error)
       call hdf5_checker(error)
     end subroutine 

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
       call unstandardize_data(copy,res%mean,res%std)
       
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
       use netcdf

       use stringtype, only : string 
       use mod_utilities, only : unstandardize_data, reservoir_type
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

       type(string) :: units(4)
       type(string) :: varname(4)

       units(1)%str = 'Kelvin'
       varname(1)%str = 'Temperature'

       units(2)%str = 'm/s'
       varname(2)%str = 'U-wind'
       
       units(3)%str = 'm/s'
       varname(3)%str = 'V-wind'

       units(4)%str = 'log(surfacepressure)'
       varname(4)%str = 'logp'

       !copy data
       allocate(copy,source=grid4d)

       !unstandarize the data
       call unstandardize_data(copy,res%mean,res%std)
       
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
               -35.256, -31.545 , 27.833, -24.122, -20.411, -16.700, -12.989, -9.278, &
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
           call nc_check(nf90_def_var(file_id,varname(4)%str,NF90_REAL,arrdims3d,array_id))
           
           call nc_check(nf90_put_att(file_id, array_id, "units", units(4)%str))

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

           call nc_check(nf90_inq_varid(file_id,varname(4)%str,array_id))
           call nc_check(nf90_put_var(file_id, array_id, grid3d,start=start3d,count=varcount3d))

           call nc_check(nf90_close(file_id))
        endif
        return
     end subroutine write_netcdf_4d_logp

     subroutine nc_check(status)
         use netcdf
         integer, intent (in) :: status

         if(status /= nf90_noerr) then
            print *, trim(nf90_strerror(status))
            stop "Stopped"
         end if
      end subroutine nc_check 
end module mod_io
