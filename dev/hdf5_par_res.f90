module res_hdf5
   use HDF5
   use mod_utilities, only : dp
   use mpires, only : mpi_res
   use mod_reservoir, only : res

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

   contains 
     subroutine writespeedygridhdf5(speedygrid)
        use resdomain, only : getoverlapindices, tileoverlapgrid
        use mod_utilities, only : speedy_data_type
        use stringtype, only : string

        type(speedy_data_type), intent(in) :: speedygrid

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

        file_path = '/scratch/user/troyarcomano/MachineLearning/speedy_data/'
        
        CALL h5open_f(error)
        
        do i=0, mpi_res%numprocs-1
           call getoverlapindices(mpi_res%numprocs,i,res%overlap,localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinput_xchunk,localinput_ychunk,localpole,localperiodicboundary)
           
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
           call tileoverlapgrid(speedygrid%speedyvariables,mpi_res%numprocs,i,res%overlap,localgrid5d)
          
           call hdf5_write_var(filename,dsetname(1)%str,localgrid5d)
           deallocate(localgrid5d)
           
           allocate(localgrid3d(dims(2),dims(3),dims(5)))
           call tileoverlapgrid(speedygrid%speedy_logp,mpi_res%numprocs,i,res%overlap,localgrid3d)
 
           call hdf5_write_var(filename,dsetname(2)%str,localgrid3d)
           deallocate(localgrid3d)
        enddo 
        CALL h5close_f(error)
        call hdf5_checker(error)
        return 
     end subroutine writespeedygridhdf5 

     subroutine readhdf5(speedygrid)
        use mod_utilities, only : speedy_data_type
        use stringtype, only    : string

        type(speedy_data_type), intent(inout)  :: speedygrid
        
        character(len=:), allocatable :: filename
        character(len=:), allocatable :: file_path
        character(len=3), parameter   :: fileend='.h5'
        character(len=19), parameter  :: filebegin='speedygrid_for_proc'
        character(len=4)              :: proc_char

        type(string)                  :: dsetname(2)
       
        dsetname(1)%str = 'grid'
        dsetname(2)%str = 'logp'

        file_path = '/scratch/user/troyarcomano/MachineLearning/speedy_data/' !overlap576/'
        write(proc_char,'(I4.4)') res%irank

        filename = file_path//filebegin//proc_char//fileend

        call hdf5_read_var(filename,dsetname(1)%str,speedygrid%speedyvariables)
        call hdf5_read_var(filename,dsetname(2)%str,speedygrid%speedy_logp)

        return 
     end subroutine

     subroutine hdf5_checker(error)
       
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

     function file_exists(filename) result(res)
       character(len=*), intent(in) :: filename
       logical                      :: res

       !Very basic way to check if a file exists
       inquire(file=trim(filename),exist=res)
       
     end function 
end module res_hdf5  
