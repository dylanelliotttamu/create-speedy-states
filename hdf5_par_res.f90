module res_hdf5
   use HDF5
   use mod_utilities, only : dp
   use mpires, only : mpi_res
   use mod_reservoir, only : res

   implicit none
   
   integer :: error  
   contains 
     subroutine writespeedygridhdf5(speedygrid)
        use resdomain, only : getoverlapindices, tileoverlapgrid

        real(kind=dp), intent(inout) :: speedygrid(:,:,:,:,:)

        real(kind=dp), allocatable :: localgrid(:,:,:,:,:)

        character(len=:), allocatable :: filename
        character(len=3), parameter   :: fileend='.h5'
        character(len=19), parameter  :: filebegin='speedygrid_for_proc'
        character(len=4)              :: proc_char
        character(len=:), allocatable :: file_path
             
        character(len=4) :: dsetname='grid'
        
        integer(HID_T) :: file_id
        integer(HID_T) :: dset_id       ! Dataset identifier
        integer(HID_T) :: dspace_id     ! Dataspace identifier
        
        integer(HSIZE_T), dimension(5) :: dims

        integer,dimension(5) :: speedydims
        integer :: rank=5, i
      
        integer :: localinput_xstart, localinput_xend, localinput_ystart, localinput_yend, localinput_xchunk, localinput_ychunk

        logical :: localpole,localperiodicboundary 
        

        file_path = '/scratch/user/troyarcomano/MachineLearning/speedy_dev/speedy_data/'
        
        CALL h5open_f(error)
        
        do i=0, mpi_res%numprocs-1
           call getoverlapindices(mpi_res%numprocs,i,res%overlap,localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinput_xchunk,localinput_ychunk,localpole,localperiodicboundary)
           
           speedydims=shape(speedygrid)
           dims(1) = speedydims(1)
           dims(2) = localinput_xchunk
           dims(3) = localinput_ychunk
           dims(4) = speedydims(4)
           dims(5) = speedydims(5)
           
           allocate(localgrid(dims(1),dims(2),dims(3),dims(4),dims(5)))
           call tileoverlapgrid(speedygrid,mpi_res%numprocs,i,res%overlap,localgrid)

           write(proc_char,'(I4.4)') i
           
           filename = file_path//filebegin//proc_char//fileend

           CALL h5fcreate_f(filename, H5F_ACC_TRUNC_F, file_id,error)
           call hdf5_checker(error)
           
           CALL h5screate_simple_f(rank, dims, dspace_id, error)
           call hdf5_checker(error)

           CALL h5dcreate_f(file_id, dsetname, H5T_NATIVE_DOUBLE, dspace_id, &
                            dset_id, error)        
           call hdf5_checker(error)

           call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, localgrid, dims,error)
           call hdf5_checker(error)

           CALL h5dclose_f(dset_id, error)
           call hdf5_checker(error)
           
           CALL h5sclose_f(dspace_id, error)
           call hdf5_checker(error)

           CALL h5fclose_f(file_id, error)
           call hdf5_checker(error)

           deallocate(localgrid)

        enddo 
        CALL h5close_f(error)
        call hdf5_checker(error)
        return 
     end subroutine writespeedygridhdf5 

     subroutine readhdf5(dat)
     
        real(kind=dp), intent(out), allocatable :: dat(:,:,:,:,:)
        
        character(len=:), allocatable :: filename
        character(len=:), allocatable :: file_path
        character(len=3), parameter   :: fileend='.h5'
        character(len=19), parameter  :: filebegin='speedygrid_for_proc'
        character(len=4)              :: proc_char

        character(len=4) :: dsetname='grid'

        integer(HID_T) :: file_id
        integer(HID_T) :: dset_id       ! Dataset identifier
        integer(HID_T) :: dspace_id     ! Dataspace identifier

        integer(HSIZE_T), dimension(5) :: dims
        integer(HSIZE_T), dimension(5) :: max_dims

        integer :: numvars, row, col, levels, time

        !TODO
        file_path = '/scratch/user/troyarcomano/MachineLearning/speedy_dev/speedy_data/overlap576/'
        write(proc_char,'(I4.4)') res%irank

        filename = file_path//filebegin//proc_char//fileend
        
        call h5open_f(error)

        call h5fopen_f(filename, H5F_ACC_RDWR_F, file_id, error)

        call h5dopen_f(file_id, dsetname, dset_id, error)

        call h5dget_space_f(dset_id, dspace_id,error)

        call h5sget_simple_extent_dims_f(dspace_id,dims, max_dims, error)

        numvars = dims(1)
        row = dims(2)
        col = dims(3)
        levels = dims(4)
        time = dims(5)

        allocate(dat(numvars,row,col,levels,time))

        call h5dread_f(dset_id, H5T_NATIVE_DOUBLE, dat, dims, error)

        call h5close_f(error)
        
        return 
     end subroutine

     subroutine hdf5_checker(error)
       
       integer, intent(in) :: error
       
       if(error.ne.0) then
         print *, 'HDF5 error',error
       endif

     end subroutine 
end module res_hdf5  
