module mod_io  
subroutine writeprediction(prediction)
    use HDF5
    use mpires, only : proc_num
    use resdomain, only : resxchunk, resychunk
    use reservoir, only : dp, chunk_size,predictionlength,predictvars

    real(kind=dp), intent(in) :: prediction(chunk_size,predictionlength)
    real(kind=dp), allocatable :: temp(:,:,:) !,:)

    character(len=3), parameter :: fileend=".h5"
    character(len=15), parameter :: filebegin="respredict_proc"
    character(len=3) :: proc_char
    character(len=21) :: filename

    character(len=4) :: dsetname='grid'

    integer(HID_T) :: file_id
    integer(HID_T) :: dset_id       ! Dataset identifi
    integer(HID_T) :: dspace_id     ! Dataspace identifier

    integer(HSIZE_T), dimension(3) :: dims
    integer :: rank=3
    integer :: error

    !dims(1) = predictvars
    dims(1) = resxchunk
    dims(2) = resychunk
    dims(3) = predictionlength

    write(proc_char,'(I3.3)') proc_num
    filename = filebegin//proc_char//fileend
    
    !allocate(temp(numvars,xchunk,ychunk,predictionlength))
    allocate(temp(resxchunk,resychunk,predictionlength))
    
    temp = reshape(prediction,(/resxchunk,resychunk,predictionlength/))
    !temp = reshape(prediction,(/numvars,xchunk,ychunk,predictionlength/))

    CALL h5open_f(error)

    CALL h5fcreate_f(filename, H5F_ACC_TRUNC_F, file_id, error)
           
    CALL h5screate_simple_f(rank, dims, dspace_id, error)
           
    CALL h5dcreate_f(file_id, dsetname, H5T_NATIVE_DOUBLE, dspace_id, &
                     dset_id, error)
    
    call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE,temp,dims,error)
    
    CALL h5dclose_f(dset_id, error)
           
    CALL h5sclose_f(dspace_id, error)
    
    CALL h5fclose_f(file_id, error)
    
    CALL h5close_f(error)
end subroutine 

subroutine writetruth(truth)
    use HDF5
    use mpires, only : proc_num
    use resdomain, only : resxchunk, resychunk, res_xstart, res_xend, res_ystart, res_yend,&
                          input_xstart, input_xend, input_ystart, input_yend, inputxchunk, inputychunk                          
    use reservoir, only : dp, chunk_size,predictionlength,predictvars

    real(kind=dp), intent(in) :: truth(chunk_size,predictionlength)
    real(kind=dp), allocatable :: temp(:,:,:) !,:)
    real(kind=dp), allocatable :: temp2(:,:,:)

    character(len=3), parameter :: fileend=".h5"
    character(len=10), parameter :: filebegin="truth_proc"
    character(len=4) :: proc_char
    character(len=17) :: filename

    character(len=4) :: dsetname='grid'

    integer(HID_T) :: file_id
    integer(HID_T) :: dset_id       ! Dataset identifi
    integer(HID_T) :: dspace_id     ! Dataspace identifier

    integer(HSIZE_T), dimension(3) :: dims
    integer :: rank=3
    integer :: error

    !dims(1) = predictvars
    dims(1) = resxchunk
    dims(2) = resychunk
    dims(3) = predictionlength

    write(proc_char,'(I4.4)') proc_num
    filename = filebegin//proc_char//fileend

    !allocate(temp(numvars,xchunk,ychunk,predictionlength))
    allocate(temp(inputxchunk,inputychunk,predictionlength))
    allocate(temp2(resxchunk,resychunk,predictionlength))

    temp = reshape(truth,(/inputxchunk,inputychunk,predictionlength/))
    !temp = reshape(prediction,(/numvars,xchunk,ychunk,predictionlength/))
    temp2 = temp(res_xstart:res_xend,res_ystart:res_yend,:)

    CALL h5open_f(error)

    CALL h5fcreate_f(filename, H5F_ACC_TRUNC_F, file_id, error)

    CALL h5screate_simple_f(rank, dims, dspace_id, error)

    CALL h5dcreate_f(file_id, dsetname, H5T_NATIVE_DOUBLE, dspace_id, &
                     dset_id, error)

    call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE,temp2,dims,error)

    CALL h5dclose_f(dset_id, error)

    CALL h5sclose_f(dspace_id, error)

    CALL h5fclose_f(file_id, error)

    CALL h5close_f(error)
end subroutine

end module mod_io
