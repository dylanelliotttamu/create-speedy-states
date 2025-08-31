module mpires
   use mpi
   use mod_utilities, only : dp, reservoir_type, mpi_type, state_vector_type
   use resdomain, only : getxyresextent,getoverlapindices,tileoverlapgrid4d,grid
   use mod_io, only : write_netcdf
   use mod_calendar, only : calendar, get_current_time_delta_hour
   implicit none
   
   type(mpi_type) :: mpi_res
   type(state_vector_type) :: internal_state_vector

   !Interface so you can put scalars and 1d arrays
   !I dont think you need 2d or higher versions of this
   !Better to do local calculations and get a scalar or array 
   !and then use this compared to send masssive arrays to get the average
   interface global_mpi_average_of_array
     module procedure global_average_of_array1d
     module procedure global_average_of_array_scalar
   end interface 
   
   interface mpi_standardize_data
     module procedure mpi_standardize_data5d
   end interface 

   contains
     subroutine startmpi()
       !Your basic mpi starting routine for fortran

       call mpi_init(mpi_res%ierr)
       call mpi_comm_size(MPI_COMM_WORLD,mpi_res%numprocs,mpi_res%ierr)
       call mpi_comm_rank(MPI_COMM_WORLD, mpi_res%proc_num,mpi_res%ierr)
   
       mpi_res%mpi_world = MPI_COMM_WORLD
       !2d domain break down makes this more complicated 
       !Need to make sure its an even number of processors
       !or 1 for testings
       if(mod(grid%speedygridnum,mpi_res%numprocs).ne.0.and.mod(grid%xgrid,mpi_res%numprocs).ne.0.and.mod(grid%ygrid,mpi_res%numprocs).ne.0) then
         if(mpi_res%proc_num.eq.0) then 
            print *, 'This code only works for evenly divisble # of processors of',grid%speedygridnum
         endif 
         call killmpi()
       endif 
       
       if(mpi_res%proc_num == 0) then
          mpi_res%is_root = .true.
       endif 
     end subroutine

     subroutine killmpi()
       if (mpi_res%is_root) print *, 'cleaning up mpi'

       !call MPI_Abort(mpi_res%mpi_world,0, mpi_res%ierr)
       call mpi_finalize(mpi_res%ierr)
       if(mpi_res%is_root) then
         print *, 'killing program'
       endif 
       stop
     end subroutine 

     subroutine predictionmpicontroller(res,timestep,outvec,feedbackvec)
        !main routine to wrap the custon mpi send and receive
       
        real(kind=dp), intent(in)        :: outvec(:)
        integer, intent(in)              :: timestep
        type(reservoir_type), intent(in) :: res

        real(kind=dp), intent(out), allocatable :: feedbackvec(:)

        allocate(feedbackvec(res%workernuminputs))

        call sendrecievegrid(res,outvec,feedbackvec(1:res%workernuminputs-res%tisr_size_input),timestep) 
    
        if(res%toa_isr_bool) then
            feedbackvec(res%workernuminputs-res%tisr_size_input+1:res%workernuminputs) = res%predictiondata(res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels+1:res%workernuminputs,res%synclength/res%timestep+timestep)
        endif
 
        return 
      end subroutine 

      subroutine sendrecievegrid(res,localgrid,feedback,timestep)
        !Custom mpi send and receive function
        !Worker sends the local data and recieves the data from the necessary
        !neighboring workers
        !The root node is special it reconstructs the full 3d state vector for
        !each variable and does the writing to the disk
        use resdomain, only : tile_4d_and_logp_to_local_state_input, tile_4d_and_logp_state_vec_res1d, unstandardize_state_vec_input
        use mod_utilities, only : unstandardize_data, standardize_data_given_pars3d

        type(reservoir_type), intent(in) :: res

        real(kind=dp),intent(in)               :: localgrid(:)
        real(kind=dp),intent(out)              :: feedback(:)
        
        integer, intent(in) :: timestep
        
        real(kind=dp), allocatable :: wholegrid4d(:,:,:,:),notworkerfeedback4d(:,:,:,:),wholegrid2d(:,:),notworkerfeedback2d(:,:)
        real(kind=dp), allocatable :: forecast_4d(:,:,:,:), forecast_2d(:,:)
        real(kind=dp), allocatable :: sendreceivedata(:), temp4d(:,:,:,:), temp2d(:,:)
        real(kind=dp), allocatable :: copy_truth_vec(:)

        integer, parameter :: root=0
        integer :: i, recieverequest, sendrequest, from, to, tag, local_domain_size, receive_size
        integer :: localres_xstart,localres_xend,localres_ystart,localres_yend,localresxchunk,localresychunk
        integer :: localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinputxchunk,localinputychunk
        integer :: status(MPI_STATUS_SIZE)

        logical, parameter :: setflag=.False.
        logical            :: localpole,localperiodicboundary
       
        character(len=18) :: res_out_root
        character(len=3)  :: file_end
        character(len=6)  :: trial_word
        character(len=2)  :: month
        character(len=4)  :: year
        character(len=2)  :: day
        character(len=2)  :: hour
        character(len=:), allocatable :: date_file
        character(len=:), allocatable :: res_out_file_name 

        !The receiving part of the routine
        !Gets all of the outvecs from each worker
        !and gives it to the master node (worker == 0) 
        !Master node reconstructs the whole global set vector and
        !then writes it out to the disk
        if(mpi_res%is_root) then
           allocate(wholegrid4d(res%predictvars,grid%xgrid,grid%ygrid,res%heightlevels))
           allocate(wholegrid2d(grid%xgrid,grid%ygrid))

           allocate(forecast_4d(res%predictvars,grid%xgrid,grid%ygrid,res%heightlevels))
           allocate(forecast_2d(grid%xgrid,grid%ygrid))
   
           allocate(temp4d(res%predictvars,grid%resxchunk,grid%resychunk,res%heightlevels))
           allocate(temp2d(grid%resxchunk,grid%resychunk))

           wholegrid4d = 0
           wholegrid2d = 0
 
           call tile_4d_and_logp_state_vec_res1d(res,localgrid,mpi_res%proc_num,temp4d,temp2d)

           wholegrid4d(:,grid%res_xstart:grid%res_xend,grid%res_ystart:grid%res_yend,:) = temp4d
           wholegrid2d(grid%res_xstart:grid%res_xend,grid%res_ystart:grid%res_yend) = temp2d
           
           deallocate(temp4d)
           deallocate(temp2d)
        endif

        tag = 11

        call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)

        if(.not.(mpi_res%is_root)) then
          local_domain_size = size(localgrid)
          allocate(sendreceivedata(local_domain_size))

          sendreceivedata = localgrid
          to = root

          call MPI_SEND(sendreceivedata,local_domain_size,MPI_DOUBLE_PRECISION,to,tag,mpi_res%mpi_world,mpi_res%ierr)
          deallocate(sendreceivedata)
        endif

        call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)

        if(mpi_res%is_root) then
           do i=1,mpi_res%numprocs-1
              !We need the xy grid for our receiving grid
              call getxyresextent(mpi_res%numprocs,i,localres_xstart,localres_xend,localres_ystart,localres_yend,localresxchunk,localresychunk)
              call getsend_receive_size_res(res,i,receive_size)

              allocate(sendreceivedata(receive_size))
              allocate(temp4d(res%predictvars,localresxchunk,localresychunk,res%heightlevels))
              allocate(temp2d(localresxchunk,localresychunk))

              from = i

              call MPI_RECV(sendreceivedata,receive_size,MPI_DOUBLE_PRECISION,from,tag,mpi_res%mpi_world,MPI_STATUS_IGNORE,mpi_res%ierr)

              call tile_4d_and_logp_state_vec_res1d(res,sendreceivedata,i,temp4d,temp2d)

              wholegrid4d(:,localres_xstart:localres_xend,localres_ystart:localres_yend,:) = temp4d
              wholegrid2d(localres_xstart:localres_xend,localres_ystart:localres_yend) = temp2d

              deallocate(sendreceivedata)
              deallocate(temp4d)
              deallocate(temp2d)
           enddo
        endif

        if(mpi_res%is_root) then
           !Make sure we dont wander too far away from realistic values of
           !specific humidity 

           !where(wholegrid4d(4,:,:,:) < -0.04)
           !      wholegrid4d(4,:,:,:) = -0.04
           !endwhere

           !where(wholegrid4d(4,:,:,:) > 23.0)
           !      wholegrid4d(4,:,:,:) = 23.0_dp
           !endwhere
           
           res_out_root='res_prediction_era'
           trial_word = 'trial_'
           file_end = '.nc'
           
           call get_current_time_delta_hour(calendar,(res%traininglength+res%synclength+res%prediction_markers(res%current_trial_number)))!*res%timestep)

           write(year,'(I4.4)') calendar%currentyear
           write(month,'(I2.2)') calendar%currentmonth
           write(day,'(I2.2)') calendar%currentday
           write(hour,'(I2.2)') calendar%currenthour

           date_file = month//'_'//day//'_'//year//'_'//hour
           res_out_file_name = res_out_root//res%trial_name//trial_word//date_file//file_end

           call write_netcdf(res,wholegrid4d,wholegrid2d,timestep,res_out_file_name)
        endif

        !Writes the truth data (remember the speedy data is chunked by xy so no
        !worker has all of it to write)
        !TODO need to figure out if I can improve the mpi logic so there is less
        !waiting by the non-writing workers   


        if(timestep == 1) then
          allocate(copy_truth_vec, source=res%predictiondata(1:res%workernuminputs - res%tisr_size_input,res%synclength/res%timestep))
          call unstandardize_state_vec_input(res,copy_truth_vec)
          call write_truth_data(res,copy_truth_vec,timestep)
          deallocate(copy_truth_vec)

          allocate(copy_truth_vec, source=res%predictiondata(1:res%workernuminputs - res%tisr_size_input,res%synclength/res%timestep+timestep))
          call unstandardize_state_vec_input(res,copy_truth_vec)
          call write_truth_data(res,copy_truth_vec,timestep+1)
          deallocate(copy_truth_vec)
        else
          allocate(copy_truth_vec, source=res%predictiondata(1:res%workernuminputs - res%tisr_size_input,res%synclength/res%timestep+timestep))
          call unstandardize_state_vec_input(res,copy_truth_vec)
          call write_truth_data(res,copy_truth_vec,timestep+1)
          deallocate(copy_truth_vec)
        endif


        
        !Now we use the master node to distribute the feedback vector to all of
        !the workers
        if(mpi_res%is_root) then
          call tile_4d_and_logp_to_local_state_input(res,res%irank,wholegrid4d,wholegrid2d,feedback)
        endif 
       
        if(mpi_res%is_root) then
          do i=1,mpi_res%numprocs-1
             !get xy extent of the ith processor to send
             !Fixed major mistake was tiling everything for the root worker only

             print *, 'rank zero sending data to rank',i
             call getsend_receive_size_input(res,i,receive_size)

             print *,'getsend_receive_size_input',receive_size

             allocate(sendreceivedata(receive_size))

             call tile_4d_and_logp_to_local_state_input(res,i,wholegrid4d,wholegrid2d,sendreceivedata)

             print *, 'size(sendreceivedata)'

             to = i

             call MPI_SEND(sendreceivedata,size(sendreceivedata),MPI_DOUBLE_PRECISION,to,tag,mpi_res%mpi_world,mpi_res%ierr)

             deallocate(sendreceivedata)

           enddo
        endif

        call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr) 

        if(.not.(mpi_res%is_root)) then
          call getsend_receive_size_input(res,res%irank,receive_size)

          print *, 'receiving rank',i,'receive_size',receive_size

          allocate(sendreceivedata(receive_size))

          from = root

          call MPI_RECV(sendreceivedata,receive_size,MPI_DOUBLE_PRECISION,from,tag,mpi_res%mpi_world,MPI_STATUS_IGNORE,mpi_res%ierr)

          feedback = sendreceivedata
          deallocate(sendreceivedata)

        endif

        return 
     end subroutine 

     subroutine local_array_mpi_write_netcdf_2d(res,localgrid)
       type(reservoir_type), intent(in) :: res
  
       real(kind=dp),intent(in)               :: localgrid(:) 
     end subroutine 

     subroutine getsend_receive_size_res(res,processor,arraysize)
       type(reservoir_type), intent(in) :: res

       integer, intent(in)  :: processor
       integer, intent(out) :: arraysize
 
       !local stuff 
       integer :: localres_xstart,localres_xend,localres_ystart,localres_yend,localresxchunk,localresychunk 
       
       call getxyresextent(mpi_res%numprocs,processor,localres_xstart,localres_xend,localres_ystart,localres_yend,localresxchunk,localresychunk) 
     
       arraysize = localresxchunk*localresychunk*res%predictvars*res%heightlevels + localresxchunk*localresychunk
     end subroutine 
     
     subroutine getsend_receive_size_input(res,processor,arraysize)
       use resdomain, only : get_processor_overlap
       type(reservoir_type), intent(in) :: res
       integer, intent(in)  :: processor
       integer, intent(out) :: arraysize

       !local stuff
       integer :: localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinputxchunk,localinputychunk
       integer :: proc_overlap
       logical :: localpole,localperiodicboundary
       

       call get_processor_overlap(res,processor,proc_overlap)

       call getoverlapindices(res%numprocs,processor,proc_overlap,localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinputxchunk,localinputychunk,localpole,localperiodicboundary)

       arraysize = localinputxchunk*localinputychunk*res%predictvars*res%heightlevels + localinputxchunk*localinputychunk

     end subroutine 

     subroutine write_truth_data(res,localgrid,timestep)
       !subroutine to write the true data to a file
       
       use resdomain, only : tile_4d_and_logp_state_vec_res1d,tile_4d_and_logp_state_vec_input_to_local_grids,get_trainingdataindices

       !input variables
       real(kind=dp), intent(in)              :: localgrid(:)
       
       integer, intent(in)                    :: timestep

       type(reservoir_type), intent(in)    :: res

       !local variables
       real(kind=dp), allocatable :: wholegrid4d(:,:,:,:), wholegrid2d(:,:)
       real(kind=dp), allocatable :: sendreceivedata(:), temp4d(:,:,:,:), temp2d(:,:)
       
       !mpi and grid local variables
       integer, parameter :: root=0
       integer :: i, recieverequest, sendrequest, from, to, tag, local_domain_size, receive_size
       integer :: localres_xstart,localres_xend,localres_ystart,localres_yend,localresxchunk,localresychunk
       integer :: localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinputxchunk,localinputychunk
       integer :: status(MPI_STATUS_SIZE)
      
       logical, parameter :: setflag=.False.
       logical            :: localpole,localperiodicboundary       

       character(len=9)  :: truth_out_root
       character(len=3)  :: file_end
       character(len=6)  :: trial_word
       character(len=2)  :: month
       character(len=4)  :: year
       character(len=2)  :: day
       character(len=2)  :: hour
       character(len=:), allocatable :: date_file
       character(len=:), allocatable :: truth_out_file_name

       if(mpi_res%is_root) then
           allocate(wholegrid4d(res%predictvars,grid%xgrid,grid%ygrid,res%heightlevels))
           allocate(wholegrid2d(grid%xgrid,grid%ygrid))

           allocate(temp4d(res%predictvars,grid%resxchunk,grid%resychunk,res%heightlevels))
           allocate(temp2d(grid%resxchunk,grid%resychunk))

           wholegrid4d = 0
           wholegrid2d = 0

           call tile_4d_and_logp_state_vec_input_to_local_grids(res,localgrid,mpi_res%proc_num,temp4d,temp2d)

           wholegrid4d(:,grid%res_xstart:grid%res_xend,grid%res_ystart:grid%res_yend,:) = temp4d
           wholegrid2d(grid%res_xstart:grid%res_xend,grid%res_ystart:grid%res_yend) = temp2d

           deallocate(temp4d)
           deallocate(temp2d)
       endif

       tag = 11

       print *, 'here worker,',res%irank 

       call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)

       if(.not.(mpi_res%is_root)) then
         local_domain_size = size(localgrid)
         allocate(sendreceivedata(local_domain_size))

         if(local_domain_size /= size(localgrid)) print *, 'worker',res%irank,'local_domain_size',local_domain_size,'size(localgrid)',size(localgrid)
         print *, 'rank', i,'sending data to master, local_domain_size',local_domain_size,'size(localgrid)',size(localgrid)
         sendreceivedata = localgrid
         to = root

         call MPI_SEND(sendreceivedata,local_domain_size,MPI_DOUBLE_PRECISION,to,tag,mpi_res%mpi_world,mpi_res%ierr)

         deallocate(sendreceivedata)
       endif

       call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)
 
       if(mpi_res%is_root) then
         do i=1,mpi_res%numprocs-1
              !We need the xy grid for our receiving grid
              call getxyresextent(mpi_res%numprocs,i,localres_xstart,localres_xend,localres_ystart,localres_yend,localresxchunk,localresychunk)
              call getsend_receive_size_input(res,i,receive_size)

              print *, 'master recieving from',i
              print *, 'getsend_receive_size_input',receive_size

              allocate(sendreceivedata(receive_size))
              allocate(temp4d(res%predictvars,localresxchunk,localresychunk,res%heightlevels))
              allocate(temp2d(localresxchunk,localresychunk))

              from = i

              !call MPI_IRECV(sendreceivedata,receive_size,MPI_DOUBLE_PRECISION,from,tag,mpi_res%mpi_world,recieverequest,mpi_res%ierr)
              !call MPI_WAIT(recieverequest,status,mpi_res%ierr)

              call MPI_RECV(sendreceivedata,receive_size,MPI_DOUBLE_PRECISION,from,tag,mpi_res%mpi_world,MPI_STATUS_IGNORE,mpi_res%ierr)

              call tile_4d_and_logp_state_vec_input_to_local_grids(res,sendreceivedata,i,temp4d,temp2d)

              wholegrid4d(:,localres_xstart:localres_xend,localres_ystart:localres_yend,:) = temp4d
              wholegrid2d(localres_xstart:localres_xend,localres_ystart:localres_yend) = temp2d

              deallocate(sendreceivedata)
              deallocate(temp4d)
              deallocate(temp2d)
           enddo
       endif   

       if(mpi_res%is_root) then
           truth_out_root = 'era_truth'
           file_end = '.nc'
           trial_word = 'trial_'
           call get_current_time_delta_hour(calendar,(res%traininglength+res%synclength+res%prediction_markers(res%current_trial_number)))!*res%timestep)
           write(year,'(I4.4)') calendar%currentyear
           write(month,'(I2.2)') calendar%currentmonth
           write(day,'(I2.2)') calendar%currentday
           write(hour,'(I2.2)') calendar%currenthour 
           date_file = month//'_'//day//'_'//year//'_'//hour
           truth_out_file_name = truth_out_root//res%trial_name//trial_word//date_file//file_end
           call write_netcdf(res,wholegrid4d,wholegrid2d,timestep,truth_out_file_name)
       endif 
       
       return 
   end subroutine 
   
   subroutine mpi_standardize_data5d(res,inputdata,mean,std)
     !High level routine to get global rms and mean 
     !then standardize each workers data and distribute the 
     !global mean and rms
     use, intrinsic :: ieee_arithmetic
     use mod_utilities, only : standardize_data_given_pars4d
     
     type(reservoir_type), intent(in)       :: res 
     real(kind=dp), intent(inout)           :: inputdata(:,:,:,:,:)
     real(kind=dp), allocatable,intent(out) :: mean(:), std(:)
     
     real(kind=dp) :: localmean, localstd
     integer       :: length, i
     
     length = size(inputdata,1)

     allocate(mean(length),std(length))

     do i=1, length 
        localmean = sum(inputdata(i,:,:,:,:))/size(inputdata(i,:,:,:,:))
        localstd = sqrt(sum((inputdata(i,:,:,:,:) - localmean)**2)/size(inputdata(i,:,:,:,:)))

        if (ISNAN(localstd)) localstd = 0.0

        call global_mpi_average_of_array(localmean)
        call global_mpi_average_of_array(localstd)
       
        call standardize_data_given_pars4d(inputdata(i,:,:,:,:),localmean,localstd)
          
        mean(i) = localmean
        std(i)  = localstd
     end do 

     return
   end subroutine      

   subroutine global_average_of_array_scalar(array)
     !input local array and get the mpi world (global)
     !average
     !This routine is only for a real scalar !NOTE may need a interface
     real(kind=dp), intent(inout) :: array
    
     real(kind=dp)                :: global_sum

     call MPI_ALLreduce(array,global_sum,1,MPI_DOUBLE_PRECISION,MPI_SUM,mpi_res%mpi_world,mpi_res%ierr)
     array = global_sum/mpi_res%numprocs

     return 
   end subroutine
   
   subroutine global_average_of_array1d(array)
     !input local array and get the mpi world (global)
     !average
     !This routine is only for a real 1d vector
     real(kind=dp), intent(inout) :: array(:)
    
     real(kind=dp), allocatable   :: global_sum(:)
     integer                      :: length 

     allocate(global_sum,mold=array)
     length = size(array,1)

     call MPI_ALLreduce(array,global_sum,length,MPI_DOUBLE_PRECISION,MPI_SUM,mpi_res%mpi_world,mpi_res%ierr)
    
     array = global_sum/mpi_res%numprocs
     
     return
   end subroutine  
   
   subroutine distribute_prediction_marker(res)
     !Routine to get random prediction marker and distribute to the network this
     !is thread safe 
     use mod_utilities, only : init_random_seed, shuffle

     type(reservoir_type), intent(inout) :: res 

     integer :: i, markertag, status, root
     integer :: cycle_length !cylc forecast ever x number of hours
     integer :: seasons !we want to average over an entire year

     markertag = 2
     root = 0
     cycle_length = res%synclength
     seasons = 4
     allocate(res%prediction_markers(res%num_predictions))

     do i=0,res%num_predictions-1
        res%prediction_markers(i+1) = cycle_length*i
     enddo 
     !if(mpi_res%is_root) then
        !call init_random_seed(mpi_res%proc_num)
        !call shuffle(600,res%num_predictions,res%prediction_markers)
        !res%prediction_markers =
     !endif 

     !call MPI_Bcast(res%prediction_markers,res%num_predictions,MPI_INT,root,mpi_res%mpi_world,mpi_res%ierr)

     return 
   end subroutine 

  subroutine run_model(grid4d,grid2d,forecast_4d,forecast_2d,res,timestep)
    use mod_utilities, only : unstandardize_data, standardize_data_given_pars3d, e_constant
    use mod_io, only : write_netcdf_speedy_full

    real(kind=dp), intent(in)        :: grid4d(:,:,:,:)
    real(kind=dp), intent(in)        :: grid2d(:,:)

    integer, intent(in)              :: timestep

    type(reservoir_type), intent(inout) :: res

    real(kind=dp), intent(out) :: forecast_4d(:,:,:,:)
    real(kind=dp), intent(out) :: forecast_2d(:,:)

    !local stuff
    real(kind=dp), allocatable :: copy(:,:,:,:)

    integer :: num_of_vars, size_x, size_y, size_z, num_of_standardized_vars
    integer :: i

    call get_current_time_delta_hour(calendar,res%traininglength+res%prediction_markers(res%current_trial_number)+res%synclength+timestep*res%timestep)
    allocate(copy,source=grid4d)

    print *,'before speedy hour forecast specific humidity',minval(copy(4,:,:,:)),maxval(copy(4,:,:,:))

    where(copy(4,:,:,:) < 0.0)
      copy(4,:,:,:) = 0.0
    endwhere

    where(copy(4,:,:,:) > 25.0)
      copy(4,:,:,:) = 25.0
    endwhere
   
    if(.not. allocated(internal_state_vector%variables3d)) then
      num_of_vars = size(grid4d,1)
      size_x = size(grid4d,2)
      size_y = size(grid4d,3)
      size_z = size(grid4d,4)

      allocate(internal_state_vector%variables3d(num_of_vars,size_x,size_y,size_z))
     endif
     if(.not. allocated(internal_state_vector%logp)) then
       size_x = size(grid4d,2)
       size_y = size(grid4d,3)
       allocate(internal_state_vector%logp(size_x,size_y))
     endif

     internal_state_vector%is_safe_to_run_speedy = .True.
     res%run_speedy = .True.

     internal_state_vector%variables3d = copy
     internal_state_vector%logp = grid2d

     internal_state_vector%era_hour = 1 !era hour of the month 1 = 00UTC of the first day of
     internal_state_vector%era_hour_plus_one  = 2!So I dont have to do calendar stuff in

     internal_state_vector%istart = 2
     internal_state_vector%era_start = 3

     internal_state_vector%iyear0 = calendar%currentyear
     internal_state_vector%imont0 = calendar%currentmonth
     internal_state_vector%iday = calendar%currentday
     internal_state_vector%ihour = calendar%currenthour

     call agcm_main(1,1,internal_state_vector)

     call clean_up_speedy()

     print *, 'after speedy specific humidity',minval(internal_state_vector%variables3d(4,:,:,:)),maxval(internal_state_vector%variables3d(4,:,:,:))
     call write_netcdf_speedy_full(internal_state_vector%variables3d,internal_state_vector%logp,timestep,'hybrid_speedy_out.nc')

     where(internal_state_vector%variables3d(4,:,:,:) < 0.0)
          internal_state_vector%variables3d(4,:,:,:) = 0.0_dp
     endwhere

     forecast_4d = internal_state_vector%variables3d
     forecast_2d = internal_state_vector%logp
     
     res%run_speedy = internal_state_vector%is_safe_to_run_speedy
  end subroutine
  
  subroutine clean_up_speedy()
     rewind(21)
     rewind(22)
     rewind(23)
     rewind(24)
     rewind(26)
     rewind(30)
     rewind(2)
     rewind(10)
     rewind(11)
     rewind(13)
     rewind(15)
  end subroutine 
end module mpires

