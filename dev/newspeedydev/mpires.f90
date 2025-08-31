module mpires
   use mpi
   use mod_utilities, only : dp, reservoir_type, mpi_type
   use resdomain, only : getxyresextent,getoverlapindices,tileoverlapgrid4d,grid
   use mod_io, only : write_netcdf
   implicit none
   
   type(mpi_type) :: mpi_res
    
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
            print *, 'This code only works for evenly disisble # of processors of',grid%speedygridnum
         endif 
         call MPI_Finalize(mpi_res%ierr)
       endif 
       
       if(mpi_res%proc_num == 0) then
          mpi_res%is_root = .true.
       endif 
     end subroutine

     subroutine predictionmpicontroller(res,timestep,outvec,feedbackvec)
        !main routine to wrap the custon mpi send and receive
       
        real(kind=dp), intent(in)        :: outvec(:)
        integer, intent(in)              :: timestep
        type(reservoir_type), intent(in) :: res

        real(kind=dp), intent(out), allocatable :: feedbackvec(:)

       ! real(kind=dp), allocatable :: localgrid(:,:,:,:), feedback(:,:,:,:)
        
        !allocate(localgrid(res%predictvars,grid%resxchunk,grid%resychunk,res%heightlevels))
        !allocate(feedback(res%predictvars,grid%inputxchunk,grid%inputychunk,res%heightlevels))
        
        !localgrid = reshape(outvec,(/res%predictvars,grid%resxchunk,grid%resychunk,res%heightlevels/))        
     
        allocate(feedbackvec(res%workernuminputs))

        call sendrecievegrid(res,outvec,feedbackvec,timestep) 
 
     
        !feedbackvec = reshape(feedback,(/res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels/))
        !deallocate(localgrid)
        !deallocate(feedback)
        return 
      end subroutine 

      subroutine sendrecievegrid(res,localgrid,feedback,timestep)
        !Custom mpi send and receive function
        !Worker sends the local data and recieves the data from the necessary
        !neighboring workers
        !The root node is special it reconstructs the full 3d state vector for
        !each variable and does the writing to the disk
        use resdomain, only : tile_4d_and_logp_to_local_state_input, tile_4d_and_logp_state_vec_res1d

        type(reservoir_type), intent(in) :: res

        real(kind=dp),intent(in)               :: localgrid(:)
        real(kind=dp),intent(out)              :: feedback(:)
        
        integer, intent(in) :: timestep
        
        real(kind=dp), allocatable :: wholegrid4d(:,:,:,:),notworkerfeedback4d(:,:,:,:),wholegrid2d(:,:),notworkerfeedback2d(:,:)
        real(kind=dp), allocatable :: sendreceivedata(:), temp4d(:,:,:,:), temp2d(:,:)

        integer, parameter :: root=0
        integer :: i, recieverequest, sendrequest, from, to, tag, local_domain_size, receive_size
        integer :: localres_xstart,localres_xend,localres_ystart,localres_yend,localresxchunk,localresychunk
        integer :: localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinputxchunk,localinputychunk
        integer :: status(MPI_STATUS_SIZE)

        logical, parameter :: setflag=.False.
        logical            :: localpole,localperiodicboundary
        
        !The receiving part of the routine
        !Gets all of the outvecs from each worker
        !and gives it to the master node (worker == 0) 
        !Master node reconstructs the whole global set vector and
        !then writes it out to the disk
        if(mpi_res%is_root) then
           allocate(wholegrid4d(res%predictvars,grid%xgrid,grid%ygrid,res%heightlevels))
           allocate(wholegrid2d(grid%xgrid,grid%ygrid))
   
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
        do i=1,mpi_res%numprocs-1
           if(mpi_res%is_root) then

              !We need the xy grid for our receiving grid  
              call getxyresextent(mpi_res%numprocs,i,localres_xstart,localres_xend,localres_ystart,localres_yend,localresxchunk,localresychunk)
              call getsend_receive_size_res(res,i,receive_size)

              allocate(sendreceivedata(receive_size))
              allocate(temp4d(res%predictvars,localresxchunk,localresychunk,res%heightlevels))
              allocate(temp2d(localresxchunk,localresychunk))

              from = i

              call MPI_IRECV(sendreceivedata,receive_size,MPI_DOUBLE_PRECISION,from,tag,mpi_res%mpi_world,recieverequest,mpi_res%ierr)
              call MPI_WAIT(recieverequest,status,mpi_res%ierr)

              call tile_4d_and_logp_state_vec_res1d(res,sendreceivedata,i,temp4d,temp2d) 

              wholegrid4d(:,localres_xstart:localres_xend,localres_ystart:localres_yend,:) = temp4d
              wholegrid2d(localres_xstart:localres_xend,localres_ystart:localres_yend) = temp2d

              deallocate(sendreceivedata)
              deallocate(temp4d)
              deallocate(temp2d)
           elseif(mpi_res%proc_num.eq.i) then

              local_domain_size = size(localgrid)
              allocate(sendreceivedata(local_domain_size))

              sendreceivedata = localgrid
              to = root

              call MPI_ISEND(sendreceivedata,local_domain_size,MPI_DOUBLE_PRECISION,to,tag,mpi_res%mpi_world,sendrequest,mpi_res%ierr)
              call MPI_WAIT(sendrequest,status,mpi_res%ierr)
              deallocate(sendreceivedata)
           endif
           call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)
        enddo

        if(mpi_res%is_root) then
           call write_netcdf(res,wholegrid4d,wholegrid2d,timestep,'reservoir_prediction.nc')
        endif

        !Writes the truth data (remember the speedy data is chunked by xy so no
        !worker has all of it to write)
        !TODO need to figure out if I can improve the mpi logic so there is less
        !waiting by the non-writing workers   

        call write_truth_data(res,res%predictiondata(:,res%synclength+timestep),timestep)

        !Now we use the master node to distribute the feedback vector to all of
        !the workers
        if(mpi_res%is_root) then
          call tile_4d_and_logp_to_local_state_input(res,res%irank,wholegrid4d,wholegrid2d,feedback)
        endif 
        
        do i=1,mpi_res%numprocs-1
           if(mpi_res%proc_num.eq.i) then
             
             call getsend_receive_size_input(res,i,receive_size)

             allocate(sendreceivedata(receive_size))
            
             from = root
            
             call MPI_IRECV(sendreceivedata,receive_size,MPI_DOUBLE_PRECISION,from,tag,mpi_res%mpi_world,recieverequest,mpi_res%ierr)
             call MPI_WAIT(recieverequest,status,mpi_res%ierr)
              
             feedback = sendreceivedata
             deallocate(sendreceivedata)

           elseif(mpi_res%is_root) then
             !get xy extent of the ith processor to send 
             !Fixed major mistake was tiling everything for the root worker only
             
             call getsend_receive_size_input(res,i,receive_size)

             allocate(sendreceivedata(receive_size))

             call tile_4d_and_logp_to_local_state_input(res,i,wholegrid4d,wholegrid2d,sendreceivedata)

             to = i
             
             call MPI_ISEND(sendreceivedata,size(sendreceivedata),MPI_DOUBLE_PRECISION,to,tag,mpi_res%mpi_world,sendrequest,mpi_res%ierr)              
             call MPI_WAIT(sendrequest,status,mpi_res%ierr)

             deallocate(sendreceivedata)
           endif 
           call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)
        enddo 
        return 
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
       type(reservoir_type), intent(in) :: res
       integer, intent(in)  :: processor
       integer, intent(out) :: arraysize

       !local stuff
       integer :: localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinputxchunk,localinputychunk
       logical :: localpole,localperiodicboundary

       call getoverlapindices(res%numprocs,processor,res%overlap,localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinputxchunk,localinputychunk,localpole,localperiodicboundary)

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
           !NOTE this is where I left off I think everything is working for
           !except if something is wrong with the north pole
           !problem is logp is zero in truth.nc
           deallocate(temp4d)
           deallocate(temp2d)
       endif
       tag = 11

       call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)
       
       do i=1,mpi_res%numprocs-1
           if(mpi_res%is_root) then

              !We need the xy grid for our receiving grid
              call getxyresextent(mpi_res%numprocs,i,localres_xstart,localres_xend,localres_ystart,localres_yend,localresxchunk,localresychunk)
              call getsend_receive_size_input(res,i,receive_size)

              allocate(sendreceivedata(receive_size))
              allocate(temp4d(res%predictvars,localresxchunk,localresychunk,res%heightlevels))
              allocate(temp2d(localresxchunk,localresychunk))

              from = i

              call MPI_IRECV(sendreceivedata,receive_size,MPI_DOUBLE_PRECISION,from,tag,mpi_res%mpi_world,recieverequest,mpi_res%ierr)
              call MPI_WAIT(recieverequest,status,mpi_res%ierr)

              call tile_4d_and_logp_state_vec_input_to_local_grids(res,sendreceivedata,i,temp4d,temp2d)

              wholegrid4d(:,localres_xstart:localres_xend,localres_ystart:localres_yend,:) = temp4d
              wholegrid2d(localres_xstart:localres_xend,localres_ystart:localres_yend) = temp2d

              deallocate(sendreceivedata)
              deallocate(temp4d)
              deallocate(temp2d)
           elseif(mpi_res%proc_num.eq.i) then

              local_domain_size = size(localgrid)
              allocate(sendreceivedata(local_domain_size))

              sendreceivedata = localgrid
              to = root

              call MPI_ISEND(sendreceivedata,local_domain_size,MPI_DOUBLE_PRECISION,to,tag,mpi_res%mpi_world,sendrequest,mpi_res%ierr)
              call MPI_WAIT(sendrequest,status,mpi_res%ierr)
              deallocate(sendreceivedata)
           endif
           call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)
       enddo

       if(mpi_res%is_root) then
           call write_netcdf(res,wholegrid4d,wholegrid2d,timestep,'reservoir_prediction_truth.nc')
       endif 
       
       return 
   end subroutine 
   
   subroutine mpi_standardize_data5d(inputdata,mean,std)
     !High level routine to get global rms and mean 
     !then standardize each workers data and distribute the 
     !global mean and rms
     use, intrinsic :: ieee_arithmetic
     use mod_utilities, only : standardize_data_given_pars4d
      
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
     !Routine to get random prediction marker and distribute to the network
     use mod_utilities, only : init_random_seed

     type(reservoir_type), intent(inout) :: res 

     integer :: i, markertag, status

     markertag = 2

     if(mpi_res%is_root) then
        call init_random_seed(mpi_res%proc_num)
        !call shuffle(1000,1,prediction_marker)
        res%prediction_marker=1
        do i=1,mpi_res%numprocs-1
           call MPI_SEND(res%prediction_marker,1,MPI_INT,i,markertag,mpi_res%mpi_world,status,mpi_res%ierr)
        enddo
     else
       call MPI_RECV(res%prediction_marker,1,MPI_INT,0,markertag,mpi_res%mpi_world,status,mpi_res%ierr)
     endif
     
     return 
   end subroutine  
end module mpires

