module mpires
   use mpi
   use mod_utilities, only : dp, reservoir_type
   use resdomain, only : getxyresextent,getoverlapindices,tileoverlapgrid,grid

   implicit none

   !TODO move this to mod_utilties 
   type mpi_type
     integer :: ierr
     integer :: numprocs
     integer :: proc_num
     integer :: mpi_world
  
     logical :: is_root = .false.
   end type mpi_type
   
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

        real(kind=dp), allocatable :: localgrid(:,:,:,:), feedback(:,:,:,:)
        
        allocate(localgrid(res%predictvars,grid%resxchunk,grid%resychunk,res%heightlevels))
        allocate(feedback(res%predictvars,grid%inputxchunk,grid%inputychunk,res%heightlevels))
        
        localgrid = reshape(outvec,(/res%predictvars,grid%resxchunk,grid%resychunk,res%heightlevels/))        
        
        call sendrecievegrid(res,localgrid,feedback,timestep) 
 
        feedbackvec = reshape(feedback,(/res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels/))
        deallocate(localgrid)
        deallocate(feedback)
        return 
      end subroutine 

      subroutine sendrecievegrid(res,localgrid,feedback,timestep)
        !Custom mpi send and receive function
        !Worker sends the local data and recieves the data from the necessary
        !neighboring workers
        !The root node is special it reconstructs the full 3d state vector for
        !each variable and does the writing to the disk
        type(reservoir_type), intent(in) :: res

        real(kind=dp),intent(in)               :: localgrid(:,:,:,:)
        real(kind=dp),intent(out), allocatable :: feedback(:,:,:,:)
        
        integer, intent(in) :: timestep
        
        real(kind=dp), allocatable :: wholegrid(:,:,:,:),notworkerfeedback(:,:,:,:)
        real(kind=dp), allocatable :: sendreceivedata(:), temp(:,:,:,:)

        integer, parameter :: root=0
        integer :: i, recieverequest, sendrequest, from, to, tag, local_domain_size
        integer :: localres_xstart,localres_xend,localres_ystart,localres_yend,localresxchunk,localresychunk
        integer :: localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinputxchunk,localinputychunk
        integer :: status(MPI_STATUS_SIZE)

        logical, parameter :: setflag=.False.
        logical            :: localpole,localperiodicboundary
         
        if(mpi_res%is_root) then
           allocate(wholegrid(res%predictvars,grid%xgrid,grid%ygrid,res%heightlevels))
           wholegrid = 0
           wholegrid(:,grid%res_xstart:grid%res_xend,grid%res_ystart:grid%res_yend,:) = localgrid
        endif
        
        tag = 11

        call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)
        do i=1,mpi_res%numprocs-1
           if(mpi_res%is_root) then

              !We need the xy grid for our receiving grid  
              call getxyresextent(mpi_res%numprocs,i,localres_xstart,localres_xend,localres_ystart,localres_yend,localresxchunk,localresychunk)

              allocate(sendreceivedata(res%predictvars*localresxchunk*localresychunk*res%heightlevels))
              allocate(temp(res%predictvars,localresxchunk,localresychunk,res%heightlevels))
              from = i

              call MPI_IRECV(sendreceivedata,size(sendreceivedata),MPI_DOUBLE_PRECISION,from,tag,mpi_res%mpi_world,recieverequest,mpi_res%ierr)
              call MPI_WAIT(recieverequest,status,mpi_res%ierr)

              temp = reshape(sendreceivedata,(/res%predictvars,localresxchunk,localresychunk,res%heightlevels/))
              
              wholegrid(:,localres_xstart:localres_xend,localres_ystart:localres_yend,:) = temp

              deallocate(sendreceivedata)
              deallocate(temp)
           elseif(mpi_res%proc_num.eq.i) then

              local_domain_size = size(localgrid)
              allocate(sendreceivedata(local_domain_size))

              sendreceivedata = reshape(localgrid,(/local_domain_size/))
              to = root

              call MPI_ISEND(sendreceivedata,local_domain_size,MPI_DOUBLE_PRECISION,to,tag,mpi_res%mpi_world,sendrequest,mpi_res%ierr)
              call MPI_WAIT(sendrequest,status,mpi_res%ierr)
              deallocate(sendreceivedata)
           endif
           call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)
        enddo

        if(mpi_res%is_root) then
           call writeprediction_netcdf(res,wholegrid,timestep,'reservoir_prediction.nc')
        endif

        !writes the truth data (remember the speedy data is chunked by xy so no
        !worker hgas all of it to write)
        !TODO need to figure out if I can improve the mpi logic so there is less
        !waiting by the non-writing workers   
        call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)     
        allocate(temp(res%predictvars,grid%inputxchunk,grid%inputychunk,res%heightlevels))
        !print *, 'worker',mpi_res%proc_num,'**',shape(temp), '**',shape(reshape(res%predictiondata(:,res%synclength+timestep),(/res%predictvars,grid%inputxchunk,grid%inputychunk,res%heightlevels/)))
        temp = reshape(res%predictiondata(:,res%synclength+timestep),(/res%predictvars,grid%inputxchunk,grid%inputychunk,res%heightlevels/))
        call write_truth_data(res,temp(:,grid%tdata_xstart:grid%tdata_xend,grid%tdata_ystart:grid%tdata_yend,:),timestep)
        deallocate(temp)

        if(mpi_res%is_root) then
           allocate(feedback(res%predictvars,grid%inputxchunk,grid%inputychunk,res%heightlevels))
           call tileoverlapgrid(wholegrid,mpi_res%numprocs,root,res%overlap,feedback) 
        endif 
        
        do i=1,mpi_res%numprocs-1
           if(mpi_res%proc_num.eq.i) then
             allocate(feedback(res%predictvars,grid%inputxchunk,grid%inputychunk,res%heightlevels))
             allocate(sendreceivedata(res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels))
            
             from = root
            
             call MPI_IRECV(sendreceivedata,size(sendreceivedata),MPI_DOUBLE_PRECISION,from,tag,mpi_res%mpi_world,recieverequest,mpi_res%ierr)
             call MPI_WAIT(recieverequest,status,mpi_res%ierr)
              
             feedback = reshape(sendreceivedata,(/res%predictvars,grid%inputxchunk,grid%inputychunk,res%heightlevels/))
             deallocate(sendreceivedata)

           elseif(mpi_res%is_root) then
             !get xy extent of the ith processor to send 
             !Fixed major mistake was tiling everything for the root worker only
             
             call getoverlapindices(mpi_res%numprocs,i,res%overlap,localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinputxchunk,localinputychunk,localpole,localperiodicboundary,setflag)

             allocate(notworkerfeedback(res%predictvars,localinputxchunk,localinputychunk,res%heightlevels))
             allocate(sendreceivedata(res%predictvars*localinputxchunk*localinputychunk*res%heightlevels))

             call tileoverlapgrid(wholegrid,mpi_res%numprocs,i,res%overlap,notworkerfeedback)
             sendreceivedata = reshape(notworkerfeedback,(/res%predictvars*localinputxchunk*localinputychunk*res%heightlevels/))

             to = i
             
             call MPI_ISEND(sendreceivedata,size(sendreceivedata),MPI_DOUBLE_PRECISION,to,tag,mpi_res%mpi_world,sendrequest,mpi_res%ierr)              
             call MPI_WAIT(sendrequest,status,mpi_res%ierr)

             deallocate(sendreceivedata)
             deallocate(notworkerfeedback)
           endif 
           call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)
        enddo 
        return 
     end subroutine 

     subroutine getsend_receive_size(processor,arraysize)
       integer, intent(in)  :: processor
       integer, intent(out) :: arraysize
 
       !local stuff 
       integer :: localres_xstart,localres_xend,localres_ystart,localres_yend,localresxchunk,localresychunk 
       
       call getxyresextent(mpi_res%numprocs,processor,localres_xstart,localres_xend,localres_ystart,localres_yend,localresxchunk,localresychunk) 
     
       arraysize = localresxchunk*localresychunk
     end subroutine 
      
     subroutine write_truth_data(res,localgrid,timestep)
       !subroutine to write the true data to a file
       
       !input variables
       real(kind=dp), intent(in)              :: localgrid(:,:,:,:)
       
       integer, intent(in)                    :: timestep

       type(reservoir_type), intent(in)    :: res

       !local variables
       real(kind=dp), allocatable :: wholegrid(:,:,:,:)
       real(kind=dp), allocatable :: sendreceivedata(:), temp(:,:,:,:)
       
       !mpi and grid local variables
       integer, parameter :: root=0
       integer :: i, recieverequest, sendrequest, from, to, tag, local_domain_size
       integer :: localres_xstart,localres_xend,localres_ystart,localres_yend,localresxchunk,localresychunk
       integer :: localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinputxchunk,localinputychunk
       integer :: status(MPI_STATUS_SIZE)

       logical, parameter :: setflag=.False.
       logical            :: localpole,localperiodicboundary       

       if(mpi_res%is_root) then
           allocate(wholegrid(res%predictvars,grid%xgrid,grid%ygrid,res%heightlevels))
           wholegrid = 0
           wholegrid(:,grid%res_xstart:grid%res_xend,grid%res_ystart:grid%res_yend,:) = localgrid
        endif

        tag = 11

        call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)
        do i=1,mpi_res%numprocs-1
           if(mpi_res%is_root) then

              !We need the xy grid for our receiving grid
              call getxyresextent(mpi_res%numprocs,i,localres_xstart,localres_xend,localres_ystart,localres_yend,localresxchunk,localresychunk)

              allocate(sendreceivedata(res%predictvars*localresxchunk*localresychunk*res%heightlevels))
              allocate(temp(res%predictvars,localresxchunk,localresychunk,res%heightlevels))
              from = i

              call MPI_IRECV(sendreceivedata,size(sendreceivedata),MPI_DOUBLE_PRECISION,from,tag,mpi_res%mpi_world,recieverequest,mpi_res%ierr)
              call MPI_WAIT(recieverequest,status,mpi_res%ierr)

              temp = reshape(sendreceivedata,(/res%predictvars,localresxchunk,localresychunk,res%heightlevels/))

              wholegrid(:,localres_xstart:localres_xend,localres_ystart:localres_yend,:) = temp

              deallocate(sendreceivedata)
              deallocate(temp)
           elseif(mpi_res%proc_num.eq.i) then

              local_domain_size = size(localgrid)
              allocate(sendreceivedata(local_domain_size))

              sendreceivedata = reshape(localgrid,(/local_domain_size/))
              to = root

              call MPI_ISEND(sendreceivedata,local_domain_size,MPI_DOUBLE_PRECISION,to,tag,mpi_res%mpi_world,sendrequest,mpi_res%ierr)
              call MPI_WAIT(sendrequest,status,mpi_res%ierr) 
              deallocate(sendreceivedata)
           endif
           call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)
        enddo
        
        if(mpi_res%is_root) then
           call writeprediction_netcdf(res,wholegrid,timestep,'reservoir_prediction_truth.nc')
        endif 
       
        return 
     end subroutine 

     subroutine writeprediction_netcdf(res,prediction,timestep,filename)
       use netcdf

       use stringtype, only : string 
       use mod_utilities, only : unstandardize_data

       real(kind=dp), intent(in)    :: prediction(:,:,:,:)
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

       units(2)%str = 'm\s'
       varname(2)%str = 'U-wind'
       
       units(3)%str = 'm\s'
       varname(3)%str = 'V-wind'

       !copy data
       allocate(copy,source=prediction)

       !unstandarize the data
       call unstandardize_data(copy,res%mean,res%std)
       
       dimsx = size(prediction,2)
       dimsy = size(prediction,3)
       dimsz = size(prediction,4)

       varcount = (/ dimsx, dimsy, dimsz, 1 /)
       start = (/ 1, 1, 1, timestep /)

       lon = (/(real(counter)*3.75,counter=0,95)/)
       lat = (/-87.159, -83.479, -79.777,  -76.070, -72.362, -68.652, &
               -64.942, -61.232, -57.521, -53.810, -50.099, -46.389, -42.678, -38.967, &
               -35.256, -31.545 , 27.833, -24.122, -20.411, -16.700, -12.989, -9.278, &
               -5.567, -1.856, 1.856, 5.567, 9.278, 12.989, 16.700, 20.411, &
               24.122, 27.833, 31.545, 35.256, 38.967, 42.678, 46.389, 50.099, &
               53.810, 57.521, 61.232, 64.942, 68.652, 72.362, 76.070, 79.777, &
               83.479, 87.159/)

       if(timestep.eq.1) then
           call nc_check(nf90_create(path=filename,cmode=NF90_CLOBBER, ncid=file_id)) !cmode=NF90_CLOBBER, ncid=file_id)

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
 
              call nc_check(nf90_def_var(file_id,varname(i)%str,NF90_REAL,arrdims,array_id))!NF90_INT,arrdims, array_id)  !NF90_REAL, arrdims, array_id)
              ! ...and assign units to them as an attribute

              call nc_check(nf90_put_att(file_id, array_id, "units", units(i)%str))

              call nc_check(nf90_enddef(file_id))

              !Write out the values
              call nc_check(nf90_put_var(file_id, array_id, copy(i,:,:,:),start = start, count=varcount))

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
   end subroutine writeprediction_netcdf

   subroutine nc_check(status)
       use netcdf
       integer, intent (in) :: status

       if(status /= nf90_noerr) then
          print *, trim(nf90_strerror(status))
          stop "Stopped"
       end if
   end subroutine nc_check
   
   subroutine mpi_standardize_data5d(inputdata,mean,std)
     !High level routine to get global rms and mean 
     !then standardize each workers data and distribute the 
     !global mean and rms
     use mod_utilities, only : standardize_data_given_pars4d
      
     real(kind=dp), intent(inout)           :: inputdata(:,:,:,:,:)
     real(kind=dp), allocatable,intent(out) :: mean(:), std(:)
     
     real(kind=dp) :: localmean, localstd
     integer       :: length, i
     
     length = size(inputdata,1)

     allocate(mean(length),std(length))

     do i=1, length 
        localmean = sum(inputdata(i,:,:,:,:))/size(inputdata(i,:,:,:,:))
        localstd = sqrt((sum(inputdata(i,:,:,:,:)**2)-sum(inputdata(i,:,:,:,:))**2/size(inputdata(i,:,:,:,:)))/size(inputdata(i,:,:,:,:))-1)
        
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

