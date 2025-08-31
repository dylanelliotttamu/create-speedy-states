module resdomain
   use mod_utilities, only : dp, grid_type, reservoir_type

   implicit none
 
   integer, parameter :: one=1
   
   type(grid_type) :: grid

   !Interface to the tiler function
   interface tileoverlapgrid
     module procedure tileoverlapgrid5d
     module procedure tileoverlapgrid4d
     module procedure tileoverlapgrid3d
     module procedure tileoverlapgrid2d
   end interface tileoverlapgrid
  
   interface tile_full_input_to_target_data
     module procedure tile_full_input_to_target_data2d
     module procedure tile_full_input_to_target_data1d
   end interface tile_full_input_to_target_data

   contains
      subroutine initializedomain(numprocs,proc_num,overlap)
         !Initializes the object grid with the processors domain info
         integer, intent(inout) :: numprocs,proc_num,overlap
         logical, parameter :: setpole=.True.
         
         call getxyresextent(numprocs,proc_num,grid%res_xstart, grid%res_xend, grid%res_ystart, grid%res_yend, grid%resxchunk,grid%resychunk)

         if((grid%res_ystart < 11).or.(grid%res_ystart > 32)) then
           overlap = overlap + 1
         endif 
           
         call getoverlapindices(numprocs,proc_num,overlap,grid%input_xstart,grid%input_xend,grid%input_ystart,grid%input_yend,grid%inputxchunk,grid%inputychunk,grid%pole,grid%periodicboundary,setpole)
         call get_trainingdataindices(numprocs,proc_num,overlap,grid%tdata_xstart,grid%tdata_xend,grid%tdata_ystart,grid%tdata_yend)
         
         grid%overlap = overlap

      end subroutine 

      subroutine getxyresextent(numprocs,proc_num,localres_xstart,localres_xend,localres_ystart,localres_yend,localxchunk,localychunk)
          !Get the ij indices on the global for the local processor of just the
          !data that is fitted by the reservoir 
          integer, intent(in) :: numprocs,proc_num
          integer, intent(out) :: localres_xstart,localres_xend,localres_ystart,localres_yend,localxchunk,localychunk
          integer :: cornerx,cornery
        
          call domaindecomposition(numprocs,localxchunk,localychunk)
          
          call getworkerlower_leftcorner(proc_num,localychunk,cornerx,cornery)

          localres_xstart = cornerx*localxchunk + 1
          localres_xend = (cornerx+1)*localxchunk

          localres_ystart = cornery*localychunk + 1
          localres_yend = (cornery+1)*localychunk
          return
      end subroutine
      
      subroutine getoverlapindices(numprocs,worker,overlap,localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinputxchunk,localinputychunk,localpole,localperiodicboundary,setflag)
        !Gets the ij indices in 2d on the global for the overlapping (input)
        !region of each processor
        integer, intent(in) :: worker, numprocs, overlap
        integer, intent(out) :: localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinputxchunk,localinputychunk
        logical, intent(out) :: localpole, localperiodicboundary
        integer :: localres_xstart,localres_xend,localres_ystart,localres_yend,localxchunk,localychunk
        logical, optional :: setflag
          
        call getxyresextent(numprocs,worker,localres_xstart,localres_xend,localres_ystart,localres_yend,localxchunk,localychunk)
        localinputxchunk = localxchunk + 2*overlap !There will always be a set number from this because there is always a left and right worker 
        localinputychunk = localychunk + 2*overlap !Start with the max and work your way down if the conditions are meet


        localperiodicboundary = .False.
        localpole = .False.

        if((localres_xstart - overlap).lt.one) then
          localinput_xstart = grid%xgrid - overlap + 1
          localperiodicboundary = .True.
        else
           localinput_xstart = localres_xstart - overlap
        endif 
        
        if((localres_xend + overlap).gt.grid%xgrid) then 
           localinput_xend = overlap
           localperiodicboundary = .True.
        else 
           
           localinput_xend = overlap + localres_xend
        endif 

        if((localres_ystart - overlap).lt.one) then
          localinput_ystart = localres_ystart
          localinputychunk = localinputychunk - overlap
          localpole = .True.
        else
           localinput_ystart = localres_ystart - overlap 
        endif

        if((localres_yend + overlap).gt.grid%ygrid) then
           localinput_yend = localres_yend
           localinputychunk = localinputychunk - overlap
           localpole = .True.
        else
           localinput_yend = overlap + localres_yend
        endif
        return
      end subroutine 
      
      subroutine domaindecomposition(workers,factorx,factory)
        !Breaks the global in 2d into each grid point rectangles based 
        !on the number of processors 
        integer, intent(in) :: workers
        integer, intent(out) :: factorx,factory
        integer :: i,n,factorMax,check

        n = grid%speedygridnum/workers
        factorMax = floor(SQRT(real(n)))

        do i=factorMax,0, i-1
           if(MOD(grid%ygrid,i).eq.0) then
              factory = i
              if(mod(n,factory).eq.0) then
                 factorx = n/factory
                 if(mod(grid%xgrid,factorx).eq.0) then
                   exit
                 endif
              endif
           endif
        enddo
        return  
      end subroutine        
         
      subroutine getworkerlower_leftcorner(worker,factory,row,col)
         !Gets lower left corner ij index for a worker
         integer, intent(in) :: worker, factory
         integer, intent(out) :: row,col
         col = mod(worker,grid%ygrid/factory)
         row = floor(real(worker)/(real(grid%ygrid)/real(factory)))
         return 
      end subroutine 

      subroutine tileoverlapgrid5d(speedygrid,numprocs,worker,overlap,localgrid)
         !tiler for the full grid and time dimension
         real(kind=dp), intent(in)               :: speedygrid(:,:,:,:,:) 
         integer, intent(in)                     :: numprocs,worker,overlap
         real(kind=dp), intent(out), allocatable :: localgrid(:,:,:,:,:)

         integer :: localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinput_xchunk,localinput_ychunk
         integer :: localres_xstart,localres_xend,localres_ystart,localres_yend,localxchunk,localychunk
         integer :: i,counter
         integer :: speedygridshape(5)
         logical :: localpole, localperiodicboundary

         speedygridshape = shape(speedygrid)
         call getxyresextent(numprocs,worker,localres_xstart,localres_xend,localres_ystart,localres_yend,localxchunk,localychunk)
         call getoverlapindices(numprocs,worker,overlap,localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinput_xchunk,localinput_ychunk,localpole,localperiodicboundary,.FALSE.)

         !Lets get the reservoir extent
         if(.NOT.localpole) then
           if(.NOT.localperiodicboundary) then
             allocate(localgrid,MOLD=speedygrid(:,localinput_xstart:localinput_xend,localinput_ystart:localinput_yend,:,:))
             localgrid = speedygrid(:,localinput_xstart:localinput_xend,localinput_ystart:localinput_yend,:,:)
           endif 
           if(localperiodicboundary) then 
              allocate(localgrid(speedygridshape(1),localinput_xchunk,localinput_ychunk,speedygridshape(4),speedygridshape(5)))
              !Now lets determine if localinput_xstart>localinput_xend because
              !if so we need to tile localgrid from localinput_xstart:xgrid
              !first
              if(localres_xend.gt.localinput_xend.or.localinput_xstart.gt.localres_xstart) then
                localgrid(:,1:(grid%xgrid-(localinput_xstart-1)),:,:,:) = speedygrid(:,localinput_xstart:grid%xgrid,localinput_ystart:localinput_yend,:,:)
                localgrid(:,(grid%xgrid-(localinput_xstart-1))+1:localinput_xchunk,:,:,:) = speedygrid(:,1:localinput_xend,localinput_ystart:localinput_yend,:,:)
              else
                 print *,'This means something is wrong1',worker
                 localgrid =speedygrid(:,localinput_xstart:localinput_xend,localinput_ystart:localinput_yend,:,:) 
              endif 
           endif
         elseif(localpole) then
            if(.NOT.localperiodicboundary) then
              allocate(localgrid(speedygridshape(1),localinput_xchunk,localinput_ychunk,speedygridshape(4),speedygridshape(5))) 
              localgrid = speedygrid(:,localinput_xstart:localinput_xend,localinput_ystart:localinput_yend,:,:)
            elseif(localperiodicboundary) then
              allocate(localgrid(speedygridshape(1),localinput_xchunk,localinput_ychunk,speedygridshape(4),speedygridshape(5)))
              !Now lets determine if localinput_xstart>localinput_xend because
              !if so we need to tile localgrid from localinput_xstart:xgrid
              !first
              if(localres_xend.gt.localinput_xend.or.localinput_xstart.gt.localres_xstart) then
                 localgrid(:,1:(grid%xgrid-(localinput_xstart-1)),:,:,:) = speedygrid(:,localinput_xstart:grid%xgrid,localinput_ystart:localinput_yend,:,:)
                 localgrid(:,(grid%xgrid-(localinput_xstart-1))+1:localinput_xchunk,:,:,:) = speedygrid(:,1:localinput_xend,localinput_ystart:localinput_yend,:,:)
              else
                 !This means something is wrong or there is no overlap
                 print *,'This means something is wrong 2',worker
                 localgrid = speedygrid(:,localinput_xstart:localinput_xend,localinput_ystart:localinput_yend,:,:)
              endif
           endif
         endif  
      end subroutine

      subroutine tileoverlapgrid4d(speedygrid,numprocs,worker,overlap,localgrid)
         !tiler that gets the full grid and gives back the local grid when there
         !is overlap 
         !NOTE only for one time step 
         !NOTE Im almost 100% this works 

         real(kind=dp), intent(in) :: speedygrid(:,:,:,:)
         integer, intent(in) :: numprocs,worker,overlap
         real(kind=dp), intent(out),allocatable :: localgrid(:,:,:,:)

         integer :: localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinput_xchunk,localinput_ychunk
         integer :: localres_xstart,localres_xend,localres_ystart,localres_yend,localxchunk,localychunk
         integer :: i,counter
         integer :: speedygridshape(4)
         logical :: localpole,localperiodicboundary

         speedygridshape = shape(speedygrid)
         call getxyresextent(numprocs,worker,localres_xstart,localres_xend,localres_ystart,localres_yend,localxchunk,localychunk)
         call getoverlapindices(numprocs,worker,overlap,localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinput_xchunk,localinput_ychunk,localpole,localperiodicboundary,.FALSE.)
         !Lets get the reservoir extent
         if(.NOT.localpole) then
           if(.NOT.localperiodicboundary) then
             allocate(localgrid,MOLD=speedygrid(:,localinput_xstart:localinput_xend,localinput_ystart:localinput_yend,:))
             localgrid = speedygrid(:,localinput_xstart:localinput_xend,localinput_ystart:localinput_yend,:)
           endif
           if(localperiodicboundary) then
              allocate(localgrid(speedygridshape(1),localinput_xchunk,localinput_ychunk,speedygridshape(4)))
 
              !Now lets determine if localinput_xstart>localinput_xend because
              !if so we need to tile localgrid from localinput_xstart:xgrid
              !first
              if(localres_xend.gt.localinput_xend.or.localinput_xstart.gt.localres_xstart) then
                 localgrid(:,1:(grid%xgrid-(localinput_xstart-1)),:,:) = speedygrid(:,localinput_xstart:grid%xgrid,localinput_ystart:localinput_yend,:)
                 localgrid(:,(grid%xgrid-(localinput_xstart-1))+1:localinput_xchunk,:,:) = speedygrid(:,1:localinput_xend,localinput_ystart:localinput_yend,:)
              else
                 !This means something is wrong or there is no overlap
                 print *,'This means something is wrong not pole',worker
                 localgrid = speedygrid(:,localinput_xstart:localinput_xend,localinput_ystart:localinput_yend,:)
              endif
           endif
         elseif(localpole) then
            if(.NOT.localperiodicboundary) then
              allocate(localgrid(speedygridshape(1),localinput_xchunk,localinput_ychunk,speedygridshape(4)))
              localgrid = speedygrid(:,localinput_xstart:localinput_xend,localinput_ystart:localinput_yend,:)
            elseif(localperiodicboundary) then
              allocate(localgrid(speedygridshape(1),localinput_xchunk,localinput_ychunk,speedygridshape(4)))
              
              !Now lets determine if localinput_xstart>localinput_xend because
              !if so we need to tile localgrid from localinput_xstart:xgrid
              !first
              if(localres_xend.gt.localinput_xend.or.localinput_xstart.gt.localres_xstart) then
                 localgrid(:,1:(grid%xgrid-(localinput_xstart-1)),:,:) = speedygrid(:,localinput_xstart:grid%xgrid,localinput_ystart:localinput_yend,:)
                 localgrid(:,(grid%xgrid-(localinput_xstart-1))+1:localinput_xchunk,:,:) = speedygrid(:,1:localinput_xend,localinput_ystart:localinput_yend,:)
              else
                 !This means something is wrong or there is no overlap
                 print *,'This means something is wrong pole',worker
                 localgrid = speedygrid(:,localinput_xstart:localinput_xend,localinput_ystart:localinput_yend,:)
              endif
           endif
         endif
         return
      end subroutine
       
      subroutine tileoverlapgrid3d(speedygrid,numprocs,worker,overlap,localgrid)
         !tiler that gets the full grid and gives back the local grid when there
         !is overlap
         !NOTE 3d grid x y time

         real(kind=dp), intent(in) :: speedygrid(:,:,:)
         integer, intent(in) :: numprocs,worker,overlap
         real(kind=dp), intent(out),allocatable :: localgrid(:,:,:)

         integer :: localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinput_xchunk,localinput_ychunk
         integer :: localres_xstart,localres_xend,localres_ystart,localres_yend,localxchunk,localychunk
         integer :: i,counter
         integer :: speedygridshape(3)
         logical :: localpole,localperiodicboundary

         speedygridshape = shape(speedygrid)
         call getxyresextent(numprocs,worker,localres_xstart,localres_xend,localres_ystart,localres_yend,localxchunk,localychunk)
         call getoverlapindices(numprocs,worker,overlap,localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinput_xchunk,localinput_ychunk,localpole,localperiodicboundary,.FALSE.)
         !Lets get the reservoir extent
         if(.NOT.localpole) then
           if(.NOT.localperiodicboundary) then
             allocate(localgrid,MOLD=speedygrid(localinput_xstart:localinput_xend,localinput_ystart:localinput_yend,:))
             localgrid = speedygrid(localinput_xstart:localinput_xend,localinput_ystart:localinput_yend,:)
           endif
           if(localperiodicboundary) then
              allocate(localgrid(localinput_xchunk,localinput_ychunk,speedygridshape(3)))

              !Now lets determine if localinput_xstart>localinput_xend because
              !if so we need to tile localgrid from localinput_xstart:xgrid
              !first
              if(localres_xend.gt.localinput_xend.or.localinput_xstart.gt.localres_xstart) then
                 localgrid(1:(grid%xgrid-(localinput_xstart-1)),:,:) = speedygrid(localinput_xstart:grid%xgrid,localinput_ystart:localinput_yend,:)
                 localgrid((grid%xgrid-(localinput_xstart-1))+1:localinput_xchunk,:,:) = speedygrid(1:localinput_xend,localinput_ystart:localinput_yend,:)
              else
                 !This means something is wrong or there is no overlap
                 print *,'This means something is wrong not pole',worker
                 localgrid = speedygrid(localinput_xstart:localinput_xend,localinput_ystart:localinput_yend,:)
              endif
           endif
         elseif(localpole) then
            if(.NOT.localperiodicboundary) then
              allocate(localgrid(localinput_xchunk,localinput_ychunk,speedygridshape(3)))
              localgrid = speedygrid(localinput_xstart:localinput_xend,localinput_ystart:localinput_yend,:)
            elseif(localperiodicboundary) then
              allocate(localgrid(localinput_xchunk,localinput_ychunk,speedygridshape(3)))

              !Now lets determine if localinput_xstart>localinput_xend because
              !if so we need to tile localgrid from localinput_xstart:xgrid
              !first
              if(localres_xend.gt.localinput_xend.or.localinput_xstart.gt.localres_xstart) then
                 localgrid(1:(grid%xgrid-(localinput_xstart-1)),:,:) = speedygrid(localinput_xstart:grid%xgrid,localinput_ystart:localinput_yend,:)
                 localgrid((grid%xgrid-(localinput_xstart-1))+1:localinput_xchunk,:,:) = speedygrid(1:localinput_xend,localinput_ystart:localinput_yend,:)
              else
                 !This means something is wrong or there is no overlap
                 print *,'This means something is wrong pole',worker
                 localgrid = speedygrid(localinput_xstart:localinput_xend,localinput_ystart:localinput_yend,:)
              endif
           endif
         endif
         return
      end subroutine

      subroutine tileoverlapgrid2d(speedygrid,numprocs,worker,overlap,localgrid)
         !tiler that gets the full grid and gives back the local grid when there
         !is overlap
         !NOTE 2d grid x y time

         real(kind=dp), intent(in) :: speedygrid(:,:)
         integer, intent(in) :: numprocs,worker,overlap
         real(kind=dp), intent(out),allocatable :: localgrid(:,:)

         integer :: localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinput_xchunk,localinput_ychunk
         integer :: localres_xstart,localres_xend,localres_ystart,localres_yend,localxchunk,localychunk
         integer :: i,counter
         integer :: speedygridshape(2)
         logical :: localpole,localperiodicboundary

         speedygridshape = shape(speedygrid)
         call getxyresextent(numprocs,worker,localres_xstart,localres_xend,localres_ystart,localres_yend,localxchunk,localychunk)
         call getoverlapindices(numprocs,worker,overlap,localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinput_xchunk,localinput_ychunk,localpole,localperiodicboundary,.FALSE.)
         !Lets get the reservoir extent
         if(.NOT.localpole) then
           if(.NOT.localperiodicboundary) then
             allocate(localgrid,MOLD=speedygrid(localinput_xstart:localinput_xend,localinput_ystart:localinput_yend))
             localgrid = speedygrid(localinput_xstart:localinput_xend,localinput_ystart:localinput_yend)
           endif
           if(localperiodicboundary) then
              allocate(localgrid(localinput_xchunk,localinput_ychunk))

              !Now lets determine if localinput_xstart>localinput_xend because
              !if so we need to tile localgrid from localinput_xstart:xgrid
              !first
              if(localres_xend.gt.localinput_xend.or.localinput_xstart.gt.localres_xstart) then
                 localgrid(1:(grid%xgrid-(localinput_xstart-1)),:) = speedygrid(localinput_xstart:grid%xgrid,localinput_ystart:localinput_yend)
                 localgrid((grid%xgrid-(localinput_xstart-1))+1:localinput_xchunk,:) = speedygrid(1:localinput_xend,localinput_ystart:localinput_yend)
              else
                 !This means something is wrong or there is no overlap
                 print *,'This means something is wrong not pole',worker
                 localgrid = speedygrid(localinput_xstart:localinput_xend,localinput_ystart:localinput_yend)
              endif
           endif
         elseif(localpole) then
            if(.NOT.localperiodicboundary) then
              allocate(localgrid(localinput_xchunk,localinput_ychunk))
              localgrid = speedygrid(localinput_xstart:localinput_xend,localinput_ystart:localinput_yend)
            elseif(localperiodicboundary) then
              allocate(localgrid(localinput_xchunk,localinput_ychunk))

              !Now lets determine if localinput_xstart>localinput_xend because
              !if so we need to tile localgrid from localinput_xstart:xgrid
              !first
              if(localres_xend.gt.localinput_xend.or.localinput_xstart.gt.localres_xstart) then
                 localgrid(1:(grid%xgrid-(localinput_xstart-1)),:) = speedygrid(localinput_xstart:grid%xgrid,localinput_ystart:localinput_yend)
                 localgrid((grid%xgrid-(localinput_xstart-1))+1:localinput_xchunk,:) = speedygrid(1:localinput_xend,localinput_ystart:localinput_yend)
              else
                 !This means something is wrong or there is no overlap
                 print *,'This means something is wrong pole',worker
                 localgrid = speedygrid(localinput_xstart:localinput_xend,localinput_ystart:localinput_yend)
              endif
           endif
         endif
         return
      end subroutine 

      subroutine get_trainingdataindices(numprocs,worker,overlap,xstart,xend,ystart,yend)
         !Get the fitting data indices in memory space
         integer, intent(in) :: worker, numprocs,overlap
         integer, intent(out) :: xstart,xend,ystart,yend 
         integer :: localres_xstart,localres_xend,localres_ystart,localres_yend,local_resxchunk,local_resychunk
         integer :: localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinput_xchunk,localinput_ychunk
         logical :: localpole,localperiodicboundary

         call getxyresextent(numprocs,worker,localres_xstart,localres_xend,localres_ystart,localres_yend,local_resxchunk,local_resychunk)
         call getoverlapindices(numprocs,worker,overlap,localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinput_xchunk,localinput_ychunk,localpole,localperiodicboundary,.FALSE.)       

         xstart = 1 + overlap
         xend =  localinput_xchunk - overlap 
         
         !print *,worker,xstart,xend,localinput_xchunk 
         if((localres_ystart - overlap).lt.one) then
          ystart = 1
          yend = localinput_ychunk - overlap
         elseif((localres_yend + overlap).gt.grid%ygrid) then
          ystart = 1 + overlap
          yend = localinput_ychunk
         else 
          ystart=1 + overlap
          yend = localinput_ychunk - overlap
         endif
         return
      end subroutine 
      
      subroutine tile_full_input_to_target_data2d(res,statevec,tiledstatevec)
        
         real(kind=dp), intent(in)  :: statevec(:,:)
         type(reservoir_type)       :: res

         real(kind=dp), allocatable, intent(out) :: tiledstatevec(:,:)
        
         real(kind=dp), allocatable :: temp5d(:,:,:,:,:), temp3d(:,:,:)
         integer :: i, j
          
         i = size(statevec,1)
         j = size(statevec,2)
          
         if(res%logp_bool) then
           allocate(temp5d(res%predictvars,grid%inputxchunk,grid%inputychunk,res%heightlevels,j))
           allocate(temp3d(grid%inputxchunk,grid%inputychunk,j))
           allocate(tiledstatevec(res%chunk_size_prediction,j))
  
           temp5d = reshape(statevec(1:res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels,:),(/res%predictvars,grid%inputxchunk,grid%inputychunk,res%heightlevels,j/))

           !if(res%timeofday_bool) then
           !   temp3d = reshape(statevec(res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels+1:res%workernuminputs-1,:),(/grid%inputxchunk,grid%inputychunk,j/))
           !else
           temp3d = reshape(statevec(res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels+1:res%workernuminputs,:),(/grid%inputxchunk,grid%inputychunk,j/))
           !endif  

           tiledstatevec(1:res%predictvars*grid%resxchunk*grid%resychunk*res%heightlevels,:) = reshape(temp5d(:,grid%tdata_xstart:grid%tdata_xend,grid%tdata_ystart:grid%tdata_yend,:,:),(/res%predictvars*grid%resxchunk*grid%resychunk*res%heightlevels,j/))
           tiledstatevec(res%predictvars*grid%resxchunk*grid%resychunk*res%heightlevels+1:res%chunk_size_prediction - res%tisr_size_input,:) = reshape(temp3d(grid%tdata_xstart:grid%tdata_xend,grid%tdata_ystart:grid%tdata_yend,:),(/grid%resxchunk*grid%resychunk,j/))

         else 
           allocate(temp5d(res%predictvars,grid%inputxchunk,grid%inputychunk,res%heightlevels,j))
           allocate(tiledstatevec(res%chunk_size_prediction,j))

           temp5d = reshape(statevec,(/res%predictvars,grid%inputxchunk,grid%inputychunk,res%heightlevels,j/))
           tiledstatevec = reshape(temp5d(:,grid%tdata_xstart:grid%tdata_xend,grid%tdata_ystart:grid%tdata_yend,:,:),(/res%predictvars*grid%resxchunk*grid%resychunk*res%heightlevels,j/)) 
         endif 
         
         return 

      end subroutine 
     
      subroutine tile_full_input_to_target_data1d(res,statevec,tiledstatevec)

         real(kind=dp), intent(in)  :: statevec(:)
         type(reservoir_type)       :: res

         real(kind=dp), allocatable, intent(out) :: tiledstatevec(:)

         real(kind=dp), allocatable :: temp4d(:,:,:,:), temp2d(:,:)
         integer :: i, j

         i = size(statevec,1)

         if(res%logp_bool) then
           allocate(temp4d(res%predictvars,grid%inputxchunk,grid%inputychunk,res%heightlevels))
           allocate(temp2d(grid%inputxchunk,grid%inputychunk))
           allocate(tiledstatevec(res%chunk_size_prediction))

           temp4d = reshape(statevec(1:res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels),(/res%predictvars,grid%inputxchunk,grid%inputychunk,res%heightlevels/))

           !if(res%timeofday_bool) then
           !   temp3d =
           !   reshape(statevec(res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels+1:res%workernuminputs-1,:),(/grid%inputxchunk,grid%inputychunk,j/))
           !else
           temp2d = reshape(statevec(res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels+1:res%workernuminputs-res%tisr_size_input),(/grid%inputxchunk,grid%inputychunk/))
           !endif

           tiledstatevec(1:res%predictvars*grid%resxchunk*grid%resychunk*res%heightlevels) = reshape(temp4d(:,grid%tdata_xstart:grid%tdata_xend,grid%tdata_ystart:grid%tdata_yend,:),(/res%predictvars*grid%resxchunk*grid%resychunk*res%heightlevels/))
           tiledstatevec(res%predictvars*grid%resxchunk*grid%resychunk*res%heightlevels+1:res%chunk_size_prediction) = reshape(temp2d(grid%tdata_xstart:grid%tdata_xend,grid%tdata_ystart:grid%tdata_yend),(/grid%resxchunk*grid%resychunk/))

         else
           allocate(temp4d(res%predictvars,grid%inputxchunk,grid%inputychunk,res%heightlevels))
           allocate(tiledstatevec(res%chunk_size_prediction))

           temp4d = reshape(statevec,(/res%predictvars,grid%inputxchunk,grid%inputychunk,res%heightlevels/))
           tiledstatevec = reshape(temp4d(1:res%predictvars,grid%tdata_xstart:grid%tdata_xend,grid%tdata_ystart:grid%tdata_yend,1:res%heightlevels),(/res%predictvars*grid%resxchunk*grid%resychunk*res%heightlevels/))
         endif

         return

      end subroutine 

      subroutine tile_4d_and_logp_state_vec_res1d(res,statevec,worker,grid4d,grid2d)

         real(kind=dp), intent(in)        :: statevec(:)
         integer, intent(in)              :: worker
         type(reservoir_type), intent(in) :: res
         
         real(kind=dp), intent(inout) :: grid4d(:,:,:,:), grid2d(:,:)
         
         integer :: localres_xstart,localres_xend,localres_ystart,localres_yend,localres_xchunk,localres_ychunk
         integer :: length
    
         length = size(statevec,1)

         call getxyresextent(res%numprocs,worker,localres_xstart,localres_xend,localres_ystart,localres_yend,localres_xchunk,localres_ychunk)

         if(res%logp_bool) then
           grid4d = reshape(statevec(1:res%predictvars*localres_xchunk*localres_ychunk*res%heightlevels),(/res%predictvars,localres_xchunk,localres_ychunk,res%heightlevels/))
           grid2d = reshape(statevec(res%predictvars*localres_xchunk*localres_ychunk*res%heightlevels+1:length),(/localres_xchunk,localres_ychunk/))
         else  
           grid4d = reshape(statevec,(/res%predictvars,localres_xchunk,localres_ychunk,res%heightlevels/))
           grid2d = 0 
         endif 
        
         return
      end subroutine 
      
      subroutine tile_4d_and_logp_state_vec_input1d(res,statevec,worker,grid4d,grid2d)
         !Tiler that takes a 1d local state vector and returns the 4d grid and
         !2d grid
         real(kind=dp), intent(in)        :: statevec(:)
         integer, intent(in)              :: worker
         type(reservoir_type), intent(in) :: res

         real(kind=dp), allocatable, intent(inout) :: grid4d(:,:,:,:), grid2d(:,:)
         
         integer :: localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinput_xchunk,localinput_ychunk
         integer :: length
         integer :: proc_overlap

         logical :: localpole,localperiodicboundary
        
         call get_processor_overlap(res,worker,proc_overlap) 

         length = size(statevec,1)

         call getoverlapindices(res%numprocs,worker,res%overlap,localinput_xstart,localinput_xend,localinput_ystart,localinput_yend,localinput_xchunk,localinput_ychunk,localpole,localperiodicboundary)
 
         if(.not.allocated(grid4d)) then
           allocate(grid4d(res%predictvars,localinput_xchunk,localinput_ychunk,res%heightlevels))
         endif 

         if(.not.allocated(grid2d)) then
           allocate(grid2d(localinput_xchunk,localinput_ychunk))
         endif

         if(res%logp_bool) then
           grid4d = reshape(statevec(1:res%predictvars*localinput_xchunk*localinput_ychunk*res%heightlevels),(/res%predictvars,localinput_xchunk,localinput_ychunk,res%heightlevels/))
           grid2d = reshape(statevec(res%predictvars*localinput_xchunk*localinput_ychunk*res%heightlevels+1:length),(/localinput_xchunk,localinput_ychunk/))
         else
           print *, 'wrong'
           grid4d = reshape(statevec,(/res%predictvars,localinput_xchunk,localinput_ychunk,res%heightlevels/))
           grid2d = 0
         endif
         return
      end subroutine

      subroutine tile_4d_and_logp_state_vec_input_to_local_grids(res,statevec,worker,grid4d,grid2d)
         !Tiler that takes a 1d local state vector and returns the 4d grid and
         !2d grid but only for the data with out any overlap
         real(kind=dp), intent(in)        :: statevec(:)
         integer, intent(in)              :: worker
         type(reservoir_type), intent(in) :: res

         real(kind=dp), intent(inout) :: grid4d(:,:,:,:), grid2d(:,:)
    
         real(kind=dp), allocatable   :: temp4d(:,:,:,:), temp2d(:,:)
         
         integer :: local_tdata_xstart,local_tdata_xend,local_tdata_ystart,local_tdata_yend
         integer :: proc_overlap

         call tile_4d_and_logp_state_vec_input1d(res,statevec,worker,temp4d,temp2d)

         call get_processor_overlap(res,worker,proc_overlap)

         call get_trainingdataindices(res%numprocs,worker,proc_overlap,local_tdata_xstart,local_tdata_xend,local_tdata_ystart,local_tdata_yend)

         grid4d = temp4d(:,local_tdata_xstart:local_tdata_xend,local_tdata_ystart:local_tdata_yend,:)
         grid2d = temp2d(local_tdata_xstart:local_tdata_xend,local_tdata_ystart:local_tdata_yend) 
         
         return 
      end subroutine 
         
      subroutine tile_4d_and_logp_to_local_state_input(res,worker,grid4d,grid2d,inputvec)
         real(kind=dp), intent(in)        :: grid4d(:,:,:,:), grid2d(:,:)
         integer, intent(in)              :: worker
         type(reservoir_type), intent(in) :: res
         
         real(kind=dp) , intent(inout)    :: inputvec(:)

         real(kind=dp), allocatable :: localgrid4d(:,:,:,:)
         real(kind=dp), allocatable :: localgrid2d(:,:)

         integer :: numvars, x, y, z, veclength
         integer :: proc_overlap

         call get_processor_overlap(res,worker,proc_overlap) 

         call tileoverlapgrid(grid4d,res%numprocs,worker,proc_overlap,localgrid4d)
         call tileoverlapgrid(grid2d,res%numprocs,worker,proc_overlap,localgrid2d)
          
         numvars = size(localgrid4d,1)
         x = size(localgrid4d,2)
         y = size(localgrid4d,3)
         z = size(localgrid4d,4)

         veclength = size(inputvec)

         inputvec(1:numvars*x*y*z) = reshape(localgrid4d,(/numvars*x*y*z/))
         inputvec(numvars*x*y*z+1:veclength) = reshape(localgrid2d,(/x*y/))
         
         return 
      end subroutine 

      subroutine standardize_state_vec_input(res,state_vec)
        !Subroutine to take state vector input and standardize the data
        !returns input state_vec standardized upon completetion
        use mod_utilities, only : standardize_data_given_pars3d, standardize_data_given_pars2d

        type(reservoir_type), intent(in) :: res

        real(kind=dp), intent(inout)     :: state_vec(:)

        !Local stuff
        real(kind=dp), allocatable :: temp4d(:,:,:,:), temp2d(:,:)

        integer :: num_of_standardized_vars, num_of_heights
        integer :: i, j, l

        call tile_4d_and_logp_state_vec_input1d(res,state_vec,res%irank,temp4d,temp2d)

        num_of_standardized_vars = size(temp4d,1)  
        num_of_heights = size(temp4d,4)

        if(res%specific_humidity_log_bool) then
           if(res%regional_vary) then
              temp4d(4,:,:,:) = log(temp4d(4,:,:,:)+res%specific_humidity_epsilon)
           endif 
        endif 

        l = 1
        do i=1, num_of_standardized_vars
           do j=1, num_of_heights
              call standardize_data_given_pars2d(temp4d(i,:,:,j),res%mean(l),res%std(l))
   
              l = l + 1
           enddo 
           !call standardize_data_given_pars3d(temp4d(i,:,:,:),res%mean(i),res%std(i))
        enddo

        call standardize_data_given_pars2d(temp2d,res%mean(l),res%std(l))
        !call standardize_data_given_pars2d(temp2d,res%mean(i),res%std(i))
        if(res%logp_bool) then
           state_vec(1:res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels) = reshape(temp4d,(/res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels/))
           state_vec(res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels+1:res%workernuminputs-res%tisr_size_input) = reshape(temp2d,(/grid%inputxchunk*grid%inputychunk/))
         else
           state_vec = reshape(temp4d,(/res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels/))
         endif
      end subroutine

      subroutine unstandardize_state_vec_res(res,state_vec)
        !Subroutine to take state vector and standardize the data
        !returns state_vec standardized upon completetion
        use mod_utilities, only : unstandardize_data

        type(reservoir_type), intent(in) :: res

        real(kind=dp), intent(inout)     :: state_vec(:)

        !Local stuff
        real(kind=dp), allocatable :: temp4d(:,:,:,:), temp2d(:,:)

        integer :: num_of_unstandardized_vars, i

        allocate(temp4d(res%predictvars,grid%resxchunk,grid%resychunk,res%heightlevels))
        allocate(temp2d(grid%resxchunk,grid%resychunk))
     
        call tile_4d_and_logp_state_vec_res1d(res,state_vec,res%irank,temp4d,temp2d)

        call unstandardize_data(res,temp4d,temp2d,res%mean,res%std)

        if(res%logp_bool) then
           state_vec(1:res%predictvars*grid%resxchunk*grid%resychunk*res%heightlevels) = reshape(temp4d,(/res%predictvars*grid%resxchunk*grid%resychunk*res%heightlevels/))
           state_vec(res%predictvars*grid%resxchunk*grid%resychunk*res%heightlevels+1:res%chunk_size_prediction) = reshape(temp2d,(/grid%resxchunk*grid%resychunk/))
        else
           state_vec = reshape(temp4d,(/res%predictvars*grid%resxchunk*grid%resychunk*res%heightlevels/))
         endif
      end subroutine

      subroutine unstandardize_state_vec_input(res,state_vec)
        !Subroutine to take state vector and standardize the data
        !returns state_vec standardized upon completetion
        use mod_utilities, only : unstandardize_data

        type(reservoir_type), intent(in) :: res

        real(kind=dp), intent(inout)     :: state_vec(:)

        !Local stuff
        real(kind=dp), allocatable :: temp4d(:,:,:,:), temp2d(:,:)

        integer :: num_of_unstandardized_vars, i

        !allocate(temp4d(res%predictvars,grid%inputxchunk,grid%inputychunk,res%heightlevels))
        !allocate(temp2d(grid%inputxchunk,grid%inputychunk))

        call tile_4d_and_logp_state_vec_input1d(res,state_vec,res%irank,temp4d,temp2d)

        call unstandardize_data(res,temp4d,temp2d,res%mean,res%std)

        if(res%logp_bool) then
           state_vec(1:res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels) = reshape(temp4d,(/res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels/))
           state_vec(res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels+1:res%workernuminputs-res%tisr_size_input) = reshape(temp2d,(/grid%inputxchunk*grid%inputychunk/))
        else
           state_vec = reshape(temp4d,(/res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels/))
         endif
      end subroutine

      subroutine set_region()
        !Determines which region this worker is (tropics, extratropics, or
        !polar region)
        !This routine changes the local copy of grid so this can only be called
        !by the processor with is grid object and not from any other processor

        !We are calling tropics (25S to 25N)
        !Extratropics (25N to 60N and 25S to 60S)
        !Polar region (60N to 90N and 60S to 90S)
    
        real(kind=dp), parameter :: pole_lat_N = 60, pole_lat_S = -60
        real(kind=dp), parameter :: extra_lat_N = 30, extra_lat_S = -30

        real(kind=dp)            :: starting_lat, ending_lat

        !Lets determine whats the smallest and largest latitude that is inputted
        !into the reservoir
        starting_lat = grid%speedylat(grid%res_ystart)
        ending_lat = grid%speedylat(grid%res_yend)

        if((starting_lat <= pole_lat_S).or.(ending_lat >= pole_lat_N)) then
          grid%region_char = 'polar'
        elseif((starting_lat <= extra_lat_S).and.(starting_lat > pole_lat_S)) then
          grid%region_char = 'extratropic'
        elseif((starting_lat >= extra_lat_N).and.(starting_lat < pole_lat_N)) then
          grid%region_char = 'extratropic'
        else
          grid%region_char = 'tropic'
        endif 
        
      end subroutine
         
      subroutine set_reservoir_by_region(res)
        !Set reservoir parameters such as noise, spectral radius, etc by
        !geographic regions : tropics, extratropics, and polar regions
   
        type(reservoir_type), intent(inout) :: res 
       
        call set_region() 

        if(grid%region_char == 'tropic') then
          !res%specific_humidity_log_bool = .True.  
          res%noisemag = 0.28
        elseif(grid%region_char == 'extratropic') then
          !res%specific_humidity_log_bool = .True.
          res%noisemag = 0.28
        elseif(grid%region_char == 'polar') then
          !res%specific_humidity_log_bool = .False.
          res%noisemag = 0.28
        else
          print *, 'something is wrong worker',res%irank,'doesnt have a region'
        endif 
  
        res%radius = get_radius_by_lat(grid%speedylat(grid%res_ystart),grid%speedylat(grid%res_yend))
        
        !The effective spectral radius can be show to be related by p' = p*alpha + (1-alpha)
        !we got good results with p' = 0.3-0.7 so lets try to modify the p to get
        !use the correct p' 
        !res%radius = res%radius*res%leakage + (1-res%leakage)
        !res%radius = (res%radius - (1 - res%leakage))/(res%leakage)

      end subroutine
  
      function get_radius_by_lat(startlat,endlat) result(radius)
        !First attempt at continuously increasing spectral radius from tropics
        !to extratropics. We keep the radius for areas above the highest_lat as
        !the poles and extra tropics seem to like spectral radius around 0.9 and
        !tropics like 0.3ish 
        real(kind=dp), intent(in) :: startlat, endlat
        real(kind=dp)             :: radius

        !descriptors to define how the function looks
        !Currently looks like this:
        !        r |    ___      ____  max_radius
        !        a |       \    /
        !        d |        \  /
        !        i |         \/
        !        u |      min_radius
        !        s ----------------------
        !            -90     0     90
        !                  lat
        real(kind=dp), parameter  :: highest_lat = 45.0_dp !Latitude where you want
                                                      !the spectral radius to be constant for any reservoir above this latitude  
        real(kind=dp), parameter  :: max_radius = 0.7_dp !Max spectral radius 
        real(kind=dp), parameter  :: min_radius = 0.3_dp !Min spectral radius
   
        !Local stuff 
        real(kind=dp) :: smallest_lat
        real(kind=dp) :: largest_lat
   
        smallest_lat = abs(min(startlat,endlat))
        largest_lat  = abs(max(startlat,endlat))

        if(smallest_lat >= highest_lat) then
          radius = max_radius
        else
          radius = (max_radius - min_radius)/highest_lat + min_radius 
        endif 
        
        return
      end function get_radius_by_lat  


      subroutine get_processor_overlap(res,processor,proc_overlap)
       type(reservoir_type), intent(in) :: res

       integer, intent(in)  :: processor
       integer, intent(out) :: proc_overlap

       integer              :: localres_xstart,localres_xend,localres_ystart,localres_yend,localxchunk,localychunk

       call getxyresextent(res%numprocs,processor,localres_xstart,localres_xend,localres_ystart,localres_yend,localxchunk,localychunk)

       if((localres_ystart < 11).or.(localres_ystart > 32)) then
           proc_overlap = 2
       else
           proc_overlap = 1
       endif
     end subroutine


end module resdomain
