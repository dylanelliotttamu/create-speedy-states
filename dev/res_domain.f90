module resdomain
   use mod_utilities, only : dp, grid_type

   implicit none
 
   integer, parameter :: one=1
   
   type(grid_type) :: grid

   !Interface to the tiler function
   interface tileoverlapgrid
     module procedure tileoverlapgrid5d
     module procedure tileoverlapgrid4d
     module procedure tileoverlapgrid3d
   end interface tileoverlapgrid

   contains
      subroutine initializedomain(numprocs,proc_num,overlap)
         !Initializes the object grid with the processors domain info
         integer, intent(in) :: numprocs,proc_num,overlap
         logical, parameter :: setpole=.True.
         
         call getxyresextent(numprocs,proc_num,grid%res_xstart, grid%res_xend, grid%res_ystart, grid%res_yend, grid%resxchunk,grid%resychunk)
        
         call getoverlapindices(numprocs,proc_num,overlap,grid%input_xstart,grid%input_xend,grid%input_ystart,grid%input_yend,grid%inputxchunk,grid%inputychunk,grid%pole,grid%periodicboundary,setpole)
         call get_trainingdataindices(numprocs,proc_num,overlap,grid%tdata_xstart,grid%tdata_xend,grid%tdata_ystart,grid%tdata_yend)
         !print *, proc_num,grid%tdata_xstart,grid%tdata_xend,grid%tdata_ystart,grid%tdata_yend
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
         implicit none
         real(kind=dp), intent(in) :: speedygrid(:,:,:,:,:) 
         integer, intent(in) :: numprocs,worker,overlap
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

         implicit none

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

         implicit none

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

end module resdomain

