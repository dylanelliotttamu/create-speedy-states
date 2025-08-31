module mod_utilities
  use MKL_SPBLAS
 
  implicit none
  
  integer, parameter :: dp=selected_real_kind(14)  
  integer, parameter :: sp = selected_real_kind(6, 37)

  type grid_type

     !i j indices in 2d space of the data that the reservoir is fitted for the processor 
     integer :: res_xstart
     integer :: res_xend
     integer :: res_ystart
     integer :: res_yend
     integer :: resxchunk
     integer :: resychunk

     !Memory space 2d indices for the fitting data
     integer :: tdata_xstart
     integer :: tdata_xend
     integer :: tdata_ystart
     integer :: tdata_yend
     
     !ij indices for the input data for the processor
     integer :: input_xstart
     integer :: input_xend
     integer :: input_ystart
     integer :: input_yend
     integer :: inputxchunk
     integer :: inputychunk

     !helpful logical flags
     logical :: pole
     logical :: periodicboundary

     !every processor needs this and its static
     integer :: speedygridnum=96*48
     integer :: xgrid=96
     integer :: ygrid=48
  end type grid_type

  type reservoir_type
    !Various parameters
    integer :: heightlevels
    integer :: predictvars

    logical :: logp_bool
    integer :: logp_size_res
    integer :: logp_size_input

    !reservoir stuff relating to the adjancency matrix
    type(SPARSE_MATRIX_T) cooA
    type(MATRIX_DESCR) descrA 
    
    real(kind=dp)              :: deg
    real(kind=dp), allocatable :: vals(:)
    real(kind=dp)              :: radius
    real(kind=dp)              :: beta
    real(kind=dp)              :: density 
         
    !COO sparse matrix holds row and col indexs  
    integer, allocatable       :: rows(:)
    integer, allocatable       :: cols(:)
    integer                    :: k

    !reservoir node size m=what you want n=closest possible num of nodes to m 
    integer                    :: m
    integer                    :: n

    !data for reservoir
    real(kind=dp), allocatable :: trainingdata(:,:)
    integer                    :: traininglength

    integer                    :: discardlength
    integer                    :: synclength
    
    real(kind=dp), allocatable :: predictiondata(:,:)
    integer                    :: predictionlength

    integer                    :: overlap
    integer                    :: prediction_marker
    
    integer                    :: chunk_size
    integer                    :: locality 
    integer                    :: workernuminputs

    !mpi stuff
    integer :: irank
    integer :: numprocs

    !Reservoir components Win, Wout, etc
    real(kind=dp), allocatable :: win(:,:)
    real(kind=dp), allocatable :: wout(:,:)
    real(kind=dp), allocatable :: states(:,:)

    !Testing batch stuff
    integer                    :: batch_size
    real(kind=dp), allocatable :: states_x_states(:,:)
    real(kind=dp), allocatable :: states_x_trainingdata(:,:)

    !prediction
    real(kind=dp), allocatable :: prediction(:,:)

    !logical flags
    logical :: noisy 
    
    !scale factors when we standardize
    real(kind=dp), allocatable :: mean(:)  !has length n where n=number of
    real(kind=dp), allocatable :: std(:)   !physical components in the state
                                           !vector
  end type reservoir_type

  type speedy_data_type
    !Holds all of the 4d speedy variables in one 5d array
    real(kind=dp), allocatable :: speedyvariables(:,:,:,:,:)
     
    !LogP is a special speedy variable
    real(kind=dp), allocatable :: speedy_logp(:,:,:)
  end type speedy_data_type

  type mpi_type
     integer :: ierr
     integer :: numprocs
     integer :: proc_num
     integer :: mpi_world

     logical :: is_root = .false.
  end type mpi_type

  !Overload the standardize_data routine 
  interface standardize_data
   module procedure standardize_data_1d
   module procedure standardize_data_2d
   module procedure standardize_data_3d
   module procedure standardize_data_4d
  end interface 

  !Overload unstandardize_data routine  
  interface unstandardize_data
    module procedure unstandardize_data_4d
  end interface

  contains
     
    subroutine unstandardize_data_4d(inputdata,mean,std)
      !Unstandardize inputdata 
      !mean and std needs to be the same length as the first dimension of 
      !inputdata
      
      real(kind=dp), intent(inout) :: inputdata(:,:,:,:)
      real(kind=dp), intent(in)    :: mean(:), std(:)
      
      integer                      :: i, n

      n = size(inputdata,1)
      
      do i=1, n
         inputdata(i,:,:,:) = inputdata(i,:,:,:)*std(i)
         inputdata(i,:,:,:) = inputdata(i,:,:,:) + mean(i)
      end do 
      
      return
    end subroutine 

    subroutine standardize_data_2d(inputdata,mean,std)
      !Standardizes the input data by subtracting the mean out 
      !and then dividing by the std 
      real(kind=dp), intent(inout) :: inputdata(:,:) !2d var with data being 1st and 2nd being time
      real(kind=dp), intent(out)   :: mean, std

      real(kind=dp)                :: mean_, std_

      mean_ = sum(inputdata)/size(inputdata)
      std_ = sqrt((sum(inputdata**2)-sum(inputdata)**2/size(inputdata))/size(inputdata)-1)  

      !Subtracts the mean out and then divides by the std
      inputdata = inputdata - mean_
      inputdata = inputdata/std_
      
      mean = mean_
      std = std_
      return 
    end subroutine
 
    subroutine standardize_data_3d(inputdata,mean,std)
      !Standardizes the input data by subtracting the mean out
      !and then dividing by the std
      real(kind=dp), intent(inout) :: inputdata(:,:,:) !3d var with data being 1st and 3nd being time
      real(kind=dp), intent(out)   :: mean, std

      real(kind=dp)                :: mean_, std_

      mean_ = sum(inputdata)/size(inputdata)
      std_ = sqrt((sum(inputdata**2)-sum(inputdata)**2/size(inputdata))/size(inputdata)-1)

      !Subtracts the mean out and then divides by the std
      inputdata = inputdata - mean_
      inputdata = inputdata/std_

      mean = mean_
      std = std_
      return
    end subroutine

    subroutine standardize_data_4d(inputdata,mean,std)
      !Standardizes the input data by subtracting the mean out
      !and then dividing by the std
      real(kind=dp), intent(inout) :: inputdata(:,:,:,:) !4d var with data being 1-3 and 4th being time
      real(kind=dp), intent(out)   :: mean, std

      real(kind=dp)                :: mean_, std_

      mean_ = sum(inputdata)/size(inputdata)
      std_ = sqrt((sum(inputdata**2)-sum(inputdata)**2/size(inputdata))/size(inputdata)-1)

      !Subtracts the mean out and then divides by the std
      inputdata = inputdata - mean_
      inputdata = inputdata/std_

      mean = mean_
      std = std_
      return
    end subroutine 

    subroutine standardize_data_1d(inputdata,mean,std)
      !Standardizes the input data by subtracting the mean out
      !and then dividing by std
      real(kind=dp), intent(inout) :: inputdata(:) !1d var data var
      real(kind=dp), intent(out)   :: mean, std

      real(kind=dp)                :: mean_, std_

      mean_ = sum(inputdata)/size(inputdata)
      std_ = sqrt((sum(inputdata**2)-sum(inputdata)**2/size(inputdata))/size(inputdata)-1)

      !Subtracts the mean out and then divides by the std
      inputdata = inputdata - mean_
      inputdata = inputdata/std_

      mean = mean_
      std = std_
      return
    end subroutine 
     
    subroutine standardize_data_given_pars4d(inputdata,mean,std)
      !Standardizes input data by the given std and mean
      real(kind=dp), intent(inout) :: inputdata(:,:,:,:)
      real(kind=dp), intent(in)    :: mean, std

      !Subtracts the mean out and then divides by the std
      inputdata = inputdata - mean
      inputdata = inputdata/std
   
      return 
    end subroutine 

    subroutine normalize_data(inputdata,min_data,max_data)
      !normalize the input data (inputdata-min)/(max-min)
      real(kind=dp), intent(inout) :: inputdata(:,:)
      real(kind=dp), intent(out)   :: min_data,max_data
      
      min_data = minval(inputdata)
      max_data = maxval(inputdata)

      inputdata = (inputdata - min_data)/(max_data-min_data)
     
      return
    end subroutine 
     
           
    subroutine gaussian_noise(inputdata,noisemag)
      !Adds gaussian noise to the input data
      real(kind=dp), intent(inout) :: inputdata(:,:)
      real(kind=dp), intent(in)    :: noisemag

      real(kind=dp), allocatable   :: gaussnoise(:,:)
      real(kind=dp), parameter     :: sigma=1.0, mean=0.0

      allocate(gaussnoise(size(inputdata,1),size(inputdata,2)))

      call init_random_seed(33)
     
      call random_gaussian_gen(gaussnoise,sigma,mean)

      inputdata = inputdata+gaussnoise*noisemag*inputdata

      deallocate(gaussnoise)

      return
    end subroutine 

    subroutine random_gaussian_gen(array,sigma,mean)
       !Returns a 2d array of normally distributed 
       !random numbers and gives you control over sigma
       !mean
       real(kind=dp), intent(inout) :: array(:,:)
       real(kind=dp), intent(in)    :: sigma, mean

       integer                      :: n, m, i, j
       
       real(kind=dp)                :: u1, u2
       real(kind=dp), parameter     :: twopi=8.0_dp*atan(1.0_dp)
       
       !dims of array
       n = size(array,1)
       m = size(array,2)
       
       do i=1,n
          do j=1,m 
             call random_number(u1)
             call random_number(u2)
             
             array(i,j) = mean + sigma*sqrt(-2.0_dp*log(u1))*cos(twopi*u2)
           enddo 
       enddo
       return 
    end subroutine

     
    subroutine init_random_seed(worker)
      !Get random seed not thread safe!!
      integer :: i, n, clock, worker
      integer, dimension(:), allocatable :: seed

      call random_seed(size = n)
      allocate(seed(n))

      call system_clock(count=clock)

      seed = clock + (18+worker*12) * (/ (i - 1, i = 1, n) /)
      call random_seed(put = seed)

      deallocate(seed)

      return 
    end

    subroutine init_random_marker(input)
      !Get random seed thats thread safe 
      integer :: i, n, clock, input
      integer, dimension(:), allocatable :: seed
 
      call random_seed(size = n)
      allocate(seed(n))
 
      seed = (3+input*2) * (/ (i - 1, i = 1, n) /)
      call random_seed(put = seed)
 
      deallocate(seed)

      return
    end

    subroutine shuffle(n,returnsize,shufflereturn)
      !K-shuffle used to get random choice 
      integer, intent(in) :: n, returnsize

      integer, dimension(1:n) :: choices, choiceshuffle
      integer, dimension(returnsize), intent(out):: shufflereturn
      real :: a
 
      integer :: n_chosen
      integer :: this
      integer :: tmp
      integer :: i

      choices = (/ ( i, i = 1, n ) /)
      n_chosen = 0
      do i = 1, n
         call random_number( a )
         this = a * ( n - n_chosen ) + 1
         tmp = choices( this )
         choiceshuffle(i) = tmp
         choices( this ) = choices( n - n_chosen )
         choices( n - n_chosen ) = tmp
         n_chosen = n_chosen + 1
      enddo
      shufflereturn = choiceshuffle(1:returnsize)

      return 
    end subroutine
    
    subroutine find_closest_divisor(target_,number_,divisor) 
      !Find closest divisor to target_ for number_
      !Example target_ = 7 number_= 64 then divisor = 8
      
      integer, intent(in)   :: target_,number_
      integer, intent(out)  :: divisor
 
      integer               :: i, radius
     
      logical               :: not_found
      
      if(modulo(number_,target_) == 0) then
        !Horray number_ is divisible by target_
        divisor = target_

      else 
        !While loop until divisor is found
        !We loop through potential divisors 
        !until we find one

        not_found = .True.    
        radius = 2

        do while(not_found)
     
           do i=target_-radius,target_+radius
              if(mod(number_,i) == 0) then
                 divisor = i
                 not_found = .False.
                 exit 
              endif 
           enddo 
           radius = radius + 1
        enddo     
     
      endif  

      return 
    end subroutine   
    
    subroutine lorenz63(stepcount,dt,xp,yp,zp)
    integer, intent(in) :: stepcount
    integer :: i 
    real(kind=dp), intent(in) :: dt
    real(kind=dp), parameter :: xi=0.0_dp, yi=1.0_dp, zi=1.05_dp, alpha=0.0_dp
    real(kind=dp) :: xdot, ydot, zdot
    real(kind=dp), intent(out) ::  xp(stepcount+1), yp(stepcount+1),zp(stepcount+1)
    
    xp(1) = xi
    yp(1) = yi
    zp(1) = zi

    do i=1,stepcount
       call advancelorenz(xp(i),yp(i),zp(i),xdot,ydot,zdot,alpha)
       
       xp(i+1) = xp(i) + (xdot * dt)
       yp(i+1) = yp(i) + (ydot * dt)
       zp(i+1) = zp(i) + (zdot * dt)
    enddo 
    return 
    
    end subroutine  

    subroutine advancelorenz(x,y,z,xdot,ydot,zdot,alpha)
      real(kind=dp), parameter :: s=10.0_dp, r=28.0_dp, b=2.66667_dp
      real(kind=dp), intent(in) :: x, y, z, alpha
      real(kind=dp), intent(out) :: xdot, ydot, zdot 
  
      xdot = s*(y - x)
      ydot = (r+alpha)*x - y - x*z
      zdot = x*y - b*z
      return

    end subroutine     
    
end module mod_utilities
