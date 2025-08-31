module mod_reservoir 
  use MKL_SPBLAS
  use mod_utilities, only : dp, reservoir_type
  use resdomain, only     : grid

  implicit none

  type(reservoir_type) :: res
  
contains

!TODO chunking with lorenz seems to be working 
!however no tests have been performed on how it compares

subroutine initialize_res(processor,num_of_procs)
   !bunch of reservoir parameters
   integer, intent(in) :: processor, num_of_procs

   res%m = 5000

   res%deg = 3
   res%radius = 0.3
   res%beta = 0.0001
  
   res%density = res%deg/res%m 

   res%discardlength = 1000
   res%traininglength = 77000
   res%predictionlength = 500
   res%synclength = 10
   
   res%predictvars = 1!3
   res%heightlevels = 2!8
   res%logp_bool = .True.
 
   res%overlap = 1

   res%irank = processor
   res%numprocs = num_of_procs

   res%noisy = .false.
   
end subroutine 
   
subroutine allocate_res()
  !Routine to allocate all of the reservoir arrays 
  integer :: nodes_per_input

  if(res%logp_bool) then
    if(grid%pole) then
       res%logp_size_input = ((grid%resxchunk+res%overlap*2)*(grid%resychunk+1*res%overlap))
    else
       res%logp_size_input = ((grid%resxchunk+res%overlap*2)*(grid%resychunk+2*res%overlap))
    endif 
  else 
    res%logp_size_input = 0
  endif 
   
  if(res%logp_bool) then
       res%logp_size_res = grid%resxchunk*grid%resychunk
  else
    res%logp_size_input = 0
  endif
  res%chunk_size = grid%resxchunk*grid%resychunk*res%predictvars*res%heightlevels + res%logp_size_res

  res%locality=0
  if(grid%pole) then
    res%locality = ((grid%resxchunk+res%overlap*2)*(grid%resychunk+1*res%overlap))*res%predictvars*res%heightlevels + res%logp_size_input - res%chunk_size
  else
    res%locality = ((grid%resxchunk+res%overlap*2)*(grid%resychunk+2*res%overlap))*res%predictvars*res%heightlevels + res%logp_size_input - res%chunk_size
  endif
  
  nodes_per_input=NINT(dble(res%m)/(dble(res%chunk_size)+dble(res%locality)))
  res%n=nodes_per_input*(res%chunk_size+res%locality)
  res%k= res%density*res%n*res%n
  res%workernuminputs = res%chunk_size+res%locality

  allocate(res%vals(res%k))
  allocate(res%trainingdata(res%workernuminputs,res%discardlength+res%traininglength))
  allocate(res%predictiondata(res%workernuminputs,res%synclength+res%predictionlength))
  allocate(res%win(res%n,res%workernuminputs))
  allocate(res%wout(res%chunk_size,res%n))
  allocate(res%rows(res%k))
  allocate(res%cols(res%k))
end subroutine

 
subroutine gen_res()
   use mod_linalg, only : mklsparse, sparse_eigen, makesparse

   integer :: i
   
   real(kind=dp)             :: eigs,average
   real(kind=dp),allocatable :: newvals(:)

   !print *, 'inside gen_res' 
   
   !print *, 'starting make sparse'
   call makesparse(res) 

   !print *, 'starting dndrv1 from worker', worker
   call sparse_eigen(res,res%n*10,6,eigs)
   !print *, eigs
 
   allocate(newvals(res%k)) 
   newvals = (res%vals/eigs)*res%radius
   res%vals = newvals
   
   call mklsparse(res)
   
   if(res%irank == 0) then 
     print *, 'radius', res%radius
     print *, 'degree', res%deg
     print *, 'max res', maxval(res%vals)
     print *, 'min res', minval(res%vals)
     print *, 'average', sum(res%vals)/size(res%vals)
     print *, 'k',res%k
     print *, 'eig',eigs
   endif 
   
   return 
end subroutine   

subroutine train_reservoir()
   use mod_utilities, only : init_random_seed
   use mpires

   integer :: q,i,num_inputs,j
   real(kind=dp), allocatable :: ip(:),rand(:),average
 
   num_inputs = size(res%trainingdata,1)

   call gen_res()

   q = res%n/res%workernuminputs

   print *, 'q',q,'n',res%n,'num inputs',res%workernuminputs

   allocate(ip(q))
   allocate(rand(q))
   !ITS working up to here at least
 
   do i=1,num_inputs
      call init_random_seed(i)
      call random_number(rand)
      ip = (-1d0 + 2*rand)
      
      res%win((i-1)*q+1:i*q,i) = ip
   enddo
   
   deallocate(rand)
   deallocate(ip) 

   print *,'starting reservoir_layer'   
   
   call reservoir_layer_chunking()
   
   print *, 'starting fit'
   call fit_chunk()
 
   print *, 'cleaning up'
   call clean_batch() 

   print *, 'starting prediction' 
   call predictcontroller()
end subroutine 

subroutine reservoir_layer()
   
   implicit none 
   integer :: i,info
   real(kind=dp), allocatable :: temp(:),x(:),y(:), test(:,:)
   real(kind=dp), parameter   :: alpha=1.0,beta=0.0
  
   allocate(temp(res%n),x(res%n),y(res%n))
 
   x = 0
   y = 0

   do i=1, res%discardlength
      info = MKL_SPARSE_D_MV(SPARSE_OPERATION_NON_TRANSPOSE,alpha,res%cooA,res%descrA,x,beta,y)
      temp = matmul(res%win,res%trainingdata(:,i))
      x = tanh(y+temp)      
   enddo
 
   res%states(:,1) = x
   do i=1,res%traininglength-1
      y = 0
      info = MKL_SPARSE_D_MV(SPARSE_OPERATION_NON_TRANSPOSE,alpha,res%cooA,res%descrA,res%states(:,i),beta,y)
      temp = matmul(res%win,res%trainingdata(:,res%discardlength+i))
      res%states(:,i+1) = tanh(y+temp)
   enddo

   res%states(2:res%n:2,:) = res%states(2:res%n:2,:)**2
   return 
end subroutine 

subroutine reservoir_layer_chunking()
   use mpires

   implicit none
   integer :: i,info, batch_number
   real(kind=dp), allocatable :: temp(:),x(:),y(:)
   real(kind=dp), parameter   :: alpha=1.0,beta=0.0

   allocate(temp(res%n),x(res%n),y(res%n))

   x = 0
   y = 0
   do i=1, res%discardlength
      info = MKL_SPARSE_D_MV(SPARSE_OPERATION_NON_TRANSPOSE,alpha,res%cooA,res%descrA,x,beta,y)
      temp = matmul(res%win,res%trainingdata(:,i))
      x = tanh(y+temp)

      y = 0
   enddo

   call initialize_chunk_training()
   
   res%states(:,1) = x
   batch_number = 0
   do i=1, res%traininglength-1
      if(mod(i+1,res%batch_size).eq.0) then
        print *,'chunking'
        batch_number = batch_number + 1

        info = MKL_SPARSE_D_MV(SPARSE_OPERATION_NON_TRANSPOSE,alpha,res%cooA,res%descrA,res%states(:,mod(i,res%batch_size)),beta,y)
        temp = matmul(res%win,res%trainingdata(:,res%discardlength+i))
        res%states(:,res%batch_size) = tanh(y+temp)

        res%states(2:res%n:2,:) = res%states(2:res%n:2,:)**2

        call chunking_matmul(batch_number)

      elseif (mod(i,res%batch_size).eq.0) then
        print *,'new state',i

        info = MKL_SPARSE_D_MV(SPARSE_OPERATION_NON_TRANSPOSE,alpha,res%cooA,res%descrA,res%states(:,res%batch_size),beta,y)
        temp = matmul(res%win,res%trainingdata(:,res%discardlength+i))
        res%states(:,1) = tanh(y+temp)

      else 
        info = MKL_SPARSE_D_MV(SPARSE_OPERATION_NON_TRANSPOSE,alpha,res%cooA,res%descrA,res%states(:,mod(i,res%batch_size)),beta,y)
        temp = matmul(res%win,res%trainingdata(:,res%discardlength+i))
        res%states(:,mod(i+1,res%batch_size)) = tanh(y+temp)
      endif 

      y = 0
   enddo
   
   !We dont need it anymore 
   deallocate(res%states)
   return
end subroutine

subroutine fit()

    use mod_linalg, only : pinv_svd
    use mpires
    integer :: i

    real(kind=dp), allocatable  :: invstates(:,:), temp(:,:), temp2(:,:)
    real(kind=dp), parameter    :: alpha=1.0, beta=0.0


    !NOTE LU factorization was the problem using SVD for pseudo-inverse
    print *, 'state x state'
    allocate(temp(res%n,res%n))
    call DGEMM('N','N',res%n,res%n,res%traininglength,alpha,res%states,res%n,transpose(res%states),res%traininglength,beta,temp,res%n)
    
    !Do regularization
    do i=1, res%n
       temp(res%n,res%n) = temp(res%n,res%n) + res%beta
    enddo

    print *, 'starting pinv'

    allocate(invstates(res%n,res%n))
    call pinv_svd(temp,res%n,res%n,invstates)

    allocate(temp2(res%workernuminputs,res%n))
    temp2 = matmul(res%trainingdata(:,res%discardlength+1:res%traininglength+res%discardlength),transpose(res%states))

    print *, 'final matmul'

    res%wout = matmul(temp2,invstates)
    print *, 'finish fit'
end subroutine


subroutine fit_chunk()

    use mod_linalg, only : pinv_svd
    use mpires 
    integer :: i 

    real(kind=dp), allocatable  :: invstates(:,:)
    real(kind=dp), parameter    :: alpha=1.0, beta=0.0


    !NOTE LU factorization was the problem using SVD for pseudo-inverse 
    
    !Do regularization
    do i=1, res%n
       res%states_x_states(res%n,res%n) = res%states_x_states(res%n,res%n) + res%beta
    enddo 
      
    print *, 'starting pinv'
 
    allocate(invstates(res%n,res%n)) 
    call pinv_svd(res%states_x_states,res%n,res%n,invstates)
   
    print *, 'final matmul'
     
    res%wout = matmul(res%states_x_trainingdata,invstates)
    print *, 'finish fit'
end subroutine  

subroutine predictcontroller()

    real(kind=dp), allocatable :: x(:)

    if(res%irank == 0) then
    print *, 'prediction marker',res%prediction_marker
    endif
 
    allocate(x(res%n))
 
    call synchronize(res%predictiondata(:,1:res%synclength),x)

    call predict(x)    
end subroutine 

subroutine synchronize(input,x)
    
    real(kind=dp), intent(in)     :: input(:,:)
    real(kind=dp), intent(inout)  :: x(:)

    real(kind=dp), allocatable    :: y(:), temp(:)
    real(kind=dp), parameter      :: alpha=1.0,beta=0.0

    integer :: info,i

    allocate(y(res%n))
    x=0
    y=0
    do i=1, res%synclength
       info = MKL_SPARSE_D_MV(SPARSE_OPERATION_NON_TRANSPOSE,alpha,res%cooA,res%descrA,x,beta,y)
       temp = matmul(res%win,input(:,i))
       x = tanh(y+temp) 
    enddo 
    
    return 
end subroutine  

subroutine predict(x)
    use mpires, only : predictionmpicontroller

    real(kind=dp), intent(inout) :: x(:)

    real(kind=dp), allocatable :: y(:), temp(:), outvec(:)
    real(kind=dp), allocatable :: feedback(:)
    real(kind=dp), allocatable :: x_augment(:),prediction(:,:)

    real(kind=dp), parameter :: alpha=1.0,beta=0.0

    integer :: info,i,j

    allocate(y(res%n),temp(res%n),outvec(res%chunk_size))
    allocate(x_augment(res%n),prediction(res%chunk_size,res%predictionlength))
    allocate(feedback(res%workernuminputs))

    prediction = 0
    y = 0
    
    do i=1, res%predictionlength
         x_augment = x
         x_augment(2:res%n:2) = x_augment(2:res%n:2)**2
         outvec = matmul(res%wout,x_augment)

         !Sends and recieves the necessary grid for automonous predict 
         !this is a MPI blocking communication no need to call MPI_barrier
         !before this routne 
         call predictionmpicontroller(res,i,outvec,feedback)
         
         !feedback = 0 
         !if((i == 1).and.(res%irank == 0)) then 
         !   print *, 'previous data',res%predictiondata(:,res%synclength)
         !   print *, '*******'
         !   print *, 'outvec', outvec
          !  print *, '*******'
          !  print *, 'feedback',feedback
         !endif  

         info = MKL_SPARSE_D_MV(SPARSE_OPERATION_NON_TRANSPOSE,alpha,res%cooA,res%descrA,x,beta,y)
         temp = matmul(res%win,feedback)
         
         x = tanh(y + temp)
         prediction(:,i) = outvec
    enddo 
    !if(res%irank.eq.0) then
    !   print *,'pred',prediction(:,1)
    !   print *, '********'
    !   print *,'truth',res%predictiondata(:,res%synclength+1)
    !   print *,'*********'
       !print *,'diff',prediction(:,1)-(res%predictiondata(:,res%synclength+1))
    !   print *, '********'
    !   print *, 'time series',prediction(1,1:15)
    !   print *, 'real', res%predictiondata(1,res%synclength+1:res%synclength+16)
    !endif 
    print *, 'finished'
end subroutine 

subroutine clean_sparse()
   deallocate(res%vals)
   deallocate(res%rows)
   deallocate(res%cols)
end subroutine 

subroutine clean_batch()
   deallocate(res%trainingdata)
   deallocate(res%states_x_trainingdata)
   deallocate(res%states_x_states)
end subroutine 

subroutine initialize_chunk_training()
   use mod_utilities, only : find_closest_divisor
 
   integer :: num_of_batches !the number of chunks we want 
   integer :: approx_batch_size !approximate size of the batch

   num_of_batches = 10 
   approx_batch_size = res%traininglength/num_of_batches  
   
   !routine to get the closest res%batch_size to num_of_batches that divides into res%traininglength
   call find_closest_divisor(approx_batch_size,res%traininglength,res%batch_size) 
   print *, 'num_of_batches,res%traininglength,res%batch_size',num_of_batches,res%traininglength,res%batch_size 
   
   allocate(res%states_x_trainingdata(res%chunk_size,res%n)) 
   !TODO major problem that I cannot fix for some reason
   !when the program uses to much memory the res%states_x_trainingdata
   !var initializes with ~infinity instead of zero which is what I assume it
   !starts out and causes errors
   res%states_x_trainingdata = 0
   allocate(res%states_x_states(res%n,res%n))
   allocate(res%states(res%n,res%batch_size))
end subroutine 

subroutine chunking_matmul(batch_number)
   use resdomain, only : tile_full_input_to_target_data

   integer, intent(in)          :: batch_number

   real(kind=dp), allocatable   :: temp(:,:), targetdata(:,:)
   real(kind=dp), parameter     :: alpha=1.0, beta=0.0
 
   integer                      :: n, m, l
    
   n = size(res%states,1)
   m = size(res%states,2)

   allocate(targetdata(res%workernuminputs,m))

   call tile_full_input_to_target_data(res,res%trainingdata(:,res%discardlength+(batch_number-1)*m+1:batch_number*m+res%discardlength),targetdata)

   allocate(temp(res%chunk_size,res%n))
   temp = matmul(targetdata,transpose(res%states))

   res%states_x_trainingdata = res%states_x_trainingdata + temp
   deallocate(temp)
   deallocate(targetdata)
 
   allocate(temp(n,n))
   call DGEMM('N','N',n,n,m,alpha,res%states,n,transpose(res%states),m,beta,temp,n)

   res%states_x_states = res%states_x_states + temp
   deallocate(temp)
   
   return 
end subroutine  

end module 
