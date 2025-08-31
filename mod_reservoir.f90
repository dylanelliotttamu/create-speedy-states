module mod_reservoir 
  use MKL_SPBLAS
  use mod_utilities, only : dp, reservoir_type, leaky_ReLU_1d
  use resdomain, only     : grid

  implicit none

  type(reservoir_type) :: res
  
contains

subroutine initialize_res(processor,num_of_procs)
   !bunch of reservoir parameters
   integer, intent(in) :: processor, num_of_procs

   res%m = 9000

   res%deg = 6
   res%radius = 0.3
   res%beta_res = 0.00001
   res%beta_persistence = 0.1
   res%sigma = 0.5_dp 
   res%leakage = 1.0_dp

   res%num_predictions = 100
   res%trial_name = '9000node_28_28_28_noise_beta_0.00001_3hrtimestep_11years_data_tisr_test_false_overlap1and2_region'
  
   res%density = res%deg/res%m 

   res%discardlength = 150!150!8!/6 !Try to get us to a rossby wave pack in November 1989 
   res%traininglength = 9414!0!188280!7800!13000!80000 !/6!0 81000
   res%predictionlength = 504!/6
   res%synclength = 24*4!/6
   res%timestep = 3

     
   res%predictvars = 4
   res%heightlevels = 8
   res%logp_bool = .True.
   res%specific_humidity_log_bool = .False.
   res%toa_isr_bool = .False.
 
   res%overlap = 1

   res%irank = processor
   res%numprocs = num_of_procs

   res%noisy = .True.
   res%noisemag = 0.2

   res%regional_vary = .True.
   res%persistence_wout = .False.
   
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

  if(res%toa_isr_bool) then
    res%tisr_size_res = grid%resxchunk*grid%resychunk
  else
    res%tisr_size_res = 0
  endif

  if(res%toa_isr_bool) then
    if(grid%pole) then
       res%tisr_size_input = ((grid%resxchunk+res%overlap*2)*(grid%resychunk+1*res%overlap))
    else
       res%tisr_size_input = ((grid%resxchunk+res%overlap*2)*(grid%resychunk+2*res%overlap))
    endif
  else
    res%tisr_size_input = 0
  endif 

  res%chunk_size = grid%resxchunk*grid%resychunk*res%predictvars*res%heightlevels + res%logp_size_res + res%tisr_size_res
  res%chunk_size_prediction = grid%resxchunk*grid%resychunk*res%predictvars*res%heightlevels + res%logp_size_res


  res%locality=0
  if(grid%pole) then
    res%locality = ((grid%resxchunk+res%overlap*2)*(grid%resychunk+1*res%overlap))*res%predictvars*res%heightlevels + res%logp_size_input + res%tisr_size_input - res%chunk_size
  else
    res%locality = ((grid%resxchunk+res%overlap*2)*(grid%resychunk+2*res%overlap))*res%predictvars*res%heightlevels + res%logp_size_input + res%tisr_size_input - res%chunk_size
  endif
  
  nodes_per_input=NINT(dble(res%m)/(dble(res%chunk_size)+dble(res%locality)))
  res%n=nodes_per_input*(res%chunk_size+res%locality)
  res%k= res%density*res%n*res%n
  res%workernuminputs = res%chunk_size+res%locality


  allocate(res%vals(res%k))
  allocate(res%predictiondata(res%workernuminputs,res%synclength/res%timestep+res%predictionlength/res%timestep))
  allocate(res%win(res%n,res%workernuminputs))
  if(res%persistence_wout) then
    allocate(res%wout(res%chunk_size,res%n+res%chunk_size))
  else
    allocate(res%wout(res%chunk_size_prediction,res%n))
  endif 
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
     print *, 'leakage', res%leakage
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
   !use mpires

   integer :: q,i,num_inputs,j
   integer :: un_noisy_sync

   real(kind=dp), allocatable :: ip(:),rand(:),average
   real(kind=dp) :: betas_loop(5)
   real(kind=dp), allocatable :: states_x_states_original_copy(:,:)

   character(len=:), allocatable :: base_trial_name
   character(len=50) :: beta_char
     
   betas_loop = [0.01,0.001,0.0001,0.00001,0.000001]
   num_inputs = size(res%trainingdata,1)

   call gen_res()

   q = res%n/res%workernuminputs

   print *, 'q',q,'n',res%n,'num inputs',res%workernuminputs

   allocate(ip(q))
   allocate(rand(q))
 
   do i=1,num_inputs
      call init_random_seed(i)
      call random_number(rand)
      ip = (-1d0 + 2*rand)
      
      res%win((i-1)*q+1:i*q,i) = res%sigma*ip
   enddo
   
   deallocate(rand)
   deallocate(ip) 

   print *,'starting reservoir_layer'   
  
   if(res%chunk_reading_and_training) then 
     do i=1, res%number_of_reading_chunks
        print *, 'starting reservoir_layer multiple reads. Chunk number:',i
        
        !We do this so there is no discard of data after the first time through
        !reservoir_layer_chunking() and helps with a lot of other stuff like
        !fitting and prediction sync 
        if(i > 0) then 
          res%discardlength = 0
          !call get_chunked_data(res)
        endif 

        call reservoir_layer_chunking(res%trainingdata(:,i:res%traininglength:res%timestep))
      enddo 
   else
     call initialize_chunk_training()
     do i=1, res%timestep
        if(res%irank == 1) print *,'training loop',i
        call reservoir_layer_chunking(res%trainingdata(:,i:res%traininglength:res%timestep))
     enddo 
   endif 

   !TODO make a for loop here to test beta 10^-2 to 10^-6
   
   base_trial_name = res%trial_name
  
   !allocate(states_x_states_original_copy,source=res%states_x_states)

   !do j=1,5
   
   !res%states_x_states = states_x_states_original_copy
 
   !write(beta_char,*) betas_loop(j)

   !res%trial_name = base_trial_name//trim(beta_char(3:len(trim(beta_char))))

   !res%beta_res = betas_loop(j)
   !print *, 'fitting using beta value of:',res%beta_res
   !print *, 'trial name:',res%trial_name

   print *, 'starting fit'

   if(res%persistence_wout) then
     call fit_mldivide_aug_state()
   else
     call fit_mldivide()
   endif 
 
   !print *, 'cleaning up'
   if(res%persistence_wout) then
     call clean_batch_aug()
   else
     call clean_batch() 
   endif

   !Try syncing on un-noisy data
   res%saved_state = 0
   un_noisy_sync = 700*res%timestep
   call synchronize(res%trainingdata(:,res%traininglength+res%prediction_markers(1)-un_noisy_sync:res%traininglength+res%prediction_markers(1)-res%timestep:res%timestep),res%saved_state,un_noisy_sync/res%timestep-1)

   do i=1, res%num_predictions
      print *, 'starting prediction number',i
      if(res%irank == 0) then
        print *, 'prediction marker',res%prediction_markers(i)
      endif
      write(res%trial_number,'(I0.3)') i
      res%current_trial_number = i

      !TODO calculate the sync length by res%prediction_markers(i) - res%prediction_markers(i+1)

      res%predictiondata = res%trainingdata(:,res%traininglength+res%prediction_markers(i):res%traininglength+res%prediction_markers(i)+res%synclength+res%predictionlength-res%timestep:res%timestep)

      call predictcontroller()
   enddo
   !enddo 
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
      x = tanh(y+temp)!leaky_ReLU_1d(y+temp)!tanh(y+temp)      
   enddo
 
   res%states(:,1) = x
   do i=1,res%traininglength-1
      y = 0
      info = MKL_SPARSE_D_MV(SPARSE_OPERATION_NON_TRANSPOSE,alpha,res%cooA,res%descrA,res%states(:,i),beta,y)
      temp = matmul(res%win,res%trainingdata(:,res%discardlength+i))
      res%states(:,i+1) = tanh(y+temp)!leaky_ReLU_1d(y+temp)!tanh(y+temp)
   enddo

   res%states(2:res%n:2,:) = res%states(2:res%n:2,:)**2
   return 
end subroutine 

subroutine reservoir_layer_chunking(trainingdata)
   use mpires
   use mod_utilities, only : gaussian_noise_1d_function

   implicit none

   real(kind=dp), intent(in) :: trainingdata(:,:)

   integer :: i,info
   integer ::  batch_number, training_length

   real(kind=dp), allocatable :: temp(:),x(:),x_(:),y(:)
   real(kind=dp), parameter   :: alpha=1.0,beta=0.0

   allocate(temp(res%n),x(res%n),x_(res%n),y(res%n))

   x = 0
   x_ = 0
   y = 0
   do i=1, res%discardlength/res%timestep
      info = MKL_SPARSE_D_MV(SPARSE_OPERATION_NON_TRANSPOSE,alpha,res%cooA,res%descrA,x,beta,y)
      temp = matmul(res%win,gaussian_noise_1d_function(trainingdata(:,i),res%noisemag))
      x_ = tanh(y+temp)!leaky_ReLU_1d(y+temp)!tanh(y+temp)
      x = (1-res%leakage)*x + res%leakage*x_ 
      y = 0
   enddo

   !call initialize_chunk_training()
 
   res%states(:,1) = x
   batch_number = 0

   if(res%chunk_reading_and_training) then
     training_length = res%chunked_training_time 
   else 
     training_length = size(trainingdata,2) - res%discardlength/res%timestep
   endif 

   do i=1, training_length - 1
      if(mod(i+1,res%batch_size).eq.0) then
        print *,'chunking'
        batch_number = batch_number + 1

        info = MKL_SPARSE_D_MV(SPARSE_OPERATION_NON_TRANSPOSE,alpha,res%cooA,res%descrA,res%states(:,mod(i,res%batch_size)),beta,y)
        temp = matmul(res%win,gaussian_noise_1d_function(trainingdata(:,res%discardlength/res%timestep+i),res%noisemag))
        x_ = tanh(y+temp)!leaky_ReLU_1d(y+temp)!tanh(y+temp)
        x = (1-res%leakage)*x + res%leakage*x_

        res%states(:,res%batch_size) = x

        res%saved_state = res%states(:,res%batch_size)

        res%states(2:res%n:2,:) = res%states(2:res%n:2,:)**2

        if(res%persistence_wout) then        
           call chunking_matmul_persistence(batch_number) 
        else
           call chunking_matmul(batch_number,trainingdata)
        endif

      elseif (mod(i,res%batch_size).eq.0) then
        print *,'new state',i

        info = MKL_SPARSE_D_MV(SPARSE_OPERATION_NON_TRANSPOSE,alpha,res%cooA,res%descrA,res%states(:,res%batch_size),beta,y)
        temp = matmul(res%win,gaussian_noise_1d_function(trainingdata(:,res%discardlength/res%timestep+i),res%noisemag))
        x_ = tanh(y+temp)!leaky_ReLU_1d(y+temp)!tanh(y+temp)
        x = (1-res%leakage)*x + res%leakage*x_

        res%states(:,1) = x

      else 
        info = MKL_SPARSE_D_MV(SPARSE_OPERATION_NON_TRANSPOSE,alpha,res%cooA,res%descrA,res%states(:,mod(i,res%batch_size)),beta,y)
        temp = matmul(res%win,gaussian_noise_1d_function(trainingdata(:,res%discardlength/res%timestep+i),res%noisemag))
        x_ = tanh(y+temp)!leaky_ReLU_1d(y+temp)!tanh(y+temp)
        x = (1-res%leakage)*x + res%leakage*x_
        
        res%states(:,mod(i+1,res%batch_size)) = x
      endif 

      y = 0
   enddo
  
   
   !We dont need it anymore 
   !deallocate(res%states)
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
       temp(i,i) = temp(i,i) + res%beta_res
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


    !Do regularization
    do i=1, res%n
       res%states_x_states(i,i) = res%states_x_states(i,i) + res%beta_res
    enddo 
      
    print *, 'starting pinv'
 
    allocate(invstates(res%n,res%n)) 
    call pinv_svd(res%states_x_states,res%n,res%n,invstates)
   
    print *, 'final matmul'
     
    res%wout = matmul(res%states_x_trainingdata,invstates)
    print *, 'finish fit'
end subroutine  

subroutine fit_mldivide()
    use mod_linalg, only : mldivide
    use mpires

    integer :: i

    real(kind=dp), allocatable  :: a_trans(:,:), b_trans(:,:), invstates(:,:)
    real(kind=dp), parameter    :: alpha=1.0, beta=0.0

    !Do regularization
    do i=1, res%n
       res%states_x_states(i,i) = res%states_x_states(i,i) + res%beta_res
    enddo

    print *, 'trying mldivide'

    !Need to take transposes before calling mldivide
    !See how forward slash and backslash solves a system in MATLAB
    allocate(a_trans(size(res%states_x_states,2),size(res%states_x_states,1)))
    allocate(b_trans(size(res%states_x_trainingdata,2),size(res%states_x_trainingdata,1)))
    a_trans = transpose(res%states_x_states)
    b_trans = transpose(res%states_x_trainingdata)

    call mldivide(a_trans,b_trans)
    res%wout = transpose(b_trans)
    print *, 'finish fit'
end subroutine 

subroutine fit_mldivide_aug_state()
    use mod_io, only : write_netcdf_2d_non_met_data
    use mod_linalg, only : pinv_svd, mldivide
    use mpires

    integer :: i

    real(kind=dp), allocatable  :: a_trans(:,:), b_trans(:,:), invstates(:,:)
    real(kind=dp), allocatable  :: prior(:,:)

    real(kind=dp), parameter    :: alpha=1.0, beta=0.0

    !Do regularization
    do i=1, res%n+res%chunk_size
       if(i <= res%chunk_size) then
          res%states_x_states_aug(i,i) = res%states_x_states_aug(i,i) + res%beta_model
       else
          res%states_x_states_aug(i,i) = res%states_x_states_aug(i,i) + res%beta_res
       endif
    enddo
    
    !NOTE moving to mldivide not using pinv anymore
    print *, 'trying mldivide'
    allocate(a_trans(size(res%states_x_states_aug,2),size(res%states_x_states_aug,1)))
    allocate(b_trans(size(res%states_x_trainingdata_aug,2),size(res%states_x_trainingdata_aug,1)))
    a_trans = transpose(res%states_x_states_aug)
    b_trans = transpose(res%states_x_trainingdata_aug)

    print *, 'shape(a_trans)',shape(a_trans),'shape(b_trans)',shape(b_trans)
    call mldivide(a_trans,b_trans)
    res%wout = transpose(b_trans)
    if(res%irank == 1)  print *,'worker',res%irank,'wout',res%wout(10:20,10:20)

    deallocate(a_trans)
    deallocate(b_trans)

    if(res%irank == 954) call write_netcdf_2d_non_met_data(res%wout,'wout','worker_954_wout.nc','unitless')

    print *, 'finish fit'
end subroutine

subroutine fit_chunk_hybrid()
    use mod_linalg, only : pinv_svd
    use mpires
    integer :: i

    real(kind=dp), allocatable  :: invstates(:,:)
    real(kind=dp), parameter    :: alpha=1.0, beta=0.0


    !Do regularization
    do i=1, res%n+res%workernuminputs
       res%states_x_states_aug(i,i) = res%states_x_states_aug(i,i) + res%beta_res
    enddo

    print *, 'starting pinv'

    allocate(invstates(res%n+res%workernuminputs,res%n+res%workernuminputs))

    call pinv_svd(res%states_x_states_aug,res%n+res%workernuminputs,res%n+res%workernuminputs,invstates)

    print *, 'final matmul'

    res%wout = matmul(res%states_x_trainingdata_aug,invstates)
    print *, 'finish fit'
end subroutine 

subroutine predictcontroller()
    real(kind=dp), allocatable :: x(:)

    allocate(x(res%n))

    x = res%saved_state

    call synchronize(res%predictiondata(:,1:res%synclength/res%timestep),x,res%synclength/res%timestep)
        
    res%saved_state = x

    if(res%persistence_wout) then
      call predict_aug(x)
    else 
      call predict(x)    
    endif 
end subroutine 

subroutine synchronize(input,x,length)
    
    real(kind=dp), intent(in)     :: input(:,:)
    real(kind=dp), intent(inout)  :: x(:)

    integer, intent(in)           :: length

    real(kind=dp), allocatable    :: y(:), temp(:), x_(:)
    real(kind=dp), parameter      :: alpha=1.0,beta=0.0

    integer :: info,i

    allocate(y(res%n))
    allocate(temp(res%n))
    allocate(x_(res%n))

    y=0
    do i=1, length
       info = MKL_SPARSE_D_MV(SPARSE_OPERATION_NON_TRANSPOSE,alpha,res%cooA,res%descrA,x,beta,y)
       temp = matmul(res%win,input(:,i))
       x_ = tanh(y+temp)!leaky_ReLU_1d(y+temp)!tanh(y+temp)
       x = (1-res%leakage)*x + res%leakage*x_
    enddo 
    
    return 
end subroutine  

subroutine predict_aug(x)
    use mpires, only : predictionmpicontroller
    use resdomain, only : standardize_state_vec_input, unstandardize_state_vec_res,tile_full_input_to_target_data
    use mod_utilities, only : gaussian_noise

    real(kind=dp), intent(inout) :: x(:)
 
    real(kind=dp), allocatable :: y(:), temp(:), outvec(:)
    real(kind=dp), allocatable :: feedback(:), persistence(:)
    real(kind=dp), allocatable :: x_temp(:),x_augment(:),prediction(:,:)

    real(kind=dp), parameter :: alpha=1.0,beta=0.0

    integer :: info,i,j

    allocate(y(res%n),temp(res%n),outvec(res%chunk_size))
    allocate(x_augment(res%n+res%chunk_size))!,prediction(res%chunk_size,res%predictionlength))
    allocate(feedback(res%workernuminputs),persistence(res%chunk_size))

    prediction = 0
    y = 0

    call tile_full_input_to_target_data(res,res%trainingdata(:,res%discardlength+res%traininglength+res%prediction_markers(res%current_trial_number)+res%synclength-3),persistence)

    do i=1, res%predictionlength
         x_temp = x
         x_temp(2:res%n:2) = x_temp(2:res%n:2)**2

         x_augment(1:res%chunk_size) = persistence
         x_augment(res%chunk_size+1:res%chunk_size+res%n) = x_temp

         outvec = matmul(res%wout,x_augment)

         prediction(:,i) = outvec 

         !persistence = outvec

         !Sends and recieves the necessary grid for automonous predict
         !this is a MPI blocking communication no need to call MPI_barrier
         !before this routne

         !Unstandardize the data before sending
         call unstandardize_state_vec_res(res,outvec)

         call predictionmpicontroller(res,i,outvec,feedback)

         if((res%irank == 0).and.(mod(i,10) == 0)) then
            print *, 'previous data',res%predictiondata(:,res%synclength/res%timestep+i+1)
            print *, '*******'
            print *, 'feedback',feedback
         endif

         !standardize the data again
         call standardize_state_vec_input(res,feedback(1:res%workernuminputs-res%tisr_size_input))

         info = MKL_SPARSE_D_MV(SPARSE_OPERATION_NON_TRANSPOSE,alpha,res%cooA,res%descrA,x,beta,y)
         temp = matmul(res%win,feedback)

         x = tanh(y+temp)!leaky_ReLU_1d(y+temp)!tanh(y + temp)
         !prediction(:,i) = outvec

         if(i <= 3) then 
           call tile_full_input_to_target_data(res,res%trainingdata(:,res%discardlength+res%traininglength+res%prediction_markers(res%current_trial_number)+res%synclength-3+i),persistence)
         else
           persistence = prediction(:,i-3)
         endif 
    enddo
    print *, 'finished'
end subroutine

subroutine predict(x)
    use mpires, only : predictionmpicontroller
    use resdomain, only : standardize_state_vec_input, unstandardize_state_vec_res
    use mod_utilities, only : gaussian_noise

    real(kind=dp), intent(inout) :: x(:)

    real(kind=dp), allocatable :: y(:), temp(:), outvec(:)
    real(kind=dp), allocatable :: feedback_res(:), local_model(:)
    real(kind=dp), allocatable :: x_temp(:),x_augment(:),prediction(:,:),x_(:)

    real(kind=dp), parameter   :: alpha=1.0,beta=0.0

    integer :: info,i,j
    
    
    allocate(y(res%n),temp(res%n),outvec(res%chunk_size_prediction))
    allocate(x_augment(res%n),prediction(res%chunk_size_prediction,res%predictionlength/res%timestep))
    allocate(feedback_res(res%workernuminputs))
    allocate(x_(res%n))

    prediction = 0
    y = 0
   
    do i=1, res%predictionlength/res%timestep
         x_temp = x
         x_temp(2:res%n:2) = x_temp(2:res%n:2)**2
     
         x_augment = x_temp
        
         outvec = matmul(res%wout,x_augment)
         
         !Sends and recieves the necessary grid for automonous predict 
         !this is a MPI blocking communication no need to call MPI_barrier
         !before this routne 
       
         !Unstandardize the data before sending
         call unstandardize_state_vec_res(res,outvec)

         if(res%irank == 572) print *, 'outvec',outvec   
        
         call predictionmpicontroller(res,i,outvec,feedback_res)
        
         if((res%irank == 0).and.(mod(i,12) == 0)) then
            print *, 'previous data',res%predictiondata(:,res%synclength/res%timestep+1+i)
            print *, '*******'
            !print *, 'outvec',
            print *, '*******'
            print *, 'feedback',feedback_res
         endif

         !standardize the data again
         call standardize_state_vec_input(res,feedback_res)


         info = MKL_SPARSE_D_MV(SPARSE_OPERATION_NON_TRANSPOSE,alpha,res%cooA,res%descrA,x,beta,y)
         temp = matmul(res%win,feedback_res)
         
         x_ = tanh(y+temp)!leaky_ReLU_1d(y+temp)!tanh(y + temp)
         x = (1-res%leakage)*x + res%leakage*x_ 

         prediction(:,i) = outvec
    enddo 

    print *, 'finished'
end subroutine 

subroutine clean_sparse()
   deallocate(res%vals)
   deallocate(res%rows)
   deallocate(res%cols)
end subroutine 

subroutine clean_batch()
   deallocate(res%states_x_trainingdata)
   deallocate(res%states_x_states)
end subroutine 

subroutine clean_batch_aug()
   deallocate(res%states_x_trainingdata_aug)
   deallocate(res%states_x_states_aug)
end subroutine

subroutine initialize_chunk_training()
   use mod_utilities, only : find_closest_divisor
 
   integer :: num_of_batches !the number of chunks we want 
   integer :: approx_batch_size !approximate size of the batch

   num_of_batches = 120!/res%timestep
   
   if(res%chunk_reading_and_training) then
      approx_batch_size = res%chunked_training_time/num_of_batches  
   else 
      approx_batch_size = (res%traininglength)/(num_of_batches)
   endif 

   !routine to get the closest res%batch_size to num_of_batches that divides into res%traininglength
   if(res%chunk_reading_and_training) then
     call find_closest_divisor(approx_batch_size,res%chunked_training_time,res%batch_size)  
     print *, 'num_of_batches,res%chunked_training_time,res%batch_size,res%current_reading_chunk',num_of_batches,res%chunked_training_time,res%batch_size,res%current_reading_chunk
   else
     call find_closest_divisor(approx_batch_size,res%traininglength/res%timestep,res%batch_size) 
     print *, 'num_of_batches,res%traininglength,res%batch_size',approx_batch_size,res%traininglength,res%batch_size 
   endif 

   if(res%persistence_wout) then
     allocate(res%states_x_trainingdata_aug(res%chunk_size,res%n+res%chunk_size))
     allocate(res%states_x_states_aug(res%n+res%chunk_size,res%n+res%chunk_size))
     allocate(res%states(res%n,res%batch_size))
     allocate(res%augmented_states(res%n+res%chunk_size,res%batch_size))
   
     res%states_x_trainingdata_aug = 0.0_dp
     res%states_x_states_aug = 0.0_dp
     res%states = 0.0_dp
     res%augmented_states = 0.0_dp
   else 
     allocate(res%states_x_trainingdata(res%chunk_size_prediction,res%n)) 
     allocate(res%states_x_states(res%n,res%n))
     allocate(res%states(res%n,res%batch_size))
     allocate(res%saved_state(res%n))
     res%states_x_trainingdata = 0.0_dp
     res%states_x_states = 0.0_dp 
     res%states = 0.0_dp
     res%saved_state = 0.0_dp 
   endif 
end subroutine 

subroutine chunking_matmul(batch_number,trainingdata)
   use resdomain, only : tile_full_input_to_target_data
   use mpires

   real(kind=dp), intent(in)    :: trainingdata(:,:)

   integer, intent(in)          :: batch_number

   real(kind=dp), allocatable   :: temp(:,:), targetdata(:,:)
   real(kind=dp), parameter     :: alpha=1.0, beta=0.0
 
   integer                      :: n, m, l
  
   n = size(res%states,1)
   m = size(res%states,2)

   !allocate(targetdata(res%chunk_size_prediction,m))
  
   call tile_full_input_to_target_data(res,trainingdata(1:res%workernuminputs - res%tisr_size_input,res%discardlength/res%timestep+(batch_number-1)*m+1:batch_number*m+res%discardlength/res%timestep),targetdata)

   allocate(temp(res%chunk_size_prediction,n))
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

subroutine chunking_matmul_persistence(batch_number)
   use resdomain, only : tile_full_input_to_target_data
   use mpires

   integer, intent(in)          :: batch_number

   real(kind=dp), allocatable   :: temp(:,:), targetdata(:,:)
   real(kind=dp), parameter     :: alpha=1.0, beta=0.0

   integer                      :: n, m, l


   n = size(res%augmented_states,1)
   m = size(res%augmented_states,2)

   !TODO We should add persistence forecast to the wout layer
   !We are adding persistence to the aug_state by defining persistence as the
   !state of the atmosphere 24 hours ago  
   call tile_full_input_to_target_data(res,res%trainingdata(:,res%discardlength+(batch_number-1)*m+1-3:batch_number*m+res%discardlength-3),targetdata) 

   res%augmented_states(1:res%chunk_size,:) = targetdata
   res%augmented_states(res%chunk_size+1:res%n+res%chunk_size,:) = res%states

   deallocate(targetdata)

   call tile_full_input_to_target_data(res,res%trainingdata(:,res%discardlength+(batch_number-1)*m+1:batch_number*m+res%discardlength),targetdata)

   allocate(temp(res%chunk_size,n))
   temp = matmul(targetdata,transpose(res%augmented_states))
   !TODO make this matmul DGEMM

   res%states_x_trainingdata_aug = res%states_x_trainingdata_aug + temp
   deallocate(temp)
   deallocate(targetdata)

   allocate(temp(n,n))
   call DGEMM('N','N',n,n,m,alpha,res%augmented_states,n,transpose(res%augmented_states),m,beta,temp,n)
   !call
   !DGEMM('N','T',n,n,m,alpha,res%augmented_states,n,res%augmented_states,m,beta,temp,n)
   res%states_x_states_aug = res%states_x_states_aug + temp
   deallocate(temp)

   return
end subroutine

end module 
