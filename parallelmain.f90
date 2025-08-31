program main
  use mpi 
  use mpires, only : mpi_res, startmpi, distribute_prediction_marker, mpi_standardize_data
  use mod_reservoir, only : res, initialize_res, train_reservoir, allocate_res
  use speedy_res_interface, only : startspeedy, speedy_data, era_data
  use resdomain, only : grid, set_reservoir_by_region
  use mod_utilities, only : init_random_seed, dp, gaussian_noise, standardize_data
  use mod_io, only : write_netcdf_2d_andrew_stuff,write_netcdf_speedy_full
  !use mod_unit_tests, only : test_linalg, test_res_domain #TODO not working yet

  implicit none 

  logical :: runspeedy = .True.
  logical :: full_run = .False.

  !Fortran has command line augs TODO 

  !Starts the MPI stuff and initializes mpi_res
  call startmpi()

  !mpi_res%numprocs = 576*2

  
  !Makes the object called res and declares all of the reservoir parameters 
  call initialize_res(mpi_res%proc_num,mpi_res%numprocs)
 
  !if(res%irank == 2) res%irank = 552
  !if(res%irank == 3) res%irank = 954

 
  !Either runs speedy if runspeedy=True or it assumes the data is already on the
  !disk and can read it 
  !see res_domain.f90 and speedy_res_interface.f90 for more
  !information
  call startspeedy(runspeedy)

  if(full_run) then
  !Target specific geographical regions with different reservoir
  !hyper-parameters if the regional_vary flag is true
  if(res%regional_vary) then
    call set_reservoir_by_region(res) 
  endif 

  !Some negative specific humidity values exist in the era_data
  !make sure we zero them out
  where (era_data%eravariables(4,:,:,:,:) < 0.0)
    era_data%eravariables(4,:,:,:,:) = 0.0_dp
  end where

  era_data%eravariables(4,:,:,:,:) = era_data%eravariables(4,:,:,:,:)*1000.0_dp !kg/kg ==> g/kg

  !convert specific humdity to log space if needed 
  if(res%specific_humidity_log_bool) then
     era_data%eravariables(4,:,:,:,:) = log(era_data%eravariables(4,:,:,:,:)+res%specific_humidity_epsilon)
  endif


  !Do the same for TISR
  if(res%toa_isr_bool) then
    where(era_data%era_tisr < 0.0_dp)
      era_data%era_tisr = 0.0_dp
    end where
  endif

  !Make prediction marker and give it to all the works 
  !Everything gets more complicated with multiple cores
  call distribute_prediction_marker(res)

  !All of the parameters are set and grid is laid out lets make the reservoir 
  call allocate_res()


  if(res%irank == 552) then
    print *, 'era max min temp',maxval(era_data%eravariables(1,:,:,:,:)),minval(era_data%eravariables(1,:,:,:,:))
    print *, 'era max min u-wind',maxval(era_data%eravariables(2,:,:,:,:)),minval(era_data%eravariables(2,:,:,:,:))
    print *, 'era max min v-wind',maxval(era_data%eravariables(3,:,:,:,:)),minval(era_data%eravariables(3,:,:,:,:))
    print *, 'era max min sp',maxval(era_data%eravariables(4,:,:,:,:)),minval(era_data%eravariables(4,:,:,:,:))
    print *, 'era max min logp',maxval(era_data%era_logp),minval(era_data%era_logp)

    if(res%toa_isr_bool) print *, 'era max min tisr',maxval(era_data%era_tisr),minval(era_data%era_tisr)
    print *, 'res%mean,res%std',res%mean,res%std
  endif

  !Standardize each variable using mpi and returns global average std and mean
  if(res%toa_isr_bool) then
     allocate(res%mean(res%predictvars*res%heightlevels+2),res%std(res%predictvars*res%heightlevels+2))
     call standardize_data(res,era_data%eravariables,era_data%era_logp,era_data%era_tisr,res%mean,res%std)
  else
     allocate(res%mean(res%predictvars*res%heightlevels+1),res%std(res%predictvars*res%heightlevels+1))
     call standardize_data(res,era_data%eravariables,era_data%era_logp,res%mean,res%std)
  endif


  if(res%irank == 552) then
    print *, 'era max min temp',maxval(era_data%eravariables(1,:,:,:,:)),minval(era_data%eravariables(1,:,:,:,:))
    print *, 'era max min u-wind',maxval(era_data%eravariables(2,:,:,:,:)),minval(era_data%eravariables(2,:,:,:,:))
    print *, 'era max min v-wind',maxval(era_data%eravariables(3,:,:,:,:)),minval(era_data%eravariables(3,:,:,:,:))
    print *, 'era max min sp',maxval(era_data%eravariables(4,:,:,:,:)),minval(era_data%eravariables(4,:,:,:,:))
    print *, 'era max min logp',maxval(era_data%era_logp),minval(era_data%era_logp)

    if(res%toa_isr_bool) print *, 'era max min tisr',maxval(era_data%era_tisr),minval(era_data%era_tisr)
    print *, 'res%mean,res%std',res%mean,res%std
  endif

  !Lets make some training data 
  allocate(res%trainingdata(res%workernuminputs,size(era_data%eravariables,5)))
  
  if(res%toa_isr_bool) then

    res%trainingdata(1:res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels,:) = reshape(era_data%eravariables,(/res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels,size(era_data%eravariables,5)/))

    res%trainingdata(res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels+1:res%workernuminputs-res%tisr_size_input,:) = reshape(era_data%era_logp,(/grid%inputxchunk*grid%inputychunk,size(era_data%eravariables,5)/))

    res%trainingdata(res%workernuminputs-res%tisr_size_input+1:res%workernuminputs,:) = reshape(era_data%era_tisr,(/grid%inputxchunk*grid%inputychunk,size(era_data%eravariables,5)/))
  else
    res%trainingdata(1:res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels,:) = reshape(era_data%eravariables,(/res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels,size(era_data%eravariables,5)/))

    res%trainingdata(res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels+1:res%workernuminputs,:) = reshape(era_data%era_logp,(/grid%inputxchunk*grid%inputychunk,size(era_data%eravariables,5)/))
  endif

  if(res%irank == 552) print *, 'res%trainingdata(res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels+1,1220:1500)',res%trainingdata(res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels+1,1220:1500)
  !era objects no longer needed
  deallocate(era_data%eravariables)
  deallocate(era_data%era_logp)


  !Need this for each worker gets a new random seed
  call init_random_seed(mpi_res%proc_num)
  
  !Does all of the training and predicting
  call train_reservoir()

  endif 
  !Finalizes mpi world
  call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)

  call mpi_finalize(mpi_res%ierr)

  if(res%irank == 0) then
     print *, 'program finished correctly'
  endif   
end program

