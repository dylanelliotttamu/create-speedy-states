program main
  use mpi 
  use mpires, only : mpi_res, startmpi, distribute_prediction_marker, mpi_standardize_data
  use mod_reservoir, only : res, initialize_res, train_reservoir, allocate_res
  use speedy_res_interface, only : startspeedy, speedy_data
  use resdomain, only : grid, get_trainingdataindices
  use mod_utilities, only : init_random_seed, dp, gaussian_noise
  !use mod_unit_tests, only : test_linalg, test_res_domain #TODO not working yet

  implicit none 

  real(kind=dp), parameter :: noisemag=0.005

  logical :: runspeedy = .True. 
  
  !Fortran has command line augs TODO 

  !Starts the MPI stuff and initializes mpi_res
  call startmpi()

  mpi_res%numprocs = 576 
  !Makes the object called res and declares all of the reservoir parameters 
  call initialize_res(mpi_res%proc_num,mpi_res%numprocs)
  
  !Either runs speedy if runspeedy=True or it assumes the data is already on the
  !disk and can read it 
  !see res_domain.f90 and speedy_res_interface.f90 for more
  !information
 
  call startspeedy(runspeedy)

  !Make prediction marker and give it to all the works 
  !Everything gets more complicated with multiple cores
  call distribute_prediction_marker(res)

  !All of the parameters are set and grid is laid out lets make the reservoir 
  call allocate_res()

  !Standardize each variable using mpi and returns global average std and mean
  allocate(res%mean(res%predictvars),res%std(res%predictvars))
  call mpi_standardize_data(speedy_data%speedyvariables,res%mean,res%std)

  !Lets get some training data
  res%trainingdata = reshape(speedy_data%speedyvariables(1,:,:,5:6,1:res%discardlength+res%traininglength),(/res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels,res%discardlength+res%traininglength/))
   
  call gaussian_noise(res%trainingdata,0.005_dp)
  
  !Distribute the prediction data
  res%predictiondata = reshape(speedy_data%speedyvariables(1,:,:,5:6,1+res%discardlength+res%traininglength+res%prediction_marker:res%discardlength+res%traininglength+1+res%prediction_marker+res%synclength+res%predictionlength),(/res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels,res%synclength+res%predictionlength/))

  !Need this for each worker gets a new random seed
  call init_random_seed(mpi_res%proc_num)

  !Does all of the training and predicting
  call train_reservoir()

  !Finalizes mpi world
  call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)

  call mpi_finalize(mpi_res%ierr)
  print *, 'success'
end program

