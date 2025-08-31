program main
  use mpi 
  use mpires, only : mpi_res, startmpi
  use mod_reservoir, only : res, initialize_res, train_reservoir, allocate_res
  !use speedy_res_interface, only : startspeedy,speedyvariables,numoftimestep
  use resdomain, only : grid, get_trainingdataindices
  use mod_utilities, only : init_random_seed, dp, lorenz63, gaussian_noise,standardize_data_1d
  !use mod_unit_tests, only : test_linalg, test_res_domain #TODO not working yet

  implicit none 

  integer, parameter :: markertag=1
  integer            :: i, status

  real(kind=dp), parameter :: noisemag=3.0
  real(kind=dp)            :: test_data(3,90001)

  logical :: runspeedy = .False. 
  
  !Fortran has command line augs TODO 

  !Starts the MPI stuff and initializes mpi_res
  call startmpi()

  call lorenz63(90000,0.02,test_data(1,:),test_data(2,:),test_data(3,:))

  allocate(res%mean(3),res%rms(3))
  call standardize_data_1d(test_data(1,:),res%mean(1),res%rms(1))
  call standardize_data_1d(test_data(2,:),res%mean(2),res%rms(2))
  call standardize_data_1d(test_data(3,:),res%mean(3),res%rms(3))
  !mpi_res%numprocs = 6 !TODO 

  !Makes the object called res and declares all of the reservoir parameters 
  call initialize_res(mpi_res%proc_num,mpi_res%numprocs)
  
  !Either runs speedy if runspeedy=True or it assumes the data is already on the
  !disk and can read it 
  !see res_domain.f90 and speedy_res_interface.f90 for more
  !information
  !call startspeedy(runspeedy)

  !Make prediction marker and give it to all the works 
  !Everything gets more complicated with multiple cores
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

  !All of the parameters are set and grid is laid out lets make the reservoir 
  call allocate_res()

  !Lets get some training data
  res%trainingdata = test_data(:,1:res%discardlength+res%traininglength)
   
  !TODO testing send recieve
  allocate(test(res%predictvars*grid%resxchunk*grid%resychunk*res%heightlevels))
  allocate(recieve(res%predictvars*grid%inputxchunk*grid%inputychunk*res%heightlevels))
  test =
reshape(speedyvariables(1:2,grid%tdata_xstart:grid%tdata_xend,grid%tdata_ystart:grid%tdata_yend,7:8,687),(/res%predictvars*grid%resxchunk*grid%resychunk*res%heightlevels/))

  call predictionmpicontroller(res,1,test,recieve)
  test2 =
reshape(test,(/res%predictvars,grid%resxchunk,grid%resychunk,res%heightlevels/))
  test3 =
reshape(recieve,(/res%predictvars,grid%inputxchunk,grid%inputychunk,res%heightlevels/))
  call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)
  !if(res%irank == 56) then
  !    print *, '*****recieve res only***',res%irank
  !    print *,
  !    test3(1,grid%tdata_xstart:grid%tdata_xend,grid%tdata_ystart:grid%tdata_yend,1)
  !    print *, '*real*****',res%irank
  !    print *, test2(1,:,:,1)
  !    print *, '***** recieve***',res%irank
  !    print *, recieve
  !    print *,
  !    '****shapes***',shape(test3(1,grid%tdata_xstart:grid%tdata_xend,grid%tdata_ystart:grid%tdata_yend,1)),',',shape(test2(1,:,:,1)),',',shape(recieve)
  !endif
  !call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)
  !if(res%irank == 57) then
  !    print *, '*****recieve res only***',res%irank
  !    print *,
  !    test3(1,grid%tdata_xstart:grid%tdata_xend,grid%tdata_ystart:grid%tdata_yend,1)
  !    print *, '*real*****',res%irank
  !    print *, test2(1,:,:,1)
  !    print *, '***** recieve***',res%irank
  !    print *, recieve
  !    print *,
  !    '****shapes***',shape(test3(1,grid%tdata_xstart:grid%tdata_xend,grid%tdata_ystart:grid%tdata_yend,1)),',',shape(test2(1,:,:,1)),',',shape(recieve)
  !endif
  !call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)
  if(res%irank == 57-24) then
      print *, '*****recieve res only***',res%irank
      print *,
test3(1,grid%tdata_xstart:grid%tdata_xend,grid%tdata_ystart:grid%tdata_yend,1)
      print *, '*real*****',res%irank
      print *, test2(1,:,:,1)
      print *, '***** recieve***',res%irank
      print *, recieve
      print *,
'****shapes***',shape(test3(1,grid%tdata_xstart:grid%tdata_xend,grid%tdata_ystart:grid%tdata_yend,1)),',',shape(test2(1,:,:,1)),',',shape(recieve)
  endif

  call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)
  call mpi_finalize(mpi_res%ierr)
  stop

  print *,'t data min max',maxval(res%trainingdata),minval(res%trainingdata)
  call gaussian_noise(res%trainingdata,0.01_dp)
  !NOTE i fixed it sorta not a perminet solution
  print *,'t data min max',maxval(res%trainingdata),minval(res%trainingdata)

  !Need this for each worker gets a new random seed
  call init_random_seed(mpi_res%proc_num)

  !Distribute the prediction data
  res%predictiondata = test_data(:,1+res%discardlength+res%traininglength+res%prediction_marker:res%discardlength+res%traininglength+1+res%prediction_marker+res%synclength+res%predictionlength)
   
  !TODO normalize and add noise 

  !Does all of the training and predicting
  call train_reservoir()

  !Finalizes mpi world
  call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)

  call mpi_finalize(mpi_res%ierr)

end program

