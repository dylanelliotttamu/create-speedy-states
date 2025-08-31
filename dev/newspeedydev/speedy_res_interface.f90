module speedy_res_interface
 !This is a very delicate module to interface
 !the very scary f77 and common block memory from 
 !SPEEDY with the more modern fortran

 !Proceed with care the pre processing flags 
 !took a while to get it to work correctly.
 !The order the common block and variables
 !delcared are important. I recommend
 !not changing anything until after the contain
 
   use mod_utilities, only : dp, speedy_data_type 
   use mod_atparam, only : ix,il,kx
   use mod_physvar, only : ug1, vg1, tg1, qg1, phig1, pslg1
   use mod_tsteps, only : currentstep

   integer, parameter :: numoftimestep=13140*6, stride=1, & !13140*6 !18300*4 this is for 50 time step days 
                         vartime=numoftimestep/stride,   &
                         numofspeedyvars=3, numoflevels=8 

   type(speedy_data_type) :: speedy_data 

 contains 
   subroutine startspeedy(runspeedy)
      use mod_reservoir, only : res
      use mpires, only : mpi_res 
      use mod_io, only : writespeedygridhdf5, readhdf5
      use resdomain, only : grid, initializedomain

      logical, intent(in) :: runspeedy
      integer, parameter  :: root=0

      call initializedomain(mpi_res%numprocs,mpi_res%proc_num,res%overlap)

      if(mpi_res%proc_num.eq.root.and.runspeedy) then
         allocate(speedy_data%speedyvariables(numofspeedyvars,grid%xgrid,grid%ygrid,numoflevels,numoftimestep))
         allocate(speedy_data%speedy_logp(grid%xgrid,grid%ygrid,numoftimestep))

         call agcm_main()

         call writespeedygridhdf5(speedy_data,res)

         deallocate(speedy_data%speedyvariables)
         deallocate(speedy_data%speedy_logp)
      endif 

      call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)
      
      allocate(speedy_data%speedyvariables(numofspeedyvars,grid%inputxchunk,grid%inputychunk,numoflevels,numoftimestep))
      allocate(speedy_data%speedy_logp(grid%xgrid,grid%ygrid,numoftimestep))

      call readhdf5(speedy_data,res)
   end subroutine startspeedy

   subroutine getspeedyvariable(varname)
     use mod_reservoir, only : res
     use mod_io, only : write_netcdf
     
     character(len=*), intent(in) :: varname
     
     integer :: nlon, nlat, nlev
    
     nlon = ix
     nlat = il
     nlev = kx
     
     currentstep = currentstep + 1
     if(MOD(currentstep,stride).eq.0) then
        speedy_data%speedyvariables(1,:,:,:,currentstep/stride) = RESHAPE(TG1,(/nlon,nlat,nlev/))

        speedy_data%speedyvariables(2,:,:,:,currentstep/stride) = RESHAPE(UG1,(/nlon,nlat,nlev/))

        speedy_data%speedyvariables(3,:,:,:,currentstep/stride) = RESHAPE(VG1,(/nlon,nlat,nlev/))

        speedy_data%speedy_logp(:,:,currentstep/stride) = reshape(PSLG1,(/nlon,nlat/))

        if(MOD(currentstep,100).eq.0) then
          print *,currentstep/stride 
        endif  
     endif 
   end subroutine getspeedyvariable

end module speedy_res_interface
