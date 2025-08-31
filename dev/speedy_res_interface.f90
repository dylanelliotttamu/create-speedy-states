module speedy_res_interface
 !This is a very delicate module to interface
 !the very scary f77 and common block memory from 
 !SPEEDY with the more modern fortran

 !Proceed with care the pre processing flags 
 !took a while to get it to work correctly.
 !The order the common block and variables
 !delcared are important. I recommend
 !not changing anything until after the contain
 
 !DEC$ NOFREEFORM
           use mod_utilities, only : dp, speedy_data_type

           include "atparam.h"
           include "atparam1.h"
           PARAMETER ( NLON=IX, NLAT=IL, NLEV=KX, NGP=NLON*NLAT )

           include "com_physvar.h"
           include "com_tsteps.h"
           integer, parameter :: numoftimestep=18300*4,stride=1,!18300*4,stride=1,
     &                           vartime=numoftimestep/stride,
     &                           numofspeedyvars=3, numoflevels=8
           integer :: currentstep !Comes from "com_tsteps.h"
           integer :: numofprocs
           
           type(speedy_data_type) :: speedy_data
 !DEC$ FREEFORM
           
 contains 
   subroutine startspeedy(runspeedy)
      use mod_reservoir, only : res
      use mpires, only : mpi_res 
      use res_hdf5, only : writespeedygridhdf5, readhdf5
      use resdomain, only : grid, initializedomain

      logical, intent(in) :: runspeedy
      integer, parameter  :: root=0

      call initializedomain(mpi_res%numprocs,mpi_res%proc_num,res%overlap)

      if(mpi_res%proc_num.eq.root.and.runspeedy) then
         allocate(speedy_data%speedyvariables(numofspeedyvars,grid%xgrid,grid%ygrid,numoflevels,numoftimestep))
         allocate(speedy_data%speedy_logp(grid%xgrid,grid%ygrid,numoftimestep))

         call AGCM_MAIN()

         call writespeedygridhdf5(speedy_data)

         deallocate(speedy_data%speedyvariables)
         deallocate(speedy_data%speedy_logp)
      endif 

      call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)

      allocate(speedy_data%speedyvariables(numofspeedyvars,grid%inputxchunk,grid%inputychunk,numoflevels,numoftimestep))
      allocate(speedy_data%speedy_logp(grid%xgrid,grid%ygrid,numoftimestep))

      call readhdf5(speedy_data)
   end subroutine startspeedy

   subroutine getspeedyvariable(varname)
     character(len=*), intent(in) :: varname
     
     currentstep = currentstep + 1
     if(MOD(currentstep,stride).eq.0) then
        
        speedy_data%speedyvariables(1,:,:,:,currentstep/stride) = RESHAPE(TG1,(/NLON,NLAT,NLEV/))

        speedy_data%speedyvariables(2,:,:,:,currentstep/stride) = RESHAPE(UG1,(/NLON,NLAT,NLEV/))

        speedy_data%speedyvariables(3,:,:,:,currentstep/stride) = RESHAPE(VG1,(/NLON,NLAT,NLEV/))
       
        speedy_data%speedy_logp(:,:,currentstep/stride) = reshape(PSLG1,(/NLON,NLAT/))

        if(MOD(currentstep,100).eq.0) then
          print *,currentstep/stride 
        endif 
     endif 
   end subroutine getspeedyvariable

end module speedy_res_interface
