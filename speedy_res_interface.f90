module speedy_res_interface
    
   use mod_utilities, only : dp, speedy_data_type, era_data_type
   use mod_atparam, only : ix,il,kx
   use mod_physvar, only : ug1, vg1, tg1, qg1, phig1, pslg1
   use mod_tsteps, only : currentstep
   use mod_calendar, only : calendar, initialize_calendar, get_current_time_delta_hour

   implicit none 

   real(kind=dp), allocatable :: average_logsp(:,:)
   integer, parameter :: numoftimestep=17520*1, stride=1, & !13140*6 !18300*4 this is for 50 time step days 
                         vartime=numoftimestep/stride,   &
                         numofspeedyvars=4, numoflevels=8 

   type(speedy_data_type) :: speedy_data 
   type(era_data_type) :: era_data

   !integer :: loop

 contains 
   subroutine startspeedy(runspeedy)
      use mod_reservoir, only : res
      use mpires, only : mpi_res 
      use mod_io, only : write_netcdf_speedy_full, read_era_data_parallel
      use resdomain, only : grid, initializedomain
      
      logical, intent(in) :: runspeedy
      integer, parameter  :: root=0

      integer             :: speedydays
      
      call initializedomain(mpi_res%numprocs,mpi_res%proc_num,res%overlap)
      if((grid%res_ystart < 11).or.(grid%res_ystart > 32)) then
           res%overlap = res%overlap + 1
      endif
      
      !loop = loop+1
      if(mpi_res%proc_num.eq.root.and.runspeedy) then
         allocate(speedy_data%speedyvariables(numofspeedyvars,grid%xgrid,grid%ygrid,numoflevels,2))!numoftimestep))
         allocate(speedy_data%speedy_logp(grid%xgrid,grid%ygrid,2))!numoftimestep))

         currentstep = 0
         speedydays = 1
         call agcm_main(speedydays,0)
         
         !call writespeedygridhdf5(speedy_data,res)

         print *, 'here'
         deallocate(speedy_data%speedyvariables)
         deallocate(speedy_data%speedy_logp)
      endif 

      !call initialize_calendar(calendar,1990,1,1,0)
      !call get_current_time_delta_hour(calendar,res%discardlength+res%traininglength+(res%num_predictions*res%synclength+res%predictionlength))

      !call MPI_Barrier(mpi_res%mpi_world, mpi_res%ierr)

      !call make_hourly_climatology(2001,2011)

      !call read_era(1990,calendar%currentyear)
      !call initialize_calendar(calendar,1990,1,1,0)
   end subroutine startspeedy

   subroutine initialize_reading_data()
     !This routine initializes the reading of the data
     !because we have 40 years of hourly era data
     !its impossible to read all of the data in at the same time
     !so we need to check how long we want to train the reservoir and then
     !divide the reading and training into chunks that are independent of the
     !chunking_fit stuff
     !
     !We first check if the training length is greater than a decade of data
     !if so we step some parameters to make sure we are able to run the program
     !correctly.
     !We then get the chunk size for reading and start reading the data
     use mod_reservoir, only : res
     use mod_calendar, only : num_of_years,get_start_and_end_year
 
     integer, parameter :: max_training_chunk=87600 !Approximately the amount of data in a decade 
     integer, parameter :: num_of_chunks = 3
    
     !Local stuff to get the start and end year of the first reading chunk 
     integer :: first_chunk_start_year, first_chunk_end_year
     integer :: numofyears,num_of_hours

     first_chunk_start_year = 1981 !We assume that we will always start with 1981 as the first year we want to start with

     call initialize_calendar(calendar,first_chunk_start_year,1,1,0)

     if(res%traininglength+res%discardlength+res%num_predictions*res%synclength+res%predictionlength > max_training_chunk) then
       !We will need to chunk the reading of the data and chunk the training
       !further
       res%chunk_reading_and_training = .True.
   
       res%current_reading_chunk = 1
       
       call num_of_years(first_chunk_start_year,res%traininglength+res%discardlength+res%num_predictions*res%synclength+res%predictionlength,numofyears) 

       res%years_in_chunk =  int(ceiling(real(numofyears)/real(num_of_chunks)))

       call get_start_and_end_year(res%current_reading_chunk,res%years_in_chunk,num_of_hours,first_chunk_start_year,first_chunk_end_year)
            
       if(res%irank == 0) print *, 'res%traininglength+res%discardlength > maxing_training_chunk, chunking data into ...'
     else 
       res%chunk_reading_and_training = .False. 
       call get_start_and_end_year(1,res%years_in_chunk,num_of_hours,first_chunk_start_year,first_chunk_end_year)
     endif 
   end subroutine  
   !subroutine get_data_in_chunks(res)
   subroutine write_restart(filename,timestep)
     use mod_io, only : write_netcdf_speedy_full_mpi
     use mpires, only : mpi_res
     
     character(len=*), intent(in) :: filename
     integer, intent(in)          :: timestep

     call write_netcdf_speedy_full_mpi(speedy_data%speedyvariables(:,:,:,:,1),speedy_data%speedy_logp(:,:,1),timestep,filename,mpi_res)
   end subroutine 

   subroutine write_restart_new(filename,timestep,grid4d,grid2d)
     use mod_io, only : write_netcdf_speedy_full_mpi
     use mpires, only : mpi_res

     character(len=*), intent(in) :: filename
     integer, intent(in)          :: timestep
     real(kind=dp), intent(in)    :: grid4d(:,:,:,:)
     real(kind=dp), intent(in)    :: grid2d(:,:)

     print *, 'timestep ',timestep 
     
     !NOTE TODO change back after letkf stuff
     call write_netcdf_speedy_full_mpi(grid4d,grid2d,timestep,filename,mpi_res)!14849+100)
     !call write_netcdf_speedy_full_mpi(grid4d,grid2d,currentstep/24,filename,mpi_res)
   end subroutine

   subroutine getspeedyvariable()
     use mod_reservoir, only : res
     use mod_io, only : write_netcdf_speedy_full
     
     integer :: nlon, nlat, nlev
    
     nlon = ix
     nlat = il
     nlev = kx
     
     if(MOD(currentstep,stride).eq.0) then
        print *, currentstep,'step'
        
        !speedy_data%speedyvariables(1,:,:,:,currentstep/stride) = reshape(tg1,(/nlon,nlat,nlev/))


        !speedy_data%speedyvariables(2,:,:,:,currentstep/stride) = reshape(ug1,(/nlon,nlat,nlev/))

        !speedy_data%speedyvariables(3,:,:,:,currentstep/stride) = reshape(vg1,(/nlon,nlat,nlev/))
        
        !speedy_data%speedyvariables(4,:,:,:,currentstep/stride) = reshape(qg1,(/nlon,nlat,nlev/))
        
        !speedy_data%speedy_logp(:,:,currentstep/stride) = reshape(PSLG1,(/nlon,nlat/))

        speedy_data%speedyvariables(1,:,:,:,1) = reshape(tg1,(/nlon,nlat,nlev/))


        speedy_data%speedyvariables(2,:,:,:,1) = reshape(ug1,(/nlon,nlat,nlev/))

        speedy_data%speedyvariables(3,:,:,:,1) = reshape(vg1,(/nlon,nlat,nlev/))

        speedy_data%speedyvariables(4,:,:,:,1) = reshape(qg1,(/nlon,nlat,nlev/))

        speedy_data%speedy_logp(:,:,1) = reshape(PSLG1,(/nlon,nlat/))
        !print *, speedy_data%speedyvariables(1,20,:,7,currentstep/stride)
        
        !if(mod(currentstep,4).eq.0) then
        !  print *, 'writing',currentstep/4
        !  call write_restart('stratosphere_run_speedy_only.nc',currentstep/4)
       ! endif 
     endif 
   end subroutine getspeedyvariable

   subroutine spectral_inverse_regridding_and_write(tgrid,ugrid,vgrid,qgrid,psgrid,filename,timestep)
      !Subroutine to make a guassian grid transform to spectral space
      !then perform an inverse transform to get back a lat/lon gaussian grid
      
      use mod_atparam
      use mod_io, only : write_netcdf_speedy_full, write_netcdf_speedy_full_mpi
      use mpires, only : mpi_res

      real(kind=dp), intent(in)    :: tgrid(:,:,:),ugrid(:,:,:),vgrid(:,:,:),qgrid(:,:,:)
      real(kind=dp), intent(in)    :: psgrid(:,:)
      integer, intent(in)          :: timestep
      character(len=*), intent(in) :: filename

      !Local stuff
      real(kind=dp), allocatable :: regrid4d(:,:,:,:), regrid2d(:,:)
      
      complex, allocatable       :: divcom(:,:,:), vorcom(:,:,:), tcom(:,:,:), pcom(:,:), qcom(:,:,:)
      complex, dimension(mx,nx)  :: ucos, vcos
      integer                    :: k, nlevs

      allocate(regrid4d(4,ix,iy*2,kx))
      allocate(regrid2d(ix,iy*2))
      allocate(divcom(mx,nx,kx))
      allocate(vorcom(mx,nx,kx)) 
      allocate(tcom(mx,nx,kx))
      allocate(qcom(mx,nx,kx))
      allocate(pcom(mx,nx))

      nlevs = kx 
      do k=1,nlevs
            call vdspec(ugrid(:,:,k),vgrid(:,:,k),vorcom(:,:,k),divcom(:,:,k),2) 
            call spec(tgrid(:,:,k),tcom(:,:,k))
            call spec(qgrid(:,:,k),qcom(:,:,k))
            if(ix.eq.iy*4) then
                call trunct(divcom(:,:,k))
                call trunct(vorcom(:,:,k))
                call trunct(tcom(:,:,k))
                call trunct(qcom(:,:,k))
            end if
        end do
      call spec(psgrid,pcom)
      if (ix.eq.iy*4) call trunct(pcom)

      do k=1,nlevs
           call uvspec(vorcom(:,:,k),divcom(:,:,k),ucos,vcos) 
           call grid(ucos,regrid4d(2,:,:,k),2)
           call grid(vcos,regrid4d(3,:,:,k),2)
      end do

      do k=1,nlevs
           call grid(tcom(:,:,k),regrid4d(1,:,:,k),  1)
           call grid(qcom(:,:,k),regrid4d(4,:,:,k),  1)
      end do

      call grid(pcom,regrid2d,1)
      
      !call write_netcdf_speedy_full(regrid4d,regrid2d,timestep,filename) 
      call write_netcdf_speedy_full_mpi(regrid4d,regrid2d,timestep,filename,mpi_res) 
   end subroutine 

   subroutine regrid_era_spectral()
     !Subroutine to regrid an already spacially regridded era data set to speedy
     !spectral domain
     !E.G takes regridded ERA data then converts that grid into spectal space
     !using speedy routines and then inverse transforms the spectral data back
     !into xy space and then saves that data

     !Troy local vars 
     use stringtype, only : string

     integer :: year_i, month_i, start_year,end_year,start_month,end_month, i

     character(len=3) :: file_end='.nc'
     character(len=7) :: file_begin = 'era_5_m'
     character(len=10) :: regrid_file = '_regridded'
     character(len=23) :: spectral_regrid_file  = '_regridded_spectral_mpi'
     character(len=2) :: mid_file='_y'
     character(len=1) :: month_1
     character(len=2) :: month_2
     character(len=4) :: year
     character(len=:), allocatable :: file_path
     character(len=:), allocatable :: regrid_file_name
     character(len=:), allocatable :: spectral_regrid_file_name
     character(len=:), allocatable :: format_month
     character(len=:), allocatable :: month
     type(string)  :: forecast_files(20) 
     type(string)  :: forecast_files_regrid(20)
     !-----------Troy stuff ---------------!
     
     start_year = 2008
     end_year = 2008
     start_month = 1
     end_month = 1

     do year_i=start_year,end_year
        do month_i=start_month,end_month
           if(month_i >= 10) then
             format_month = '(I2)'

             write(year,'(I4)') year_i
             write(month_2,'(I2)') month_i

             month = month_2

             file_path = '/scratch/user/troyarcomano/ERA_5/'//year//'/'

             regrid_file_name = file_path//file_begin//month//mid_file//year//regrid_file//file_end
             spectral_regrid_file_name = file_path//file_begin//month//mid_file//year//spectral_regrid_file//file_end
          else
             format_month = '(I1)'

             write(year,'(I4)') year_i
             write(month_1,'(I1)') month_i

             month = month_1

             file_path = '/scratch/user/troyarcomano/ERA_5/'//year//'/'

             regrid_file_name = file_path//file_begin//month//mid_file//year//regrid_file//file_end
             spectral_regrid_file_name = file_path//file_begin//month//mid_file//year//spectral_regrid_file//file_end
         endif

         print *,regrid_file_name
         print *, spectral_regrid_file_name
         call regrid_month_era(regrid_file_name,spectral_regrid_file_name) 
       enddo 
     enddo 
   end subroutine 

   subroutine regrid_month_era(filename,newfilename)
     use mod_io, only : read_netcdf_4d, read_netcdf_3d
     character(len=*), intent(in) :: filename,newfilename

     !Local stuff
     real(kind=dp), allocatable :: tgrid(:,:,:,:),ugrid(:,:,:,:),vgrid(:,:,:,:),qgrid(:,:,:,:)
     real(kind=dp), allocatable :: psgrid(:,:,:) 
     
     integer :: t, time_len

     print *, 'Regridding ERA 5 data'
     call read_netcdf_4d('Temperature',filename,tgrid)

     call read_netcdf_4d('U-wind',filename,ugrid)

     call read_netcdf_4d('V-wind',filename,vgrid)

     !call read_netcdf_4d('Specific_Humidity',filename,qgrid)
     call read_netcdf_4d('Specific-Humidity',filename,qgrid)
     call read_netcdf_3d('logp',filename,psgrid)

     time_len = size(tgrid,4)
     
     do t=1,time_len
        call spectral_inverse_regridding_and_write(tgrid(:,:,:,t),ugrid(:,:,:,t),vgrid(:,:,:,t),qgrid(:,:,:,t),psgrid(:,:,t),newfilename,t)
     enddo 
   end subroutine 
   
   subroutine read_era(start_year,end_year)
     use mod_reservoir, only : res
     use resdomain, only : grid
     use mpires, only : mpi_res
     use mod_io, only : read_era_data_parallel, read_era_data_full
     use mod_calendar, only : numof_hours

     integer, intent(in) :: start_year,end_year
    
     integer :: year_i, month_i,start_month,end_month
     integer :: numofhours, hour_counter, temp_length, temp_file_length

     type(era_data_type) :: era_data_temp

     character(len=3) :: file_end='.nc'
     character(len=7) :: file_begin = 'era_5_y'
     character(len=23) :: spectral_regrid_file  = '_regridded_spectral_mpi'
     !character(len=10) :: spectral_regrid_file  = '_regridded'
     character(len=14) :: regrid_mpi = '_regridded_mpi'
     character(len=2) :: mid_file='_y'
     character(len=1) :: month_1
     character(len=2) :: month_2
     character(len=4) :: year
     character(len=:), allocatable :: file_path
     character(len=:), allocatable :: regrid_file_name
     character(len=:), allocatable :: spectral_regrid_file_name
     character(len=:), allocatable :: format_month
     character(len=:), allocatable :: month

     !-----------Troy stuff ---------------!

     start_month = 1
     end_month = 12

     call numof_hours(start_year,end_year,numofhours) 

     !numofhours = numofhours/res%timestep

     allocate(era_data%eravariables(numofspeedyvars,grid%inputxchunk,grid%inputychunk,numoflevels,numofhours))
     allocate(era_data%era_logp(grid%inputxchunk,grid%inputychunk,numofhours))

     if(res%toa_isr_bool) then
       allocate(era_data%era_tisr(grid%inputxchunk,grid%inputychunk,numofhours))
     endif
     
     !print *, numofhours
     hour_counter = 1

     do year_i=start_year,end_year
 
         write(year,'(I4)') year_i

         file_path = '/scratch/user/troyarcomano/ERA_5/'//year//'/'
         regrid_file_name = file_path//file_begin//year//regrid_mpi//file_end

         if(res%irank == 0) print *, regrid_file_name

         call read_era_data_parallel(regrid_file_name,res,mpi_res,grid,era_data_temp)

         temp_length = size(era_data_temp%eravariables,5)
         temp_file_length = temp_length

         !temp_length = temp_length/res%timestep


         era_data%eravariables(:,:,:,:,hour_counter:temp_length+hour_counter-1) = era_data_temp%eravariables!(:,:,:,:,1:temp_file_length:res%timestep)
         era_data%era_logp(:,:,hour_counter:temp_length+hour_counter-1) = era_data_temp%era_logp!(:,:,1:temp_file_length:res%timestep)

         if(res%toa_isr_bool) then
           era_data%era_tisr(:,:,hour_counter:temp_length+hour_counter-1) = era_data_temp%era_tisr!(:,:,1:temp_file_length:res%timestep)
         endif

         hour_counter = temp_length+hour_counter

         deallocate(era_data_temp%eravariables)
         deallocate(era_data_temp%era_logp)
         
         if(allocated(era_data_temp%era_tisr)) then
            deallocate(era_data_temp%era_tisr)
         endif
 
       !enddo 
    enddo 
  end subroutine
  
  subroutine read_model_states(start_year,end_year)
     use mod_reservoir, only : res
     use resdomain, only : grid
     use mpires, only : mpi_res
     use mod_io, only : read_speedy_data_parallel
     use mod_calendar, only : numof_hours

     integer, intent(in) :: start_year,end_year

     integer :: year_i, month_i,start_month,end_month
     integer :: numofhours, hour_counter, temp_length

     type(speedy_data_type) :: speedy_data_temp

     character(len=3) :: file_end='.nc'
     character(len=9) :: file_begin = 'restart_y'
     character(len=2) :: mid_file='_m'
     character(len=1) :: month_1
     character(len=2) :: month_2
     character(len=4) :: year
     character(len=:), allocatable :: file_path
     character(len=:), allocatable :: restart_file_name
     character(len=:), allocatable :: format_month
     character(len=:), allocatable :: month

     !-----------Troy stuff ---------------!

     start_month = 1
     end_month = 12

     call numof_hours(start_year,end_year,numofhours)
     allocate(speedy_data%speedyvariables(numofspeedyvars,grid%inputxchunk,grid%inputychunk,numoflevels,numofhours))
     allocate(speedy_data%speedy_logp(grid%inputxchunk,grid%inputychunk,numofhours))

     hour_counter = 1

     do year_i=start_year,end_year
        do month_i=start_month,end_month

         write(year,'(I4)') year_i
         write(month_2,'(I0.2)') month_i

         month = month_2

         file_path = '/scratch/user/troyarcomano/FortranReservoir/hybridspeedy/restart_files_hour/'
         !file_path = '/scratch/user/troyarcomano/FortranReservoir/hybridspeedy/restart_files/'
         restart_file_name = file_path//file_begin//year//mid_file//month//file_end

         call read_speedy_data_parallel(restart_file_name,mpi_res,grid,speedy_data_temp)

         temp_length = size(speedy_data_temp%speedyvariables,5)
         !print
         !*,'hour_counter:temp_length+hour_counter',hour_counter,temp_length+hour_counter
         speedy_data%speedyvariables(:,:,:,:,hour_counter:temp_length+hour_counter-1) = speedy_data_temp%speedyvariables
         speedy_data%speedy_logp(:,:,hour_counter:temp_length+hour_counter-1) = speedy_data_temp%speedy_logp

         hour_counter = temp_length+hour_counter

         deallocate(speedy_data_temp%speedyvariables)
         deallocate(speedy_data_temp%speedy_logp)

       enddo
    enddo
  end subroutine
  
  subroutine make_hourly_climatology(startyear,endyear)
    use mod_reservoir, only : res
    use resdomain, only : grid
    use mod_io, only : write_netcdf_speedy_full

    integer, intent(in) :: startyear,endyear

    real(kind=dp), allocatable :: hourly_climate4d(:,:,:,:,:), hourly_climate2d(:,:,:)

    !Local stuff
    integer :: length_of_time 
    integer :: i  

    integer, parameter :: hours_in_a_day = 24
    integer, parameter :: hours_in_normal_year = 8760
    integer, parameter :: hours_in_leap_year = 8784
     
    allocate(hourly_climate4d(numofspeedyvars,grid%xgrid,grid%ygrid,numoflevels,hours_in_normal_year))
    allocate(hourly_climate2d(grid%xgrid,grid%ygrid,hours_in_normal_year))

    hourly_climate4d = 0.0_dp
    hourly_climate2d = 0.0_dp

    res%overlap = 0
    do i=startyear, endyear
       print *, i 
       call read_era(i,i)
       era_data%eravariables(4,:,:,:,:) = era_data%eravariables(4,:,:,:,:) * 1000.0_dp

       if(size(era_data%eravariables,5) == hours_in_normal_year) then
         hourly_climate4d = hourly_climate4d + era_data%eravariables
         print *, era_data%eravariables(1,20,20,8,1380:2163)
         hourly_climate2d = hourly_climate2d + era_data%era_logp
       elseif(size(era_data%eravariables,5) == hours_in_leap_year) then
         hourly_climate4d(:,:,:,:,1:1440) = hourly_climate4d(:,:,:,:,1:1440) + era_data%eravariables(:,:,:,:,1:1440)
         hourly_climate4d(:,:,:,:,1441:8760) = hourly_climate4d(:,:,:,:,1441:8760) + era_data%eravariables(:,:,:,:,1465:8784)
         print *, era_data%eravariables(1,20,20,8,1380:2163)
         hourly_climate2d(:,:,1:1440) = hourly_climate2d(:,:,1:1440) + era_data%era_logp(:,:,1:1440)
         hourly_climate2d(:,:,1441:8760) = hourly_climate2d(:,:,1441:8760) + era_data%era_logp(:,:,1465:8784)
       endif 
      
       deallocate(era_data%eravariables)
       deallocate(era_data%era_logp) 

    enddo  
 
    hourly_climate4d = hourly_climate4d/(endyear-startyear+1) 
    hourly_climate2d = hourly_climate2d/(endyear-startyear+1)
    do i=1, hours_in_normal_year
       call write_netcdf_speedy_full(hourly_climate4d(:,:,:,:,i),hourly_climate2d(:,:,i),i,'regridded_era_climatology1990_2010.nc') 
    enddo 
        
  end subroutine   

   
end module speedy_res_interface
