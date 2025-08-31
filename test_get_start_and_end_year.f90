program main 

 use mod_calendar, only : get_start_and_end_year, num_of_years

 implicit none

 integer :: current_reading_chunk,years_in_chunk,num_of_hours,startyear,endyear,numofyears

 current_reading_chunk = 1
 years_in_chunk = 5
 num_of_hours = 30000
 
 call get_start_and_end_year(current_reading_chunk,years_in_chunk,num_of_hours,startyear,endyear)

 call num_of_years(1981,num_of_hours,numofyears)
 
 print *,startyear,endyear
 print *, numofyears
end program 
