program main

  character(len=:), allocatable :: test_char
  character(len=100) :: beta_char
  real :: beta(5)

  beta = [0.01,0.001,0.0001,0.000001,0.0000001]

  print *, beta(1)

  write(beta_char,*) beta(4)

  test_char = 'adfasgdklasdklgjs23'
  
  print *, len(trim(beta_char))
  test_char = test_char//trim(beta_char(3:len(trim(beta_char))))

  print *, test_char
  
end program 
