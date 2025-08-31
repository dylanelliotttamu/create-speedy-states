module reservoir
   use MKL_SPBLAS

   implicit none
   integer, parameter :: dp=SELECTED_REAL_KIND(14) !TODO move this to utilities module 
   integer, parameter :: m=5000, discardlength=1000, traininglength=70000
   integer, parameter :: predictionlength=500, synclength=10, &
                         predictvars=3,heightlevels=8
   real(kind=dp), parameter :: deg=6, density=deg/m
   integer :: numinputs, locality, &
                         chunk_size, &
                         nodes_per_input, &
                         n, &
                         k, & 
                         workernuminputs 
   real(kind=dp), parameter :: radius=0.6,beta=0.001
   integer :: prediction_marker
   integer, allocatable :: rows(:), cols(:)
   real(kind=dp), allocatable :: vals(:), trainingdata(:,:), &
                    predictiondata(:,:), &
                    win(:,:), wout(:,:)
   integer :: overlap=1
   type(SPARSE_MATRIX_T) cooA
   type(MATRIX_DESCR) descrA
   
   contains
     subroutine mklsparse
         integer :: stat
   
         stat = mkl_sparse_d_create_coo(cooA, SPARSE_INDEX_BASE_ONE, n, n, k, rows, cols, vals)
         if(stat.ne.0) then
            print *, 'MKL sparse creation failed because of stat error',stat,'exiting'
            stop 
         endif 
         descrA % TYPE = SPARSE_MATRIX_TYPE_GENERAL
     end subroutine
     
end module reservoir
