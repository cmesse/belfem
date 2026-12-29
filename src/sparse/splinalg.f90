/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California,
 * through Lawrence Berkeley National Laboratory (subject to receipt of any required
 * approvals from the U.S. Dept. of Energy).  All rights reserved.
 *
 * Developers: Christian Messe, Gregory Giard
 *
 * See the top-level LICENSE file for the complete license and disclaimer.
 */
 
subroutine matvec_csr( n, m, nnz, values, indices, pointers, x, y, base ) bind ( c )
#ifdef BELFEM_OMP
    use omp_lib
#endif
    use, intrinsic :: iso_c_binding
    implicit none
#ifdef BELFEM_INT64
    integer, parameter :: int_t = C_INT64_T
#else
    integer, parameter :: int_t = C_INT32_T
#endif
    integer( int_t ), intent( in ) :: n ! number of rows in matrix
    integer( int_t ), intent( in ) :: m ! number of columns in matrix
    integer( int_t ), intent( in ) :: nnz ! number of nonzeros
    real( c_double ), dimension( nnz ), intent( in ) :: values
    integer( int_t ), dimension( nnz ), intent( in  ) :: indices    ! column indices
    integer( int_t ), dimension( n + 1 ), intent( in  ) :: pointers ! row pointers
    real( c_double ), dimension( m ), intent( in ) :: x    ! left hand side
    real( c_double ), dimension( n ), intent( inout ) :: y ! right hand side

    ! indexing base of pointers and indices: 0 for C, 1 for Fortran. The
    ! caller passes pointers( 1 ) so the kernel works in either base and
    ! the matrix never has to be rewritten for a matvec.
    integer( int_t ), intent( in ) :: base

    integer( int_t ) i, j, a, b, off
    real( c_double ) :: yi

    ! shift from the caller's base to Fortran's 1-based array access.
    ! The slice upper bound needs off - 1, which is just -base, so it is
    ! spelled that way below rather than computing ( - 1 + off ).
    off = 1 - base

    ! reset values
    y = 0.0d0

#ifdef BELFEM_OMP
!$omp parallel do &
!$omp shared(n,m,nnz,x,y,pointers,values,indices,off,base) &
!$omp schedule(static) &
!$omp private(a,b,yi)
#endif
    do i = 1, n
        a = pointers(i) + off
        b = pointers(i+1) - base
        yi = 0.0d0
        do j = a, b
            yi = yi + values(j) * x(indices(j) + off)
        end do
        y(i) = yi
    end do
#ifdef BELFEM_OMP
!$omp end parallel do
#endif

end subroutine matvec_csr

subroutine matvec_csc( n, m, nnz, values, indices, pointers, x, y, base ) bind ( c )
#ifdef BELFEM_OMP
    use omp_lib
#endif
    use, intrinsic :: iso_c_binding
    implicit none
#ifdef BELFEM_INT64
    integer, parameter :: int_t = C_INT64_T
#else
    integer, parameter :: int_t = C_INT32_T
#endif
    integer( int_t ), intent( in ) :: n ! number of rows in matrix
    integer( int_t ), intent( in ) :: m ! number of columns in matrix
    integer( int_t ), intent( in ) :: nnz ! number of nonzeros
    real( c_double ), dimension( nnz ), intent( in ) :: values
    integer( int_t ), dimension( nnz ), intent( in  ) :: indices    ! row indices
    integer( int_t ), dimension( m + 1 ), intent( in  ) :: pointers ! column pointers
    real( c_double ), dimension( m ), intent( in ) :: x ! left hand side
    real( c_double ), dimension( n ), intent( inout ) :: y ! right hand side

    ! indexing base of pointers and indices: 0 for C, 1 for Fortran.
    ! See the note in matvec_csr.
    integer( int_t ), intent( in ) :: base

    integer( int_t ) i, j, a, b, off
    real( c_double ) :: xj
#ifdef BELFEM_OMP
    real( c_double ), allocatable :: w( :, : ) ! one copy of y per thread
    integer :: k, id, nt, ierr
#endif

    ! shift from the caller's base to Fortran's 1-based array access.
    ! The slice upper bound needs off - 1, which is just -base, so it is
    ! spelled that way below rather than computing ( - 1 + off ).
    off = 1 - base

    ! reset values
    y = 0.0d0

    ! The column loop scatters into y, so each thread sums into its own copy: n * 8 bytes. The
    ! copies are on the heap; an array reduction would put them on the thread stacks, which
    ! overflow for large n. With one thread, or without the memory, the serial loop runs.
#ifdef BELFEM_OMP
    nt = omp_get_max_threads()
    ierr = 1
    if ( nt > 1 ) allocate( w( n, nt ), stat = ierr )
    if ( ierr == 0 ) then
!$omp parallel num_threads(nt) default(none) &
!$omp shared(n,m,nnz,x,y,pointers,values,indices,off,base,w) &
!$omp private(i,j,k,id,a,b,xj)
        id = omp_get_thread_num() + 1
        w( :, id ) = 0.0d0
!$omp do schedule(static)
        do j = 1, m
            a  = pointers(j) + off
            b  = pointers(j+1) - base
            xj = x(j)
            do i = a, b
                w(indices(i) + off, id) = w(indices(i) + off, id) + values(i) * xj
            end do
        end do
!$omp end do
        ! The team can be smaller than nt: the other columns of w are not set. The static
        ! schedule gives a thread the same rows for every k, so no barrier is needed.
        do k = 1, omp_get_num_threads()
!$omp do schedule(static)
            do i = 1, n
                y(i) = y(i) + w(i, k)
            end do
!$omp end do nowait
        end do
!$omp end parallel
        deallocate( w )
        return
    end if
#endif

    do j = 1, m
        a  = pointers(j) + off
        b =  pointers(j+1) - base
        xj = x(j)
        do i = a, b
            y(indices(i) + off) = y(indices(i) + off) + values(i) * xj
        end do
    end do

end subroutine matvec_csc