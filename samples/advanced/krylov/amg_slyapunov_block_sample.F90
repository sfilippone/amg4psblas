!
!
!                             AMG4PSBLAS version 1.0
!    Algebraic Multigrid Package
!               based on PSBLAS (Parallel Sparse BLAS version 3.7)
!
!    (C) Copyright 2021
!
!        Salvatore Filippone
!        Pasqua D'Ambra
!        Fabio Durastante
!
!    Redistribution and use in source and binary forms, with or without
!    modification, are permitted provided that the following conditions
!    are met:
!      1. Redistributions of source code must retain the above copyright
!         notice, this list of conditions and the following disclaimer.
!      2. Redistributions in binary form must reproduce the above copyright
!         notice, this list of conditions, and the following disclaimer in the
!         documentation and/or other materials provided with the distribution.
!      3. The name of the AMG4PSBLAS group or the names of its contributors may
!         not be used to endorse or promote products derived from this
!         software without specific prior written permission.
!
!    THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
!    ``AS IS'' AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
!    TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR
!    PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE AMG4PSBLAS GROUP OR ITS CONTRIBUTORS
!    BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
!    CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
!    SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
!    INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
!    CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
!    ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
!    POSSIBILITY OF SUCH DAMAGE.
!
!
!
!                Parallel Sparse BLAS  version 3.5
!      (C) Copyright 2006-2018
!        Salvatore Filippone
!        Alfredo Buttari
!
!    Redistribution and use in source and binary forms, with or without
!    modification, are permitted provided that the following conditions
!    are met:
!      1. Redistributions of source code must retain the above copyright
!         notice, this list of conditions and the following disclaimer.
!      2. Redistributions in binary form must reproduce the above copyright
!         notice, this list of conditions, and the following disclaimer in the
!         documentation and/or other materials provided with the distribution.
!      3. The name of the PSBLAS group or the names of its contributors may
!         not be used to endorse or promote products derived from this
!         software without specific prior written permission.
!
!    THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
!    ``AS IS'' AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
!    TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR
!    PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE PSBLAS GROUP OR ITS CONTRIBUTORS
!    BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
!    CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
!    SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
!    INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
!    CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
!    ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
!    POSSIBILITY OF SUCH DAMAGE.
!
!
! File: amg_slyapunov_block_sample.F90
!
! Block Lyapunov equation for a distributed advection-diffusion-reaction stencil.
! A is the negative of the semidiscrete PDE generator and is SPD at zero velocity.
! The primal Gramian satisfies A*X + X*A^T = C*W*C^T.
! For the dual equation, use A^T in place of A.
! Read the RHS rank and the sensor data for each column, followed by
! one record with the positive diagonal weights of W.
! Supply a control file as in the advanced pdegen example. The Lyapunov
! parameters precede the pdegen solver and preconditioner records.
! Only EXTENDED uses the inner solver and builds the AMG4PSBLAS preconditioner.
program amg_slyapunov_block_sample
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use psb_base_mod
  use psb_partidx_mod, only : idx2ijk, dist1Didx
  use psb_ext_mod
#if defined(PSB_HAVE_CUDA)
  use psb_cuda_mod
#endif
  use psb_krylov_mod, only : psb_s_polynomial_blockkrylov_type, psb_s_extended_blockkrylov_type
  use psb_mex_mod, only : psb_gelyapunov
  use amg_prec_mod, only : amg_sprec_type, amg_version_string_
  use data_input
!$ use omp_lib, only : omp_get_num_threads
  implicit none

  type(psb_ctxt_type) :: ctxt
  type(psb_desc_type), target :: desc_a
  type(psb_sspmat_type), target :: a
  type(psb_s_multivect_type), target :: c
  type(amg_sprec_type), target :: prec
  type(psb_s_polynomial_blockkrylov_type) :: space
  type(psb_s_extended_blockkrylov_type) :: extended_space
  real(psb_spk_), allocatable :: y(:,:)

  ! Support for multiple matrix formats
  type(psb_s_csr_sparse_mat), target  :: acsr
  type(psb_s_csc_sparse_mat), target  :: acsc
  type(psb_s_coo_sparse_mat), target  :: acoo
  type(psb_s_hll_sparse_mat), target  :: ahll
  type(psb_s_ell_sparse_mat), target  :: aell
  type(psb_s_dia_sparse_mat), target  :: adia
  type(psb_s_hdia_sparse_mat), target :: ahdia
  type(psb_s_dns_sparse_mat), target  :: adns
  type(psb_i_base_vect_type), target        :: ivect
  type(psb_s_base_vect_type), target      :: dvect
  type(psb_s_base_multivect_type), target :: dmvect
  class(psb_s_base_sparse_mat), pointer     :: amold
  class(psb_i_base_vect_type), pointer        :: imold => ivect
  class(psb_s_base_vect_type), pointer      :: vmold => dvect
  class(psb_s_base_multivect_type), pointer :: mvmold => dmvect
#if defined(PSB_HAVE_CUDA)
  type(psb_s_cuda_hlg_sparse_mat), target   :: ahlg
  type(psb_s_cuda_csrg_sparse_mat), target  :: acsrg
  type(psb_s_cuda_elg_sparse_mat), target   :: aelg
  type(psb_s_cuda_hdiag_sparse_mat), target :: ahdiag
  type(psb_i_vect_cuda), target               :: ivgpu
  type(psb_s_vect_cuda), target             :: dvgpu
  type(psb_s_multivect_cuda), target        :: dmvgpu
#endif

  ! Lyapunov problem and outer iteration
  integer(psb_ipk_) :: d, m, maxit, trace, rhs_rank
  integer(psb_ipk_), allocatable :: node(:,:)
  real(psb_spk_) :: length, nu, alpha, velocity(3) = 0, tol
  real(psb_spk_), allocatable :: center(:,:), sigma(:), weight(:)
  real(psb_spk_), parameter :: pi = acos(-1.0_psb_spk_)
  character(16) :: rhs, afmt, basis, equation

  ! Solver data
  type solverdata
    character(len=40) :: kmethd      ! Iterative solver
    integer(psb_ipk_) :: istopc      ! stopping criterion
    integer(psb_ipk_) :: itmax       ! maximum number of iterations
    integer(psb_ipk_) :: itrace      ! tracing
    integer(psb_ipk_) :: irst        ! restart
    integer(psb_ipk_) :: steps       ! steps
    character         :: base_type   ! base type
    real(psb_spk_)    :: eps         ! stopping tolerance
  end type solverdata
  type(solverdata)    :: s_choice

  ! preconditioner data
  type precdata
    ! preconditioner type
    character(len=40) :: descr       ! verbose description of the prec
    character(len=10) :: ptype       ! preconditioner type

    integer(psb_ipk_) :: outer_sweeps ! number of outer sweeps: sweeps for 1-level,
    ! AMG cycles for ML
    ! general AMG data
    character(len=32) :: mlcycle      ! AMG cycle type
    integer(psb_ipk_) :: maxlevs      ! maximum number of levels in AMG preconditioner

    ! AMG aggregation
    character(len=32) :: aggr_prol    ! aggregation type: SMOOTHED, NONSMOOTHED
    character(len=32) :: par_aggr_alg ! parallel aggregation algorithm: DEC, SYMDEC
    character(len=32) :: aggr_type    ! Type of aggregation SOC1, SOC2, MATCHBOXP
    integer(psb_ipk_) :: aggr_size    ! Requested size of the aggregates for MATCHBOXP
    character(len=32) :: aggr_ord     ! ordering for aggregation: NATURAL, DEGREE
    character(len=32) :: aggr_filter  ! filtering: FILTER, NO_FILTER
    real(psb_spk_)    :: mncrratio    ! minimum aggregation ratio
    real(psb_spk_), allocatable :: athresv(:)   ! smoothed aggregation threshold vector
    integer(psb_ipk_)           :: thrvsz       ! size of threshold vector
    real(psb_spk_)              :: athres       ! smoothed aggregation threshold
    integer(psb_ipk_) :: csize        ! minimum size of coarsest matrix
    integer(psb_ipk_) :: csizepp      ! minimum size of coarsest matrix per process

    ! AMG smoother or pre-smoother; also 1-lev preconditioner
    character(len=32) :: smther       ! (pre-)smoother type: BJAC, AS
    integer(psb_ipk_) :: jsweeps      ! (pre-)smoother / 1-lev prec. sweeps
    integer(psb_ipk_) :: degree       ! degree for polynomial smoother
    character(len=32) :: pvariant     ! polynomial  variant
    character(len=32) :: prhovariant  ! how to estimate rho(M^{-1}A)
    real(psb_spk_)    :: prhovalue    ! if previous is set value, we set it from this one
    integer(psb_ipk_) :: novr         ! number of overlap layers
    character(len=32) :: restr        ! restriction over application of AS
    character(len=32) :: prol         ! prolongation over application of AS
    character(len=32) :: solve        ! local subsolver type: ILU, MILU, ILUT,
                                                      ! UMF, MUMPS, SLU, FWGS, BWGS, JAC
    integer(psb_ipk_) :: ssweeps      ! inner solver sweeps
    character(len=32) :: variant      ! AINV variant: LLK, etc
    integer(psb_ipk_) :: fill         ! fill-in for incomplete LU factorization
    integer(psb_ipk_) :: invfill      ! Inverse fill-in for INVK
    real(psb_spk_)    :: thr          ! threshold for ILUT factorization

    ! AMG post-smoother; ignored by 1-lev preconditioner
    character(len=32) :: smther2      ! post-smoother type: BJAC, AS
    integer(psb_ipk_) :: jsweeps2     ! post-smoother sweeps
    integer(psb_ipk_) :: degree2      ! degree for polynomial smoother
    character(len=32) :: pvariant2    ! polynomial  variant
    character(len=32) :: prhovariant2 ! how to estimate rho(M^{-1}A)
    real(psb_spk_)    :: prhovalue2   ! if previous is set value, we set it from this one
    integer(psb_ipk_) :: novr2        ! number of overlap layers
    character(len=32) :: restr2       ! restriction  over application of AS
    character(len=32) :: prol2        ! prolongation over application of AS
    character(len=32) :: solve2       ! local subsolver type: ILU, MILU, ILUT,
                                                      ! UMF, MUMPS, SLU, FWGS, BWGS, JAC
    integer(psb_ipk_) :: ssweeps2     ! inner solver sweeps
    character(len=32) :: variant2     ! AINV variant: LLK, etc
    integer(psb_ipk_) :: fill2        ! fill-in for incomplete LU factorization
    integer(psb_ipk_) :: invfill2     ! Inverse fill-in for INVK
    real(psb_spk_)    :: thr2         ! threshold for ILUT factorization

    ! coarsest-level solver
    character(len=32) :: cmat         ! coarsest matrix layout: REPL, DIST
    character(len=32) :: csolve       ! coarsest-lev solver: BJAC, SLUDIST (distr. mat.);
                                            ! UMF, MUMPS, SLU, ILU, ILUT, MILU (repl. mat.)
    character(len=32) :: csbsolve     ! coarsest-lev local subsolver: ILU, ILUT, MILU,
                                                                  ! UMF, MUMPS, SLU
    integer(psb_ipk_) :: cfill        ! fill-in for incomplete LU factorization
    real(psb_spk_)    :: cthres       ! threshold for ILUT factorization
    integer(psb_ipk_) :: cjswp        ! sweeps for GS or JAC coarsest-lev subsolver

    ! settings for the Krylov method
    character(len=16) :: krm_method   ! Krylov method for coarsest level
    character(len=16) :: krm_prec     ! Preconditioner for coarsest level
    character(len=16) :: krm_subsolve ! Subsolver for coarsest level
    character(len=16) :: krm_global   ! Is the solver global or local? TRUE or FALSE
    real(psb_spk_)    :: krm_eps      ! Stopping tolerance
    integer(psb_ipk_) :: krm_irst     ! Restart for Krylov method
    integer(psb_ipk_) :: krm_istop    ! Stopping criterion
    integer(psb_ipk_) :: krm_itmax    ! Maximum number of iterations
    integer(psb_ipk_) :: krm_itrace   ! Trace of the lower Krylov iterations
    integer(psb_ipk_) :: krm_fillin   ! Fill-in for incomplete LU factorization

    ! Dump data
    integer(psb_ipk_) :: dlmin        ! Minimum level to dump
    integer(psb_ipk_) :: dlmax        ! Maximum level to dump
    logical           :: dump             = .false.
    logical           :: dump_ac          = .false.
    logical           :: dump_rp          = .false.
    logical           :: dump_tprol       = .false.
    logical           :: dump_smoother    = .false.
    logical           :: dump_solver      = .false.
    logical           :: dump_global_num  = .false.
  end type precdata
  type(precdata)      :: p_choice

  integer(psb_mpk_) :: iam, np
  integer(psb_ipk_) :: info, solve_info, iter, axis, j, k, nth, nblocks
  integer(psb_epk_) :: amatsize, descsize, csize, vsize, ysize, ntasks, precsize
  integer(psb_lpk_) :: n, stride(3)
  real(psb_dpk_) :: t1, tcreate, tsolve, thier, tsmth
  real(psb_spk_) :: h, diffusion, advection, sub(3), diag(3), sup(3), residual
  logical :: upwind(3), symmetric, extended

  info = psb_success_
  call psb_init(ctxt)
  call psb_info(ctxt, iam, np)
  if (iam < 0) stop 1
  nth = 1
!$omp parallel shared(nth)
!$omp master
!$ nth = omp_get_num_threads()
!$omp end master
!$omp end parallel

  call psb_set_errverbosity(itwo)
  if (iam == psb_root_) then
    write(*, *) 'Welcome to AMG4PSBLAS version: ', amg_version_string_
    write(*, *) 'This is the amg_slyapunov_block_sample sample program'
  end if

  call get_parms(ctxt, afmt, m, s_choice, p_choice)
  rhs = psb_toupper(rhs)
  basis = psb_toupper(basis)
  equation = psb_toupper(equation)
  if (len_trim(afmt) == 0) call check(psb_err_invalid_input_, 'matrix format must be specified')
  if (m < 1 .or. maxit < 1 .or. trace < 0) &
    call check(psb_err_invalid_input_, 'm and maxit must be positive, and trace nonnegative')
  if (.not. all(ieee_is_finite([length,nu,alpha,tol,velocity(1:d)]))) &
    call check(psb_err_invalid_input_, 'PDE and solver parameters must be finite')
  if (length <= 0 .or. nu <= 0 .or. alpha < 0 .or. tol <= 0) &
    call check(psb_err_invalid_input_, 'length, nu and tol must be positive, and alpha nonnegative')
  if (equation /= 'PRIMAL' .and. equation /= 'DUAL') &
    call check(psb_err_invalid_input_, 'equation must be PRIMAL or DUAL')
  if (basis /= 'POLYNOMIAL' .and. basis /= 'EXTENDED') &
    call check(psb_err_invalid_input_, 'basis must be POLYNOMIAL or EXTENDED')

  if (.not. all(ieee_is_finite(weight)) .or. any(weight <= 0)) &
    call check(psb_err_invalid_input_, 'RHS weights must be finite and positive')

  select case (rhs)
  case ('GAUSSIAN')
    if (.not. all(ieee_is_finite(sigma)) .or. .not. all(ieee_is_finite(center(1:d,:)))) &
      call check(psb_err_invalid_input_, 'Gaussian parameters must be finite')
    if (any(sigma <= 0) .or. any(center(1:d,:) <= 0) .or. any(center(1:d,:) >= length)) &
      call check(psb_err_invalid_input_, 'Gaussian widths must be positive and centers inside the domain')
    do j = 2, rhs_rank
      do k = 1, j-1
        if (all(center(1:d,j) == center(1:d,k))) &
          call check(psb_err_invalid_input_, 'Gaussian centers must be distinct')
      end do
    end do
  case ('NODE','SINE')
    if (any(node(1:d,:) < 1) .or. any(node(1:d,:) > m)) &
      call check(psb_err_invalid_input_, 'node or mode indices must be between 1 and m')
    do j = 2, rhs_rank
      do k = 1, j-1
        if (all(node(1:d,j) == node(1:d,k))) &
          call check(psb_err_invalid_input_, 'node or mode indices must be distinct')
      end do
    end do
  end select

  !
  !  Select matrix and matching vector formats
  !
   select case (psb_toupper(afmt))
#ifdef PSB_HAVE_CUDA
    case("HLG")
      amold => ahlg
      vmold => dvgpu
      mvmold => dmvgpu
      imold => ivgpu
    case("CSRG")
      amold => acsrg
      vmold => dvgpu
      mvmold => dmvgpu
      imold => ivgpu
    case("HDIAG")
      amold => ahdiag
      vmold => dvgpu
      mvmold => dmvgpu
      imold => ivgpu
    case("ELG")
      amold => aelg
      vmold => dvgpu
      mvmold => dmvgpu
      imold => ivgpu
#endif
    case("CSR")
      amold => acsr
      vmold => dvect
      mvmold => dmvect
      imold => ivect
    case("HLL")
      amold => ahll
      vmold => dvect
      mvmold => dmvect
      imold => ivect
    case("ELL")
      amold => aell
      vmold => dvect
      mvmold => dmvect
      imold => ivect
    case("CSC")
      amold => acsc
      vmold => dvect
      mvmold => dmvect
      imold => ivect
    case("COO")
      amold => acoo
      vmold => dvect
      mvmold => dmvect
      imold => ivect
    case("DIA")
      amold => adia
      vmold => dvect
      mvmold => dmvect
      imold => ivect
    case("HDIA")
      amold => ahdia
      vmold => dvect
      mvmold => dmvect
      imold => ivect
    case("ADNS","DNS")
      amold => adns
      vmold => dvect
      mvmold => dmvect
      imold => ivect
    case default
#ifdef PSB_HAVE_CUDA
      amold => ahlg
      vmold => dvgpu
      mvmold => dmvgpu
      imold => ivgpu
#else
      amold => acsr
      vmold => dvect
      mvmold => dmvect
      imold => ivect
#endif
   end select
#if defined(PSB_HAVE_CUDA)
   !
   ! BEWARE: if you have NGPUS  per node, the default is to
   ! attach to mod(IAM,NGPUS)
   !
  call psb_cuda_init(ctxt)
#endif

  n = 1
  do axis = 1, d
    if (n > huge(n)/m) call check(psb_err_invalid_input_, 'grid size exceeds the global index range')
    stride(axis) = n
    n = n*m
  end do

  if (rhs_rank > n) call check(psb_err_invalid_input_, 'RHS columns exceed the grid size')

  h = length / (real(m,kind=psb_spk_) + 1)
  call check(merge(psb_success_,psb_err_invalid_input_,h > 0), 'grid spacing')
  diffusion = (nu/h)/h
  do axis = 1, d
    ! Reversing the velocity swaps the two off-diagonals and assembles A^T for the dual equation.
    advection = velocity(axis)/h
    if (equation == 'DUAL') advection = -advection
    upwind(axis) = abs(advection)/2 > diffusion
    sub(axis) = -diffusion - advection/2
    diag(axis) = 2*diffusion
    sup(axis) = -diffusion + advection/2
    if (upwind(axis)) then
      sub(axis) = -diffusion - max(advection,0.0_psb_spk_)
      diag(axis) = 2*diffusion + abs(advection)
      sup(axis) = -diffusion + min(advection,0.0_psb_spk_)
    end if
  end do
  call check(merge(psb_success_,psb_err_invalid_input_, &
    all(ieee_is_finite(sub(1:d))) .and. all(ieee_is_finite(sup(1:d))) .and. &
    ieee_is_finite(sum(diag(1:d))+alpha)), 'stencil coefficients')

  symmetric = all(velocity(1:d) == 0)
  extended = (basis == 'EXTENDED')
  if (extended) then
    s_choice%kmethd = psb_toupper(s_choice%kmethd)
    if (s_choice%kmethd == 'AUTO') s_choice%kmethd = merge('CG   ','GMRES',symmetric)
    select case (s_choice%kmethd)
    case ('CG','DP-BCG')
      if (.not. symmetric) call check(psb_err_invalid_input_, 'block CG requires zero velocity')
    case ('GMRES','RGMRES')
    case default
      call check(psb_err_invalid_input_, 'unknown block inner solver: '//trim(s_choice%kmethd))
    end select
  end if

  call psb_barrier(ctxt)
  t1 = psb_wtime()
  call assemble()
  call psb_barrier(ctxt)
  tcreate = psb_wtime() - t1
  call psb_amx(ctxt,tcreate)
  if (iam == psb_root_) then
    write(psb_out_unit,'(a,i0,a,i0)') 'Dimension: ', d, ', points per axis: ', m
    do axis = 1, d
      write(psb_out_unit,'(a,i0,2a)') 'Axis ', axis, ': ', trim(merge('upwind ', 'central', upwind(axis)))
    end do
    write(psb_out_unit,'(2a)') 'Lyapunov equation: ', trim(equation)
    write(psb_out_unit,'(a,a,a,i0)') 'RHS type: ', trim(rhs), ', rank: ', rhs_rank
    if (extended) then
      write(psb_out_unit,'(2a)') 'Krylov basis: ', trim(basis)
    else
      write(psb_out_unit,'(4a)') 'Krylov basis: ', trim(basis), ' / block ', trim(merge('Lanczos', 'Arnoldi', symmetric))
    end if
  end if

  if (extended) then
    if (iam == psb_root_) then
      write(psb_out_unit,'(2a)') 'Inner solver: ', trim(s_choice%kmethd)
      write(psb_out_unit,'(a,es12.5)') 'Inner relative tolerance: ', s_choice%eps
      write(psb_out_unit,'(a,i0,a,i0)') 'Inner iteration limit: ', s_choice%itmax, ', restart: ', s_choice%irst
    end if

    !
    ! initialize the preconditioner
    !
    call prec%init(ctxt, p_choice%ptype, info)
    select case(trim(psb_toupper(p_choice%ptype)))
      case ('NONE', 'NOPREC')
        ! Do nothing, keep defaults

      case ('JACOBI', 'L1-JACOBI', 'GS', 'FWGS', 'FBGS')
        ! 1-level sweeps from "outer_sweeps"
        call prec%set('smoother_sweeps', p_choice%jsweeps, info)

      case ('BJAC', 'POLY')
        call prec%set('smoother_sweeps',  p_choice%jsweeps,   info)
        call prec%set('sub_solve',        p_choice%solve,     info)
        call prec%set('solver_sweeps',    p_choice%ssweeps,   info)
        call prec%set('poly_degree',      p_choice%degree,    info)
        call prec%set('poly_variant',     p_choice%pvariant,  info)
        if (psb_toupper(p_choice%solve) == 'MUMPS') &
          & call prec%set('mumps_loc_glob', 'local_solver',       info)
        call prec%set('sub_fillin',       p_choice%fill,      info)
        call prec%set('sub_iluthrs',      p_choice%thr,       info)

      case('AS')
        call prec%set('smoother_sweeps',  p_choice%jsweeps,   info)
        call prec%set('sub_ovr',          p_choice%novr,      info)
        call prec%set('sub_restr',        p_choice%restr,     info)
        call prec%set('sub_prol',         p_choice%prol,      info)
        call prec%set('sub_solve',        p_choice%solve,     info)
        call prec%set('solver_sweeps',    p_choice%ssweeps,   info)
        if (psb_toupper(p_choice%solve) == 'MUMPS') &
          & call prec%set('mumps_loc_glob', 'local_solver',       info)
        call prec%set('sub_fillin',      p_choice%fill,       info)
        call prec%set('sub_iluthrs',     p_choice%thr,        info)

      case ('ML')
        ! multilevel preconditioner
        call prec%set('ml_cycle',         p_choice%mlcycle,       info)
        call prec%set('outer_sweeps',     p_choice%outer_sweeps,  info)
        if (p_choice%csize > 0) &
          & call prec%set('min_coarse_size',              p_choice%csize,     info)
        if (p_choice%csizepp > 0) &
          & call prec%set('min_coarse_size_per_process',  p_choice%csizepp,   info)
        if (p_choice%mncrratio > 1) &
          & call prec%set('min_cr_ratio',                 p_choice%mncrratio, info)
        if (p_choice%maxlevs > 0) &
          & call prec%set('max_levs',                     p_choice%maxlevs,   info)
        if (p_choice%athres  >= szero) &
          & call prec%set('aggr_thresh',                  p_choice%athres,    info)
        if (p_choice%thrvsz > 0) then
          do k = 1, min(p_choice%thrvsz, prec%get_nlevs() - 1)
            call prec%set('aggr_thresh',                    p_choice%athresv(k),  info, ilev = (k+1))
          end do
        end if

        call prec%set('aggr_prol',        p_choice%aggr_prol,     info)
        call prec%set('par_aggr_alg',     p_choice%par_aggr_alg,  info)
        call prec%set('aggr_type',        p_choice%aggr_type,     info)
        call prec%set('aggr_size',        p_choice%aggr_size,     info)

        call prec%set('aggr_ord',         p_choice%aggr_ord,      info)
        call prec%set('aggr_filter',      p_choice%aggr_filter,   info)

        call prec%set('smoother_type',    p_choice%smther,        info)
        call prec%set('smoother_sweeps',  p_choice%jsweeps,       info)
        call prec%set('poly_degree',      p_choice%degree,        info)
        call prec%set('poly_variant',     p_choice%pvariant,      info)

        if (p_choice%prhovalue > szero) then
          call prec%set('poly_rho_ba',        p_choice%prhovalue,   info)
        else
          call prec%set('poly_rho_estimate',  p_choice%prhovariant, info)
        end if

      select case (psb_toupper(p_choice%smther))
        case ('GS', 'BWGS', 'FBGS', 'JACOBI', 'L1-JACOBI', 'L1-FBGS')
          ! do nothing
        case default
          call prec%set('sub_ovr',        p_choice%novr,  info)
          call prec%set('sub_restr',      p_choice%restr, info)
          call prec%set('sub_prol',       p_choice%prol,  info)

          select case(trim(psb_toupper(p_choice%solve)))
            case('INVK')
              call prec%set('sub_solve',  p_choice%solve,   info)

            case('INVT')
              call prec%set('sub_solve',  p_choice%solve,   info)

            case('AINV')
              call prec%set('sub_solve',  p_choice%solve,   info)
              call prec%set('ainv_alg',   p_choice%variant, info)

            case default
              call prec%set('sub_solve',  p_choice%solve,   info)
              if (psb_toupper(p_choice%solve) == 'MUMPS') &
                & call prec%set('mumps_loc_glob', 'local_solver', info)
          end select

          call prec%set('solver_sweeps',  p_choice%ssweeps, info)
          call prec%set('sub_fillin',     p_choice%fill,    info)
          call prec%set('inv_fillin',     p_choice%invfill, info)
          call prec%set('sub_iluthrs',    p_choice%thr,     info)
      end select

      if (psb_toupper(p_choice%smther2) /= 'NONE') then
        call prec%set('smoother_type',   p_choice%smther2,   info, pos = 'post')
        call prec%set('smoother_sweeps', p_choice%jsweeps2,  info, pos = 'post')
        call prec%set('poly_degree',     p_choice%degree2,   info, pos = 'post')
        call prec%set('poly_variant',    p_choice%pvariant2, info, pos = 'post')

        if (p_choice%prhovalue > szero) then
           call prec%set('poly_rho_ba',       p_choice%prhovalue2,    info, pos = 'post')
        else
           call prec%set('poly_rho_estimate', p_choice%prhovariant2,  info, pos = 'post')
        end if

        select case (psb_toupper(p_choice%smther2))
          case ('GS', 'BWGS', 'FBGS', 'JACOBI', 'L1-JACOBI', 'L1-FBGS')
            ! do nothing
          case default
            call prec%set('sub_ovr',        p_choice%novr2,     info, pos = 'post')
            call prec%set('sub_restr',      p_choice%restr2,    info, pos = 'post')
            call prec%set('sub_prol',       p_choice%prol2,     info, pos = 'post')
            select case(trim(psb_toupper(p_choice%solve2)))
              case('INVK')
                call prec%set('sub_solve',  p_choice%solve2,    info)

              case('INVT')
                call prec%set('sub_solve',  p_choice%solve2,    info)

              case('AINV')
                call prec%set('sub_solve',  p_choice%solve2,    info)
                call prec%set('ainv_alg',   p_choice%variant2,  info)

              case default
                call prec%set('sub_solve',  p_choice%solve2,    info, pos = 'post')
                if (psb_toupper(p_choice%solve2) == 'MUMPS') &
                    & call prec%set('mumps_loc_glob', 'local_solver', info)
            end select

            call prec%set('solver_sweeps',  p_choice%ssweeps2,  info, pos = 'post')
            call prec%set('sub_fillin',     p_choice%fill2,     info, pos = 'post')
            call prec%set('inv_fillin',     p_choice%invfill2,  info, pos = 'post')
            call prec%set('sub_iluthrs',    p_choice%thr2,      info, pos = 'post')
        end select
      end if

      call prec%set('coarse_solve',     p_choice%csolve,        info)
      call prec%set('coarse_mat',       p_choice%cmat,          info)
       ! Set for the case of a KRM solver
      if (psb_toupper(p_choice%csolve) == 'KRM') then
        call prec%set('krm_method',     p_choice%krm_method,    info)
        call prec%set('krm_kprec',      p_choice%krm_prec,      info)
        call prec%set('krm_sub_solve',  p_choice%krm_subsolve,  info)
        call prec%set('krm_global',     p_choice%krm_global,    info)
        call prec%set('krm_eps',        p_choice%krm_eps,       info)
        call prec%set('krm_irst',       p_choice%krm_irst,      info)
        call prec%set('krm_istopc',     p_choice%krm_istop,     info)
        call prec%set('krm_itmax',      p_choice%krm_itmax,     info)
        call prec%set('krm_itrace',     p_choice%krm_itrace,    info)
        call prec%set('krm_fillin',     p_choice%krm_fillin,    info)
      else
        if (psb_toupper(p_choice%csolve) == 'BJAC') &
          & call prec%set('coarse_subsolve', p_choice%csbsolve,     info)
        call prec%set('coarse_fillin',  p_choice%cfill,         info)
        call prec%set('coarse_iluthrs', p_choice%cthres,        info)
        call prec%set('coarse_sweeps',  p_choice%cjswp,         info)
      end if
    end select

    ! build the preconditioner
    call psb_barrier(ctxt)
    t1 = psb_wtime()
    call prec%hierarchy_build(a, desc_a, info)
    thier = psb_wtime() - t1
    call check(info, 'build AMG hierarchy')

    call psb_barrier(ctxt)
    t1 = psb_wtime()
    call prec%smoothers_build(a, desc_a, info, &
                              & amold = amold, vmold = vmold, imold = imold)
    tsmth = psb_wtime() - t1
    call check(info, 'build AMG smoothers')

    call psb_amx(ctxt, thier)
    call psb_amx(ctxt, tsmth)

    if(iam == psb_root_) then
      write(psb_out_unit, '(" ")')
      write(psb_out_unit, '("Preconditioner:      ", a)')      trim(p_choice%descr)
      write(psb_out_unit, '("Preconditioner time: ", es12.5)') thier + tsmth
      write(psb_out_unit, '(" ")')
    end if

    if (p_choice%dump) then
      call prec%dump(info, istart = p_choice%dlmin, iend = p_choice%dlmax, &
                    & ac = p_choice%dump_ac, rp = p_choice%dump_rp, tprol = p_choice%dump_tprol, &
                    & smoother = p_choice%dump_smoother, solver = p_choice%dump_solver, &
                    & global_num = p_choice%dump_global_num)
    end if

    call prec%allocate_wrk(info, vmold = vmold)
    call check(info, 'allocate preconditioner workspace')
  end if

  call psb_barrier(ctxt)
  t1 = psb_wtime()
  if (extended) then
    call psb_gelyapunov(extended_space, a, desc_a, c, prec, y, maxit, tol, trace=trace, issym=symmetric, &
      info=solve_info, iter=iter, err=residual, solver=s_choice%kmethd, inner_tol=s_choice%eps, &
      inner_maxit=s_choice%itmax, inner_restart=s_choice%irst)
  else
    call psb_gelyapunov(space, a, desc_a, c, y, maxit, tol, trace=trace, issym=symmetric, &
      info=solve_info, iter=iter, err=residual)
  end if
  if (solve_info /= -1) call check(solve_info, 'Lyapunov solve')
  ! Recover the Gramian for the positive RHS by linearity in the RHS.
  y = -y
  call psb_barrier(ctxt)
  tsolve = psb_wtime() - t1
  call psb_amx(ctxt,tsolve)

  amatsize = a%sizeof()
  descsize = desc_a%sizeof()
  csize = c%sizeof()
  vsize = 0
  if (extended) then
    nblocks = extended_space%size
    do j = 1, nblocks
      vsize = vsize + extended_space%V(j)%sizeof()
    end do
    precsize = prec%sizeof(global=.true.)
    call prec%descr(info, iout = psb_out_unit)
    call check(info, 'describe preconditioner')
    call prec%print_detailed_sizeof(global = .true.)
  else
    nblocks = space%size
    do j = 1, nblocks
      vsize = vsize + space%V(j)%sizeof()
    end do
  end if
  ysize = 0
  if (allocated(y)) ysize = size(y,kind=psb_epk_) * (storage_size(y,kind=psb_epk_)/8)
  ntasks = nth
  call psb_sum(ctxt,amatsize)
  call psb_sum(ctxt,descsize)
  call psb_sum(ctxt,csize)
  call psb_sum(ctxt,vsize)
  call psb_sum(ctxt,ysize)
  call psb_sum(ctxt,ntasks)

  if (iam == psb_root_) then
    write(psb_out_unit,'()')
    write(psb_out_unit,'("Number of processes             : ",i12)') np
    write(psb_out_unit,'("Number of threads on root       : ",i12)') nth
    write(psb_out_unit,'("Total number of tasks           : ",i12)') ntasks
    write(psb_out_unit,'("Matrix size                     : ",i12)') n
    write(psb_out_unit,'("Overall matrix creation time    : ",es12.5)') tcreate
    if (extended) then
      write(psb_out_unit,'("Preconditioner                  : ",a)') trim(p_choice%descr)
      write(psb_out_unit,'("Number of levels in hierarchy   : ",i12)') prec%get_nlevs()
      write(psb_out_unit,'("Time to build hierarchy         : ",es12.5)') thier
      write(psb_out_unit,'("Time to build smoothers         : ",es12.5)') tsmth
      write(psb_out_unit,'("Total preconditioner setup time : ",es12.5)') thier + tsmth
    end if
    write(psb_out_unit,'("Time to solve Lyapunov equation  : ",es12.5)') tsolve
    if (extended) then
      if (iter > 0) write(psb_out_unit,'("Time per block pair step        : ",es12.5)') tsolve/iter
      write(psb_out_unit,'("Number of block pair steps      : ",i12)') iter
    else
      if (iter > 0) write(psb_out_unit,'("Time per block iteration        : ",es12.5)') tsolve/iter
      write(psb_out_unit,'("Number of block iterations      : ",i12)') iter
    end if
    write(psb_out_unit,'("Basis dimension                 : ",i12)') int(nblocks,psb_lpk_)*rhs_rank
    write(psb_out_unit,'("Convergence indicator on exit   : ",es12.5)') residual
    write(psb_out_unit,'("Info on exit                    : ",i12)') solve_info
    write(psb_out_unit,'("Total memory for          A (B)  : ",i12)') amatsize
    if (extended) write(psb_out_unit,'("Total memory for       PREC (B)  : ",i12)') precsize
    write(psb_out_unit,'("Total memory for     DESC_A (B)  : ",i12)') descsize
    write(psb_out_unit,'("Total memory for          C (B)  : ",i12)') csize
    write(psb_out_unit,'("Total memory for    basis V (B)  : ",i12)') vsize
    write(psb_out_unit,'("Total memory for  reduced Y (B)  : ",i12)') ysize
    write(psb_out_unit,'("Storage format for            A  : ",a)') a%get_fmt()
    write(psb_out_unit,'("Storage format for       DESC_A  : ",a)') desc_a%get_fmt()
    if (solve_info == -1) write(psb_out_unit,'(a)') 'The requested tolerance was not reached.'
  end if

  if (extended) then
    call extended_space%free(info)
    call check(info, 'free extended Krylov space')
    call prec%deallocate_wrk(info)
    call check(info, 'free workspace for preconditioner')
    call prec%free(info)
    call check(info, 'free preconditioner')
  else
    call space%free(info)
    call check(info, 'free polynomial Krylov space')
  end if
  call psb_gefree(c, desc_a, info)
  call check(info, 'free RHS multivector')
  call psb_spfree(a, desc_a, info)
  call check(info, 'free sparse matrix')
  call psb_cdfree(desc_a, info)
  call check(info, 'free descriptor')
#if defined(PSB_HAVE_CUDA)
  call psb_cuda_exit()
#endif
  call psb_exit(ctxt)
  if (solve_info /= psb_success_) stop 1

contains

  ! Read the control file on the root and broadcast the parameters.
  subroutine get_parms(ctxt, afmt, idim, solve, prec)
    implicit none
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_)   :: idim
    character(len=*)    :: afmt
    type(solverdata)    :: solve
    type(precdata)      :: prec

    integer(psb_ipk_)   :: iam, np, inp_unit, j
    character(len=1024) :: filename

    call psb_info(ctxt, iam, np)

    if (iam == psb_root_) then
      if (command_argument_count() /= 1) then
        write(psb_err_unit, *) 'Usage: amg_slyapunov_block_sample ctrl-file '
        call psb_abort(ctxt)
        stop
      end if

      call get_command_argument(1, filename)

      inp_unit = 30
      open(inp_unit, file = filename, action = 'read', iostat = info)

      if (info /= psb_success_) then
        write(psb_err_unit, *) 'Could not open file ', filename, ' for input'
        call psb_abort(ctxt)
        stop
      end if

      write(psb_err_unit, *) 'Opened file ', trim(filename), ' for input'

      ! Read input data
      call read_data(afmt, inp_unit)              ! matrix storage format
      call read_data(d, inp_unit)                 ! spatial dimension
      if (d /= 2 .and. d /= 3) call check(psb_err_invalid_input_, 'd must be 2 or 3')
      call read_data(idim, inp_unit)              ! interior points per axis
      call read_data(length, inp_unit)            ! domain length
      call read_data(nu, inp_unit)                ! diffusivity
      call read_data(velocity(1:d), inp_unit)     ! advection velocity
      call read_data(alpha, inp_unit)             ! reaction coefficient
      call read_data(rhs, inp_unit)               ! sensor type
      call read_data(rhs_rank, inp_unit)          ! number of RHS columns
      if (rhs_rank < 2) call check(psb_err_invalid_input_, 'RHS rank must be at least two')
      if (rhs_rank > huge(0_psb_mpk_)/rhs_rank) &
        call check(psb_err_invalid_mvect_size_, 'RHS rank exceeds the QR message size limit')
    end if

    call psb_bcast(ctxt, rhs_rank)
    allocate(center(3,rhs_rank), sigma(rhs_rank), node(3,rhs_rank), weight(rhs_rank), stat=info)
    if (info /= psb_success_) call check(psb_err_alloc_dealloc_, 'allocate RHS parameters')
    center = 0
    sigma = 0
    node = 0

    if (iam == psb_root_) then
      select case (psb_toupper(rhs))
      case ('GAUSSIAN')
        do j = 1, rhs_rank
          call read_data(center(1:d,j), inp_unit) ! sensor center
          call read_data(sigma(j), inp_unit)      ! Gaussian width
        end do
      case ('NODE','SINE')
        do j = 1, rhs_rank
          call read_data(node(1:d,j), inp_unit)   ! interior node or mode indices
        end do
      case default
        call check(psb_err_invalid_input_, 'RHS type must be GAUSSIAN, NODE or SINE')
      end select
      call read_data(weight, inp_unit)            ! one positive weight per column

      ! Lyapunov projection
      call read_data(maxit, inp_unit)             ! maximum outer iterations
      call read_data(tol, inp_unit)               ! relative residual tolerance
      call read_data(trace, inp_unit)             ! outer tracing
      call read_data(equation, inp_unit)          ! PRIMAL or DUAL
      call read_data(basis, inp_unit)             ! POLYNOMIAL or EXTENDED

      ! Keep the full pdegen solver record. The extended space takes the
      ! method, iteration limit, restart and tolerance for the inner solves.
      ! Krylov solver data
      call read_data(solve%kmethd, inp_unit)      ! Krylov solver
      call read_data(solve%istopc, inp_unit)      ! stopping criterion
      call read_data(solve%itmax, inp_unit)       ! max num iterations
      call read_data(solve%itrace, inp_unit)      ! tracing
      call read_data(solve%irst, inp_unit)        ! restart
      call read_data(solve%steps, inp_unit)       ! steps
      call read_data(solve%base_type, inp_unit)   ! base type
      call read_data(solve%eps, inp_unit)         ! tolerance

      ! preconditioner type
      call read_data(prec%descr, inp_unit)        ! verbose description of the prec
      call read_data(prec%ptype, inp_unit)        ! preconditioner type

      ! First smoother / 1-lev preconditioner
      call read_data(prec%smther, inp_unit)       ! smoother type
      call read_data(prec%jsweeps, inp_unit)      ! (pre-)smoother / 1-lev prec sweeps
      call read_data(prec%degree, inp_unit)       ! (pre-)smoother / 1-lev prec sweeps
      call read_data(prec%pvariant, inp_unit)     !
      call read_data(prec%prhovariant, inp_unit)  ! how to estimate rho(M^{-1}A)
      call read_data(prec%prhovalue, inp_unit)    ! if previous is set value, we set it from this one
      call read_data(prec%novr, inp_unit)         ! number of overlap layers
      call read_data(prec%restr, inp_unit)        ! restriction  over application of AS
      call read_data(prec%prol, inp_unit)         ! prolongation over application of AS
      call read_data(prec%solve, inp_unit)        ! local subsolver
      call read_data(prec%ssweeps, inp_unit)      ! inner solver sweeps
      call read_data(prec%variant, inp_unit)      ! AINV variant
      call read_data(prec%fill, inp_unit)         ! fill-in for incomplete LU
      call read_data(prec%invfill, inp_unit)      ! Inverse fill-in for INVK
      call read_data(prec%thr, inp_unit)          ! threshold for ILUT

      ! Second smoother / AMG post-smoother (if NONE ignored in main)
      call read_data(prec%smther2, inp_unit)      ! smoother type
      call read_data(prec%jsweeps2, inp_unit)     ! (post-)smoother sweeps
      call read_data(prec%degree2, inp_unit)      ! (post-)smoother sweeps
      call read_data(prec%pvariant2, inp_unit)    ! Polynomial variant
      call read_data(prec%prhovariant2, inp_unit) ! how to estimate rho(M^{-1}A)
      call read_data(prec%prhovalue2, inp_unit)   ! if previous is set value, we set it from this one
      call read_data(prec%novr2, inp_unit)        ! number of overlap layers
      call read_data(prec%restr2, inp_unit)       ! restriction  over application of AS
      call read_data(prec%prol2, inp_unit)        ! prolongation over application of AS
      call read_data(prec%solve2, inp_unit)       ! local subsolver
      call read_data(prec%ssweeps2, inp_unit)     ! inner solver sweeps
      call read_data(prec%variant2, inp_unit)     ! AINV variant
      call read_data(prec%fill2, inp_unit)        ! fill-in for incomplete LU
      call read_data(prec%invfill2, inp_unit)     ! Inverse fill-in for INVK
      call read_data(prec%thr2, inp_unit)         ! threshold for ILUT

      ! general AMG data
      call read_data(prec%mlcycle, inp_unit)      ! AMG cycle type
      call read_data(prec%outer_sweeps, inp_unit) ! number of 1lev/outer sweeps
      call read_data(prec%maxlevs, inp_unit)      ! max number of levels in AMG prec
      call read_data(prec%csize, inp_unit)        ! min size coarsest mat
      call read_data(prec%csizepp, inp_unit)      ! min size per process coarsest mat

      ! aggregation
      call read_data(prec%aggr_prol, inp_unit)    ! aggregation type
      call read_data(prec%par_aggr_alg, inp_unit) ! parallel aggregation alg
      call read_data(prec%aggr_type, inp_unit)    ! type of aggregation
      call read_data(prec%aggr_size, inp_unit)    ! Requested size of the aggregates for MATCHBOXP
      call read_data(prec%aggr_ord, inp_unit)     ! ordering for aggregation
      call read_data(prec%mncrratio, inp_unit)    ! minimum aggregation ratio
      call read_data(prec%aggr_filter, inp_unit)  ! filtering
      call read_data(prec%athres, inp_unit)       ! smoothed aggr thresh
      call read_data(prec%thrvsz, inp_unit)       ! size of aggr thresh vector
      if (prec%thrvsz > 0) then
        call psb_realloc(prec%thrvsz, prec%athresv, info)
        call read_data(prec%athresv, inp_unit)    ! aggr thresh vector
      else
        read(inp_unit, *)                         ! dummy read to skip a record
      end if

      ! coasest-level solver
      call read_data(prec%csolve, inp_unit)       ! coarsest-lev solver
      call read_data(prec%csbsolve, inp_unit)     ! coarsest-lev subsolver
      call read_data(prec%cmat, inp_unit)         ! coarsest mat layout
      call read_data(prec%cfill, inp_unit)        ! fill-in for incompl LU
      call read_data(prec%cthres, inp_unit)       ! Threshold for ILUT
      call read_data(prec%cjswp, inp_unit)        ! sweeps for GS/JAC subsolver

      ! Krylov method for coarsest level
      call read_data(prec%krm_method, inp_unit)   ! Krylov method for coarsest level
      call read_data(prec%krm_prec, inp_unit)     ! Preconditioner for coarsest level
      call read_data(prec%krm_subsolve, inp_unit) ! Subsolver for coarsest level
      call read_data(prec%krm_global, inp_unit)   ! Is the solver global or local? TRUE or FALSE
      call read_data(prec%krm_eps, inp_unit)      ! Stopping tolerance
      call read_data(prec%krm_irst, inp_unit)     ! Restart for Krylov method
      call read_data(prec%krm_istop, inp_unit)    ! Stopping criterion
      call read_data(prec%krm_itmax, inp_unit)    ! Maximum number of iterations
      call read_data(prec%krm_itrace, inp_unit)   ! Trace of the lower Krylov iterations
      call read_data(prec%krm_fillin, inp_unit)   ! Fill-in for incomplete LU factorization

      ! dump
      call read_data(prec%dump, inp_unit)         ! Dump on file?
      call read_data(prec%dlmin, inp_unit)        ! Minimum level to dump
      call read_data(prec%dlmax, inp_unit)        ! Maximum level to dump
      call read_data(prec%dump_ac, inp_unit)        ! Dump AC
      call read_data(prec%dump_rp, inp_unit)        ! Dump RP
      call read_data(prec%dump_tprol, inp_unit)     ! Dump TPROL
      call read_data(prec%dump_smoother, inp_unit)  ! Dump SMOOTHER
      call read_data(prec%dump_solver, inp_unit)    ! Dump SOLVER
      call read_data(prec%dump_global_num, inp_unit)! Global numering ?

      if (inp_unit /= psb_inp_unit) close(inp_unit)
    end if

    call psb_bcast(ctxt, afmt)
    call psb_bcast(ctxt, d)
    call psb_bcast(ctxt, idim)
    call psb_bcast(ctxt, length)
    call psb_bcast(ctxt, nu)
    call psb_bcast(ctxt, velocity)
    call psb_bcast(ctxt, alpha)
    call psb_bcast(ctxt, rhs)
    call psb_bcast(ctxt, center)
    call psb_bcast(ctxt, sigma)
    call psb_bcast(ctxt, node)
    call psb_bcast(ctxt, weight)
    call psb_bcast(ctxt, maxit)
    call psb_bcast(ctxt, tol)
    call psb_bcast(ctxt, trace)
    call psb_bcast(ctxt, equation)
    call psb_bcast(ctxt, basis)

    call psb_bcast(ctxt, solve%kmethd)
    call psb_bcast(ctxt, solve%istopc)
    call psb_bcast(ctxt, solve%itmax)
    call psb_bcast(ctxt, solve%itrace)
    call psb_bcast(ctxt, solve%irst)
    call psb_bcast(ctxt, solve%steps)
    call psb_bcast(ctxt, solve%base_type)
    call psb_bcast(ctxt, solve%eps)

    call psb_bcast(ctxt, prec%descr)
    call psb_bcast(ctxt, prec%ptype)

    ! broadcast first (pre-)smoother / 1-lev prec data
    call psb_bcast(ctxt, prec%smther)
    call psb_bcast(ctxt, prec%jsweeps)
    call psb_bcast(ctxt, prec%degree)
    call psb_bcast(ctxt, prec%pvariant)
    call psb_bcast(ctxt, prec%prhovariant)
    call psb_bcast(ctxt, prec%prhovalue)
    call psb_bcast(ctxt, prec%novr)
    call psb_bcast(ctxt, prec%restr)
    call psb_bcast(ctxt, prec%prol)
    call psb_bcast(ctxt, prec%solve)
    call psb_bcast(ctxt, prec%ssweeps)
    call psb_bcast(ctxt, prec%variant)
    call psb_bcast(ctxt, prec%fill)
    call psb_bcast(ctxt, prec%invfill)
    call psb_bcast(ctxt, prec%thr)

    ! broadcast second (post-)smoother
    call psb_bcast(ctxt, prec%smther2)
    call psb_bcast(ctxt, prec%jsweeps2)
    call psb_bcast(ctxt, prec%degree2)
    call psb_bcast(ctxt, prec%pvariant2)
    call psb_bcast(ctxt, prec%prhovariant2)
    call psb_bcast(ctxt, prec%prhovalue2)
    call psb_bcast(ctxt, prec%novr2)
    call psb_bcast(ctxt, prec%restr2)
    call psb_bcast(ctxt, prec%prol2)
    call psb_bcast(ctxt, prec%solve2)
    call psb_bcast(ctxt, prec%ssweeps2)
    call psb_bcast(ctxt, prec%variant2)
    call psb_bcast(ctxt, prec%fill2)
    call psb_bcast(ctxt, prec%invfill2)
    call psb_bcast(ctxt, prec%thr2)

    ! broadcast AMG parameters
    call psb_bcast(ctxt, prec%mlcycle)
    call psb_bcast(ctxt, prec%outer_sweeps)
    call psb_bcast(ctxt, prec%maxlevs)
    call psb_bcast(ctxt, prec%csize)
    call psb_bcast(ctxt, prec%csizepp)

    call psb_bcast(ctxt, prec%aggr_prol)
    call psb_bcast(ctxt, prec%par_aggr_alg)
    call psb_bcast(ctxt, prec%aggr_type)
    call psb_bcast(ctxt, prec%aggr_size)
    call psb_bcast(ctxt, prec%aggr_ord)
    call psb_bcast(ctxt, prec%aggr_filter)
    call psb_bcast(ctxt, prec%mncrratio)
    call psb_bcast(ctxt, prec%thrvsz)
    if (prec%thrvsz > 0) then
      if (iam /= psb_root_) call psb_realloc(prec%thrvsz, prec%athresv, info)
      call psb_bcast(ctxt, prec%athresv)
    end if
    call psb_bcast(ctxt, prec%athres)

    call psb_bcast(ctxt, prec%cmat)
    call psb_bcast(ctxt, prec%csolve)
    call psb_bcast(ctxt, prec%csbsolve)
    call psb_bcast(ctxt, prec%cfill)
    call psb_bcast(ctxt, prec%cthres)
    call psb_bcast(ctxt, prec%cjswp)

    ! Krylov method for coarsest level (broadcast)
    call psb_bcast(ctxt, prec%krm_method)
    call psb_bcast(ctxt, prec%krm_prec)
    call psb_bcast(ctxt, prec%krm_subsolve)
    call psb_bcast(ctxt, prec%krm_global)
    call psb_bcast(ctxt, prec%krm_eps)
    call psb_bcast(ctxt, prec%krm_irst)
    call psb_bcast(ctxt, prec%krm_istop)
    call psb_bcast(ctxt, prec%krm_itmax)
    call psb_bcast(ctxt, prec%krm_itrace)
    call psb_bcast(ctxt, prec%krm_fillin)

    ! dump
    call psb_bcast(ctxt, prec%dump)
    call psb_bcast(ctxt, prec%dlmin)
    call psb_bcast(ctxt, prec%dlmax)
    call psb_bcast(ctxt, prec%dump_ac)
    call psb_bcast(ctxt, prec%dump_rp)
    call psb_bcast(ctxt, prec%dump_tprol)
    call psb_bcast(ctxt, prec%dump_smoother)
    call psb_bcast(ctxt, prec%dump_solver)
    call psb_bcast(ctxt, prec%dump_global_num)
  end subroutine get_parms

  subroutine assemble()
    integer(psb_lpk_), allocatable :: rows(:)
    integer(psb_ipk_), allocatable :: bounds(:)
    integer(psb_lpk_) :: row(7), col(7), p, local_size
    integer(psb_ipk_) :: nlocal, entry, axis, grid(3), r, status
    integer(psb_ipk_) :: lower(3), upper(3), i, j, k
    integer(psb_mpk_) :: dims(3), coords(3), dims_info
    real(psb_spk_) :: value(7)
    real(psb_spk_), allocatable :: sensor(:,:)
    real(psb_spk_) :: offset(3)
    real(psb_spk_), allocatable :: weight_root(:)

    ! Split the spatial grid as in pdegen. In 2D leave the third axis inactive.
    dims = 1
#if !defined(PSB_SERIAL_MPI)
    dims(1:d) = 0
    call mpi_dims_create(np, int(d,psb_mpk_), dims(1:d), dims_info)
    call check(int(dims_info,psb_ipk_), 'create MPI process grid')
#endif
    if (np == 1 .or. any(dims(1:d) > m)) then
      ! Keep a balanced row distribution when the process grid is too wide.
      local_size = n/np
      if (iam < mod(n,int(np,psb_lpk_))) local_size = local_size+1
      if (local_size > huge(nlocal)/(2*d+1)) &
        call check(psb_err_invalid_input_, 'local stencil exceeds the local index range')
      nlocal = int(local_size,psb_ipk_)
      call psb_cdall(ctxt,desc_a,status,nl=nlocal)
    else
      call idx2ijk(coords, iam, dims, base=0_psb_mpk_)
      allocate(bounds(0:maxval(dims)), stat=status)
      if (status /= 0) call check(psb_err_alloc_dealloc_, 'allocate axis bounds')
      lower = 1
      upper = 1
      do axis = 1, d
        call dist1Didx(bounds(0:dims(axis)), m, int(dims(axis),psb_ipk_))
        lower(axis) = bounds(coords(axis))
        upper(axis) = bounds(coords(axis)+1)-1
      end do
      local_size = product(int(upper-lower+1,psb_lpk_))
      if (local_size > huge(nlocal)/(2*d+1)) &
        call check(psb_err_invalid_input_, 'local stencil exceeds the local index range')
      nlocal = int(local_size,psb_ipk_)
      allocate(rows(nlocal), stat=status)
      if (status /= 0) call check(psb_err_alloc_dealloc_, 'allocate local row indices')
      r = 0
      do k = lower(3), upper(3)
        do j = lower(2), upper(2)
          do i = lower(1), upper(1)
            r = r+1
            rows(r) = i+int(j-1,psb_lpk_)*m+int(k-1,psb_lpk_)*m*m
          end do
        end do
      end do
      call psb_cdall(ctxt,desc_a,status,vl=rows)
    end if
    call check(status, 'allocate descriptor')
    rows = desc_a%get_global_indices()
    call psb_spall(a,desc_a,status,nnz=(2*d+1)*nlocal)
    call check(status, 'allocate sparse matrix')
    do r = 1, size(rows,kind=psb_ipk_)
      p = rows(r)
      grid = grid_coordinates(p)
      row = p
      entry = 1
      col(entry) = p
      value(entry) = sum(diag(1:d)) + alpha
      do axis = 1, d
        ! Skip neighbors on the homogeneous Dirichlet boundary.
        if (grid(axis) > 1) then
          entry = entry+1
          col(entry) = p-stride(axis)
          value(entry) = sub(axis)
        end if
        if (grid(axis) < m) then
          entry = entry+1
          col(entry) = p+stride(axis)
          value(entry) = sup(axis)
        end if
      end do
      call psb_spins(entry,row,col,value,a,desc_a,status)
      call check(status, 'insert stencil row')
    end do
    call psb_cdasb(desc_a,status,mold=imold)
    call check(status, 'assemble descriptor')
    call psb_spasb(a,desc_a,status,mold=amold)
    call check(status, 'assemble sparse matrix')

    allocate(sensor(desc_a%get_local_cols(),rhs_rank), weight_root(rhs_rank), stat=status)
    if (status /= 0) call check(psb_err_alloc_dealloc_, 'allocate local RHS entries')
    sensor = szero
    ! Fold the weights into the RHS factor as C*sqrt(W).
    weight_root = sqrt(weight)
    do r = 1, size(rows,kind=psb_ipk_)
      grid = grid_coordinates(rows(r))
      if (rhs == 'SINE') offset(1:d) = pi*real(grid(1:d),kind=psb_spk_)/(real(m,kind=psb_spk_) + 1)
      do j = 1, rhs_rank
        select case (rhs)
        case ('GAUSSIAN')
          offset(1:d) = (real(grid(1:d),kind=psb_spk_)*h-center(1:d,j))/sigma(j)
          sensor(r,j) = exp(-sum(offset(1:d)**2))
        case ('NODE')
          if (all(grid(1:d) == node(1:d,j))) sensor(r,j) = sone
        case ('SINE')
          sensor(r,j) = product(sin(offset(1:d)*real(node(1:d,j),kind=psb_spk_)))
        end select
      end do
      sensor(r,:) = sensor(r,:)*weight_root
    end do
    call c%bld(sensor,mold=mvmold)
    call c%set_asb()
    call check(merge(psb_success_,psb_err_invalid_mvect_state_,c%is_asb()), 'assemble RHS multivector')
    call psb_halo(c,desc_a,status)
    call check(status, 'fill RHS halo entries')
  end subroutine assemble

  function grid_coordinates(p) result(grid)
    integer(psb_lpk_), intent(in) :: p
    integer(psb_ipk_) :: grid(3)

    grid = 1
    grid(1:d) = int(mod((p-1)/stride(1:d),int(m,psb_lpk_)),psb_ipk_) + 1
  end function grid_coordinates

  subroutine check(status,operation)
    integer(psb_ipk_), intent(in) :: status
    character(*), intent(in) :: operation
    if (status == psb_success_) return
    write(psb_err_unit,'(a,i0,3a,i0)') 'Rank ', iam, ': ', operation, ' failed with status ', status
    call psb_abort(ctxt)
    stop 1
  end subroutine check
end program amg_slyapunov_block_sample
