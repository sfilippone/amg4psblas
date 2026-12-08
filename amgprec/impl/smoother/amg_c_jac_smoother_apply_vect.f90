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
!        Daniela di Serafino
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
subroutine amg_c_jac_smoother_apply_vect(alpha, sm, x, beta, y, desc_data, trans, &
     & sweeps, work, wv, info, init, initu)
  use psb_base_mod
  use amg_c_diag_solver
  use psb_base_linsolve_conv_mod, only : log_conv
  use amg_c_jac_smoother, amg_protect_name => amg_c_jac_smoother_apply_vect
  implicit none
  complex(psb_spk_), intent(in)                    :: alpha, beta
  class(amg_c_jac_smoother_type), intent(inout) :: sm
  type(psb_c_vect_type), intent(inout)          :: x, y
  type(psb_desc_type), intent(in)               :: desc_data
  character(len=1), intent(in)                  :: trans
  integer(psb_ipk_), intent(in)                 :: sweeps
  complex(psb_spk_), target, intent(inout)         :: work(:)
  type(psb_c_vect_type), intent(inout)          :: wv(:)
  integer(psb_ipk_), intent(out)                :: info
  character, intent(in), optional                 :: init
  type(psb_c_vect_type), intent(inout), optional  :: initu
  
  ! Local variables
  integer(psb_ipk_)       :: n_row, n_col
  type(psb_c_vect_type)   :: tx, ty, r
  complex(psb_spk_), pointer :: aux(:)
  type(psb_ctxt_type)     :: ctxt
  integer(psb_ipk_)       :: np, me, i, err_act
  character               :: trans_, init_
  real(psb_dpk_)          :: res, resdenum
  logical                 :: sweeps_in_output
  character(len=20)       :: name = 'c_jac_smoother_apply_v'

  call psb_erractionsave(err_act)

  info = psb_success_
  ctxt = desc_data%get_context()
  call psb_info(ctxt, me, np)

  init_ = 'Z'
  if(present(init)) init_ = psb_toupper(init)

  trans_ = psb_toupper(trans)
  select case(trans_)
    case('N', 'T', 'C')
    case default
      call psb_errpush(psb_err_iarg_invalid_i_, name)
      goto 9999
  end select

  if(.not.allocated(sm%sv)) then
    info = 1121 !psb_err_invalid_mat_state_ ?
    call psb_errpush(info, name)
    goto 9999
  end if

  n_row = desc_data%get_local_rows()
  n_col = desc_data%get_local_cols()

  if(4*n_col <= size(work)) then
    aux => work(:)
  else
    allocate(aux(4*n_col), stat = info)
    if(info /= psb_success_) then
      info = psb_err_alloc_request_
      call psb_errpush(info, name, &
           & i_err = (/4*n_col, izero, izero, izero, izero/), &
           & a_err = 'complex(psb_spk_)')
      goto 9999
    end if
  endif

  if(sm%checkres) then
    call psb_geall(r, desc_data, info)
    call psb_geasb(r, desc_data, info)
    resdenum = psb_genrm2(x, desc_data, info)
  end if

  if((.not. sm%sv%is_iterative()) .and. ((sweeps == 1) .or. (sm%nd_nnz_tot == 0))) then
    ! If .not. sv%is_iterative, there's no need to pass init
    call sm%sv%apply(alpha, x, beta, y, desc_data, trans_, aux, wv, info)

    if(info /= psb_success_) then
      call psb_errpush(psb_err_internal_error_, name, a_err = 'Error in sub_aply Jacobi Sweeps = 1')
      goto 9999
    endif

  else if(sweeps >= 0) then
    select type (smsv => sm%sv)
      class is (amg_c_diag_solver_type)
        !
        ! This means we are dealing with a pure Jacobi smoother/solver.
        !
        ! With a zero initial guess, ALPHA = 1 and BETA = 0 the sweeps work
        ! in Y itself, so there is no copy of the result into Y at the end.
        ! Y must have the halo entries for the products with the matrix.
        sweeps_in_output = (init_ == 'Z') .and. (alpha == cone) .and. (beta == czero) &
             & .and. (.not. sm%checkres) .and. same_type_as(x%v, y%v) &
             & .and. same_type_as(y%v, wv(1)%v) .and. (y%get_nrows() >= n_col)
        if(sweeps_in_output) then
          call sm%sv%apply(cone, x, czero, y, desc_data, trans_, aux, wv(3:), info, init = 'Z')
          do i = 1, sweeps-1
            if(info /= psb_success_) exit
            ! WV(1) = -A*Y(j), then Y += D^(-1)*(X + WV(1)) in one pass
            call psb_spmm(-cone, sm%pa, y, czero, wv(1), desc_data, info, work = aux, trans = trans_)
            if(info /= psb_success_) exit
            call y%add_scaled_sum(n_row, smsv%dv, x, wv(1), info)
          end do
          if(info /= psb_success_) then
            info = psb_err_internal_error_
            call psb_errpush(info, name, a_err = 'subsolve with Jacobi sweeps in the output')
            goto 9999
          end if
        else
          associate(tx => wv(1), ty => wv(2))
            select case (init_)
              case('Z')
                call sm%sv%apply(cone, x, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Z')

              case('Y')
                call psb_geaxpby(cone, x, czero, tx, desc_data, info)
                call psb_geaxpby(cone, y, czero, ty, desc_data, info)
                call psb_spmm(-cone, sm%pa, ty, cone, tx, desc_data, info, work = aux, trans = trans_)
                call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')

              case('U')
                if(.not.present(initu)) then
                  call psb_errpush(psb_err_internal_error_, name, a_err = 'missing initu to smoother_apply')
                  goto 9999
                end if
                call psb_geaxpby(cone, x, czero, tx, desc_data, info)
                call psb_geaxpby(cone, initu, czero, ty, desc_data, info)
                call psb_spmm(-cone, sm%pa, ty, cone, tx, desc_data, info, work = aux, trans = trans_)
                call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')

              case default
                call psb_errpush(psb_err_internal_error_, name, a_err = 'wrong init to smoother_apply')
                goto 9999
            end select

            do i = 1, sweeps-1
              !
              ! Compute Y(j+1) =  Y(j)+ D^(-1)*(X-A*Y(j)), 
              !  where is the diagonal and  A the matrix.
              !
              if(same_type_as(x%v, ty%v)) then
                ! TX = -A*Y(j) (no copy of X into TX), then Y += D^(-1)*(X + TX)
                ! in one pass (DV holds D^(-1))
                call psb_spmm(-cone, sm%pa, ty, czero, tx, desc_data, info, work = aux, trans = trans_)
                if(info /= psb_success_) exit
                call ty%add_scaled_sum(n_row, smsv%dv, x, tx, info)
                if(info /= psb_success_) exit
              else
                ! X has a different storage (e.g. host X with device work vectors)
                call psb_geaxpby(cone, x, czero, tx, desc_data, info)
                call psb_spmm(-cone, sm%pa, ty, cone, tx, desc_data, info, work = aux, trans = trans_)
                if(info /= psb_success_) exit
                call sm%sv%apply(cone, tx, cone, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')
                if(info /= psb_success_) exit
              end if

              if(sm%checkres .and. (mod(i, sm%checkiter) == 0)) then
                call psb_geaxpby(cone, x, czero, r, desc_data, info)
                call psb_spmm(-cone, sm%pa, ty, cone, r, desc_data, info)
                res = psb_genrm2(r, desc_data, info)

                if(sm%printres) call log_conv("BJAC", me, i, sm%printiter, res, resdenum, sm%tol)

                if(res < sm%tol*resdenum) then
                  if(sm%printres .and. (mod(sm%printiter, sm%checkiter) /= 0)) &
                        & call log_conv("BJAC", me, i, ione, res, resdenum, sm%tol)
                  exit
                end if
              end if
            end do

            if(info == psb_success_) call psb_geaxpby(alpha, ty, beta, y, desc_data, info)

            if(info /= psb_success_) then
              info=psb_err_internal_error_
              call psb_errpush(info, name, a_err = 'subsolve with Jacobi sweeps > 1')
              goto 9999
            end if
          end associate
        end if

      class default
        !
        ! Apply multiple sweeps of a block-Jacobi solver
        ! to compute an approximate solution of a linear system.
        !
        if(size(wv) < 2) then
          info = psb_err_internal_error_
          call psb_errpush(info, name, a_err = 'invalid wv size in smoother_apply')
          goto 9999
        end if

        associate(tx => wv(1), ty => wv(2))
          !
          !  Unroll the first iteration and fold it inside SELECT CASE
          !  this will save one AXPBY and one SPMM when INIT=Z, and will be
          !  significant when sweeps=1 (a common case)
          !
          select case (init_)
            case('Z')
              call sm%sv%apply(cone, x, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Z')

            case('Y')
              call psb_geaxpby(cone, x, czero, tx, desc_data, info)
              call psb_geaxpby(cone, y, czero, ty, desc_data, info)
              call psb_spmm(-cone, sm%nd, ty, cone, tx, desc_data, info, work = aux, trans = trans_)
              call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')

            case('U')
              if(.not.present(initu)) then
                call psb_errpush(psb_err_internal_error_, name, a_err = 'missing initu to smoother_apply')
                goto 9999
              end if
              call psb_geaxpby(cone, x, czero, tx, desc_data, info)
              call psb_geaxpby(cone, initu, czero, ty, desc_data, info)
              call psb_spmm(-cone, sm%nd, ty, cone, tx, desc_data, info, work = aux, trans = trans_)
              call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')

            case default
              call psb_errpush(psb_err_internal_error_, name, a_err = 'wrong init to smoother_apply')
              goto 9999
          end select

          do i = 1, sweeps-1
            !
            ! Compute Y(j+1) = D^(-1)*(X - ND*Y(j)), where D and ND are the
            ! block diagonal part and the remaining part of the local matrix
            ! and Y(j) is the approximate solution at sweep j.
            !
            call psb_geaxpby(cone, x, czero, tx, desc_data, info)
            call psb_spmm(-cone, sm%nd, ty, cone, tx, desc_data, info, work = aux, trans = trans_)

            if(info /= psb_success_) exit

            call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')

            if(info /= psb_success_) exit

            if(sm%checkres .and. (mod(i, sm%checkiter) == 0)) then
              call psb_geaxpby(cone, x, czero, r, r, desc_data, info)
              call psb_spmm(-cone, sm%pa, ty, cone, r, desc_data, info)
              res = psb_genrm2(r, desc_data, info)

              if(sm%printres) call log_conv("BJAC", me, i, sm%printiter, res, resdenum, sm%tol)

              if(res < (sm%tol * resdenum)) then
                if((sm%printres) .and. (mod(sm%printiter, sm%checkiter) /= 0)) &
                  & call log_conv("BJAC", me, i, ione, res, resdenum, sm%tol)
                exit
              end if
            end if
          end do

          if(info == psb_success_) call psb_geaxpby(alpha, ty, beta, y, desc_data, info)

          if(info /= psb_success_) then
            info = psb_err_internal_error_
            call psb_errpush(info, name, a_err = 'subsolve with Jacobi sweeps > 1')
            goto 9999
          end if
        end associate
    end select
  else
    info = psb_err_iarg_neg_
    call psb_errpush(info, name, i_err = (/itwo, sweeps, izero, izero, izero/))
    goto 9999
  endif

  if(4*n_col > size(work)) deallocate(aux)

  if(sm%checkres) call psb_gefree(r, desc_data, info)

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(err_act)
  return
end subroutine amg_c_jac_smoother_apply_vect

subroutine amg_c_jac_smoother_apply_vect_mvect(alpha, sm, x, beta, y, idx_y, &
              & desc_data, trans, sweeps, work, wv, info, init, initu)
  use psb_base_mod
  use amg_c_diag_solver
  use psb_base_linsolve_conv_mod, only : log_conv
  use amg_c_jac_smoother, amg_protect_name => amg_c_jac_smoother_apply_vect_mvect
  implicit none 
  complex(psb_spk_), intent(in)                    :: alpha, beta
  class(amg_c_jac_smoother_type), intent(inout) :: sm
  type(psb_c_vect_type), intent(inout)          :: x
  type(psb_c_multivect_type), intent(inout)     :: y
  integer(psb_ipk_), intent(in)                 :: idx_y
  type(psb_desc_type), intent(in)               :: desc_data
  character(len=1), intent(in)                  :: trans
  integer(psb_ipk_), intent(in)                 :: sweeps
  complex(psb_spk_), target, intent(inout)         :: work(:)
  type(psb_c_vect_type), intent(inout)          :: wv(:)
  integer(psb_ipk_), intent(out)                :: info
  character, intent(in), optional                 :: init
  type(psb_c_vect_type), intent(inout), optional  :: initu
  
  ! Local variables
  integer(psb_ipk_)       :: n_row, n_col
  type(psb_c_vect_type)   :: tx, ty, r
  complex(psb_spk_), pointer :: aux(:)
  type(psb_ctxt_type)     :: ctxt
  integer(psb_ipk_)       :: np, me, i, err_act
  character               :: trans_, init_
  real(psb_dpk_)          :: res, resdenum
  character(len=20)       :: name = 'c_jac_smoother_apply_v_mv'

  call psb_erractionsave(err_act)

  info = psb_success_
  ctxt = desc_data%get_context()
  call psb_info(ctxt, me, np)

  init_ = 'Z'
  if(present(init)) init_ = psb_toupper(init)

  trans_ = psb_toupper(trans)
  select case(trans_)
    case('N', 'T', 'C')
    case default
      call psb_errpush(psb_err_iarg_invalid_i_, name)
      goto 9999
  end select

  if(.not.allocated(sm%sv)) then
    info = 1121 !psb_err_invalid_mat_state_ ?
    call psb_errpush(info, name)
    goto 9999
  end if

  n_row = desc_data%get_local_rows()
  n_col = desc_data%get_local_cols()

  if(4*n_col <= size(work)) then
    aux => work(:)
  else
    allocate(aux(4*n_col), stat = info)
    if(info /= psb_success_) then
      info = psb_err_alloc_request_
      call psb_errpush(info, name, &
           & i_err = (/4*n_col, izero, izero, izero, izero/), &
           & a_err = 'complex(psb_spk_)')
      goto 9999
    end if
  endif

  if(sm%checkres) then
    call psb_geall(r, desc_data, info)
    call psb_geasb(r, desc_data, info)
    resdenum = psb_genrm2(x, desc_data, info)
  end if

  if((.not. sm%sv%is_iterative()) .and. ((sweeps == 1) .or. (sm%nd_nnz_tot == 0))) then
    ! If .not. sv%is_iterative, there's no need to pass init
    call sm%sv%apply(alpha, x, beta, y, idx_y, desc_data, trans_, aux, wv, info)

    if(info /= psb_success_) then
      call psb_errpush(psb_err_internal_error_, name, a_err = 'Error in sub_aply Jacobi Sweeps = 1')
      goto 9999
    endif

  else if(sweeps >= 0) then
    select type (smsv => sm%sv)
      class is (amg_c_diag_solver_type)
        !
        ! This means we are dealing with a pure Jacobi smoother/solver.
        !
        associate(tx => wv(1), ty => wv(2))
          select case (init_)
            case('Z')
              call sm%sv%apply(cone, x, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Z')

            case('Y')
              call psb_geaxpby(cone, x, czero, tx, desc_data, info)
              call psb_geaxpby(cone, y, idx_y, czero, ty, desc_data, info)
              call psb_spmm(-cone, sm%pa, ty, cone, tx, desc_data, info, work = aux, trans = trans_)
              call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')

            case('U')
              if(.not.present(initu)) then
                call psb_errpush(psb_err_internal_error_, name, a_err = 'missing initu to smoother_apply')
                goto 9999
              end if
              call psb_geaxpby(cone, x, czero, tx, desc_data, info)
              call psb_geaxpby(cone, initu, czero, ty, desc_data, info)
              call psb_spmm(-cone, sm%pa, ty, cone, tx, desc_data, info, work = aux, trans = trans_)
              call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')

            case default
              call psb_errpush(psb_err_internal_error_, name, a_err = 'wrong init to smoother_apply')
              goto 9999
          end select

          do i = 1, sweeps-1
            !
            ! Compute Y(j+1) =  Y(j)+ D^(-1)*(X-A*Y(j)), 
            !  where is the diagonal and  A the matrix.
            !
            call psb_geaxpby(cone, x, czero, tx, desc_data, info)
            call psb_spmm(-cone, sm%pa, ty, cone, tx, desc_data, info, &
                            & work = aux, trans = trans_)
            if(info /= psb_success_) exit

            call sm%sv%apply(cone, tx, cone, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')
            if(info /= psb_success_) exit

            if(sm%checkres .and. (mod(i, sm%checkiter) == 0)) then
              call psb_geaxpby(cone, x, czero, r, desc_data, info)
              call psb_spmm(-cone, sm%pa, ty, cone, r, desc_data, info)
              res = psb_genrm2(r, desc_data, info)

              if(sm%printres) call log_conv("BJAC", me, i, sm%printiter, res, resdenum, sm%tol)

              if(res < (sm%tol * resdenum)) then
                if(sm%printres .and. (mod(sm%printiter, sm%checkiter) /= 0)) &
                      & call log_conv("BJAC", me, i, ione, res, resdenum, sm%tol)
                exit
              end if
            end if
          end do

          if(info == psb_success_) call psb_geaxpby(alpha, ty, beta, y, idx_y, desc_data, info)

          if(info /= psb_success_) then
            info = psb_err_internal_error_
            call psb_errpush(info, name, a_err = 'subsolve with Jacobi sweeps > 1')
            goto 9999
          end if
        end associate

      class default
        !
        ! Apply multiple sweeps of a block-Jacobi solver
        ! to compute an approximate solution of a linear system.
        !
        if(size(wv) < 2) then
          info = psb_err_internal_error_
          call psb_errpush(info, name, a_err = 'invalid wv size in smoother_apply')
          goto 9999
        end if

        associate(tx => wv(1), ty => wv(2))
          !
          !  Unroll the first iteration and fold it inside SELECT CASE
          !  this will save one AXPBY and one SPMM when INIT=Z, and will be
          !  significant when sweeps=1 (a common case)
          !
          select case (init_)
            case('Z')
              call sm%sv%apply(cone, x, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Z')

            case('Y')
              call psb_geaxpby(cone, x, czero, tx, desc_data, info)
              call psb_geaxpby(cone, y, idx_y, czero, ty, desc_data, info)
              call psb_spmm(-cone, sm%nd, ty, cone, tx, desc_data, info, work = aux, trans = trans_)
              call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')

            case('U')
              if(.not.present(initu)) then
                call psb_errpush(psb_err_internal_error_, name, a_err = 'missing initu to smoother_apply')
                goto 9999
              end if
              call psb_geaxpby(cone, x, czero, tx, desc_data, info)
              call psb_geaxpby(cone, initu, czero, ty, desc_data, info)
              call psb_spmm(-cone, sm%nd, ty, cone, tx, desc_data, info, work = aux, trans = trans_)
              call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')

            case default
              call psb_errpush(psb_err_internal_error_, name, a_err = 'wrong init to smoother_apply')
              goto 9999
          end select

          do i = 1, sweeps-1
            !
            ! Compute Y(j+1) = D^(-1)*(X - ND*Y(j)), where D and ND are the
            ! block diagonal part and the remaining part of the local matrix
            ! and Y(j) is the approximate solution at sweep j.
            !
            call psb_geaxpby(cone, x, czero, tx, desc_data, info)
            call psb_spmm(-cone, sm%nd, ty, cone, tx, desc_data, info, work = aux, trans = trans_)

            if(info /= psb_success_) exit

            call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')

            if(info /= psb_success_) exit

            if(sm%checkres .and. (mod(i, sm%checkiter) == 0)) then
              call psb_geaxpby(cone, x, czero, r, desc_data, info)    !TO CHECK: here can't use "separate" r for output
              call psb_spmm(-cone, sm%pa, ty, cone, r, desc_data, info)
              res = psb_genrm2(r, desc_data, info)

              if(sm%printres) call log_conv("BJAC", me, i, sm%printiter, res, resdenum, sm%tol)

              if(res < (sm%tol * resdenum)) then
                if((sm%printres) .and. (mod(sm%printiter, sm%checkiter) /= 0)) &
                  & call log_conv("BJAC", me, i, ione, res, resdenum, sm%tol)
                exit
              end if
            end if
          end do

          if(info == psb_success_) call psb_geaxpby(alpha, ty, beta, y, idx_y, desc_data, info)

          if(info /= psb_success_) then
            info = psb_err_internal_error_
            call psb_errpush(info, name, a_err = 'subsolve with Jacobi sweeps > 1')
            goto 9999
          end if
        end associate
    end select
  else
    info = psb_err_iarg_neg_
    call psb_errpush(info, name, i_err = (/itwo, sweeps, izero, izero, izero/))
    goto 9999
  endif

  if(4*n_col > size(work)) deallocate(aux)

  if(sm%checkres) call psb_gefree(r, desc_data, info)

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(err_act)
  return
end subroutine amg_c_jac_smoother_apply_vect_mvect

subroutine amg_c_jac_smoother_apply_mvect_vect(alpha, sm, x, idx_x, beta, y, &
              & desc_data, trans, sweeps, work, wv, info, init, initu)
  use psb_base_mod
  use amg_c_diag_solver
  use psb_base_linsolve_conv_mod, only : log_conv
  use amg_c_jac_smoother, amg_protect_name => amg_c_jac_smoother_apply_mvect_vect
  implicit none 
  complex(psb_spk_), intent(in)                    :: alpha, beta
  class(amg_c_jac_smoother_type), intent(inout) :: sm
  type(psb_c_multivect_type), intent(inout)     :: x
  integer(psb_ipk_), intent(in)                 :: idx_x
  type(psb_c_vect_type), intent(inout)          :: y
  type(psb_desc_type), intent(in)               :: desc_data
  character(len=1), intent(in)                  :: trans
  integer(psb_ipk_), intent(in)                 :: sweeps
  complex(psb_spk_), target, intent(inout)         :: work(:)
  type(psb_c_vect_type), intent(inout)          :: wv(:)
  integer(psb_ipk_), intent(out)                :: info
  character, intent(in), optional                 :: init
  type(psb_c_vect_type), intent(inout), optional  :: initu
  
  ! Local variables
  integer(psb_ipk_)       :: n_row, n_col
  type(psb_c_vect_type)   :: tx, ty, r
  complex(psb_spk_), pointer :: aux(:)
  type(psb_ctxt_type)     :: ctxt
  integer(psb_ipk_)       :: np, me, i, err_act
  character               :: trans_, init_
  real(psb_dpk_)          :: res, resdenum
  character(len=20)       :: name = 'c_jac_smoother_apply_mv_v'

  call psb_erractionsave(err_act)

  info = psb_success_
  ctxt = desc_data%get_context()
  call psb_info(ctxt, me, np)

  init_ = 'Z'
  if(present(init)) init_ = psb_toupper(init)

  trans_ = psb_toupper(trans)
  select case(trans_)
    case('N', 'T', 'C')
    case default
      call psb_errpush(psb_err_iarg_invalid_i_, name)
      goto 9999
  end select

  if(.not.allocated(sm%sv)) then
    info = 1121 !psb_err_invalid_mat_state_ ?
    call psb_errpush(info, name)
    goto 9999
  end if

  n_row = desc_data%get_local_rows()
  n_col = desc_data%get_local_cols()

  if(4*n_col <= size(work)) then
    aux => work(:)
  else
    allocate(aux(4*n_col), stat = info)
    if(info /= psb_success_) then
      info = psb_err_alloc_request_
      call psb_errpush(info, name, &
           & i_err = (/4*n_col, izero, izero, izero, izero/), &
           & a_err = 'complex(psb_spk_)')
      goto 9999
    end if
  endif

  if(sm%checkres) then
    call psb_geall(r, desc_data, info)
    call psb_geasb(r, desc_data, info)
    ! Need a copy because psb_genrm2 implementation for multivectors is missing.
    ! call psb_geaxpby(cone, x, idx_x, czero, tx, desc_data, info)
    resdenum = psb_genrm2(x, idx_x, desc_data, info)
  end if

  if((.not. sm%sv%is_iterative()) .and. ((sweeps == 1) .or. (sm%nd_nnz_tot == 0))) then
    ! If .not. sv%is_iterative, there's no need to pass init
    call sm%sv%apply(alpha, x, idx_x, beta, y, desc_data, trans_, aux, wv, info)

    if(info /= psb_success_) then
      call psb_errpush(psb_err_internal_error_, name, a_err = 'Error in sub_aply Jacobi Sweeps = 1')
      goto 9999
    endif

  else if(sweeps >= 0) then
    select type (smsv => sm%sv)
      class is (amg_c_diag_solver_type)
        !
        ! This means we are dealing with a pure Jacobi smoother/solver.
        !
        associate(tx => wv(1), ty => wv(2))
          select case (init_)
            case('Z')
              ! Need a copy because sv%apply implementation for multivectors does not support output on a vector.
              call psb_geaxpby(cone, x, idx_x, czero, tx, desc_data, info)
              call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Z')

            case('Y')
              call psb_geaxpby(cone, x, idx_x, czero, tx, desc_data, info)
              call psb_geaxpby(cone, y, czero, ty, desc_data, info)
              call psb_spmm(-cone, sm%pa, ty, cone, tx, desc_data, info, work = aux, trans = trans_)
              call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')

            case('U')
              if(.not.present(initu)) then
                call psb_errpush(psb_err_internal_error_, name, a_err = 'missing initu to smoother_apply')
                goto 9999
              end if
              call psb_geaxpby(cone, x, idx_x, czero, tx, desc_data, info)
              call psb_geaxpby(cone, initu, czero, ty, desc_data, info)
              call psb_spmm(-cone, sm%pa, ty, cone, tx, desc_data, info, work = aux, trans = trans_)
              call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')

            case default
              call psb_errpush(psb_err_internal_error_, name, a_err = 'wrong init to smoother_apply')
              goto 9999
          end select

          do i = 1, sweeps-1
            !
            ! Compute Y(j+1) =  Y(j)+ D^(-1)*(X-A*Y(j)), 
            !  where is the diagonal and  A the matrix.
            !
            call psb_geaxpby(cone, x, idx_x, czero, tx, desc_data, info)
            call psb_spmm(-cone, sm%pa, ty, cone, tx, desc_data, info, &
                            & work = aux, trans = trans_)
            if(info /= psb_success_) exit

            call sm%sv%apply(cone, tx, cone, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')
            if(info /= psb_success_) exit

            if(sm%checkres .and. (mod(i, sm%checkiter) == 0)) then
              call psb_geaxpby(cone, x, idx_x, czero, r, desc_data, info)
              call psb_spmm(-cone, sm%pa, ty, cone, r, desc_data, info)
              res = psb_genrm2(r, desc_data, info)

              if(sm%printres) call log_conv("BJAC", me, i, sm%printiter, res, resdenum, sm%tol)

              if(res < (sm%tol * resdenum)) then
                if(sm%printres .and. (mod(sm%printiter, sm%checkiter) /= 0)) &
                      & call log_conv("BJAC", me, i, ione, res, resdenum, sm%tol)
                exit
              end if
            end if
          end do

          if(info == psb_success_) call psb_geaxpby(alpha, ty, beta, y, desc_data, info)

          if(info /= psb_success_) then
            info = psb_err_internal_error_
            call psb_errpush(info, name, a_err = 'subsolve with Jacobi sweeps > 1')
            goto 9999
          end if
        end associate

      class default
        !
        ! Apply multiple sweeps of a block-Jacobi solver
        ! to compute an approximate solution of a linear system.
        !
        if(size(wv) < 2) then
          info = psb_err_internal_error_
          call psb_errpush(info, name, a_err = 'invalid wv size in smoother_apply')
          goto 9999
        end if

        associate(tx => wv(1), ty => wv(2))
          !
          !  Unroll the first iteration and fold it inside SELECT CASE
          !  this will save one AXPBY and one SPMM when INIT=Z, and will be
          !  significant when sweeps=1 (a common case)
          !
          select case (init_)
            case('Z')
              ! Need a copy because v%apply implementation for multivectors does not support output on a vector.
              call psb_geaxpby(cone, x, idx_x, czero, tx, desc_data, info)
              call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Z')

            case('Y')
              call psb_geaxpby(cone, x, idx_x, czero, tx, desc_data, info)
              call psb_geaxpby(cone, y, czero, ty, desc_data, info)
              call psb_spmm(-cone, sm%nd, ty, cone, tx, desc_data, info, work = aux, trans = trans_)
              call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')

            case('U')
              if(.not.present(initu)) then
                call psb_errpush(psb_err_internal_error_, name, a_err = 'missing initu to smoother_apply')
                goto 9999
              end if
              call psb_geaxpby(cone, x, idx_x, czero, tx, desc_data, info)
              call psb_geaxpby(cone, initu, czero, ty, desc_data, info)
              call psb_spmm(-cone, sm%nd, ty, cone, tx, desc_data, info, work = aux, trans = trans_)
              call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')

            case default
              call psb_errpush(psb_err_internal_error_, name, a_err = 'wrong init to smoother_apply')
              goto 9999
          end select

          do i = 1, sweeps-1
            !
            ! Compute Y(j+1) = D^(-1)*(X - ND*Y(j)), where D and ND are the
            ! block diagonal part and the remaining part of the local matrix
            ! and Y(j) is the approximate solution at sweep j.
            !
            call psb_geaxpby(cone, x, idx_x, czero, tx, desc_data, info)
            call psb_spmm(-cone, sm%nd, ty, cone, tx, desc_data, info, work = aux, trans = trans_)

            if(info /= psb_success_) exit

            call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')

            if(info /= psb_success_) exit

            if(sm%checkres .and. (mod(i, sm%checkiter) == 0)) then
              call psb_geaxpby(cone, x, idx_x, czero, r, desc_data, info)    !TO CHECK: here can't use "separate" r for output
              call psb_spmm(-cone, sm%pa, ty, cone, r, desc_data, info)
              res = psb_genrm2(r, desc_data, info)

              if(sm%printres) call log_conv("BJAC", me, i, sm%printiter, res, resdenum, sm%tol)

              if(res < (sm%tol * resdenum)) then
                if((sm%printres) .and. (mod(sm%printiter, sm%checkiter) /= 0)) &
                  & call log_conv("BJAC", me, i, ione, res, resdenum, sm%tol)
                exit
              end if
            end if
          end do

          if(info == psb_success_) call psb_geaxpby(alpha, ty, beta, y, desc_data, info)

          if(info /= psb_success_) then
            info = psb_err_internal_error_
            call psb_errpush(info, name, a_err = 'subsolve with Jacobi sweeps > 1')
            goto 9999
          end if
        end associate
    end select
  else
    info = psb_err_iarg_neg_
    call psb_errpush(info, name, i_err = (/itwo, sweeps, izero, izero, izero/))
    goto 9999
  endif

  if(4*n_col > size(work)) deallocate(aux)

  if(sm%checkres) call psb_gefree(r, desc_data, info)

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(err_act)
  return
end subroutine amg_c_jac_smoother_apply_mvect_vect

subroutine amg_c_jac_smoother_apply_mvect_col(alpha, sm, x, idx_x, beta, y, idx_y, &
              & desc_data, trans, sweeps, work, wv, info, init, initu)
  use psb_base_mod
  use amg_c_diag_solver
  use psb_base_linsolve_conv_mod, only : log_conv
  use amg_c_jac_smoother, amg_protect_name => amg_c_jac_smoother_apply_mvect_col
  implicit none 
  complex(psb_spk_), intent(in)                    :: alpha, beta
  class(amg_c_jac_smoother_type), intent(inout) :: sm
  type(psb_c_multivect_type), intent(inout)     :: x, y
  integer(psb_ipk_), intent(in)                 :: idx_x, idx_y
  type(psb_desc_type), intent(in)               :: desc_data
  character(len=1), intent(in)                  :: trans
  integer(psb_ipk_), intent(in)                 :: sweeps
  complex(psb_spk_), target, intent(inout)         :: work(:)
  type(psb_c_vect_type), intent(inout)          :: wv(:)
  integer(psb_ipk_), intent(out)                :: info
  character, intent(in), optional                 :: init
  type(psb_c_vect_type), intent(inout), optional  :: initu
  
  ! Local variables
  integer(psb_ipk_)       :: n_row, n_col
  type(psb_c_vect_type)   :: tx, ty, r
  complex(psb_spk_), pointer :: aux(:)
  type(psb_ctxt_type)     :: ctxt
  integer(psb_ipk_)       :: np, me, i, err_act
  character               :: trans_, init_
  real(psb_dpk_)          :: res, resdenum
  logical                 :: sweeps_in_output
  character(len=20)       :: name = 'c_jac_smoother_apply_mv_col'

  call psb_erractionsave(err_act)

  info = psb_success_
  ctxt = desc_data%get_context()
  call psb_info(ctxt, me, np)

  init_ = 'Z'
  if(present(init)) init_ = psb_toupper(init)

  trans_ = psb_toupper(trans)
  select case(trans_)
    case('N', 'T', 'C')
    case default
      call psb_errpush(psb_err_iarg_invalid_i_, name)
      goto 9999
  end select

  if(.not.allocated(sm%sv)) then
    info = 1121 !psb_err_invalid_mat_state_ ?
    call psb_errpush(info, name)
    goto 9999
  end if

  n_row = desc_data%get_local_rows()
  n_col = desc_data%get_local_cols()

  if(4*n_col <= size(work)) then
    aux => work(:)
  else
    allocate(aux(4*n_col), stat = info)
    if(info /= psb_success_) then
      info = psb_err_alloc_request_
      call psb_errpush(info, name, &
           & i_err = (/4*n_col, izero, izero, izero, izero/), &
           & a_err = 'complex(psb_spk_)')
      goto 9999
    end if
  endif

  if(sm%checkres) then
    call psb_geall(r, desc_data, info)
    call psb_geasb(r, desc_data, info)
    ! Need a copy because psb_genrm2 implementation for multivectors is missing.
    ! call psb_geaxpby(cone, x, idx_x, czero, tx, desc_data, info)
    resdenum = psb_genrm2(x, idx_x, desc_data, info)
  end if

  if((.not. sm%sv%is_iterative()) .and. ((sweeps == 1) .or. (sm%nd_nnz_tot == 0))) then
    ! If .not. sv%is_iterative, there's no need to pass init
    call sm%sv%apply(alpha, x, idx_x, beta, y, idx_y, desc_data, trans_, aux, wv, info)

    if(info /= psb_success_) then
      call psb_errpush(psb_err_internal_error_, name, a_err = 'Error in sub_aply Jacobi Sweeps = 1')
      goto 9999
    endif

  else if(sweeps >= 0) then
    select type (smsv => sm%sv)
      class is (amg_c_diag_solver_type)
        !
        ! This means we are dealing with a pure Jacobi smoother/solver.
        !
        ! With a zero initial guess, ALPHA = 1 and BETA = 0 the sweeps work
        ! in column IDX_Y of Y itself, reading column IDX_X of X in place, so
        ! there is no copy of X into a work vector and no copy of the result
        ! into Y. Y must have the halo entries for the products with the
        ! matrix. X and Y may be the same multivector, with IDX_X /= IDX_Y.
        sweeps_in_output = (init_ == 'Z') .and. (alpha == cone) .and. (beta == czero) &
             & .and. (.not. sm%checkres) .and. same_type_as(x%v, y%v) &
             & .and. (y%get_nrows() >= n_col)
        if(sweeps_in_output) then
          call sm%sv%apply(cone, x, idx_x, czero, y, idx_y, desc_data, trans_, aux, wv(3:), info, init = 'Z')
          do i = 1, sweeps-1
            if(info /= psb_success_) exit
            ! WV(1) = -A*Y(j), then Y += D^(-1)*(X + WV(1)) in one pass
            call psb_spmm(-cone, sm%pa, y, idx_y, czero, wv(1), desc_data, info, &
                            & work = aux, trans = trans_)
            if(info /= psb_success_) exit
            call y%add_scaled_sum(n_row, smsv%dv, x, idx_x, wv(1), idx_y, info)
          end do
          if(info /= psb_success_) then
            info = psb_err_internal_error_
            call psb_errpush(info, name, a_err = 'subsolve with Jacobi sweeps in the output')
            goto 9999
          end if
        else
          associate(tx => wv(1), ty => wv(2))
            select case (init_)
              case('Z')
                ! Need a copy because sv%apply implementation for multivectors does not support output on a vector.
                ! With a third work vector the copy of X is kept there for the sweeps below.
                if(size(wv) >= 3) then
                  call psb_geaxpby(cone, x, idx_x, czero, wv(3), desc_data, info)
                  call sm%sv%apply(cone, wv(3), czero, ty, desc_data, trans_, aux, wv(4:), info, init = 'Z')
                else
                  call psb_geaxpby(cone, x, idx_x, czero, tx, desc_data, info)
                  call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Z')
                end if

              case('Y')
                call psb_geaxpby(cone, x, idx_x, czero, tx, desc_data, info)
                call psb_geaxpby(cone, y, idx_y, czero, ty, desc_data, info)
                call psb_spmm(-cone, sm%pa, ty, cone, tx, desc_data, info, work = aux, trans = trans_)
                call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')
                if(size(wv) >= 3) call psb_geaxpby(cone, x, idx_x, czero, wv(3), desc_data, info)

              case('U')
                if(.not.present(initu)) then
                  call psb_errpush(psb_err_internal_error_, name, a_err = 'missing initu to smoother_apply')
                  goto 9999
                end if
                call psb_geaxpby(cone, x, idx_x, czero, tx, desc_data, info)
                call psb_geaxpby(cone, initu, czero, ty, desc_data, info)
                call psb_spmm(-cone, sm%pa, ty, cone, tx, desc_data, info, work = aux, trans = trans_)
                call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')
                if(size(wv) >= 3) call psb_geaxpby(cone, x, idx_x, czero, wv(3), desc_data, info)

              case default
                call psb_errpush(psb_err_internal_error_, name, a_err = 'wrong init to smoother_apply')
                goto 9999
            end select

            do i = 1, sweeps-1
              !
              ! Compute Y(j+1) =  Y(j)+ D^(-1)*(X-A*Y(j)), 
              !  where is the diagonal and  A the matrix.
              !
              if(size(wv) >= 3) then
                ! X is in WV(3). TX = -A*Y(j), then Y += D^(-1)*(X + TX) in one pass
                call psb_spmm(-cone, sm%pa, ty, czero, tx, desc_data, info, &
                                & work = aux, trans = trans_)
                if(info /= psb_success_) exit
                call ty%add_scaled_sum(n_row, smsv%dv, wv(3), tx, info)
                if(info /= psb_success_) exit
              else
                call psb_geaxpby(cone, x, idx_x, czero, tx, desc_data, info)
                call psb_spmm(-cone, sm%pa, ty, cone, tx, desc_data, info, &
                                & work = aux, trans = trans_)
                if(info /= psb_success_) exit

                call sm%sv%apply(cone, tx, cone, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')
                if(info /= psb_success_) exit
              end if

              if(sm%checkres .and. (mod(i, sm%checkiter) == 0)) then
                call psb_geaxpby(cone, x, idx_x, czero, r, desc_data, info)
                call psb_spmm(-cone, sm%pa, ty, cone, r, desc_data, info)
                res = psb_genrm2(r, desc_data, info)

                if(sm%printres) call log_conv("BJAC", me, i, sm%printiter, res, resdenum, sm%tol)

                if(res < (sm%tol * resdenum)) then
                  if(sm%printres .and. (mod(sm%printiter, sm%checkiter) /= 0)) &
                        & call log_conv("BJAC", me, i, ione, res, resdenum, sm%tol)
                  exit
                end if
              end if
            end do

            if(info == psb_success_) call psb_geaxpby(alpha, ty, beta, y, idx_y, desc_data, info)

            if(info /= psb_success_) then
              info = psb_err_internal_error_
              call psb_errpush(info, name,  a_err = 'subsolve with Jacobi sweeps > 1')
              goto 9999
            end if
          end associate
        end if

      class default
        !
        ! Apply multiple sweeps of a block-Jacobi solver
        ! to compute an approximate solution of a linear system.
        !
        if(size(wv) < 2) then
          info = psb_err_internal_error_
          call psb_errpush(info, name, a_err = 'invalid wv size in smoother_apply')
          goto 9999
        end if

        associate(tx => wv(1), ty => wv(2))
          !
          !  Unroll the first iteration and fold it inside SELECT CASE
          !  this will save one AXPBY and one SPMM when INIT=Z, and will be
          !  significant when sweeps=1 (a common case)
          !
          select case (init_)
            case('Z')
              ! Need a copy because v%apply implementation for multivectors does not support output on a vector.
              call psb_geaxpby(cone, x, idx_x, czero, tx, desc_data, info)
              call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Z')

            case('Y')
              call psb_geaxpby(cone, x, idx_x, czero, tx, desc_data, info)
              call psb_geaxpby(cone, y, idx_y, czero, ty, desc_data, info)
              call psb_spmm(-cone, sm%nd, ty, cone, tx, desc_data, info, work = aux, trans = trans_)
              call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')

            case('U')
              if(.not.present(initu)) then
                call psb_errpush(psb_err_internal_error_, name, a_err = 'missing initu to smoother_apply')
                goto 9999
              end if
              call psb_geaxpby(cone, x, idx_x, czero, tx, desc_data, info)
              call psb_geaxpby(cone, initu, czero, ty, desc_data, info)
              call psb_spmm(-cone, sm%nd, ty, cone, tx, desc_data, info, work = aux, trans = trans_)
              call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')

            case default
              call psb_errpush(psb_err_internal_error_, name, a_err = 'wrong init to smoother_apply')
              goto 9999
          end select

          do i = 1, sweeps-1
            !
            ! Compute Y(j+1) = D^(-1)*(X - ND*Y(j)), where D and ND are the
            ! block diagonal part and the remaining part of the local matrix
            ! and Y(j) is the approximate solution at sweep j.
            !
            call psb_geaxpby(cone, x, idx_x, czero, tx, desc_data, info)
            call psb_spmm(-cone, sm%nd, ty, cone, tx, desc_data, info, work = aux, trans = trans_)

            if(info /= psb_success_) exit

            call sm%sv%apply(cone, tx, czero, ty, desc_data, trans_, aux, wv(3:), info, init = 'Y')

            if(info /= psb_success_) exit

            if(sm%checkres .and. (mod(i, sm%checkiter) == 0)) then
              call psb_geaxpby(cone, x, idx_x, czero, r, desc_data, info)    !TO CHECK: here can't use "separate" r for output
              call psb_spmm(-cone, sm%pa, ty, cone, r, desc_data, info)
              res = psb_genrm2(r, desc_data, info)

              if(sm%printres) call log_conv("BJAC", me, i, sm%printiter, res, resdenum, sm%tol)

              if(res < (sm%tol * resdenum)) then
                if((sm%printres) .and. (mod(sm%printiter, sm%checkiter) /= 0)) &
                  & call log_conv("BJAC", me, i, ione, res, resdenum, sm%tol)
                exit
              end if
            end if
          end do

          if(info == psb_success_) call psb_geaxpby(alpha, ty, beta, y, idx_y, desc_data, info)

          if(info /= psb_success_) then
            info = psb_err_internal_error_
            call psb_errpush(info, name, a_err = 'subsolve with Jacobi sweeps > 1')
            goto 9999
          end if
        end associate
    end select
  else
    info = psb_err_iarg_neg_
    call psb_errpush(info, name, i_err = (/itwo, sweeps, izero, izero, izero/))
    goto 9999
  endif

  if(4*n_col > size(work)) deallocate(aux)

  if(sm%checkres) call psb_gefree(r, desc_data, info)

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(err_act)
  return
end subroutine amg_c_jac_smoother_apply_mvect_col