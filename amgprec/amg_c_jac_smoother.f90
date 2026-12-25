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
!
! File: amg_c_jac_smoother_mod.f90
!
! Module: amg_c_jac_smoother_mod
!
!  This module defines:
!    the amg_c_jac_smoother_type data structure containing the
!    smoother for a Jacobi/block Jacobi smoother.
!  The smoother stores in ND the block off-diagonal matrix.
!  One special case is treated separately, when the solver is DIAG or L1-DIAG
!  then the ND is the entire off-diagonal part of the matrix (including the
!  main diagonal block), so that it becomes possible to implement
!  a pure Jacobi or L1-Jacobi global solver.
!
module amg_c_jac_smoother
  use amg_c_base_smoother_mod

  type, extends(amg_c_base_smoother_type) :: amg_c_jac_smoother_type
    ! The local solver component is inherited from the
    ! parent type.
    !    class(amg_c_base_solver_type), allocatable :: sv
    !
    type(psb_cspmat_type), pointer  :: pa => null()
    type(psb_cspmat_type) :: nd
    integer(psb_lpk_)       :: nd_nnz_tot
    logical                 :: checkres
    logical                 :: printres
    integer(psb_ipk_)       :: checkiter
    integer(psb_ipk_)       :: printiter
    real(psb_dpk_)          :: tol
  contains
    procedure, pass(sm) :: apply_a    => amg_c_jac_smoother_apply
    procedure, pass(sm) :: apply_v    => amg_c_jac_smoother_apply_vect
    procedure, pass(sm) :: apply_mv    => amg_c_jac_smoother_apply_mvect
    procedure, pass(sm) :: apply_mv_v => amg_c_jac_smoother_apply_mvect_vect
    procedure, pass(sm) :: apply_v_mv => amg_c_jac_smoother_apply_vect_mvect
    procedure, pass(sm) :: apply_mv_col => amg_c_jac_smoother_apply_mvect_col
    
    procedure, pass(sm) :: dump    => amg_c_jac_smoother_dmp
    procedure, pass(sm) :: build   => amg_c_jac_smoother_bld
    procedure, pass(sm) :: cnv     => amg_c_jac_smoother_cnv
    procedure, pass(sm) :: clone   => amg_c_jac_smoother_clone
    procedure, pass(sm) :: clone_settings => amg_c_jac_smoother_clone_settings
    procedure, pass(sm) :: clear_data     => amg_c_jac_smoother_clear_data  
    procedure, pass(sm) :: free    => c_jac_smoother_free
    procedure, pass(sm) :: cseti   => amg_c_jac_smoother_cseti
    procedure, pass(sm) :: csetc   => amg_c_jac_smoother_csetc
    procedure, pass(sm) :: csetr   => amg_c_jac_smoother_csetr
    procedure, pass(sm) :: descr   => amg_c_jac_smoother_descr
    procedure, pass(sm) :: sizeof  => c_jac_smoother_sizeof
    procedure, pass(sm) :: default => c_jac_smoother_default
    procedure, pass(sm) :: get_nzeros => c_jac_smoother_get_nzeros
    procedure, pass(sm) :: get_wrksz => c_jac_smoother_get_wrksize
    procedure, nopass   :: get_fmt    => c_jac_smoother_get_fmt
    procedure, nopass   :: get_id     => c_jac_smoother_get_id
  end type amg_c_jac_smoother_type

  type, extends(amg_c_jac_smoother_type) :: amg_c_l1_jac_smoother_type
  contains
    procedure, pass(sm) :: build   => amg_c_l1_jac_smoother_bld
    procedure, pass(sm) :: clone   => amg_c_l1_jac_smoother_clone
    procedure, pass(sm) :: descr   => amg_c_l1_jac_smoother_descr
    procedure, nopass   :: get_fmt => c_l1_jac_smoother_get_fmt
    procedure, nopass   :: get_id  => c_l1_jac_smoother_get_id
  end type amg_c_l1_jac_smoother_type

  private :: c_jac_smoother_free, &
            & c_jac_smoother_sizeof, c_jac_smoother_get_nzeros, &
            & c_jac_smoother_get_fmt, c_jac_smoother_get_id, &
            & c_jac_smoother_get_wrksize

  private :: c_l1_jac_smoother_get_fmt, c_l1_jac_smoother_get_id

  interface
    subroutine amg_c_jac_smoother_apply(alpha, sm, x, beta, y, desc_data, trans, &
         & sweeps, work, info, init, initu)
      import :: psb_desc_type, amg_c_jac_smoother_type, psb_spk_, psb_ipk_
      complex(psb_spk_), intent(in)                    :: alpha, beta
      class(amg_c_jac_smoother_type), intent(inout) :: sm
      complex(psb_spk_), intent(inout)                 :: x(:), y(:)
      type(psb_desc_type), intent(in)               :: desc_data
      character(len=1), intent(in)                  :: trans
      integer(psb_ipk_), intent(in)                 :: sweeps
      complex(psb_spk_), target, intent(inout)         :: work(:)
      integer(psb_ipk_), intent(out)                :: info
      character, intent(in), optional         :: init
      complex(psb_spk_), intent(inout), optional :: initu(:)
    end subroutine amg_c_jac_smoother_apply
  end interface

  interface
    subroutine amg_c_jac_smoother_apply_vect(alpha, sm, x, beta, y, desc_data, trans, &
                  & sweeps, work, wv, info, init, initu)
      import :: psb_desc_type, amg_c_jac_smoother_type, psb_c_vect_type, &
              & psb_spk_, psb_ipk_
      implicit none 
      complex(psb_spk_), intent(in)                    :: alpha, beta
      class(amg_c_jac_smoother_type), intent(inout) :: sm
      type(psb_c_vect_type), intent(inout)          :: x, y
      type(psb_desc_type), intent(in)               :: desc_data
      character(len=1), intent(in)                   :: trans
      integer(psb_ipk_), intent(in)                 :: sweeps
      complex(psb_spk_), target, intent(inout)         :: work(:)
      type(psb_c_vect_type), intent(inout)          :: wv(:)
      integer(psb_ipk_), intent(out)                :: info
      character, intent(in), optional                 :: init
      type(psb_c_vect_type), intent(inout), optional  :: initu
    end subroutine amg_c_jac_smoother_apply_vect

    subroutine amg_c_jac_smoother_apply_mvect(alpha, sm, x, beta, y, desc_data, trans, &
                  & sweeps, work, wv, info, init, initu)
      import :: psb_desc_type, amg_c_jac_smoother_type, psb_c_multivect_type, &
              & psb_spk_, psb_ipk_
      implicit none
      complex(psb_spk_), intent(in)                    :: alpha, beta
      class(amg_c_jac_smoother_type), intent(inout) :: sm
      type(psb_c_multivect_type), intent(inout)          :: x, y
      type(psb_desc_type), intent(in)               :: desc_data
      character(len=1), intent(in)                   :: trans
      integer(psb_ipk_), intent(in)                 :: sweeps
      complex(psb_spk_), target, intent(inout)         :: work(:)
      type(psb_c_multivect_type), intent(inout)          :: wv(:)
      integer(psb_ipk_), intent(out)                :: info
      character, intent(in), optional                 :: init
      type(psb_c_multivect_type), intent(inout), optional  :: initu
    end subroutine amg_c_jac_smoother_apply_mvect
  end interface

  interface 
    subroutine amg_c_jac_smoother_apply_vect_mvect(alpha, sm, x, beta, y, idx_y, &
                  & desc_data, trans, sweeps, work, wv, info, init, initu)
      import :: psb_spk_, amg_c_jac_smoother_type, &
              & psb_c_multivect_type, psb_ipk_, &
              & psb_desc_type, psb_c_vect_type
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
    end subroutine amg_c_jac_smoother_apply_vect_mvect
  end interface

  interface 
    subroutine amg_c_jac_smoother_apply_mvect_vect(alpha, sm, x, idx_x, beta, y, &
                  & desc_data, trans, sweeps, work, wv, info, init, initu)
      import :: psb_spk_, amg_c_jac_smoother_type, &
              & psb_c_multivect_type, psb_ipk_, &
              & psb_desc_type, psb_c_vect_type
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
    end subroutine amg_c_jac_smoother_apply_mvect_vect
  end interface

  interface
    subroutine amg_c_jac_smoother_apply_mvect_col(alpha, sm, x, idx_x, beta, y, idx_y, &
                  & desc_data, trans, sweeps, work, wv, info, init, initu)
      import :: psb_desc_type, amg_c_jac_smoother_type, &
              & psb_c_multivect_type, psb_c_vect_type, &
              & psb_spk_, psb_ipk_
      implicit none 
      complex(psb_spk_), intent(in)                    :: alpha, beta
      class(amg_c_jac_smoother_type), intent(inout) :: sm
      type(psb_c_multivect_type), intent(inout)     :: x, y
      integer(psb_ipk_), intent(in)                 :: idx_x, idx_y
      type(psb_desc_type), intent(in)               :: desc_data
      character(len=1), intent(in)                   :: trans
      integer(psb_ipk_), intent(in)                 :: sweeps
      complex(psb_spk_), target, intent(inout)         :: work(:)
      type(psb_c_vect_type), intent(inout)          :: wv(:)
      integer(psb_ipk_), intent(out)                :: info
      character, intent(in), optional                 :: init
      type(psb_c_vect_type), intent(inout), optional  :: initu
    end subroutine amg_c_jac_smoother_apply_mvect_col
  end interface

  interface
    subroutine amg_c_jac_smoother_bld(a, desc_a, sm, info, amold, vmold, imold)
      import :: psb_desc_type, amg_c_jac_smoother_type, psb_c_vect_type, psb_spk_, &
           & psb_cspmat_type, psb_c_base_sparse_mat, psb_c_base_vect_type, &
           & psb_ipk_, psb_i_base_vect_type
      type(psb_cspmat_type), intent(inout), target        :: a
      Type(psb_desc_type), Intent(inout)                  :: desc_a
      class(amg_c_jac_smoother_type), intent(inout)       :: sm
      integer(psb_ipk_), intent(out)                      :: info
      class(psb_c_base_sparse_mat), intent(in), optional :: amold
      class(psb_c_base_vect_type), intent(in), optional  :: vmold
      class(psb_i_base_vect_type), intent(in), optional  :: imold
    end subroutine amg_c_jac_smoother_bld
  end interface

  interface
    subroutine amg_c_jac_smoother_cnv(sm, info, amold, vmold, imold)
      import :: amg_c_jac_smoother_type, psb_spk_, &
           & psb_c_base_sparse_mat, psb_c_base_vect_type, &
           & psb_ipk_, psb_i_base_vect_type
      class(amg_c_jac_smoother_type), intent(inout) :: sm
      integer(psb_ipk_), intent(out)                :: info
      class(psb_c_base_sparse_mat), intent(in), optional :: amold
      class(psb_c_base_vect_type), intent(in), optional  :: vmold
      class(psb_i_base_vect_type), intent(in), optional  :: imold
    end subroutine amg_c_jac_smoother_cnv
  end interface

  interface
    subroutine amg_c_jac_smoother_dmp(sm, desc, level, info, prefix, head, smoother, solver, global_num)
      import :: psb_cspmat_type, psb_c_vect_type, psb_c_base_vect_type, &
           & psb_spk_, amg_c_jac_smoother_type, psb_epk_, psb_desc_type, &
           & psb_ipk_
      implicit none
      class(amg_c_jac_smoother_type), intent(in)  :: sm
      type(psb_desc_type), intent(in)             :: desc
      integer(psb_ipk_), intent(in)               :: level
      integer(psb_ipk_), intent(out)              :: info
      character(len=*), intent(in), optional  :: prefix, head
      logical, optional, intent(in)           :: smoother, solver, global_num
    end subroutine amg_c_jac_smoother_dmp
  end interface

  interface
    subroutine amg_c_jac_smoother_clone(sm, smout, info)
      import :: amg_c_jac_smoother_type, psb_spk_, &
           & amg_c_base_smoother_type, psb_ipk_
      class(amg_c_jac_smoother_type), intent(inout)               :: sm
      class(amg_c_base_smoother_type), allocatable, intent(inout) :: smout
      integer(psb_ipk_), intent(out)                              :: info
    end subroutine amg_c_jac_smoother_clone
  end interface

  interface
    subroutine amg_c_jac_smoother_clone_settings(sm, smout, info)
      import :: amg_c_jac_smoother_type, psb_spk_, &
           & amg_c_base_smoother_type, psb_ipk_
      class(amg_c_jac_smoother_type), intent(inout)   :: sm
      class(amg_c_base_smoother_type), intent(inout)  :: smout
      integer(psb_ipk_), intent(out)                  :: info
    end subroutine amg_c_jac_smoother_clone_settings
  end interface

  interface
    subroutine amg_c_jac_smoother_clear_data(sm, info)
      import :: amg_c_jac_smoother_type, psb_spk_, psb_ipk_
      class(amg_c_jac_smoother_type), intent(inout) :: sm
      integer(psb_ipk_), intent(out)                :: info
    end subroutine amg_c_jac_smoother_clear_data
  end interface

  interface
    subroutine amg_c_jac_smoother_descr(sm, info, iout, coarse, prefix)
      import :: amg_c_jac_smoother_type, psb_ipk_
      class(amg_c_jac_smoother_type), intent(in) :: sm
      integer(psb_ipk_), intent(out)               :: info
      integer(psb_ipk_), intent(in), optional :: iout
      logical, intent(in), optional           :: coarse
      character(len=*), intent(in), optional  :: prefix
    end subroutine amg_c_jac_smoother_descr
  end interface

  interface
    subroutine amg_c_jac_smoother_cseti(sm, what, val, info, idx)
      import :: psb_spk_, amg_c_jac_smoother_type, psb_ipk_
      implicit none
      class(amg_c_jac_smoother_type), intent(inout) :: sm
      character(len=*), intent(in)                  :: what
      integer(psb_ipk_), intent(in)                 :: val
      integer(psb_ipk_), intent(out)                :: info
      integer(psb_ipk_), intent(in), optional :: idx
    end subroutine amg_c_jac_smoother_cseti
  end interface

  interface
    subroutine amg_c_jac_smoother_csetc(sm, what, val, info, idx)
      import :: psb_spk_, amg_c_jac_smoother_type, psb_ipk_
      implicit none
      class(amg_c_jac_smoother_type), intent(inout) :: sm
      character(len=*), intent(in)                  :: what
      character(len=*), intent(in)                  :: val
      integer(psb_ipk_), intent(out)                :: info
      integer(psb_ipk_), intent(in), optional :: idx
    end subroutine amg_c_jac_smoother_csetc
  end interface

  interface
    subroutine amg_c_jac_smoother_csetr(sm, what, val, info, idx)
      import :: psb_spk_, amg_c_jac_smoother_type, psb_epk_, psb_ipk_
      implicit none
      class(amg_c_jac_smoother_type), intent(inout) :: sm
      character(len=*), intent(in)                  :: what
      real(psb_spk_), intent(in)                  :: val
      integer(psb_ipk_), intent(out)                :: info
      integer(psb_ipk_), intent(in), optional :: idx
    end subroutine amg_c_jac_smoother_csetr
  end interface

  interface
    subroutine amg_c_l1_jac_smoother_bld(a, desc_a, sm, info, amold, vmold, imold)
      import :: psb_desc_type, amg_c_l1_jac_smoother_type, psb_c_vect_type, &
           & psb_cspmat_type, psb_c_base_sparse_mat, psb_c_base_vect_type, &
           & psb_ipk_, psb_i_base_vect_type
      type(psb_cspmat_type), intent(inout), target        :: a
      Type(psb_desc_type), Intent(inout)                  :: desc_a
      class(amg_c_l1_jac_smoother_type), intent(inout)       :: sm
      integer(psb_ipk_), intent(out)                      :: info
      class(psb_c_base_sparse_mat), intent(in), optional :: amold
      class(psb_c_base_vect_type), intent(in), optional  :: vmold
      class(psb_i_base_vect_type), intent(in), optional  :: imold
    end subroutine amg_c_l1_jac_smoother_bld
  end interface

  interface
    subroutine amg_c_l1_jac_smoother_clone(sm, smout, info)
      import :: amg_c_l1_jac_smoother_type, &
           & amg_c_base_smoother_type, psb_ipk_
      class(amg_c_l1_jac_smoother_type), intent(inout)            :: sm
      class(amg_c_base_smoother_type), allocatable, intent(inout) :: smout
      integer(psb_ipk_), intent(out)                              :: info
    end subroutine amg_c_l1_jac_smoother_clone
  end interface

  interface
    subroutine amg_c_l1_jac_smoother_clone_settings(sm, smout, info)
      import :: amg_c_l1_jac_smoother_type, &
           & amg_c_base_smoother_type, psb_ipk_
      class(amg_c_l1_jac_smoother_type), intent(inout)            :: sm
      class(amg_c_base_smoother_type), allocatable, intent(inout) :: smout
      integer(psb_ipk_), intent(out)                              :: info
    end subroutine amg_c_l1_jac_smoother_clone_settings
  end interface

  interface
    subroutine amg_c_l1_jac_smoother_clear_data(sm, info)
      import :: amg_c_l1_jac_smoother_type, &
           & amg_c_base_smoother_type, psb_ipk_
      class(amg_c_l1_jac_smoother_type), intent(inout)  :: sm
      integer(psb_ipk_), intent(out)                    :: info
    end subroutine amg_c_l1_jac_smoother_clear_data
  end interface

  interface
    subroutine amg_c_l1_jac_smoother_descr(sm, info, iout, coarse, prefix)
      import :: amg_c_l1_jac_smoother_type, psb_ipk_
      class(amg_c_l1_jac_smoother_type), intent(in) :: sm
      integer(psb_ipk_), intent(out)                  :: info
      integer(psb_ipk_), intent(in), optional :: iout
      logical, intent(in), optional           :: coarse
      character(len=*), intent(in), optional  :: prefix
    end subroutine amg_c_l1_jac_smoother_descr
  end interface
contains
  subroutine c_jac_smoother_free(sm, info)
    implicit none
    ! Arguments
    class(amg_c_jac_smoother_type), intent(inout) :: sm
    integer(psb_ipk_), intent(out)                  :: info
    integer(psb_ipk_) :: err_act
    character(len=20) :: name = 'c_jac_smoother_free'

    call psb_erractionsave(err_act)
    info = psb_success_

    if(allocated(sm%sv)) then
      call sm%sv%free(info)
      if(info /= psb_success_) then
        info = psb_err_alloc_dealloc_
        call psb_errpush(info, name)
        goto 9999
      end if
    end if
    call sm%nd%free()
    sm%pa => null()

    call psb_erractionrestore(err_act)
    return

  9999 call psb_error_handler(err_act)
    return
  end subroutine c_jac_smoother_free

  function c_jac_smoother_sizeof(sm) result(val)
    implicit none
    ! Arguments
    class(amg_c_jac_smoother_type), intent(in) :: sm
    integer(psb_epk_) :: val

    val = psb_sizeof_lp
    if(allocated(sm%sv)) val = val + sm%sv%sizeof()
    val = val + sm%nd%sizeof()
    return
  end function c_jac_smoother_sizeof

  subroutine c_jac_smoother_default(sm)
    implicit none
    ! Arguments
    class(amg_c_jac_smoother_type), intent(inout) :: sm

    !
    ! Default: BJAC with no residual check
    !
    sm%checkres = .false.
    sm%printres = .false.
    sm%checkiter = -1
    sm%printiter = -1
    sm%tol = 0

    if(allocated(sm%sv))  call sm%sv%default()
    return
  end subroutine c_jac_smoother_default

  function c_jac_smoother_get_nzeros(sm) result(val)
    implicit none
    ! Arguments
    class(amg_c_jac_smoother_type), intent(in) :: sm
    integer(psb_epk_) :: val
    integer(psb_ipk_)        :: i

    val = 0
    if(allocated(sm%sv)) val = val + sm%sv%get_nzeros()
    val = val + sm%nd%get_nzeros()
    return
  end function c_jac_smoother_get_nzeros

  function c_jac_smoother_get_wrksize(sm) result(val)
    implicit none
    class(amg_c_jac_smoother_type), intent(inout) :: sm
    integer(psb_ipk_)  :: val

    val = 2
    if(allocated(sm%sv)) val = val + sm%sv%get_wrksz()
  end function c_jac_smoother_get_wrksize

  function c_jac_smoother_get_fmt() result(val)
    implicit none
    character(len=32)  :: val

    val = "Jacobi smoother"
  end function c_jac_smoother_get_fmt

  function c_jac_smoother_get_id() result(val)
    implicit none
    integer(psb_ipk_)  :: val

    val = amg_jac_
  end function c_jac_smoother_get_id

  function c_l1_jac_smoother_get_fmt() result(val)
    implicit none
    character(len=32)  :: val

    val = "L1-Jacobi smoother"
  end function c_l1_jac_smoother_get_fmt

  function c_l1_jac_smoother_get_id() result(val)
    implicit none
    integer(psb_ipk_)  :: val

    val = amg_l1_jac_
  end function c_l1_jac_smoother_get_id
end module amg_c_jac_smoother