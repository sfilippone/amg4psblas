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
! File: amg_c_prec_type.f90
!
! Module: amg_c_prec_type
!
!  This module defines:
!  - the amg_c_prec_type data structure containing the preconditioner and related
!    data structures;
!
!  It contains routines for
!  - Building and applying;
!  - checking if the preconditioner is correctly defined;
!  - printing a	description of the preconditioner;
!  - deallocating the preconditioner data structure.
!

module amg_c_prec_type
  use amg_base_prec_type
  use amg_c_base_solver_mod
  use amg_c_base_smoother_mod
  use amg_c_base_aggregator_mod
  use amg_c_onelev_mod
  use psb_base_mod, only : psb_erractionsave, psb_erractionrestore, &
                          & psb_errstatus_fatal, psb_ctxt_type
  use psb_prec_mod, only : psb_cprec_type

  !
  ! Type: amg_cprec_type.
  !
  !  This is the data type containing all the information about the multilevel
  !  preconditioner ('d', 's', 'c' and 'z', according to the real/complex, 
  !  single/double precision version of AMG4PSBLAS).
  !  It consists of an array of 'one-level' intermediate data structures
  !  of type amg_conelev_type, each containing the information needed to apply
  !  the smoothing and the coarse-space correction at a generic level. RT is the
  !  real data type, i.e. S for both S and C, and D for both D and Z.
  !
  !  type amg_cprec_type
  !    type(amg_conelev_type), allocatable :: precv(:)
  !  end type amg_cprec_type
  !
  !  Note that the levels are numbered in increasing order starting from
  !  the level 1 as the finest one, and the number of levels is given by
  !  size(precv(:))  which is the id of the coarsest level.
  !  In the multigrid literature many authors number the levels in the opposite
  !  order, with level 0 being the id of the coarsest level.
  !
  !
  integer, parameter, private :: wv_size_=4

  type, extends(psb_cprec_type) :: amg_cprec_type
    type(amg_saggr_data)  :: ag_data
    !
    ! Number of outer sweeps. Sometimes  2 V-cycles may be better than 1 W-cycle.
    !
    integer(psb_ipk_)     :: outer_sweeps = 1
    !
    ! Coarse solver requires some tricky checks, and for this we need to
    ! record the choice in the format given by the user, 
    ! to keep track against what is put later in the multilevel array
    !
    integer(psb_ipk_)     :: coarse_solver = -1

    !
    ! The multilevel hierarchy
    !
    type(amg_c_onelev_type), allocatable :: precv(:)
    integer(psb_ipk_)                    :: nlevs = 0
  contains
    procedure, pass(prec) :: psb_c_apply2_mvect_col => amg_c_apply2_mvect_col
    procedure, pass(prec) :: psb_c_apply1_mvect_col => amg_c_apply1_mvect_col
    procedure, pass(prec) :: psb_c_apply2_mvect     => amg_c_apply2_mvect
    procedure, pass(prec) :: psb_c_apply1_mvect     => amg_c_apply1_mvect
    procedure, pass(prec) :: allocate_block_wrk      => amg_c_allocate_block_wrk
    procedure, pass(prec) :: psb_c_apply2_vect      => amg_c_apply2_vect
    procedure, pass(prec) :: psb_c_apply1_vect      => amg_c_apply1_vect
    procedure, pass(prec) :: psb_c_apply2v          => amg_c_apply2v
    procedure, pass(prec) :: psb_c_apply1v          => amg_c_apply1v

    procedure, pass(prec) :: init   => amg_cprecinit
    procedure, pass(prec) :: build  => amg_cprecbld
    procedure, pass(prec) :: dump   => amg_c_dump
    procedure, pass(prec) :: cnv    => amg_c_cnv
    procedure, pass(prec) :: clone  => amg_c_clone
    procedure, pass(prec) :: free   => amg_c_prec_free

    procedure, pass(prec) :: allocate_wrk     => amg_c_allocate_wrk
    procedure, pass(prec) :: free_wrk         => amg_c_free_wrk
    procedure, pass(prec) :: deallocate_wrk   => amg_c_free_wrk
    procedure, pass(prec) :: is_allocated_wrk => amg_c_is_allocated_wrk

    procedure, pass(prec) :: get_complexity => amg_c_get_compl
    procedure, pass(prec) :: cmp_complexity => amg_c_cmp_compl

    procedure, pass(prec) :: get_avg_cr => amg_c_get_avg_cr
    procedure, pass(prec) :: cmp_avg_cr => amg_c_cmp_avg_cr
    procedure, pass(prec) :: set_nlevs  => amg_c_set_nlevs
    procedure, pass(prec) :: get_nlevs  => amg_c_get_nlevs
    procedure, pass(prec) :: get_nzeros => amg_c_get_nzeros
    procedure, pass(prec) :: sizeof                 => amg_cprec_sizeof
    procedure, pass(prec) :: detailed_sizeof        => amg_cprec_detailed_sizeof
    procedure, pass(prec) :: print_detailed_sizeof  => amg_cprec_print_detailed_sizeof

    procedure, pass(prec) :: cseti  => amg_ccprecseti
    procedure, pass(prec) :: csetc  => amg_ccprecsetc
    procedure, pass(prec) :: csetr  => amg_ccprecsetr

    procedure, pass(prec) :: setsm  => amg_cprecsetsm
    procedure, pass(prec) :: setsv  => amg_cprecsetsv
    procedure, pass(prec) :: setag  => amg_cprecsetag
    generic, public       :: set    => setsm, setsv, setag 

    procedure, pass(prec) :: move_alloc => c_prec_move_alloc

    procedure, pass(prec) :: get_smoother => amg_c_get_smootherp
    procedure, pass(prec) :: get_solver   => amg_c_get_solverp
    procedure, pass(prec) :: hierarchy_build    => amg_c_hierarchy_bld
    procedure, pass(prec) :: hierarchy_rebuild  => amg_c_hierarchy_rebld
    procedure, pass(prec) :: hierarchy_free     => amg_c_hierarchy_free    
    procedure, pass(prec) :: smoothers_build    => amg_c_smoothers_bld
    procedure, pass(prec) :: smoothers_free     => amg_c_smoothers_free
    procedure, pass(prec) :: descr      => amg_cfile_prec_descr
    procedure, pass(prec) :: memory_use => amg_cfile_prec_memory_use
  end type amg_cprec_type

  private :: amg_c_dump, amg_c_get_compl, amg_c_cmp_compl, &
            & amg_c_get_avg_cr,  amg_c_cmp_avg_cr, &
            & amg_c_get_nzeros, amg_c_get_nlevs, c_prec_move_alloc

  !
  ! Interfaces to routines for checking the definition of the preconditioner, 
  ! for printing its description and for deallocating its data structure
  !
  interface amg_precfree
    module procedure amg_cprecfree
  end interface

  interface amg_precdescr
    subroutine amg_cfile_prec_descr(prec, info, iout, root, verbosity, prefix)
      import :: amg_cprec_type, psb_ipk_
      implicit none
      ! Arguments
      class(amg_cprec_type), intent(in)       :: prec
      integer(psb_ipk_), intent(out)          :: info
      integer(psb_ipk_), intent(in), optional :: iout
      integer(psb_ipk_), intent(in), optional :: root
      integer(psb_ipk_), intent(in), optional :: verbosity
      character(len=*), intent(in), optional  :: prefix
    end subroutine amg_cfile_prec_descr
  end interface

  interface amg_memory_use
    subroutine amg_cfile_prec_memory_use(prec, info, iout, root, verbosity, prefix, global)
      import :: amg_cprec_type, psb_ipk_
      implicit none
      ! Arguments
      class(amg_cprec_type), intent(in)       :: prec
      integer(psb_ipk_), intent(out)          :: info
      integer(psb_ipk_), intent(in), optional :: iout
      integer(psb_ipk_), intent(in), optional :: root
      integer(psb_ipk_), intent(in), optional :: verbosity
      character(len=*), intent(in), optional  :: prefix
      logical, intent(in), optional           :: global
    end subroutine amg_cfile_prec_memory_use
  end interface

  interface amg_sizeof
    module procedure amg_cprec_sizeof
  end interface
  
  interface amg_detailed_sizeof
    module procedure amg_cprec_detailed_sizeof
  end interface

  interface amg_precapply
    subroutine amg_cprecaply2_mvect_col(prec, x, idx_x, y, idx_y, desc_data, info, trans, work)
      import :: psb_cspmat_type, psb_desc_type, psb_spk_, psb_ipk_, &
              & psb_c_vect_type, psb_c_multivect_type, amg_cprec_type
      type(amg_cprec_type), intent(inout)       :: prec
      type(psb_c_multivect_type), intent(inout) :: x, y
      integer(psb_ipk_), intent(in)             :: idx_x, idx_y
      type(psb_desc_type), intent(in)           :: desc_data
      integer(psb_ipk_), intent(out)            :: info
      character(len=1), optional                      :: trans
      complex(psb_spk_), intent(inout), optional, target :: work(:)
    end subroutine amg_cprecaply2_mvect_col

    subroutine amg_cprecaply2_mvect(prec, x, y, desc_data, info, trans, work)
      import :: psb_cspmat_type, psb_desc_type, psb_spk_, psb_ipk_, &
              & psb_c_vect_type, psb_c_multivect_type, amg_cprec_type
      type(amg_cprec_type), intent(inout)       :: prec
      type(psb_c_multivect_type), intent(inout) :: x, y
      type(psb_desc_type), intent(in)           :: desc_data
      integer(psb_ipk_), intent(out)            :: info
      character(len=1), optional                      :: trans
      complex(psb_spk_), intent(inout), optional, target :: work(:)
    end subroutine amg_cprecaply2_mvect

    subroutine amg_cprecaply1_mvect_col(prec, x, idx_x, desc_data, info, trans, work)
      import :: psb_cspmat_type, psb_desc_type, psb_spk_, psb_ipk_, &
              & psb_c_vect_type, psb_c_multivect_type, amg_cprec_type
      type(amg_cprec_type), intent(inout)       :: prec
      type(psb_c_multivect_type), intent(inout) :: x
      integer(psb_ipk_), intent(in)             :: idx_x
      type(psb_desc_type), intent(in)           :: desc_data
      integer(psb_ipk_), intent(out)            :: info
      character(len=1), optional                      :: trans
      complex(psb_spk_), intent(inout), optional, target :: work(:)
    end subroutine amg_cprecaply1_mvect_col

    subroutine amg_cprecaply1_mvect(prec, x, desc_data, info, trans, work)
      import :: psb_cspmat_type, psb_desc_type, psb_spk_, psb_ipk_, &
              & psb_c_vect_type, psb_c_multivect_type, amg_cprec_type
      type(amg_cprec_type), intent(inout)       :: prec
      type(psb_c_multivect_type), intent(inout) :: x
      type(psb_desc_type), intent(in)           :: desc_data
      integer(psb_ipk_), intent(out)            :: info
      character(len=1), optional                      :: trans
      complex(psb_spk_), intent(inout), optional, target :: work(:)
    end subroutine amg_cprecaply1_mvect

    subroutine amg_cprecaply2_vect(prec, x, y, desc_data, info, trans, work)
      import :: psb_cspmat_type, psb_desc_type, &
              & psb_spk_, psb_c_vect_type, amg_cprec_type, psb_ipk_
      type(amg_cprec_type), intent(inout)   :: prec
      type(psb_c_vect_type), intent(inout)  :: x, y
      type(psb_desc_type), intent(in)       :: desc_data
      integer(psb_ipk_), intent(out)        :: info
      character(len=1), optional                      :: trans
      complex(psb_spk_), intent(inout), optional, target :: work(:)
    end subroutine amg_cprecaply2_vect

    subroutine amg_cprecaply1_vect(prec, x, desc_data, info, trans, work)
      import :: psb_cspmat_type, psb_desc_type, &
              & psb_spk_, psb_c_vect_type, amg_cprec_type, psb_ipk_
      type(amg_cprec_type), intent(inout)   :: prec
      type(psb_c_vect_type), intent(inout)  :: x
      type(psb_desc_type), intent(in)       :: desc_data
      integer(psb_ipk_), intent(out)        :: info
      character(len=1), optional                      :: trans
      complex(psb_spk_), intent(inout), optional, target :: work(:)
    end subroutine amg_cprecaply1_vect

    subroutine amg_cprecaply(prec, x, y, desc_data, info, trans, work)
      import :: psb_cspmat_type, psb_desc_type, psb_spk_, amg_cprec_type, psb_ipk_
      type(amg_cprec_type), intent(inout) :: prec
      complex(psb_spk_), intent(inout)       :: x(:), y(:)
      type(psb_desc_type), intent(in)     :: desc_data
      integer(psb_ipk_), intent(out)      :: info
      character(len=1), optional                      :: trans
      complex(psb_spk_), intent(inout), optional, target :: work(:)
    end subroutine amg_cprecaply

    subroutine amg_cprecaply1(prec, x, desc_data, info, trans)
      import :: psb_cspmat_type, psb_desc_type, psb_spk_, amg_cprec_type, psb_ipk_
      type(amg_cprec_type), intent(inout) :: prec
      complex(psb_spk_), intent(inout)       :: x(:)
      type(psb_desc_type), intent(in)     :: desc_data
      integer(psb_ipk_), intent(out)      :: info
      character(len=1), optional  :: trans
    end subroutine amg_cprecaply1
  end interface

  interface
    subroutine amg_cprecsetsm(prec, val, info, ilev, ilmax, pos)
      import :: psb_cspmat_type, psb_desc_type, psb_spk_, &
              & amg_cprec_type, amg_c_base_smoother_type, psb_ipk_
      class(amg_cprec_type), target, intent(inout)  :: prec
      class(amg_c_base_smoother_type), intent(in)   :: val
      integer(psb_ipk_), intent(out)                :: info
      integer(psb_ipk_), optional, intent(in) :: ilev, ilmax
      character(len=*), optional, intent(in)  :: pos
    end subroutine amg_cprecsetsm

    subroutine amg_cprecsetsv(prec, val, info, ilev, ilmax, pos)
      import :: psb_cspmat_type, psb_desc_type, psb_spk_, &
              & amg_cprec_type, amg_c_base_solver_type, psb_ipk_
      class(amg_cprec_type), intent(inout)      :: prec
      class(amg_c_base_solver_type), intent(in) :: val
      integer(psb_ipk_), intent(out)            :: info
      integer(psb_ipk_), optional, intent(in) :: ilev, ilmax
      character(len=*), optional, intent(in)  :: pos
    end subroutine amg_cprecsetsv

    subroutine amg_cprecsetag(prec, val, info, ilev, ilmax, pos)
      import :: psb_cspmat_type, psb_desc_type, psb_spk_, &
              & amg_cprec_type, amg_c_base_aggregator_type, psb_ipk_
      class(amg_cprec_type), intent(inout)          :: prec
      class(amg_c_base_aggregator_type), intent(in) :: val
      integer(psb_ipk_), intent(out)                :: info
      integer(psb_ipk_), optional, intent(in) :: ilev, ilmax
      character(len=*), optional, intent(in)  :: pos
    end subroutine amg_cprecsetag

    subroutine amg_ccprecseti(prec, what, val, info, ilev, ilmax, pos, idx)
      import :: psb_cspmat_type, psb_desc_type, psb_spk_, &
              & amg_cprec_type, psb_ipk_
      class(amg_cprec_type), intent(inout)  :: prec
      character(len=*), intent(in)          :: what
      integer(psb_ipk_), intent(in)         :: val
      integer(psb_ipk_), intent(out)        :: info
      integer(psb_ipk_), optional, intent(in) :: ilev, ilmax, idx
      character(len=*), optional, intent(in)  :: pos
    end subroutine amg_ccprecseti

    subroutine amg_ccprecsetr(prec, what, val, info, ilev, ilmax, pos, idx)
      import :: psb_cspmat_type, psb_desc_type, psb_spk_, &
              & amg_cprec_type, psb_ipk_
      class(amg_cprec_type), intent(inout)  :: prec
      character(len=*), intent(in)          :: what
      real(psb_spk_), intent(in)            :: val
      integer(psb_ipk_), intent(out)        :: info
      integer(psb_ipk_), optional, intent(in) :: ilev, ilmax, idx
      character(len=*), optional, intent(in)  :: pos
    end subroutine amg_ccprecsetr

    subroutine amg_ccprecsetc(prec, what, string, info, ilev, ilmax, pos, idx)
      import :: psb_cspmat_type, psb_desc_type, psb_spk_, &
              & amg_cprec_type, psb_ipk_
      class(amg_cprec_type), intent(inout)  :: prec
      character(len=*), intent(in)          :: what
      character(len=*), intent(in)          :: string
      integer(psb_ipk_), intent(out)        :: info
      integer(psb_ipk_), optional, intent(in) :: ilev, ilmax, idx
      character(len=*), optional, intent(in)  :: pos
    end subroutine amg_ccprecsetc
  end interface

  interface amg_precinit
    subroutine amg_cprecinit(ctxt, prec, ptype, info)
      import :: psb_cspmat_type, psb_desc_type, psb_spk_, &
              & amg_cprec_type, psb_ipk_, psb_ctxt_type
      type(psb_ctxt_type), intent(in)       :: ctxt
      class(amg_cprec_type), intent(inout)  :: prec
      character(len=*), intent(in)          :: ptype
      integer(psb_ipk_), intent(out)        :: info
    end subroutine amg_cprecinit
  end interface amg_precinit

  interface amg_precbld
    subroutine amg_cprecbld(a, desc_a, prec, info, amold, vmold, imold)
      import :: psb_cspmat_type, psb_desc_type, psb_spk_, &
              & psb_c_base_sparse_mat, psb_c_base_vect_type, &
              & psb_i_base_vect_type, amg_cprec_type, psb_ipk_
      implicit none
      type(psb_cspmat_type), intent(inout), target  :: a
      type(psb_desc_type), intent(inout), target    :: desc_a
      class(amg_cprec_type), intent(inout), target  :: prec
      integer(psb_ipk_), intent(out)                :: info
      class(psb_c_base_sparse_mat), intent(in), optional  :: amold
      class(psb_c_base_vect_type), intent(in), optional   :: vmold
      class(psb_i_base_vect_type), intent(in), optional   :: imold
      ! character, intent(in), optional                      :: upd
    end subroutine amg_cprecbld
  end interface amg_precbld

  interface amg_hierarchy_bld
    subroutine amg_c_hierarchy_bld(a, desc_a, prec, info, cpymat)
      import :: psb_cspmat_type, psb_desc_type, psb_spk_, &
              & amg_cprec_type, psb_ipk_
      implicit none
      type(psb_cspmat_type), intent(inout), target  :: a
      type(psb_desc_type), intent(inout), target    :: desc_a
      class(amg_cprec_type), intent(inout), target  :: prec
      integer(psb_ipk_), intent(out)                :: info
      logical, intent(in), optional   :: cpymat
      ! character, intent(in), optional :: upd
    end subroutine amg_c_hierarchy_bld
  end interface amg_hierarchy_bld

  interface amg_hierarchy_rebld
    subroutine amg_c_hierarchy_rebld(a, desc_a, prec, info)
      import :: psb_cspmat_type, psb_desc_type, psb_spk_, &
              & amg_cprec_type, psb_ipk_
      implicit none
      type(psb_cspmat_type), intent(in), target     :: a
      type(psb_desc_type), intent(inout), target    :: desc_a
      class(amg_cprec_type), intent(inout), target  :: prec
      integer(psb_ipk_), intent(out)                :: info
      ! character, intent(in), optional :: upd
    end subroutine amg_c_hierarchy_rebld
  end interface amg_hierarchy_rebld

  interface amg_smoothers_bld
    subroutine amg_c_smoothers_bld(a, desc_a, prec, info, amold, vmold, imold)
      import :: psb_cspmat_type, psb_desc_type, psb_spk_, &
              & psb_c_base_sparse_mat, psb_c_base_vect_type, &
              & psb_i_base_vect_type, amg_cprec_type, psb_ipk_
      implicit none
      type(psb_cspmat_type), intent(in), target     :: a
      type(psb_desc_type), intent(inout), target    :: desc_a
      class(amg_cprec_type), intent(inout), target  :: prec
      integer(psb_ipk_), intent(out)                :: info
      class(psb_c_base_sparse_mat), intent(in), optional  :: amold
      class(psb_c_base_vect_type), intent(in), optional   :: vmold
      class(psb_i_base_vect_type), intent(in), optional   :: imold
      ! character, intent(in), optional                     :: upd
    end subroutine amg_c_smoothers_bld
  end interface amg_smoothers_bld

  interface amg_smoothers_free
    module procedure amg_c_smoothers_free
  end interface amg_smoothers_free

  interface amg_hierarchy_free
    module procedure amg_c_hierarchy_free
  end interface amg_hierarchy_free

contains
  !
  ! Function returning a pointer to the smoother
  !
  function amg_c_get_smootherp(prec, ilev) result(val)
    implicit none
    class(amg_cprec_type), target, intent(in) :: prec
    integer(psb_ipk_), optional :: ilev
    class(amg_c_base_smoother_type), pointer  :: val

    integer(psb_ipk_) :: ilev_

    val => null()

    ! What is a good default?
    ilev_ = 1
    if(present(ilev)) ilev_ = ilev

    if(allocated(prec%precv)) then
      if((1 <= ilev_) .and. (ilev_ <= prec%get_nlevs())) then
        if(allocated(prec%precv(ilev_)%sm)) then
          val => prec%precv(ilev_)%sm
        end if
      end if
    end if
  end function amg_c_get_smootherp

  !
  ! Function returning a pointer to the solver
  !
  function amg_c_get_solverp(prec, ilev) result(val)
    implicit none
    class(amg_cprec_type), target, intent(in) :: prec
    integer(psb_ipk_), optional                 :: ilev
    class(amg_c_base_solver_type), pointer  :: val
    integer(psb_ipk_)        :: ilev_

    val => null()
    ! What is a good default?
    ilev_ = 1
    if(present(ilev)) ilev_ = ilev

    if(allocated(prec%precv)) then
      if((1<=ilev_) .and. (ilev_ <= prec%get_nlevs())) then
        if(allocated(prec%precv(ilev_)%sm)) then
          if(allocated(prec%precv(ilev_)%sm%sv)) then
            val => prec%precv(ilev_)%sm%sv
          end if
        end if
      end if
    end if
  end function amg_c_get_solverp

  !
  ! Function returning the size of the precv(:) array
  !
  function amg_c_get_nlevs(prec) result(val)
    implicit none
    class(amg_cprec_type), intent(in) :: prec
    integer(psb_ipk_) :: val

    !!$   val = 0
    !!$   if(allocated(prec%precv)) then
    !!$     val = size(prec%precv)
    !!$   end if
    val = prec%nlevs
    !!$   write(0, *) ' NLEVS: ', prec%nlevs, val, size(prec%precv)
  end function amg_c_get_nlevs

  subroutine amg_c_set_nlevs(prec, nl) 
    implicit none
    class(amg_cprec_type), intent(inout) :: prec
    integer(psb_ipk_) :: nl

    prec%nlevs = nl
  end subroutine amg_c_set_nlevs

  !
  ! Function returning the size of the amg_prec_type data structure
  ! in bytes or in number of nonzeros of the operator(s) involved.
  !
  function amg_c_get_nzeros(prec) result(val)
    implicit none
    class(amg_cprec_type), intent(in) :: prec
    integer(psb_epk_) :: val

    integer(psb_ipk_) :: i

    val = 0
    if(allocated(prec%precv)) then
      do i = 1, prec%get_nlevs()
        val = val + prec%precv(i)%get_nzeros()
      end do
    end if
  end function amg_c_get_nzeros

  function amg_cprec_sizeof(prec, global) result(val)
    implicit none
    class(amg_cprec_type), intent(in) :: prec
    logical, intent(in), optional :: global
    integer(psb_epk_) :: val

    integer(psb_ipk_)   :: i
    type(psb_ctxt_type) :: ctxt
    
    logical :: global_

    global_ = .false.
    if(present(global)) global_ = global
    
    val = 0
    val = val + psb_sizeof_ip
    if(allocated(prec%precv)) then
      do i = 1, prec%get_nlevs()
        val = val + prec%precv(i)%sizeof()
      end do
    end if
    if(global_) then
      ctxt = prec%ctxt
      call psb_sum(ctxt, val)
    end if
  end function amg_cprec_sizeof

  function amg_cprec_detailed_sizeof(prec, global) result(val)
    implicit none
    !....Parameters...
    class(amg_cprec_type), intent(in) :: prec
    logical, intent(in), optional :: global

    integer(psb_epk_)   :: val(amg_prec_sz_array_size_)
    integer(psb_ipk_)   :: i
    type(psb_ctxt_type) :: ctxt
    logical             :: global_

    global_ = .false.
    if (present(global)) global_ = global
    ctxt = prec%ctxt

    val = 0
    if(allocated(prec%precv)) then
      do i = 1, size(prec%precv)
        val = val + prec%precv(i)%detailed_sizeof()
      end do
    end if
    if(global_) call psb_sum(ctxt, val)
    return
  end function amg_cprec_detailed_sizeof

  subroutine amg_cprec_print_detailed_sizeof(prec, global, unit)
    implicit none
    !....Parameters...
    class(amg_cprec_type), intent(in) :: prec
    logical, intent(in), optional :: global
    integer, optional             :: unit

    integer(psb_epk_)   :: val(amg_prec_sz_array_size_)
    type(psb_ctxt_type) :: ctxt    
    integer(psb_ipk_)   :: iam, np
    integer(psb_ipk_)   :: unit_
    logical             :: global_

    global_ = .false.
    if(present(global)) global_ = global
    ctxt = prec%ctxt
    unit_ = psb_out_unit
    if(present(unit)) unit_ = unit
    call psb_info(ctxt, iam, np)

    val = prec%detailed_sizeof(global_)
    if((.not. global_) .or. (iam == psb_root_)) then
      write(unit_,*) iam,'   PREC            AC: ', val(amg_prec_sz_ac_)
      write(unit_,*) iam,'   PREC       DESC_AC: ', val(amg_prec_sz_desc_ac_)
      write(unit_,*) iam,'   PREC        LINMAP: ', val(amg_prec_sz_linmap_)
      write(unit_,*) iam,'   PREC            SM: ', val(amg_prec_sz_sm_)
      write(unit_,*) iam,'   PREC           SM2: ', val(amg_prec_sz_sm2_)
      write(unit_,*) iam,'   PREC         TPROL: ', val(amg_prec_sz_tprol_)
      write(unit_,*) iam,'   PREC          AGGR: ', val(amg_prec_sz_aggr_)
      write(unit_,*) iam,'   PREC           WRK: ', val(amg_prec_sz_wrk_)
      write(unit_,*) iam,'   PREC         Total: ', sum(val)
    end if
    return
  end subroutine amg_cprec_print_detailed_sizeof

  !
  ! Operator complexity: ratio of total number
  ! of nonzeros in the aggregated matrices at the
  ! various level to the nonzeroes at the fine level
  ! (original matrix)
  !
  function amg_c_get_compl(prec) result(val)
    implicit none
    class(amg_cprec_type), intent(in) :: prec
    complex(psb_spk_)  :: val

    val = prec%ag_data%op_complexity
  end function amg_c_get_compl

  subroutine amg_c_cmp_compl(prec)
    implicit none
    class(amg_cprec_type), intent(inout) :: prec

    real(psb_spk_)     :: num, den, nmin
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_)   :: il, nl

    num = -sone
    den = sone
    ctxt = prec%ctxt
    if(allocated(prec%precv)) then
      il = 1
      num = prec%precv(il)%base_a%get_nzeros()
      if(num >= szero) then
        den = num
        nl = prec%get_nlevs()
    !!$      write(0, *) 'Inside cmp_compl ', nl, size(prec%precv)
        do il = 2, nl
    !!$      write(0, *) '                 ', il, associated(prec%precv(il)%base_a)
          num = num + max(0, prec%precv(il)%base_a%get_nzeros())
        end do
      end if
    end if
    nmin = num
    call psb_min(ctxt, nmin)
    if(nmin < szero) then
      num = szero
      den = sone
    else
      call psb_sum(ctxt, num)
      call psb_sum(ctxt, den)
    end if
    prec%ag_data%op_complexity = num/den
  end subroutine amg_c_cmp_compl

  !
  ! Average coarsening ratio
  !
  function amg_c_get_avg_cr(prec) result(val)
    implicit none
    class(amg_cprec_type), intent(in) :: prec
    complex(psb_spk_)  :: val

    val = prec%ag_data%avg_cr
  end function amg_c_get_avg_cr

  subroutine amg_c_cmp_avg_cr(prec)
    implicit none
    class(amg_cprec_type), intent(inout) :: prec

    real(psb_spk_)    :: avgcr
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_)   :: il, nl, iam, np

    avgcr = szero
    nl = prec%get_nlevs()
    do il = 2, nl
      if(prec%precv(il)%base_desc%is_ok()) then 
        ctxt = prec%precv(il)%base_desc%get_ctxt()
        call psb_info(ctxt, iam, np)
        if(iam >= 0) avgcr = avgcr + max(szero, prec%precv(il)%szratio)
      end if
    end do
    avgcr = avgcr / (nl-1)
    ctxt = prec%ctxt
    call psb_info(ctxt, iam, np)
    call psb_sum(ctxt, avgcr)
    prec%ag_data%avg_cr = avgcr/np
  end subroutine amg_c_cmp_avg_cr

  !
  ! Subroutines: amg_Tprec_free
  ! Version: complex
  !
  !  These routines deallocate the amg_Tprec_type data structures.
  !
  ! Arguments:
  !  p       -  type(amg_Tprec_type), input.
  !             The data structure to be deallocated.
  !  info    -  integer, output.
  !             error code.
  !
  subroutine amg_cprecfree(p, info)
    implicit none
    ! Arguments
    type(amg_cprec_type), intent(inout) :: p
    integer(psb_ipk_), intent(out)        :: info

    ! Local variables
    integer(psb_ipk_)   :: me, err_act, i
    character(len=20)   :: name

    info = psb_success_
    name = 'amg_cprecfree'
    call psb_erractionsave(err_act)
    if(psb_errstatus_fatal()) then
      info = psb_err_internal_error_
      return
    end if

    me = -1
    call p%free(info)
    return
  end subroutine amg_cprecfree

  subroutine amg_c_prec_free(prec, info)
    implicit none
    ! Arguments
    class(amg_cprec_type), intent(inout) :: prec
    integer(psb_ipk_), intent(out)        :: info

    ! Local variables
    integer(psb_ipk_)   :: me, err_act, i
    character(len=20)   :: name

    info = psb_success_
    name = 'amg_cprecfree'
    call psb_erractionsave(err_act)
    if(psb_errstatus_fatal()) then
      info = psb_err_internal_error_
      goto 9999
    end if

    me = -1
    if(allocated(prec%precv)) then
      do i = 1, prec%get_nlevs()
        call prec%precv(i)%free(info)
        if(psb_errstatus_fatal()) then
          info = psb_err_internal_error_
          call psb_errpush(info, name)
          goto 9999
        end if
      end do
      deallocate(prec%precv, stat=info)
    end if
    call psb_erractionrestore(err_act)
    return

  9999 call psb_error_handler(err_act)
    return
  end subroutine amg_c_prec_free

  subroutine amg_c_smoothers_free(prec, info)
    implicit none
    ! Arguments
    class(amg_cprec_type), intent(inout) :: prec
    integer(psb_ipk_), intent(out)        :: info

    ! Local variables
    integer(psb_ipk_)   :: me, err_act, i
    character(len=20)   :: name

    info = psb_success_
    name = 'amg_c_smoothers_free'
    call psb_erractionsave(err_act)
    if(psb_errstatus_fatal()) then
      info = psb_err_internal_error_
      goto 9999
    end if

    if(allocated(prec%precv)) then
      do i = 1, prec%get_nlevs()
        call prec%precv(i)%free_smoothers(info)
      end do
    end if

    call psb_erractionrestore(err_act)
    return

  9999 call psb_error_handler(err_act)
    return
  end subroutine amg_c_smoothers_free

  subroutine amg_c_hierarchy_free(prec, info)
    implicit none
    ! Arguments
    class(amg_cprec_type), intent(inout) :: prec
    integer(psb_ipk_), intent(out)        :: info

    ! Local variables
    integer(psb_ipk_)   :: me, err_act, i
    character(len=20)   :: name

    info = psb_success_
    name = 'amg_c_hierarchy_free'
    call psb_erractionsave(err_act)
    if(psb_errstatus_fatal()) then
      info = psb_err_internal_error_
      goto 9999
    end if

    me = -1
    write(0, *) 'Missing implementation '

    call psb_erractionrestore(err_act)
    return

  9999 call psb_error_handler(err_act)
    return
  end subroutine amg_c_hierarchy_free

  !
  ! Top level methods.
  !
  subroutine amg_c_apply2_mvect(prec, x, y, desc_data, info, trans, work)
    implicit none
    class(amg_cprec_type), intent(inout)      :: prec
    type(psb_c_multivect_type), intent(inout) :: x, y
    type(psb_desc_type), intent(in)           :: desc_data
    integer(psb_ipk_), intent(out)            :: info
    character(len=1), optional                      :: trans
    complex(psb_spk_), intent(inout), optional, target :: work(:)

    integer(psb_ipk_) :: err_act
    character(len=20) :: name = 'c_prec_apply'

    call psb_erractionsave(err_act)

    select type(prec)
      type is (amg_cprec_type)
        call amg_precapply(prec, x, y, desc_data, info, trans, work)

      class default
        info = psb_err_missing_override_method_
        call psb_errpush(info, name)
        goto 9999
    end select

    call psb_erractionrestore(err_act)
    return

  9999 call psb_error_handler(err_act)
    return
  end subroutine amg_c_apply2_mvect

  subroutine amg_c_apply1_mvect(prec, x, desc_data, info, trans, work)
    implicit none
    class(amg_cprec_type), intent(inout)      :: prec
    type(psb_c_multivect_type), intent(inout) :: x
    type(psb_desc_type), intent(in)           :: desc_data
    integer(psb_ipk_), intent(out)            :: info
    character(len=1), optional                      :: trans
    complex(psb_spk_), intent(inout), optional, target :: work(:)

    integer(psb_ipk_) :: err_act
    character(len=20) :: name = 'c_prec_apply'

    call psb_erractionsave(err_act)

    select type(prec)
      type is (amg_cprec_type)
        call amg_precapply(prec, x, desc_data, info, trans, work)

      class default
        info = psb_err_missing_override_method_
        call psb_errpush(info, name)
        goto 9999
    end select

    call psb_erractionrestore(err_act)
    return

  9999 call psb_error_handler(err_act)
    return
  end subroutine amg_c_apply1_mvect

  subroutine amg_c_apply2_mvect_col(prec, x, idx_x, y, idx_y, desc_data, info, trans, work)
    implicit none
    class(amg_cprec_type), intent(inout)      :: prec
    type(psb_c_multivect_type), intent(inout) :: x, y
    integer(psb_ipk_), intent(in)             :: idx_x, idx_y
    type(psb_desc_type), intent(in)           :: desc_data
    integer(psb_ipk_), intent(out)            :: info
    character(len=1), optional                      :: trans
    complex(psb_spk_), intent(inout), optional, target :: work(:)

    integer(psb_ipk_) :: err_act
    character(len=20) :: name = 'c_prec_apply'

    call psb_erractionsave(err_act)

    select type(prec)
      type is (amg_cprec_type)
        call amg_precapply(prec, x, idx_x, y, idx_y, desc_data, info, trans, work)

      class default
        info = psb_err_missing_override_method_
        call psb_errpush(info, name)
        goto 9999
    end select

    call psb_erractionrestore(err_act)
    return

  9999 call psb_error_handler(err_act)
    return
  end subroutine amg_c_apply2_mvect_col

  subroutine amg_c_apply1_mvect_col(prec, x, idx_x, desc_data, info, trans, work)
    implicit none
    class(amg_cprec_type), intent(inout)      :: prec
    type(psb_c_multivect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in)             :: idx_x
    type(psb_desc_type), intent(in)           :: desc_data
    integer(psb_ipk_), intent(out)            :: info
    character(len=1), optional                      :: trans
    complex(psb_spk_), intent(inout), optional, target :: work(:)

    integer(psb_ipk_) :: err_act
    character(len=20) :: name = 'c_prec_apply'

    call psb_erractionsave(err_act)

    select type(prec)
      type is (amg_cprec_type)
        call amg_precapply(prec, x, idx_x, desc_data, info, trans, work)

      class default
        info = psb_err_missing_override_method_
        call psb_errpush(info, name)
        goto 9999
    end select

    call psb_erractionrestore(err_act)
    return

  9999 call psb_error_handler(err_act)
    return
  end subroutine amg_c_apply1_mvect_col

  subroutine amg_c_apply2_vect(prec, x, y, desc_data, info, trans, work)
    implicit none
    class(amg_cprec_type), intent(inout)  :: prec
    type(psb_c_vect_type), intent(inout)   :: x, y
    type(psb_desc_type), intent(in)        :: desc_data
    integer(psb_ipk_), intent(out)         :: info
    character(len=1), optional                      :: trans
    complex(psb_spk_), intent(inout), optional, target :: work(:)
    integer(psb_ipk_) :: err_act
    character(len=20) :: name = 'c_prec_apply'

    call psb_erractionsave(err_act)

    select type(prec)
      type is (amg_cprec_type)
        call amg_precapply(prec, x, y, desc_data, info, trans, work)

      class default
        info = psb_err_missing_override_method_
        call psb_errpush(info, name)
        goto 9999
    end select

    call psb_erractionrestore(err_act)
    return

    9999 call psb_error_handler(err_act)
    return
  end subroutine amg_c_apply2_vect

  subroutine amg_c_apply1_vect(prec, x, desc_data, info, trans, work)
    implicit none
    class(amg_cprec_type), intent(inout)  :: prec
    type(psb_c_vect_type), intent(inout)   :: x
    type(psb_desc_type), intent(in)         :: desc_data
    integer(psb_ipk_), intent(out)          :: info
    character(len=1), optional                      :: trans
    complex(psb_spk_), intent(inout), optional, target :: work(:)
    integer(psb_ipk_) :: err_act
    character(len=20) :: name = 'c_prec_apply'

    call psb_erractionsave(err_act)

    select type(prec)
      type is (amg_cprec_type)
        call amg_precapply(prec, x, desc_data, info, trans, work)

      class default
        info = psb_err_missing_override_method_
        call psb_errpush(info, name)
        goto 9999
    end select

    call psb_erractionrestore(err_act)
    return

  9999 call psb_error_handler(err_act)
    return
  end subroutine amg_c_apply1_vect

  subroutine amg_c_apply2v(prec, x, y, desc_data, info, trans, work)
    implicit none
    class(amg_cprec_type), intent(inout)  :: prec
    complex(psb_spk_), intent(inout)         :: x(:), y(:)
    type(psb_desc_type), intent(in)       :: desc_data
    integer(psb_ipk_), intent(out)        :: info
    character(len=1), optional                      :: trans
    complex(psb_spk_), intent(inout), optional, target :: work(:)

    integer(psb_ipk_) :: err_act
    character(len=20) :: name = 'c_prec_apply'

    call psb_erractionsave(err_act)

    select type(prec)
      type is (amg_cprec_type)
        call amg_precapply(prec, x, y, desc_data, info, trans, work)

      class default
        info = psb_err_missing_override_method_
        call psb_errpush(info, name)
        goto 9999
    end select

    call psb_erractionrestore(err_act)
    return

  9999 call psb_error_handler(err_act)
    return
  end subroutine amg_c_apply2v

  subroutine amg_c_apply1v(prec, x, desc_data, info, trans)
    implicit none
    class(amg_cprec_type), intent(inout)  :: prec
    complex(psb_spk_), intent(inout)         :: x(:)
    type(psb_desc_type), intent(in)       :: desc_data
    integer(psb_ipk_), intent(out)        :: info
    character(len=1), optional  :: trans

    integer(psb_ipk_) :: err_act
    character(len=20) :: name = 'c_prec_apply'

    call psb_erractionsave(err_act)

    select type(prec)
      type is (amg_cprec_type)
        call amg_precapply(prec, x, desc_data, info, trans)

      class default
        info = psb_err_missing_override_method_
        call psb_errpush(info, name)
        goto 9999
    end select

    call psb_erractionrestore(err_act)
    return

  9999 call psb_error_handler(err_act)
    return
  end subroutine amg_c_apply1v

  subroutine amg_c_dump(prec, info, istart, iend, iproc, prefix, head, &
                        & ac, rp, smoother, solver, tprol, global_num)
    implicit none
    class(amg_cprec_type), intent(in)     :: prec
    integer(psb_ipk_), intent(out)          :: info
    integer(psb_ipk_), intent(in), optional :: istart, iend, iproc
    character(len=*), intent(in), optional  :: prefix, head
    logical, optional, intent(in)           :: smoother, solver, ac, rp, tprol, global_num

    integer(psb_ipk_)   :: i, j, il1, iln, lev
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_)   :: iam, np, iproc_
    character(len=80)   :: prefix_
    character(len=120)  :: fname ! len should be at least 20 more than
    
    !  len of prefix_
    info = psb_success_
    ctxt = prec%ctxt
    call psb_info(ctxt, iam, np)
    iln = prec%get_nlevs()

    if(present(istart)) then
      il1 = max(1, istart)
    else
      il1 = min(2, iln)
    end if

    if(present(iend)) iln = min(iln, iend)

    iproc_ = -1
    if(present(iproc)) iproc_ = iproc

    if((iproc_ == -1) .or. (iproc_ == iam)) then
      do lev = il1, iln
        call prec%precv(lev)%dump(lev, info, prefix = prefix, head = head, &
            & ac = ac, smoother = smoother, solver = solver, rp = rp, tprol = tprol, global_num = global_num)
      end do
    end if
  end subroutine amg_c_dump

  subroutine amg_c_cnv(prec, info, amold, vmold, imold)
    implicit none
    class(amg_cprec_type), intent(inout) :: prec
    integer(psb_ipk_), intent(out)       :: info
    class(psb_c_base_sparse_mat), intent(in), optional :: amold
    class(psb_c_base_vect_type), intent(in), optional  :: vmold
    class(psb_i_base_vect_type), intent(in), optional  :: imold

    integer(psb_ipk_) :: i

    info = psb_success_
    if(allocated(prec%precv)) then
      do i = 1, prec%get_nlevs()
        if(info == psb_success_) call prec%precv(i)%cnv(info, amold=amold, &
                                                      & vmold=vmold, imold=imold)
      end do
    end if
  end subroutine amg_c_cnv

  subroutine amg_c_clone(prec, precout, info)
    implicit none
    class(amg_cprec_type), intent(inout) :: prec
    class(psb_cprec_type), intent(inout) :: precout
    integer(psb_ipk_), intent(out)       :: info

    call precout%free(info)
    if(info == psb_success_) call amg_c_inner_clone(prec, precout, info)
  end subroutine amg_c_clone

  subroutine amg_c_inner_clone(prec, precout, info)
    implicit none
    class(amg_cprec_type), intent(inout)         :: prec
    class(psb_cprec_type), target, intent(inout) :: precout
    integer(psb_ipk_), intent(out)             :: info
    ! Local vars
    integer(psb_ipk_)   :: i, j, ln, lev
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_)   :: iam, np

    info = psb_success_
    select type(pout => precout)
      class is (amg_cprec_type)
        pout%ctxt          = prec%ctxt
        pout%ag_data       = prec%ag_data
        pout%outer_sweeps  = prec%outer_sweeps
        pout%nlevs         = prec%nlevs
        if(allocated(prec%precv)) then
          ln = prec%get_nlevs()
          allocate(pout%precv(ln), stat=info)
          if(info /= psb_success_) goto 9999
          if(ln >= 1) call prec%precv(1)%clone(pout%precv(1), info)

          do lev = 2, ln
            if(info /= psb_success_) exit
            !!$ write(0, *) 'Inner_clone must be checked and reimplemented! '
            call prec%precv(lev)%clone(pout%precv(lev), info)
            if(info == psb_success_) then
              pout%precv(lev)%base_a          => pout%precv(lev)%ac
              pout%precv(lev)%base_desc       => pout%precv(lev)%desc_ac
              pout%precv(lev)%linmap%p_desc_U => pout%precv(lev-1)%base_desc
              pout%precv(lev)%linmap%p_desc_V => pout%precv(lev)%base_desc
            end if
          end do
        end if
        if(allocated(prec%precv(1)%wrk)) call pout%allocate_wrk(info, vmold=prec%precv(1)%wrk%vx2l%v)

      class default
        write(0, *) 'Error: wrong out type'
        info = psb_err_invalid_input_
    end select
  9999 continue
  end subroutine amg_c_inner_clone

  subroutine c_prec_move_alloc(prec, b, info)
    use psb_base_mod
    implicit none
    class(amg_cprec_type), intent(inout) :: prec
    class(amg_cprec_type), intent(inout), target :: b
    integer(psb_ipk_), intent(out) :: info
    integer(psb_ipk_) :: i

    if(same_type_as(prec, b)) then
      if(allocated(b%precv)) then
        ! This might not be required if FINAL procedures are available.
        call b%free(info)
        if(info /= psb_success_) then
          !?????
    !!$      return
        endif
      end if
      b%ctxt         = prec%ctxt
      b%ag_data       = prec%ag_data
      b%outer_sweeps  = prec%outer_sweeps

      call move_alloc(prec%precv, b%precv)
      ! Fix the pointers except on level 1.
      do i = 2, size(b%precv)
        b%precv(i)%base_a           => b%precv(i)%ac
        b%precv(i)%base_desc        => b%precv(i)%desc_ac
        b%precv(i)%linmap%p_desc_U  => b%precv(i-1)%base_desc
        b%precv(i)%linmap%p_desc_V  => b%precv(i)%base_desc
      end do
    else
      write(0, *) 'Warning: PREC%move_alloc onto different type?'
      info = psb_err_internal_error_
    end if
  end subroutine c_prec_move_alloc

  subroutine amg_c_allocate_wrk(prec, info, vmold, desc)
    use psb_base_mod
    implicit none
    ! Arguments
    class(amg_cprec_type), intent(inout) :: prec
    integer(psb_ipk_), intent(out)        :: info
    class(psb_c_base_vect_type), intent(in), optional  :: vmold
    !
    ! In AMG the DESC optional argument is ignored, since
    ! the necessary info is contained in the various entries of the
    ! PRECV component.
    type(psb_desc_type), intent(in), optional  :: desc

    ! Local variables
    integer(psb_ipk_) :: me, err_act, i, j, level, nlev, nc2l
    character(len=20) :: name

    info = psb_success_
    name = 'amg_c_allocate_wrk'

    call psb_erractionsave(err_act)
    if(psb_errstatus_fatal()) then
      info = psb_err_internal_error_
      goto 9999
    end if

    nlev = prec%get_nlevs()
    level = 1
    do level = 1, nlev
      call prec%precv(level)%allocate_wrk(info, vmold=vmold)
      if(psb_errstatus_fatal()) then
        nc2l = prec%precv(level)%base_desc%get_local_cols()
        info = psb_err_alloc_request_
        call psb_errpush(info, name, i_err = (/2*nc2l/), a_err = 'complex(psb_spk_)')
        goto 9999
      end if
    end do

    call psb_erractionrestore(err_act)
    return

  9999 call psb_error_handler(err_act)
    return
  end subroutine amg_c_allocate_wrk

  subroutine amg_c_allocate_block_wrk(prec, info, ncols, mvmold, vmold)
    use psb_base_mod
    implicit none
    class(amg_cprec_type), target, intent(inout) :: prec
    integer(psb_ipk_), intent(out) :: info
    integer(psb_ipk_), intent(in) :: ncols
    class(psb_c_base_multivect_type), intent(in) :: mvmold
    class(psb_c_base_vect_type), optional, intent(in) :: vmold
    integer(psb_ipk_) :: level, nlev, i, nw, ierr
    type(psb_desc_type), pointer :: transfer_desc

    info = psb_err_invalid_mvect_size_
    if (ncols < 1) return
    info = psb_err_invalid_input_
    if (.not.allocated(prec%precv)) return
    info = psb_success_
    if (.not.prec%is_allocated_wrk()) call prec%allocate_wrk(info, vmold=vmold)
    if (info /= psb_success_) return

    nlev = prec%get_nlevs()
    do level = 1, nlev
      associate(lv => prec%precv(level), wk => prec%precv(level)%wrk)
        if (.not.lv%base_desc%is_valid()) cycle
        ! mv(4) is shared by prolongation to the finer level and restriction
        ! to the coarser level. Either map may need a larger halo than A.
        transfer_desc => lv%base_desc
        if (level > 1) then
          if (lv%linmap%get_kind() == psb_map_gen_linear_) then
            if (lv%linmap%desc_V%get_local_cols() > transfer_desc%get_local_cols()) &
              & transfer_desc => lv%linmap%desc_V
          end if
        end if
        if (level < nlev) then
          associate(map => prec%precv(level+1)%linmap)
            if (map%get_kind() == psb_map_gen_linear_) then
              if (map%desc_U%get_local_cols() > transfer_desc%get_local_cols()) &
                & transfer_desc => map%desc_U
            end if
          end associate
        end if
        nw = 4 + size(wk%wv)
        if (allocated(wk%mv)) then
          if (size(wk%mv) == nw) then
            if (wk%mv(1)%get_ncols() == ncols .and. same_type_as(wk%mv(1)%v,mvmold) .and. &
              & wk%mv(4)%get_nrows() >= transfer_desc%get_local_cols()) cycle
          end if
          call wk%free_block(info)
          if (info /= psb_success_) return
        end if
        allocate(wk%mv(nw),stat=info)
        if (info /= psb_success_) then
          info = psb_err_alloc_dealloc_
          return
        end if
        do i = 1, nw
          if (i == 4) then
            call psb_geasb(wk%mv(i),transfer_desc,info,n=ncols,mold=mvmold,scratch=.true.)
          else
            call psb_geasb(wk%mv(i),lv%base_desc,info,n=ncols,mold=mvmold,scratch=.true.)
          end if
          if (info /= psb_success_) then
            call wk%free_block(ierr)
            return
          end if
        end do
      end associate
    end do
  end subroutine amg_c_allocate_block_wrk

  subroutine amg_c_free_wrk(prec, info)
    use psb_base_mod
    implicit none
    ! Arguments
    class(amg_cprec_type), intent(inout) :: prec
    integer(psb_ipk_), intent(out)        :: info

    ! Local variables
    integer(psb_ipk_) :: me, err_act, i, j, level, nlev, nc2l
    character(len=20) :: name

    info = psb_success_
    name = 'amg_c_free_wrk'

    call psb_erractionsave(err_act)
    if(psb_errstatus_fatal()) then
      info = psb_err_internal_error_
      goto 9999
    end if

    if(allocated(prec%precv)) then
      nlev = prec%get_nlevs()
      do level = 1, nlev
        call prec%precv(level)%free_wrk(info)
      end do
    end if

    call psb_erractionrestore(err_act)
    return

  9999 call psb_error_handler(err_act)
    return
  end subroutine amg_c_free_wrk

  function amg_c_is_allocated_wrk(prec) result(res)
    use psb_base_mod
    implicit none
    ! Arguments
    class(amg_cprec_type), intent(in) :: prec
    logical :: res

    res = .false.
    if(.not.allocated(prec%precv)) return
    res = allocated(prec%precv(1)%wrk)
  end function amg_c_is_allocated_wrk
end module amg_c_prec_type
