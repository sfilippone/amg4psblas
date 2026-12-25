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
subroutine amg_c_base_solver_apply_vect(alpha, sv, x, beta, y, &
                  & desc_data, trans, work, wv, info, init, initu)
  use psb_base_mod
  use amg_c_base_solver_mod, amg_protect_name => amg_c_base_solver_apply_vect
  implicit none 
  complex(psb_spk_), intent(in)                    :: alpha, beta
  class(amg_c_base_solver_type), intent(inout)  :: sv
  type(psb_c_vect_type), intent(inout)          :: x, y
  type(psb_desc_type), intent(in)               :: desc_data
  character(len=1), intent(in)                  :: trans
  complex(psb_spk_), target, intent(inout)         :: work(:)
  type(psb_c_vect_type), intent(inout)          :: wv(:)
  integer(psb_ipk_), intent(out)                :: info
  character, intent(in), optional                 :: init
  type(psb_c_vect_type), intent(inout), optional  :: initu

  ! Local variables
  integer(psb_ipk_) :: err_act
  character(len=20) :: name = 'c_base_solver_apply_vect'

  call psb_erractionsave(err_act)

  info = psb_err_missing_override_method_
  call psb_errpush(info,name)
  goto 9999 

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(err_act)
  return
end subroutine amg_c_base_solver_apply_vect

subroutine amg_c_base_solver_apply_vect_mvect(alpha, sv, x, beta, y, idx_y, &
                  & desc_data, trans, work, wv, info, init, initu)
  use psb_base_mod
  use amg_c_base_solver_mod, amg_protect_name => amg_c_base_solver_apply_vect_mvect
  implicit none 
  complex(psb_spk_), intent(in)                    :: alpha, beta
  class(amg_c_base_solver_type), intent(inout)  :: sv
  type(psb_c_vect_type), intent(inout)          :: x
  type(psb_c_multivect_type), intent(inout)     :: y
  integer(psb_ipk_), intent(in)                 :: idx_y
  type(psb_desc_type), intent(in)               :: desc_data
  character(len=1), intent(in)                  :: trans
  complex(psb_spk_), target, intent(inout)         :: work(:)
  type(psb_c_vect_type), intent(inout)          :: wv(:)
  integer(psb_ipk_), intent(out)                :: info
  character, intent(in), optional                 :: init
  type(psb_c_vect_type), intent(inout), optional  :: initu

  ! Local variables
  integer(psb_ipk_) :: err_act
  character(len=20) :: name = 'c_base_solver_apply_vect_mvect'

  call psb_erractionsave(err_act)

  info = psb_err_missing_override_method_
  call psb_errpush(info, name)
  goto 9999 

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(err_act)
  return
end subroutine amg_c_base_solver_apply_vect_mvect

subroutine amg_c_base_solver_apply_mvect_vect(alpha, sv, x, idx_x, beta, y, &
                  & desc_data, trans, work, wv, info, init, initu)
  use psb_base_mod
  use amg_c_base_solver_mod, amg_protect_name => amg_c_base_solver_apply_mvect_vect
  implicit none 
  complex(psb_spk_), intent(in)                    :: alpha, beta
  class(amg_c_base_solver_type), intent(inout)  :: sv
  type(psb_c_multivect_type), intent(inout)     :: x
  integer(psb_ipk_), intent(in)                 :: idx_x
  type(psb_c_vect_type), intent(inout)          :: y
  type(psb_desc_type), intent(in)               :: desc_data
  character(len=1), intent(in)                  :: trans
  complex(psb_spk_), target, intent(inout)         :: work(:)
  type(psb_c_vect_type), intent(inout)          :: wv(:)
  integer(psb_ipk_), intent(out)                :: info
  character, intent(in), optional                 :: init
  type(psb_c_vect_type), intent(inout), optional  :: initu

  ! Local variables
  integer(psb_ipk_) :: err_act
  character(len=20) :: name = 'c_base_solver_apply_mvect_vect'

  call psb_erractionsave(err_act)

  info = psb_err_missing_override_method_
  call psb_errpush(info, name)
  goto 9999 

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(err_act)
  return
end subroutine amg_c_base_solver_apply_mvect_vect

subroutine amg_c_base_solver_apply_mvect_col(alpha, sv, x, idx_x, beta, y, idx_y, &
                  & desc_data, trans, work, wv, info, init, initu)
  use psb_base_mod
  use amg_c_base_solver_mod, amg_protect_name => amg_c_base_solver_apply_mvect_col
  implicit none 
  complex(psb_spk_), intent(in)                    :: alpha, beta
  class(amg_c_base_solver_type), intent(inout)  :: sv
  type(psb_c_multivect_type), intent(inout)     :: x, y
  integer(psb_ipk_), intent(in)                 :: idx_x, idx_y
  type(psb_desc_type), intent(in)               :: desc_data
  character(len=1), intent(in)                  :: trans
  complex(psb_spk_), target, intent(inout)         :: work(:)
  type(psb_c_vect_type), intent(inout)          :: wv(:)
  integer(psb_ipk_), intent(out)                :: info
  character, intent(in), optional                 :: init
  type(psb_c_vect_type), intent(inout), optional  :: initu

  ! Local variables
  integer(psb_ipk_) :: err_act
  character(len=20) :: name = 'c_base_solver_apply_mvect_col'

  call psb_erractionsave(err_act)

  info = psb_err_missing_override_method_
  call psb_errpush(info, name)
  goto 9999 

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(err_act)
  return
end subroutine amg_c_base_solver_apply_mvect_col

subroutine amg_c_base_solver_apply_mvect(alpha, sv, x, beta, y, &
              & desc_data, trans, work, wv, info, init, initu)
  use psb_base_mod
  use amg_c_base_solver_mod, amg_protect_name => amg_c_base_solver_apply_mvect
  implicit none
  complex(psb_spk_), intent(in)                    :: alpha, beta
  class(amg_c_base_solver_type), intent(inout)  :: sv
  type(psb_c_multivect_type), intent(inout)          :: x, y
  type(psb_desc_type), intent(in)               :: desc_data
  character(len=1), intent(in)                  :: trans
  complex(psb_spk_), target, intent(inout)         :: work(:)
  type(psb_c_multivect_type), intent(inout)          :: wv(:)
  integer(psb_ipk_), intent(out)                :: info
  character, intent(in), optional                 :: init
  type(psb_c_multivect_type), intent(inout), optional  :: initu

  ! Compatibility for local and external solvers exposing only a vector solve.
  type(psb_c_vect_type) :: vx, vy, vu, vw(size(wv))
  integer(psb_ipk_) :: i, j, ierr
  logical :: copy_y

  copy_y = (beta /= czero)
  if (present(init)) copy_y = copy_y.or.(psb_toupper(init) == 'Y')
  call psb_geasb(vx,desc_data,info,scratch=.true.)
  if (info == psb_success_) call psb_geasb(vy,desc_data,info,scratch=.true.)
  if (present(initu).and.(info == psb_success_)) call psb_geasb(vu,desc_data,info,scratch=.true.)
  do i = 1, size(vw)
    if (info /= psb_success_) exit
    call psb_geasb(vw(i),desc_data,info,scratch=.true.)
  end do
  do j = 1, x%get_ncols()
    if (info /= psb_success_) exit
    call psb_geaxpby(cone,x,j,czero,vx,desc_data,info)
    if (info /= psb_success_) exit
    if (copy_y) call psb_geaxpby(cone,y,j,czero,vy,desc_data,info)
    if (info /= psb_success_) exit
    if (present(initu)) then
      call psb_geaxpby(cone,initu,j,czero,vu,desc_data,info)
      if (info /= psb_success_) exit
      call sv%apply(alpha,vx,beta,vy,desc_data,trans,work,vw,info,init,vu)
    else
      call sv%apply(alpha,vx,beta,vy,desc_data,trans,work,vw,info,init)
    end if
    if (info /= psb_success_) exit
    call psb_geaxpby(cone,vy,czero,y,j,desc_data,info)
  end do
  call vx%free(ierr)
  call vy%free(ierr)
  if (present(initu)) call vu%free(ierr)
  do i = 1, size(vw)
    call vw(i)%free(ierr)
  end do

end subroutine amg_c_base_solver_apply_mvect
