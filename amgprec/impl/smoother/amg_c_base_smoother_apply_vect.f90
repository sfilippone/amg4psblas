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
subroutine amg_c_base_smoother_apply_vect(alpha, sm, x, beta, y, &
                  & desc_data, trans, sweeps, work, wv, info, init, initu)
  use psb_base_mod
  use amg_c_base_smoother_mod, amg_protect_name => amg_c_base_smoother_apply_vect
  implicit none 
  complex(psb_spk_), intent(in)                      :: alpha, beta
  class(amg_c_base_smoother_type), intent(inout)  :: sm
  type(psb_c_vect_type), intent(inout)            :: x, y
  type(psb_desc_type), intent(in)                 :: desc_data
  character(len=1), intent(in)                    :: trans
  integer(psb_ipk_), intent(in)                   :: sweeps
  complex(psb_spk_), target, intent(inout)           :: work(:)
  type(psb_c_vect_type), intent(inout)            :: wv(:)
  integer(psb_ipk_), intent(out)                  :: info
  character, intent(in), optional                 :: init
  type(psb_c_vect_type), intent(inout), optional  :: initu
  
  ! Local variables
  integer(psb_ipk_) :: err_act
  character(len=20) :: name = 'c_base_smoother_apply'

  call psb_erractionsave(err_act)
  info = psb_success_

  if(sweeps == 0) then  
    !
    ! K^0 = I
    ! zero sweeps of any smoother is just the identity.
    !
    call psb_geaxpby(alpha, x, beta, y, desc_data, info) 

  else
    if(allocated(sm%sv)) then
      call sm%sv%apply(alpha, x, beta, y, desc_data, trans, work, wv, info, &
                        init = init, initu = initu)
    else
      info = 1121 !psb_err_invalid_mat_state_ ?
    endif
  end if

  if(info /= psb_success_) then 
    call psb_errpush(info, name)
    goto 9999 
  end if

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(err_act)
  return
end subroutine amg_c_base_smoother_apply_vect

subroutine amg_c_base_smoother_apply_vect_mvect(alpha, sm, x, beta, y, idx_y, &
                  & desc_data, trans, sweeps, work, wv, info, init, initu)
  use psb_base_mod
  use amg_c_base_smoother_mod, amg_protect_name => amg_c_base_smoother_apply_vect_mvect
  implicit none 
  complex(psb_spk_), intent(in)                      :: alpha, beta
  class(amg_c_base_smoother_type), intent(inout)  :: sm
  type(psb_c_vect_type), intent(inout)            :: x
  type(psb_c_multivect_type), intent(inout)       :: y
  integer(psb_ipk_), intent(in)                   :: idx_y
  type(psb_desc_type), intent(in)                 :: desc_data
  character(len=1), intent(in)                    :: trans
  integer(psb_ipk_), intent(in)                   :: sweeps
  complex(psb_spk_), target, intent(inout)           :: work(:)
  type(psb_c_vect_type), intent(inout)            :: wv(:)
  integer(psb_ipk_), intent(out)                  :: info
  character, intent(in), optional                 :: init
  type(psb_c_vect_type), intent(inout), optional  :: initu
  
  ! Local variables
  integer(psb_ipk_) :: err_act
  character(len=20) :: name = 'c_base_smoother_apply'

  call psb_erractionsave(err_act)
  info = psb_success_

  if(sweeps == 0) then  
    !
    ! K^0 = I
    ! zero sweeps of any smoother is just the identity.
    !
    call psb_geaxpby(alpha, x, beta, y, idx_y, desc_data, info) 

  else
    if(allocated(sm%sv)) then
      call sm%sv%apply(alpha, x, beta, y, idx_y, desc_data, trans, work, wv, info, &
                        init = init, initu = initu)
    else
      info = 1121 !psb_err_invalid_mat_state_ ?
    endif
  end if

  if(info /= psb_success_) then 
    call psb_errpush(info, name)
    goto 9999 
  end if

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(err_act)
  return
end subroutine amg_c_base_smoother_apply_vect_mvect

subroutine amg_c_base_smoother_apply_mvect_vect(alpha, sm, x, idx_x, beta, y, &
                  & desc_data, trans, sweeps, work, wv, info, init, initu)
  use psb_base_mod
  use amg_c_base_smoother_mod, amg_protect_name => amg_c_base_smoother_apply_mvect_vect
  implicit none 
  complex(psb_spk_), intent(in)                      :: alpha, beta
  class(amg_c_base_smoother_type), intent(inout)  :: sm
  type(psb_c_multivect_type), intent(inout)       :: x
  integer(psb_ipk_), intent(in)                   :: idx_x
  type(psb_c_vect_type), intent(inout)            :: y
  type(psb_desc_type), intent(in)                 :: desc_data
  character(len=1), intent(in)                    :: trans
  integer(psb_ipk_), intent(in)                   :: sweeps
  complex(psb_spk_), target, intent(inout)           :: work(:)
  type(psb_c_vect_type), intent(inout)            :: wv(:)
  integer(psb_ipk_), intent(out)                  :: info
  character, intent(in), optional                 :: init
  type(psb_c_vect_type), intent(inout), optional  :: initu
  
  ! Local variables
  integer(psb_ipk_) :: err_act
  character(len=20) :: name = 'c_base_smoother_apply'

  call psb_erractionsave(err_act)
  info = psb_success_

  if(sweeps == 0) then  
    !
    ! K^0 = I
    ! zero sweeps of any smoother is just the identity.
    !
    call psb_geaxpby(alpha, x, idx_x, beta, y, desc_data, info) 

  else
    if(allocated(sm%sv)) then
      call sm%sv%apply(alpha, x, idx_x, beta, y, desc_data, trans, work, wv, info, &
                        init = init, initu = initu)
    else
      info = 1121 !psb_err_invalid_mat_state_ ?
    endif
  end if

  if(info /= psb_success_) then 
    call psb_errpush(info, name)
    goto 9999 
  end if

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(err_act)
  return
end subroutine amg_c_base_smoother_apply_mvect_vect

subroutine amg_c_base_smoother_apply_mvect_col(alpha, sm, x, idx_x, beta, y, idx_y, &
                  & desc_data, trans, sweeps, work, wv, info, init, initu)
  use psb_base_mod
  use amg_c_base_smoother_mod, amg_protect_name => amg_c_base_smoother_apply_mvect_col
  implicit none 
  complex(psb_spk_), intent(in)                      :: alpha, beta
  class(amg_c_base_smoother_type), intent(inout)  :: sm
  type(psb_c_multivect_type), intent(inout)       :: x, y
  integer(psb_ipk_), intent(in)                   :: idx_x, idx_y
  type(psb_desc_type), intent(in)                 :: desc_data
  character(len=1), intent(in)                    :: trans
  integer(psb_ipk_), intent(in)                   :: sweeps
  complex(psb_spk_), target, intent(inout)           :: work(:)
  type(psb_c_vect_type), intent(inout)            :: wv(:)
  integer(psb_ipk_), intent(out)                  :: info
  character, intent(in), optional                 :: init
  type(psb_c_vect_type), intent(inout), optional  :: initu
  
  ! Local variables
  integer(psb_ipk_) :: err_act
  character(len=20) :: name = 'c_base_smoother_apply'

  call psb_erractionsave(err_act)
  info = psb_success_

  if(sweeps == 0) then  
    !
    ! K^0 = I
    ! zero sweeps of any smoother is just the identity.
    !
    call psb_geaxpby(alpha, x, idx_x, beta, y, idx_y, desc_data, info) 

  else
    if(allocated(sm%sv)) then
      call sm%sv%apply(alpha, x, idx_x, beta, y, idx_y, desc_data, trans, work, wv, info, &
                        init = init, initu = initu)
    else
      info = 1121 !psb_err_invalid_mat_state_ ?
    endif
  end if

  if(info /= psb_success_) then 
    call psb_errpush(info, name)
    goto 9999 
  end if

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(err_act)
  return
end subroutine amg_c_base_smoother_apply_mvect_col

subroutine amg_c_base_smoother_apply_mvect(alpha, sm, x, beta, y, &
              & desc_data, trans, sweeps, work, wv, info, init, initu)
  use psb_base_mod
  use amg_c_base_smoother_mod, amg_protect_name => amg_c_base_smoother_apply_mvect
  implicit none
  complex(psb_spk_), intent(in)                      :: alpha, beta
  class(amg_c_base_smoother_type), intent(inout)  :: sm
  type(psb_c_multivect_type), intent(inout)            :: x, y
  type(psb_desc_type), intent(in)                 :: desc_data
  character(len=1), intent(in)                    :: trans
  integer(psb_ipk_), intent(in)                   :: sweeps
  complex(psb_spk_), target, intent(inout)           :: work(:)
  type(psb_c_multivect_type), intent(inout)            :: wv(:)
  integer(psb_ipk_), intent(out)                  :: info
  character, intent(in), optional                 :: init
  type(psb_c_multivect_type), intent(inout), optional  :: initu

  if (sweeps == 0) then
    call psb_geaxpby(alpha,x,beta,y,desc_data,info)
  else if (.not.allocated(sm%sv)) then
    info = psb_err_invalid_input_
  else
    call sm%sv%apply(alpha,x,beta,y,desc_data,trans,work,wv,info,init,initu)
  end if

end subroutine amg_c_base_smoother_apply_mvect
