module m_simulation_qed

#include "os-config.h"
#include "os-preprocess.fpp"

use m_simulation
use m_system

! this is just meant to prevent re-exporting m_simulation symbols, everything is public
private

type, extends( t_simulation ) :: t_simulation_qed

contains

   procedure :: allocate_objs      => allocate_objs_qed

end type t_simulation_qed

public :: t_simulation_qed

contains

!-----------------------------------------------------------------------------------------
! Initialize simulation objects
!-----------------------------------------------------------------------------------------
subroutine allocate_objs_qed( sim )

  use m_particles_qed

  implicit none

  class( t_simulation_qed ), intent(inout) :: sim

  SCR_ROOT('Allocating QED particle objects.')

  allocate( t_particles_qed :: sim%part )

  ! allocate any remaining objects in superclass
  call sim % t_simulation % allocate_objs()

end subroutine allocate_objs_qed


end module m_simulation_qed