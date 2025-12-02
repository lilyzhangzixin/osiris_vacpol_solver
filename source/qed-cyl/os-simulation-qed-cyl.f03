module m_simulation_qedcyl

#include "os-config.h"
#include "os-preprocess.fpp"

use m_system
use m_simulation_cyl_modes, only: t_simulation_cyl_modes
use m_particles_qedcyl,        only: t_particles_qedcyl

implicit none

private

type, extends( t_simulation_cyl_modes ) :: t_simulation_qedcyl

contains
  procedure :: allocate_objs => allocate_objs_qedcyl

end type t_simulation_qedcyl

public :: t_simulation_qedcyl

contains

!-----------------------------------------------------------------------------------------
! Initialize simulation objects
!-----------------------------------------------------------------------------------------
subroutine allocate_objs_qedcyl( sim )

  implicit none

  class( t_simulation_qedcyl ), intent(inout) :: sim

  SCR_ROOT('Allocating QEDCYL objects.')

  allocate( t_particles_qedcyl :: sim%part )

  ! allocate any remaining objects in superclass
  call sim % t_simulation_cyl_modes % allocate_objs()

end subroutine allocate_objs_qedcyl




end module m_simulation_qedcyl
