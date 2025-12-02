! This file is meant to be included by os-emf-define.f03


integer, parameter, public :: p_maxlen_emf_solver_name = 32

type, abstract, public :: t_emf_solver
use m_vdf_define, only: t_vdf 
  integer :: gir_pos
!-------Lily's added QED bits---------
  type( t_vdf ) :: e12, b12
  ! invariant quantities
  type( t_vdf ) :: inv1,inv2,inv112, inv212
    ! polarization and magnetization
  type( t_vdf ) :: p,m12
  ! copies of B, P, M , inv made
  type( t_vdf ) :: bcopy, ecopy, pcopy, mcopy
  type( t_vdf ) :: inv1copy, inv112copy, inv2copy, inv212copy
  type( t_vdf ), pointer :: e12_part =>null(), b12_part => null()
  ! em field values for qed interpolation
  type( t_vdf ), pointer :: b_part_00 => null(), e_part_00 => null()
  type( t_vdf ), pointer :: b_part_01 => null(), e_part_01 => null()
  type( t_vdf ), pointer :: b_part_10 => null(), e_part_10 => null()
  type( t_vdf ), pointer :: b_part_11 => null(), e_part_11 => null()
 
  ! invariants for 2D code -> to be generalized for 1D case
  type( t_vdf ), pointer :: inv1_00 => null(), inv2_00 => null()
  type( t_vdf ), pointer :: inv1_01 => null(), inv2_01 => null()
  type( t_vdf ), pointer :: inv1_10 => null(), inv2_10 => null()
  type( t_vdf ), pointer :: inv1_11 => null(), inv2_11 => null()

  ! magnetization for 2D code -> to be generalized for 1D case
  type( t_vdf ), pointer :: m_00 => null()
  type( t_vdf ), pointer :: m_01 => null()
  type( t_vdf ), pointer :: m_10 => null()
  type( t_vdf ), pointer :: m_11 => null()

  ! invariants for 3D code -> to be generalized for 2D case
  type( t_vdf ), pointer :: inv1_001 => null(), inv2_001 => null()
  type( t_vdf ), pointer :: inv1_010 => null(), inv2_010 => null()
  type( t_vdf ), pointer :: inv1_100 => null(), inv2_100 => null()
  type( t_vdf ), pointer :: inv1_011 => null(), inv2_011 => null()
  type( t_vdf ), pointer :: inv1_101 => null(), inv2_101 => null()
  type( t_vdf ), pointer :: inv1_110 => null(), inv2_110 => null()
  type( t_vdf ), pointer :: inv1_111 => null(), inv2_111 => null()

  ! magnetization for 3D code -> to be generalized for 2D case
  type( t_vdf ), pointer :: m_011 => null()
  type( t_vdf ), pointer :: m_101 => null()
  type( t_vdf ), pointer :: m_110 => null()

  ! em field values for qed interpolation 3D
  type( t_vdf ), pointer :: b_part_001 => null(), e_part_110 => null()
  type( t_vdf ), pointer :: b_part_100 => null(), e_part_011 => null()
  type( t_vdf ), pointer :: b_part_010 => null(), e_part_101 => null()
  type( t_vdf ), pointer :: b_part_111 => null(), e_part_111 => null()
  type( t_vdf ), pointer :: b_part_011 => null(), e_part_100 => null()
  type( t_vdf ), pointer :: b_part_101 => null(), e_part_010 => null()
  type( t_vdf ), pointer :: b_part_110 => null(), e_part_001 => null()
 
  !-------end---------
contains
  procedure(init_emf_solver), deferred :: init
  procedure(advance_emf_solver), deferred  :: advance
  procedure(min_gc_emf_solver), deferred  :: min_gc
  procedure(name_emf_solver), deferred  :: name
  procedure(read_input_emf_solver), deferred  :: read_input
  procedure(test_stability_emf_solver), deferred :: test_stability
  procedure :: cleanup => cleanup_emf_solver
end type

abstract interface
  subroutine init_emf_solver( this, gix_pos, coords )
    import t_emf_solver
    class( t_emf_solver ), intent(inout) :: this
    integer, intent(in), dimension(:) :: gix_pos
    integer, intent(in) :: coords
  end subroutine
end interface

abstract interface
  subroutine advance_emf_solver( this, e, b, jay, dt, bnd_con, no_co,send_msg, recv_msg  )
    import t_emf_solver, t_vdf, p_double, t_emf_bound, t_node_conf,t_vdf_msg
    class( t_emf_solver ), intent(inout) :: this
    class( t_vdf ), intent(inout) :: e, b, jay
    real(p_double), intent(in) :: dt
    class( t_emf_bound ), intent(inout) :: bnd_con
    type( t_node_conf ), intent(in) :: no_co
    type(t_vdf_msg), dimension(2), intent(inout) :: send_msg, recv_msg
  end subroutine
end interface

abstract interface
  subroutine min_gc_emf_solver( this, min_gc )
    import t_emf_solver, p_x_dim
    class( t_emf_solver ), intent(in) :: this
    integer, dimension(:,:), intent(inout) :: min_gc
  end subroutine
end interface

abstract interface
  function name_emf_solver( this )
    import t_emf_solver, p_maxlen_emf_solver_name
    class( t_emf_solver ), intent(in) :: this
    character( len = p_maxlen_emf_solver_name ) :: name_emf_solver
  end function name_emf_solver
end interface

abstract interface
  subroutine read_input_emf_solver( this, input_file, dx, dt )
    import t_emf_solver, t_input_file, p_double
    class( t_emf_solver ), intent(inout) :: this
    class( t_input_file ), intent(inout) :: input_file
    real(p_double), dimension(:), intent(in) :: dx
    real(p_double), intent(in) :: dt
  end subroutine read_input_emf_solver
end interface

abstract interface
  subroutine test_stability_emf_solver( this, dt, dx )
    import t_emf_solver, p_double
    class( t_emf_solver ), intent(in) :: this
    real(p_double), intent(in)  ::  dt
    real(p_double), dimension(:), intent(in)  ::  dx
  end subroutine test_stability_emf_solver
end interface  

! Most solvers don't use the cleanup feature, so a simple subroutine is defined
! in os-emf-solver that doesn't do anything
interface
  subroutine cleanup_emf_solver( this )
    import t_emf_solver
    class( t_emf_solver ), intent(inout) :: this
  end subroutine cleanup_emf_solver
end interface

