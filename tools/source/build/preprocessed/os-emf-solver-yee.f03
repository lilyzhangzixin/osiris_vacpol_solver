# 0 "emf/solver/os-emf-solver-yee.f03"
# 0 "<built-in>"
# 0 "<command-line>"
# 1 "emf/solver/os-emf-solver-yee.f03"
!-----------------------------------------------------------------------------------------
! Yee solver
! K. YEE, NUMERICAL SOLUTION OF INITIAL BOUNDARY VALUE PROBLEMS INVOLVING MAXWELLS
! EQUATIONS IN ISOTROPIC MEDIA, IEEE Transactions on Antenna Propagation, vol. 14,
! no. 3, pp. 302-307, 1966.
!-----------------------------------------------------------------------------------------

# 1 "./os-config.h" 1
! Configuration file for osiris

! ----------------------------------------------------------------------------------------
! Algorithm options
! ----------------------------------------------------------------------------------------

! ----------------------------------------------------------------------------------------
! System options
! ----------------------------------------------------------------------------------------

! MPI supports MPI_IN_PLACE in global operations
!#define 1

! Use OpenMP
!#define 1

! Use SIMD optimized code
!#define SIMD
!#define SIMD_SSE
!#define SIMD_AVX
!#define SIMD_BGQ
!#define SIMD_MIC

! Use SION for checkpointing (not available on all systems)
!#define __RST_IO__ = __RST_SION__

! Use log files
!#define __USE_LOG__

! Use MPE for logging and profiling
!#define __USE_MPE__

! Compiler does not fully support the sizeof intrinsic which is a Fortran 2003 feature
!#define __NO_SIZEOF__

! Use the PAPI library for profiling
!#define __USE_PAPI__


! ----------------------------------------------------------------------------------------
! Distribution Options
! ----------------------------------------------------------------------------------------
!
! Optional modules to be removed for distribution
! These are all turned on by default unless the __DISTRO__ preprocessor macro is defined
!
! ----------------------------------------------------------------------------------------



! Include Ionization module


! Include binary collisions module


! Include particle tracking module


! Include perfectly matched layers boundary conditions for EMF


! Include spin advance module which is disabled by default
! #define __HAS_SPIN__

! Include a debug flag for cylindrical modes simulations
! #define __CYL_MODES_DEBUG__

! Compile functions for reporting B fields in the RaDiO module
! #define __HAS_RAD_BFLD__
# 9 "emf/solver/os-emf-solver-yee.f03" 2
# 1 "./os-preprocess.fpp" 1
!
! File: os-preprocess.fpp
!
! A set of preprocessing macros for osiris, and the fpp/cpp preprocessor
!
!



! Macros for the IBM CPP/GNU preprocessor




! Assertion macro



! Debug functions
# 33 "./os-preprocess.fpp"
! SCR hostname functions







! LOG functions




! ERROR functions






! WARNING functions




! functions for restart io
# 10 "emf/solver/os-emf-solver-yee.f03" 2

module m_emf_solver_yee

use m_parameters
use m_emf_define
use m_vdf_define
use m_input_file
use m_vdf_comm
use m_node_conf
private

type, extends( t_emf_solver ), public :: t_emf_solver_yee

    procedure(dedt_yee), pointer :: dedt => null()
    procedure(dbdt_yee), pointer :: dbdt => null()
    procedure (nldedt_yee), pointer:: nldedt => null()
    procedure (nldbdt_yee), pointer:: nldbdt => null()
    procedure (copymag_yee), pointer:: copymag => null()
    procedure (copyb_yee), pointer:: copyb => null()
    procedure (invariant_yee), pointer:: invariant => null()
    procedure (define_pm_yee), pointer:: define_pm => null()
    procedure (qed_interp_yee), pointer:: qed_interp => null()


contains

    procedure :: init => init_yee
    procedure :: advance => advance_yee
    procedure :: min_gc => min_gc_yee
    procedure :: name => name_yee
    procedure :: read_input => read_input_yee
    procedure :: test_stability => test_stability_yee

end type t_emf_solver_yee

interface
    subroutine dedt_yee( this, e, b, jay, dt )
        import t_emf_solver_yee, t_vdf, p_double
        class( t_emf_solver_yee ), intent(in) :: this
        type( t_vdf ), intent(inout) :: e
        type( t_vdf ), intent(in) :: b, jay
        real(p_double), intent(in) :: dt
    end subroutine
end interface

interface
    subroutine dbdt_yee( this, b, e, dt )
        import t_emf_solver_yee, t_vdf, p_double
        class( t_emf_solver_yee ), intent(in) :: this
        type( t_vdf ), intent(inout) :: b
        type( t_vdf ), intent(in) :: e
        real(p_double), intent(in) :: dt
    end subroutine
end interface

interface
    subroutine invariant_yee( this, e, b, no_co, send_msg, recv_msg)
        import t_emf_solver_yee, t_vdf, t_node_conf, t_vdf_msg
        class( t_emf_solver_yee ), intent(inout) :: this
        type( t_vdf ), intent(inout) :: e, b
        type( t_node_conf ), intent(in) :: no_co
        type(t_vdf_msg), dimension(2), intent(inout) :: send_msg, recv_msg
    end subroutine
end interface

interface
    subroutine define_pm_yee( this, e, b, csi, no_co, send_msg, recv_msg)
        import t_emf_solver_yee, t_vdf, t_node_conf, t_vdf_msg, p_k_fld
        class( t_emf_solver_yee ), intent(inout) :: this
        type( t_vdf ), intent(inout) :: e, b
        real(p_k_fld), intent(in) :: csi
        type( t_node_conf ), intent(in) :: no_co
        type(t_vdf_msg), dimension(2), intent(inout) :: send_msg, recv_msg
    end subroutine
end interface

interface
    subroutine nldedt_yee( this, e, b, csi, dt, no_co, send_msg, recv_msg)
        import t_emf_solver_yee, t_vdf, p_double, p_k_fld, t_node_conf, t_vdf_msg
        class( t_emf_solver_yee ), intent(inout) :: this
        type( t_vdf ), intent(inout) :: e, b
        real(p_double), intent(in) :: dt
        real(p_k_fld), intent(inout) :: csi
        type( t_node_conf ), intent(in) :: no_co
        type(t_vdf_msg), dimension(2), intent(inout) :: send_msg, recv_msg
    end subroutine
end interface

interface
    subroutine nldbdt_yee( this, b, e, dt)
        import t_emf_solver_yee, t_vdf, p_double, t_node_conf, t_vdf_msg
        class( t_emf_solver_yee ), intent(inout) :: this
        type( t_vdf ), intent(inout) :: b, e
        real(p_double), intent(in) :: dt
    end subroutine
end interface

interface
    subroutine copyb_yee( this, b, e)
        import t_emf_solver_yee, t_vdf
        class( t_emf_solver_yee ), intent(inout) :: this
        type( t_vdf ), intent(inout) :: b, e
    end subroutine
end interface

interface
    subroutine copymag_yee( this, b, e)
        import t_emf_solver_yee, t_vdf
        class( t_emf_solver_yee ), intent(inout) :: this
        type( t_vdf ), intent(inout) :: b, e
    end subroutine
end interface

interface
    subroutine qed_interp_yee(this, e, b, no_co, send_msg, recv_msg)
        import t_emf_solver_yee, t_vdf, t_node_conf, t_vdf_msg
        class( t_emf_solver_yee ), intent(inout) :: this
        type( t_vdf ), intent( in ) :: e, b
        type( t_node_conf ), intent(in) :: no_co
        type(t_vdf_msg), dimension(2), intent(inout) :: send_msg, recv_msg
    end subroutine
end interface

contains

function name_yee( this )

    implicit none

    class( t_emf_solver_yee ), intent(in) :: this
    character( len = p_maxlen_emf_solver_name ) :: name_yee

    name_yee = "Yee"

end function name_yee

subroutine dbdt_1d_yee( this, b, e, dt )

    implicit none

    class( t_emf_solver_yee ), intent(in) :: this
    type( t_vdf ), intent( inout ) :: b
    type( t_vdf ), intent(in) :: e
    real(p_double), intent(in) :: dt

    real(p_k_fld) :: dtdx1
    integer :: i1

    dtdx1 = real( dt/b%dx_(1), p_k_fld ) !*c*c !c=1

    !$omp parallel do
    do i1 = 0, b%nx_(1)+1
        !B1
        ! b%f1( 1, i1 ) = b%f1( 1, i1 )

        !B2
        b%f1( 2, i1 ) = b%f1( 2, i1 ) &
                            + dtdx1 * ( e%f1( 3, i1+1 ) - e%f1( 3, i1 ))

        !B3
        b%f1( 3, i1 ) = b%f1( 3, i1 ) &
                            - dtdx1 * ( e%f1( 2, i1+1 ) - e%f1( 2, i1 ))
    enddo
    !$omp end parallel do

end subroutine dbdt_1d_yee

subroutine dbdt_2d_yee( this, b, e, dt )

    implicit none

    class( t_emf_solver_yee ), intent(in) :: this
    type( t_vdf ), intent( inout ) :: b
    type( t_vdf ), intent(in) :: e
    real(p_double), intent(in) :: dt

    real(p_k_fld) :: dtdx1, dtdx2
    integer :: i1, i2
    print*,"dbdt is starting to run"
    dtdx1 = real(dt/b%dx_(1), p_k_fld) !*c*c !c=1
    dtdx2 = real(dt/b%dx_(2), p_k_fld) !*c*c !c=1

    !$omp parallel do private(i1)
    do i2 = 0, b%nx_(2)+1
        do i1 = 0, b%nx_(1)+1

        !B1
        b%f2( 1, i1, i2 ) = b%f2( 1, i1, i2 ) &
                            - dtdx2 * ( e%f2( 3, i1, i2+1 ) - e%f2( 3, i1, i2 ))

        !B2
        b%f2( 2, i1, i2 ) = b%f2( 2, i1, i2 ) &
                            + dtdx1 * ( e%f2( 3, i1+1, i2 ) - e%f2( 3, i1, i2 ))

        !B3
        b%f2( 3, i1, i2 ) = b%f2( 3, i1, i2 ) &
                            - dtdx1 * ( e%f2( 2, i1+1, i2 ) - e%f2( 2, i1, i2 )) &
                            + dtdx2 * ( e%f2( 1, i1, i2+1 ) - e%f2( 1, i1, i2 ))

        enddo
    enddo
    !$omp end parallel do
    print*,"dbdt is finished"
end subroutine dbdt_2d_yee

subroutine dbdt_cyl_2d_yee( this, b, e, dt )

    implicit none

    class( t_emf_solver_yee ), intent(in) :: this
    type( t_vdf ), intent( inout ) :: b
    type( t_vdf ), intent( in ) :: e
    real(p_double), intent(in) :: dt

    real(p_k_fld) :: dtdz, dtdr
    real(p_k_fld) :: tmp, rm, rp
    integer :: i1, i2, i2_0, gshift_i2

    dtdz = real(dt/b%dx_(1), p_k_fld)
    dtdr = real(dt/b%dx_(2), p_k_fld)

    gshift_i2 = this % gir_pos - 2

    if ( gshift_i2 < 0 ) then
        ! This node contains the cylindrical axis so start the solver in cell 2
        i2_0 = 2
    else
        i2_0 = 0
    endif

    do i2 = i2_0, b%nx_(2)+1

        rp = i2 + gshift_i2 + 0.5 ! position of the upper edge of the cell (normalized to dr)
        rm = i2 + gshift_i2 - 0.5 ! position of the lower edge of the cell (normalized to dr)
        tmp = dtdr/(i2 + gshift_i2) ! (dt/dr) / position of the middle of the cell (normalized to dr)

        do i1 = 0, b%nx_(1)+1
        !B1
        b%f2( 1, i1, i2 ) = b%f2(1, i1, i2) - tmp * ( rp*e%f2(3, i1, i2+1) - rm*e%f2(3, i1, i2))

        !B2
        b%f2( 2, i1, i2 ) = b%f2(2, i1, i2) + dtdz * ( e%f2( 3, i1+1, i2 ) - e%f2( 3, i1, i2 ))

        !B3
        b%f2( 3, i1, i2 ) = b%f2( 3, i1, i2 ) - &
                                    dtdz * ( e%f2( 2, i1+1, i2 ) - e%f2( 2, i1, i2 )) + &
                                    dtdr * ( e%f2( 1, i1, i2+1 ) - e%f2( 1, i1, i2 ))
        enddo
    enddo

    if ( gshift_i2 < 0 ) then

        ! guard cell 1 (i2 = 0)
        do i1 = 0, b%nx_(1)+1
        b%f2( 1, i1, 0 ) = b%f2( 1, i1, 2 )
        b%f2( 2, i1, 0 ) = - b%f2( 2, i1, 3 )
        b%f2( 3, i1, 0 ) = - b%f2( 3, i1, 2 )
        enddo

        ! axial cell (i2 = 1)
        do i1 = 0, b%nx_(1)+1
        ! rmid = 0 in this cell so the rot E component is calculated differently
        b%f2( 1, i1, 1 ) = b%f2(1, i1, 1) - 4 * dtdr * e%f2(3, i1, 2)

        ! B2 is not defined on axis so just reflect the corresponding value inside the box
        b%f2( 2, i1, 1 ) = - b%f2( 2, i1, 2 )

        ! B3 is zero on axis
        b%f2( 3, i1, 1 ) = 0.0_p_k_fld
        enddo

    endif

end subroutine dbdt_cyl_2d_yee


subroutine dbdt_3d_yee( this, b, e, dt )

    implicit none

    class( t_emf_solver_yee ), intent(in) :: this
    type( t_vdf ), intent( inout ) :: b
    type( t_vdf ), intent(in) :: e
    real(p_double), intent(in) :: dt

    real(p_k_fld) :: dtdx1, dtdx2, dtdx3
    integer :: i1, i2, i3

    dtdx1 = real( dt/b%dx_(1), p_k_fld )
    dtdx2 = real( dt/b%dx_(2), p_k_fld )
    dtdx3 = real( dt/b%dx_(3), p_k_fld )

    !$omp parallel do private(i2,i1)
    do i3 = 0, b%nx_(3)+1
        do i2 = 0, b%nx_(2)+1
            do i1 = 0, b%nx_(1)+1

                !B1
                b%f3( 1, i1, i2, i3 ) = b%f3( 1, i1, i2, i3 ) &
                                    - dtdx2 * ( e%f3( 3, i1, i2+1, i3 ) - e%f3( 3, i1, i2, i3 )) &
                                    + dtdx3 * ( e%f3( 2, i1, i2, i3+1 ) - e%f3( 2, i1, i2, i3 ))

                !B2
                b%f3( 2, i1, i2, i3 ) = b%f3( 2, i1, i2, i3 ) &
                                    + dtdx1 * ( e%f3( 3, i1+1, i2, i3 ) - e%f3( 3, i1, i2, i3 )) &
                                    - dtdx3 * ( e%f3( 1, i1, i2, i3+1 ) - e%f3( 1, i1, i2, i3 ))
                !B3
                b%f3( 3, i1, i2, i3 ) = b%f3( 3, i1, i2, i3 ) &
                                    - dtdx1 * ( e%f3( 2, i1+1, i2, i3 ) - e%f3( 2, i1, i2, i3 )) &
                                    + dtdx2 * ( e%f3( 1, i1, i2+1, i3 ) - e%f3( 1, i1, i2, i3 ))

            enddo
        enddo
    enddo
    !$omp end parallel do

end subroutine dbdt_3d_yee

subroutine dedt_1d_yee( this, e, b, jay, dt )

    implicit none

    class( t_emf_solver_yee ), intent(in) :: this
    type( t_vdf ), intent(inout) :: e
    type( t_vdf ), intent(in) :: b, jay

    real(p_double), intent(in) :: dt
    real(p_k_fld) :: dtdx1, dtif
    integer :: i1

    dtdx1 = real( dt/e%dx_(1), p_k_fld )
    dtif = real( dt, p_k_fld )

    !$omp parallel do
    do i1 = 1, e%nx_(1)+1
        ! E1
        e%f1(1, i1) = e%f1(1, i1) - dtif * jay%f1(1, i1)

        ! E2
        e%f1(2, i1) = e%f1(2, i1) &
                        - dtif * jay%f1(2, i1) &
                        - dtdx1 * ( b%f1(3, i1) - b%f1(3, i1-1) )

        ! E3
        e%f1(3, i1) = e%f1(3, i1) &
                        - dtif * jay%f1(3, i1) &
                        + dtdx1 * ( b%f1(2, i1) - b%f1(2, i1-1))
    enddo
    !$omp end parallel do

end subroutine dedt_1d_yee

subroutine dedt_2d_yee( this, e, b, jay, dt )

    implicit none

    class( t_emf_solver_yee ), intent(in) :: this
    type( t_vdf ), intent(inout) :: e
    type( t_vdf ), intent(in) :: b, jay

    real(p_double), intent(in) :: dt

    integer :: i1, i2
    real(p_k_fld) :: dtdx1, dtdx2, dtif

    dtdx1 = real( dt/e%dx_(1), p_k_fld )
    dtdx2 = real( dt/e%dx_(2), p_k_fld )
    dtif = real( dt, p_k_fld )
    print*, "dedt is starting to run"
    !$omp parallel do private(i1)
    do i2 = 1, e%nx_(2)+1
        do i1 = 1, e%nx_(1)+1
            ! E1
            e%f2(1, i1, i2) = e%f2(1, i1, i2) &
                            - dtif * jay%f2(1, i1, i2) &
                            + dtdx2 * ( b%f2(3, i1, i2) - b%f2(3, i1, i2-1) )

            ! E2
            e%f2(2, i1, i2) = e%f2(2, i1, i2) &
                            - dtif * jay%f2(2, i1, i2) &
                            - dtdx1 * ( b%f2(3, i1, i2) - b%f2(3, i1-1, i2) )

            ! E3
            e%f2(3, i1, i2) = e%f2(3, i1, i2) &
                            - dtif * jay%f2(3, i1, i2) &
                            + dtdx1 * ( b%f2(2, i1, i2) - b%f2(2, i1-1, i2)) &
                            - dtdx2 * ( b%f2(1, i1, i2) - b%f2(1, i1, i2-1))
        enddo
    enddo
    !$omp end parallel do
    print*, "dedt is finished"
end subroutine dedt_2d_yee

subroutine dedt_cyl_2d_yee( this, e, b, jay, dt )

    implicit none

    class( t_emf_solver_yee ), intent(in) :: this
    type( t_vdf ), intent(inout) :: e
    type( t_vdf ), intent(in) :: b, jay
    real(p_double), intent(in) :: dt

    real(p_k_fld) :: dtdz, dtdr, dtif
    real(p_k_fld) :: tmp, rcp, rcm
    integer :: i1, i2, gshift_i2

    dtdz = real(dt/b%dx_(1), p_k_fld)
    dtdr = real(dt/b%dx_(2), p_k_fld)
    dtif = real( dt, p_k_fld )

    gshift_i2 = this % gir_pos - 2

    do i2 = 1, e%nx_(2)+1

        tmp = dtdr / (( i2 + gshift_i2 ) - 0.5)
        rcp = ( i2 + gshift_i2 )
        rcm = ( i2 + gshift_i2 - 1 )

        do i1 = 1, e%nx_(1)+2
            ! E1
            e%f2(1, i1, i2) = e%f2(1, i1, i2) &
                            - dtif * jay%f2(1, i1, i2) &
                            + tmp * ( rcp * b%f2(3, i1, i2) - rcm * b%f2(3, i1, i2-1) )

            ! E2
            e%f2(2, i1, i2) = e%f2(2, i1, i2) &
                            - dtif * jay%f2(2, i1, i2) &
                            - dtdz * ( b%f2(3, i1, i2) - b%f2(3, i1-1, i2) )

            ! E3
            e%f2(3, i1, i2) = e%f2(3, i1, i2) &
                            - dtif * jay%f2(3, i1, i2) &
                            + dtdz * ( b%f2(2, i1, i2) - b%f2(2, i1-1, i2)) &
                            - dtdr * ( b%f2(1, i1, i2) - b%f2(1, i1, i2-1))
        enddo
    enddo

    ! Correct values on axial boundary. (there is a little redundancy between this and update_boundary
    ! it needs to be checked)
    if ( gshift_i2 < 0 ) then
        ! axial cell (i2 = 1)
        do i1 = 1, e%nx_(1)+2
            e%f2(1, i1, 1) = e%f2(1, i1, 2)
            e%f2(2, i1, 1) = 0
            e%f2(3, i1, 1) = - e%f2(3, i1, 2)
        enddo
    endif

end subroutine dedt_cyl_2d_yee

subroutine dedt_3d_yee( this, e, b, jay, dt )

    implicit none

    class( t_emf_solver_yee ), intent(in) :: this
    type( t_vdf ), intent(inout) :: e
    type( t_vdf ), intent(in) :: b, jay

    real(p_double), intent(in) :: dt

    real(p_k_fld) :: dtdx1, dtdx2, dtdx3, dtif
    integer :: i1, i2, i3

    dtdx1 = real( dt/e%dx_(1), p_k_fld )
    dtdx2 = real( dt/e%dx_(2), p_k_fld )
    dtdx3 = real( dt/e%dx_(3), p_k_fld )
    dtif = real( dt, p_k_fld )

    !$omp parallel do private(i2,i1)
    do i3 = 1, e%nx_(3)+1
        do i2 = 1, e%nx_(2)+1
            do i1 = 1, e%nx_(1)+1

            e%f3( 1, i1, i2, i3 ) = e%f3( 1, i1, i2, i3 ) &
            - dtif * jay%f3( 1, i1, i2, i3 ) &
            + dtdx2 * ( b%f3( 3, i1, i2, i3 ) - b%f3( 3, i1, i2-1, i3 ) ) &
            - dtdx3 * ( b%f3( 2, i1, i2, i3 ) - b%f3( 2, i1, i2, i3-1 ) )

            e%f3( 2, i1, i2, i3 ) = e%f3( 2, i1, i2, i3 ) &
            - dtif * jay%f3( 2, i1, i2, i3 ) &
            + dtdx3 * ( b%f3( 1, i1, i2, i3 ) - b%f3( 1, i1, i2, i3-1 ) ) &
            - dtdx1 * ( b%f3( 3, i1, i2, i3 ) - b%f3( 3, i1-1, i2, i3 ) )

            e%f3( 3, i1, i2, i3 ) = e%f3( 3, i1, i2, i3 ) &
            - dtif * jay%f3( 3, i1, i2, i3 ) &
            + dtdx1 * ( b%f3( 2, i1, i2, i3 ) - b%f3( 2, i1-1, i2, i3 ) ) &
            - dtdx2 * ( b%f3( 1, i1, i2, i3 ) - b%f3( 1, i1, i2-1, i3 ) )

            enddo
        enddo
    enddo
    !$omp end parallel do

end subroutine dedt_3d_yee

subroutine test_stability_yee( this, dt, dx )

    implicit none

    class( t_emf_solver_yee ), intent(in) :: this
    real(p_double), intent(in) :: dt
    real(p_double), dimension(:), intent(in) :: dx

    real(p_double) :: cour
    integer :: i

    cour = 0.0
    do i = 1, p_x_dim
        cour = cour + 1.0/(dx(i))**2
    enddo
    cour = sqrt(1.0/cour)

    if (dt > cour) then
        if ( mpi_node() == 0 ) then
           print *, '(*error*) Yee EMF solver stability condition violated, aborting'
           print *, 'dx   = ', dx(1:p_x_dim)
           print *, 'dt   = ', dt, ' max(dt) = ', cour
        endif
        call abort_program(p_err_invalid)
    endif

end subroutine test_stability_yee

subroutine min_gc_yee( this, min_gc )

    implicit none

    class( t_emf_solver_yee ), intent(in) :: this
    integer, dimension(:,:), intent(inout) :: min_gc

    min_gc(p_lower,:) = 1
    min_gc(p_upper,:) = 2

end subroutine

subroutine init_yee( this, gix_pos, coords )

    implicit none

    class( t_emf_solver_yee ), intent(inout) :: this
    integer, intent(in), dimension(:) :: gix_pos
    integer, intent(in) :: coords

    select case (p_x_dim)
    case(1)
        this % dedt => dedt_1d_yee
        this % dbdt => dbdt_1d_yee
        this % nldedt => nl_dedt_1d
        this % nldbdt => nl_dbdt_1d
    case(2)
        if ( coords == p_cylindrical_b ) then
            ! Cylindrical (r-z) coordinates solvers
            this % dedt => dedt_cyl_2d_yee
            this % dbdt => dbdt_cyl_2d_yee
            this % nldedt => nl_dedt_2d
            this % nldbdt => nl_dbdt_2d
            ! Radial position of lower cell
            this % gir_pos = gix_pos(2)
        else
            this % dedt => dedt_2d_yee
            this % dbdt => dbdt_2d_yee
            this % nldedt => nl_dedt_2d
            this % nldbdt => nl_dbdt_2d
        endif
    case(3)
        this % dedt => dedt_3d_yee
        this % dbdt => dbdt_3d_yee
        this % nldedt => nl_dedt_3d
        this % nldbdt => nl_dbdt_3d
    end select

end subroutine init_yee

subroutine read_input_yee( this, input_file, dx, dt )

    implicit none

    class( t_emf_solver_yee ), intent(inout) :: this
    class( t_input_file ), intent(inout) :: input_file
    real(p_double), dimension(:), intent(in) :: dx
    real(p_double), intent(in) :: dt

    real :: dummy_
    integer :: ierr

    namelist /nl_emf_solver/ dummy_

    dummy_ = huge(1.0)

    call get_namelist( input_file, "nl_emf_solver", ierr )

    if ( ierr == 0 ) then
        read (input_file%nml_text, nml = nl_emf_solver, iostat = ierr)
        if (ierr /= 0) then
            if ( mpi_node() == 0 ) then
                write(0,*) ""
                write(0,*) "   Error reading Yee EMF solver parameters"
                write(0,*) "   aborting..."
            endif
            stop
        endif
    endif

    if ( dummy_ /= huge(1.0) ) then
        if ( mpi_node() == 0 ) then
            write(0,*) ""
            write(0,*) "   Error reading Yee EMF solver parameters"
            write(0,*) "   This solver does not accept any input parameters."
            write(0,*) "   aborting..."
        endif
        stop
    endif

end subroutine read_input_yee

subroutine invariant(this, e, b, no_co,send_msg, recv_msg)
    use m_vdf_comm
    implicit none
    integer, parameter :: rank = 1
    integer :: i1,i2,i3
    ! dummy variables
    integer :: choose = 1

      class( t_emf_solver_yee), intent(inout) :: this
      type( t_node_conf ), intent(in) :: no_co
      type(t_vdf_msg), dimension(2), intent(inout) :: send_msg, recv_msg
      type( t_vdf ), intent(inout) :: b, e
      print*,"invariant is starting"
      select case(p_x_dim)

      case(1)

        do i1 = 0 , this%e12%nx_(1) +1
          this%inv112%f1(1, i1) = this%e12%f1(1,i1)**2 + this%e12%f1(2,i1)**2 + this%e12%f1(3,i1)**2 - b%f1(1,i1)**2 - b%f1(2,i1)**2 - b%f1(3,i1)**2

          this%inv212%f1(1, i1) = this%e12%f1(1,i1)*b%f1(1,i1) + &
                         this%e12%f1(2,i1)*b%f1(2,i1) + &
                      this%e12%f1(3,i1)*b%f1(3,i1)

        ! this%inv1%f1(1, i1) = 0.5*(this%inv112%f1(1, i1+1) + this%inv112%f1(1, i1))
        ! this%inv2%f1(1, i1) = 0.5*(this%inv212%f1(1, i1+1) + this%inv212%f1(1, i1))

         this%inv1%f1(1, i1) = e%f1(1,i1)**2 + e%f1(2,i1)**2 + e%f1(3,i1)**2 &
                    - this%b12%f1(1,i1)**2 - this%b12%f1(2,i1)**2 - this%b12%f1(3,i1)**2

           this%inv2%f1(1, i1) = e%f1(1,i1)*this%b12%f1(1,i1) + &
                         e%f1(2,i1)*this%b12%f1(2,i1) + &
                      e%f1(3,i1)*this%b12%f1(3,i1)

         ! this%inv112%f1(1, i1) = (this%inv112%f1(1, i1) + this%inv112copy%f1(1, i1))*0.5


          enddo

      case(2)


        select case(choose)

        case (1)


        do i2 = 0, e%nx_(2)+1
            do i1 = 0 , e%nx_(1)+1

            this%inv1_11%f2(1,i1,i2) = this%e_part_11%f2( 1, i1, i2 )**2 + this%e_part_11%f2( 2, i1, i2 )**2 + &
                        this%e_part_11%f2( 3, i1, i2 )**2 - this%b_part_11%f2( 1, i1, i2 )**2 - &
                        this%b_part_11%f2( 2, i1, i2 )**2 - this%b_part_11%f2( 3, i1, i2 )**2


            this%inv2_11%f2(1,i1,i2) = this%e_part_11%f2( 1, i1, i2 )*this%b_part_11%f2( 1, i1, i2 ) + &
                        this%e_part_11%f2( 2, i1, i2 )*this%b_part_11%f2( 2, i1, i2 ) + &
                        this%e_part_11%f2( 3, i1, i2 )*this%b_part_11%f2( 3, i1, i2 )


          enddo
        enddo

          do i2 = 1, e%nx_(2)+1
            do i1 = 1 , e%nx_(1)+1

            this%inv1_00%f2(1,i1,i2) = 0.25*(this%inv1_11%f2(1,i1,i2) + this%inv1_11%f2(1,i1-1,i2) + &
                        this%inv1_11%f2(1,i1,i2-1) + this%inv1_11%f2(1,i1-1,i2-1))

            this%inv1_01%f2(1,i1,i2) = 0.5*(this%inv1_11%f2(1,i1,i2) + this%inv1_11%f2(1,i1-1,i2))

            this%inv1_10%f2(1,i1,i2) = 0.5*(this%inv1_11%f2(1,i1,i2) + this%inv1_11%f2(1,i1,i2-1))

            this%inv2_00%f2(1,i1,i2) = 0.25*(this%inv2_11%f2(1,i1,i2) + this%inv2_11%f2(1,i1-1,i2) + &
                        this%inv2_11%f2(1,i1,i2-1) + this%inv2_11%f2(1,i1-1,i2-1))

            this%inv2_01%f2(1,i1,i2) = 0.5*(this%inv2_11%f2(1,i1,i2) + this%inv2_11%f2(1,i1-1,i2))

            this%inv2_10%f2(1,i1,i2) = 0.5*(this%inv2_11%f2(1,i1,i2) + this%inv2_11%f2(1,i1,i2-1))

             enddo
          enddo

        end select


        call update_boundary(this%inv1_00,p_vdf_replace, no_co, send_msg, recv_msg)
        call update_boundary(this%inv1_01,p_vdf_replace, no_co, send_msg, recv_msg)
        call update_boundary(this%inv1_10,p_vdf_replace, no_co, send_msg, recv_msg)
        call update_boundary(this%inv1_11,p_vdf_replace, no_co, send_msg, recv_msg)

        call update_boundary(this%inv2_00,p_vdf_replace, no_co, send_msg, recv_msg)
        call update_boundary(this%inv2_01,p_vdf_replace, no_co, send_msg, recv_msg)
        call update_boundary(this%inv2_10,p_vdf_replace, no_co, send_msg, recv_msg)
        call update_boundary(this%inv2_11,p_vdf_replace, no_co, send_msg, recv_msg)

      case(3)


        do i3 = 1, e%nx_(3)
          do i2 = 1, e%nx_(2)
            do i1 = 1 , e%nx_(1)

              this%inv1_111%f3(1,i1,i2,i3) = this%e_part_111%f3( 1, i1, i2, i3 )**2 + this%e_part_111%f3( 2, i1, i2, i3 )**2 + &
                         this%e_part_111%f3( 3, i1, i2, i3 )**2 - this%b_part_111%f3( 1, i1, i2, i3 )**2 - &
                         this%b_part_111%f3( 2, i1, i2, i3 )**2 - this%b_part_111%f3( 3, i1, i2, i3 )**2


              this%inv2_111%f3(1,i1,i2,i3) = this%e_part_111%f3( 1, i1, i2, i3 )*this%b_part_111%f3( 1, i1, i2, i3 ) + &
                         this%e_part_111%f3( 2, i1, i2, i3 )*this%b_part_111%f3( 2, i1, i2, i3 ) + &
                         this%e_part_111%f3( 3, i1, i2, i3 )*this%b_part_111%f3( 3, i1, i2, i3 )


            enddo
          enddo
        enddo

        do i3 = 1, e%nx_(3)
          do i2 = 1, e%nx_(2)
            do i1 = 1 , e%nx_(1)

              !this%inv1_000%f3(1,i1,i2,i3) = 0.125*(this%inv1_111%f3(1,i1,i2,i3) + this%inv1_111%f3(1,i1-1,i2,i3) + &
              ! this%inv1_111%f3(1,i1,i2-1,i3) + this%inv1_111%f3(1,i1-1,i2-1,i3)+ &
              ! this%inv1_111%f3(1,i1,i2,i3-1) + this%inv1_111%f3(1,i1-1,i2,i3-1) + &
              ! this%inv1_111%f3(1,i1,i2-1,i3-1) + this%inv1_111%f3(1,i1-1,i2-1,i3-1))

              this%inv1_011%f3(1,i1,i2,i3) = 0.5*(this%inv1_111%f3(1,i1,i2,i3) + this%inv1_111%f3(1,i1-1,i2,i3))

              this%inv1_101%f3(1,i1,i2,i3) = 0.5*(this%inv1_111%f3(1,i1,i2,i3) + this%inv1_111%f3(1,i1,i2-1,i3))

              this%inv1_010%f3(1,i1,i2,i3) = 0.25*(this%inv1_111%f3(1,i1,i2,i3) + this%inv1_111%f3(1,i1-1,i2,i3) + &
                           this%inv1_111%f3(1,i1,i2,i3-1) + this%inv1_111%f3(1,i1-1,i2,i3-1))

              this%inv1_100%f3(1,i1,i2,i3) = 0.25*(this%inv1_111%f3(1,i1,i2,i3) + this%inv1_111%f3(1,i1,i2-1,i3) + &
                           this%inv1_111%f3(1,i1,i2,i3-1) + this%inv1_111%f3(1,i1,i2-1,i3-1))

            this%inv1_001%f3(1,i1,i2,i3) = 0.25*(this%inv1_111%f3(1,i1,i2,i3) + this%inv1_111%f3(1,i1-1,i2,i3) + &
                  this%inv1_111%f3(1,i1,i2-1,i3) + this%inv1_111%f3(1,i1-1,i2-1,i3))

            this%inv1_110%f3(1,i1,i2,i3) = 0.5*(this%inv1_111%f3(1,i1,i2,i3) + this%inv1_111%f3(1,i1,i2,i3-1))

              !this%inv2_000%f3(1,i1,i2,i3) = 0.125*(this%inv2_111%f3(1,i1,i2,i3) + this%inv2_111%f3(1,i1-1,i2,i3) + &
              ! this%inv2_111%f3(1,i1,i2-1,i3) + this%inv2_111%f3(1,i1-1,i2-1,i3)+ &
              ! this%inv2_111%f3(1,i1,i2,i3-1) + this%inv2_111%f3(1,i1-1,i2,i3-1) + &
              ! this%inv2_111%f3(1,i1,i2-1,i3-1) + this%inv2_111%f3(1,i1-1,i2-1,i3-1))

              this%inv2_011%f3(1,i1,i2,i3) = 0.5*(this%inv2_111%f3(1,i1,i2,i3) + this%inv2_111%f3(1,i1-1,i2,i3))

              this%inv2_101%f3(1,i1,i2,i3) = 0.5*(this%inv2_111%f3(1,i1,i2,i3) + this%inv2_111%f3(1,i1,i2-1,i3))

              this%inv2_010%f3(1,i1,i2,i3) = 0.25*(this%inv2_111%f3(1,i1,i2,i3) + this%inv2_111%f3(1,i1-1,i2,i3) + &
                           this%inv2_111%f3(1,i1,i2,i3-1) + this%inv2_111%f3(1,i1-1,i2,i3-1))

              this%inv2_100%f3(1,i1,i2,i3) = 0.25*(this%inv2_111%f3(1,i1,i2,i3) + this%inv2_111%f3(1,i1,i2-1,i3) + &
                           this%inv2_111%f3(1,i1,i2,i3-1) + this%inv2_111%f3(1,i1,i2-1,i3-1))

            this%inv2_001%f3(1,i1,i2,i3) = 0.25*(this%inv2_111%f3(1,i1,i2,i3) + this%inv2_111%f3(1,i1-1,i2,i3) + &
                  this%inv2_111%f3(1,i1,i2-1,i3) + this%inv2_111%f3(1,i1-1,i2-1,i3))

            this%inv2_110%f3(1,i1,i2,i3) = 0.5*(this%inv2_111%f3(1,i1,i2,i3) + this%inv2_111%f3(1,i1,i2,i3-1))

             enddo
        enddo
        enddo


        !call update_boundary(this%inv1_000,p_vdf_replace, no_co, send_msg, recv_msg)
        call update_boundary(this%inv1_011,p_vdf_replace, no_co, send_msg, recv_msg)
        call update_boundary(this%inv1_101,p_vdf_replace, no_co, send_msg, recv_msg)
        call update_boundary(this%inv1_010,p_vdf_replace, no_co, send_msg, recv_msg)
        call update_boundary(this%inv1_100,p_vdf_replace, no_co, send_msg, recv_msg)
        call update_boundary(this%inv1_001,p_vdf_replace, no_co, send_msg, recv_msg)
        call update_boundary(this%inv1_110,p_vdf_replace, no_co, send_msg, recv_msg)
        call update_boundary(this%inv1_111,p_vdf_replace, no_co, send_msg, recv_msg)

        !call update_boundary(this%inv2_000,p_vdf_replace, no_co, send_msg, recv_msg)
        call update_boundary(this%inv2_011,p_vdf_replace, no_co, send_msg, recv_msg)
        call update_boundary(this%inv2_101,p_vdf_replace, no_co, send_msg, recv_msg)
        call update_boundary(this%inv2_010,p_vdf_replace, no_co, send_msg, recv_msg)
        call update_boundary(this%inv2_100,p_vdf_replace, no_co, send_msg, recv_msg)
        call update_boundary(this%inv2_001,p_vdf_replace, no_co, send_msg, recv_msg)
        call update_boundary(this%inv2_110,p_vdf_replace, no_co, send_msg, recv_msg)
        call update_boundary(this%inv2_111,p_vdf_replace, no_co, send_msg, recv_msg)

      end select
      print*,"invariant is finished"
end subroutine invariant

subroutine define_pm(this, e, b, csi, no_co, send_msg, recv_msg)
        use m_vdf_comm
        implicit none

        class( t_emf_solver_yee ), intent(inout) :: this
        real(p_k_fld), intent(in) :: csi
        type( t_node_conf ), intent(in) :: no_co
        type(t_vdf_msg), dimension(2), intent(inout) :: send_msg, recv_msg
        type( t_vdf ), intent(inout) :: b, e
        integer :: i1 , i2, i3
      !Lily's test
      print*, "value of csi at define_pm is", csi
      print*, "define_pm is starting"
        select case ( p_x_dim )

               case (1)
            do i1 = 1, e%nx_(1)+1

                this%p%f1( 1, i1) = csi*(2*this%inv1%f1(1,i1)*e%f1(1, i1) + 7*this%inv2%f1(1,i1)*this%b12%f1(1, i1))
                this%p%f1( 2, i1) = csi*(2*this%inv1%f1(1,i1)*e%f1(2, i1) + 7*this%inv2%f1(1,i1)*this%b12%f1(2, i1))
                this%p%f1( 3, i1) = csi*(2*this%inv1%f1(1,i1)*e%f1(3, i1) + 7*this%inv2%f1(1,i1)*this%b12%f1(3, i1))

            enddo
            do i1 = 0, b%nx_(1)+1

                this%m12%f1( 1, i1) = -csi*(2*this%inv112%f1(1,i1)*b%f1(1, i1) - 7*this%inv212%f1(1,i1)*this%e12%f1(1, i1))
                this%m12%f1( 2, i1) = -csi*(2*this%inv112%f1(1,i1)*b%f1(2, i1) - 7*this%inv212%f1(1,i1)*this%e12%f1(2, i1))
                this%m12%f1( 3, i1) = -csi*(2*this%inv112%f1(1,i1)*b%f1(3, i1) - 7*this%inv212%f1(1,i1)*this%e12%f1(3, i1))
            enddo

        do i1 = 0, b%nx_(1)+1

                this%m12%f1( 1, i1) = 0.5*(this%m12%f1(1, i1) + this%mcopy%f1(1,i1))
                this%m12%f1( 2, i1) = 0.5*(this%m12%f1(2, i1) + this%mcopy%f1(2,i1))
                this%m12%f1( 3, i1) = 0.5*(this%m12%f1(3, i1) + this%mcopy%f1(3,i1))
            enddo


             case (2)

              do i2 = 1, e%nx_(2) +1
                  do i1 = 1 , e%nx_(1) +1

                  this%p%f2( 1, i1, i2) = csi*(2*this%inv1_10%f2(1, i1, i2)*e%f2(1, i1, i2) + 7*this%inv2_10%f2(1, i1, i2)*this%b_part_10%f2(1, i1, i2))
                this%p%f2( 2, i1, i2) = csi*(2*this%inv1_01%f2(1, i1, i2)*e%f2(2, i1, i2) + 7*this%inv2_01%f2(1, i1, i2)*this%b_part_01%f2(2, i1, i2))
                this%p%f2( 3, i1, i2) = csi*(2*this%inv1_00%f2(1, i1, i2)*e%f2(3, i1, i2) + 7*this%inv2_00%f2(1, i1, i2)*this%b_part_00%f2(3, i1, i2))

                  enddo
                enddo

             do i2 = 0, b%nx_(2)+1
               do i1 = 0 , b%nx_(1)+1

                this%m_01%f2( 1, i1, i2) = -csi*(2*this%inv1_01%f2(1,i1, i2)*b%f2(1, i1, i2) - 7*this%inv2_01%f2(1,i1, i2)*this%e_part_01%f2(1, i1, i2))
                this%m_10%f2( 2, i1, i2) = -csi*(2*this%inv1_10%f2(1,i1, i2)*b%f2(2, i1, i2) - 7*this%inv2_10%f2(1,i1, i2)*this%e_part_10%f2(2, i1, i2))
                this%m_11%f2( 3, i1, i2) = -csi*(2*this%inv1_11%f2(1,i1, i2)*b%f2(3, i1, i2) - 7*this%inv2_11%f2(1,i1, i2)*this%e_part_11%f2(3, i1, i2))

               enddo
             end do

             do i2 = 0, b%nx_(2)+1
               do i1 = 0 , b%nx_(1)+1

                this%m_01%f2( 1, i1, i2) = 0.5*(this%m_01%f2( 1, i1, i2) + this%mcopy%f2(1,i1, i2))
                this%m_10%f2( 2, i1, i2) = 0.5*(this%m_10%f2( 2, i1, i2) + this%mcopy%f2(2,i1, i2))
                this%m_11%f2( 3, i1, i2) = 0.5*(this%m_11%f2( 3, i1, i2) + this%mcopy%f2(3,i1, i2))


             enddo
             end do
         print*, "value of m at centre at define_pm is",this%m_01%f2 (3,(b%nx_(2)+1)/2,(b%nx_(2)+1)/2)
         print*,"value of p at centre at define_pm is",this%p%f2 (2,(e%nx_(2)+1)/2,(e%nx_(2)+1)/2)
            call update_boundary(this%m_01,p_vdf_replace, no_co, send_msg, recv_msg)
              call update_boundary(this%m_10,p_vdf_replace, no_co, send_msg, recv_msg)
              call update_boundary(this%m_11,p_vdf_replace, no_co, send_msg, recv_msg)
              call update_boundary(this%p,p_vdf_replace, no_co, send_msg, recv_msg)




             case (3)

             do i3 = 1, e%nx_(3) +1
                 do i2 = 1, e%nx_(2) +1
                      do i1 = 1 , e%nx_(1) +1

                          this%p%f3( 1, i1, i2, i3) = csi*(2*this%inv1_100%f3(1, i1, i2, i3)*e%f3(1, i1, i2, i3) + 7*this%inv2_100%f3(1, i1, i2, i3)*this%b_part_100%f3(1, i1, i2, i3))
                        this%p%f3( 2, i1, i2, i3) = csi*(2*this%inv1_010%f3(1, i1, i2, i3)*e%f3(2, i1, i2, i3) + 7*this%inv2_010%f3(1, i1, i2, i3)*this%b_part_010%f3(2, i1, i2, i3))
                        this%p%f3( 3, i1, i2, i3) = csi*(2*this%inv1_001%f3(1, i1, i2, i3)*e%f3(3, i1, i2, i3) + 7*this%inv2_001%f3(1, i1, i2, i3)*this%b_part_001%f3(3, i1, i2, i3))

                      enddo
                    enddo
               enddo

             do i3 = 0, b%nx_(3)+1
                 do i2 = 0, b%nx_(2)+1
                    do i1 = 1 , b%nx_(1) +1

                        this%m_011%f3( 1, i1, i2, i3) = -csi*(2*this%inv1_011%f3(1,i1, i2, i3)*b%f3(1, i1, i2, i3) - 7*this%inv2_011%f3(1,i1, i2, i3)*this%e_part_011%f3(1, i1, i2, i3))
                        this%m_101%f3( 2, i1, i2, i3) = -csi*(2*this%inv1_101%f3(1,i1, i2, i3)*b%f3(2, i1, i2, i3) - 7*this%inv2_101%f3(1,i1, i2, i3)*this%e_part_101%f3(2, i1, i2, i3))
                        this%m_110%f3( 3, i1, i2, i3) = -csi*(2*this%inv1_110%f3(1,i1, i2, i3)*b%f3(3, i1, i2, i3) - 7*this%inv2_110%f3(1,i1, i2, i3)*this%e_part_110%f3(3, i1, i2, i3))

                       enddo
                 enddo
             enddo

             do i3 = 0, b%nx_(3)+1
                 do i2 = 0, b%nx_(2)+1
                       do i1 = 1 , b%nx_(1) +1

                        this%m_011%f3( 1, i1, i2, i3) = 0.5*(this%m_011%f3( 1, i1, i2, i3) + this%mcopy%f3(1,i1, i2, i3))
                        this%m_101%f3( 2, i1, i2, i3) = 0.5*(this%m_101%f3( 2, i1, i2, i3) + this%mcopy%f3(2,i1, i2, i3))
                        this%m_110%f3( 3, i1, i2, i3) = 0.5*(this%m_110%f3( 3, i1, i2, i3) + this%mcopy%f3(3,i1, i2, i3))

                     enddo
                enddo
            enddo

            call update_boundary(this%m_011,p_vdf_replace, no_co, send_msg, recv_msg)
              call update_boundary(this%m_101,p_vdf_replace, no_co, send_msg, recv_msg)
              call update_boundary(this%m_110,p_vdf_replace, no_co, send_msg, recv_msg)
              call update_boundary(this%p,p_vdf_replace, no_co, send_msg, recv_msg)

             end select

    print*, "define_pm is finished"
end subroutine define_pm

subroutine nl_dedt_1d( this, e, b, csi, dt, no_co, send_msg, recv_msg)
! Iterative loop to advance E field with non linear corrections
    implicit none

    class( t_emf_solver_yee ), intent(inout) :: this
    type( t_vdf ), intent(inout) :: e,b
    real(p_k_fld), intent(inout) :: csi
    real(p_double), intent(in) :: dt
    type( t_node_conf ), intent(in) :: no_co
    type(t_vdf_msg), dimension(2), intent(inout) :: send_msg, recv_msg
    type( t_vdf ) :: evdf
    real(p_k_fld) :: dtdx1, dtdx1_2
    real(p_double), dimension(e%nx_(1)+1) :: dummyx
    real(p_double), dimension(e%nx_(1)+1) :: dummyy
    real(p_double), dimension(e%nx_(1)+1) :: dummyz
    integer :: i1 = 1, a = 0


    dtdx1 = real( dt/e%dx_(1), p_k_fld )

    dtdx1_2 = real( dt/b%dx_(1), p_k_fld ) !*c*c !c=1

    do a = 0, 10

        do i1 = 1 , e%nx_(1) + 1

            dummyx(i1) = e%f1(1,i1)

            dummyy(i1)= e%f1(2,i1) - this%p%f1(2,i1) + this%pcopy%f1(2,i1) &
            + dtdx1*(this%m12%f1(3,i1) - this%m12%f1(3,i1-1))

                dummyz(i1) = e%f1(3,i1) - this%p%f1(3,i1) + this%pcopy%f1(3,i1) &
            - dtdx1*(this%m12%f1(2,i1) - this%m12%f1(2,i1-1))

            enddo

        !
    ! ! A partir daqui é a nova versão!!!
    ! "From here is the new version!!!"
    !
    !
            do i1 = 0, b%nx_(1) +1
        !B1
            b%f1( 1, i1 ) = this%bcopy%f1( 1, i1 )

        !B2
        b%f1( 2, i1 ) = this%bcopy%f1( 2, i1 ) &
                + dtdx1_2 * (dummyz( i1+1 ) - dummyz( i1 ))

        !B3
        b%f1( 3, i1 ) = this%bcopy%f1( 3, i1 ) &
                - dtdx1_2 * (dummyy( i1+1 ) - dummyy( i1 ))

        enddo

        do i1 = 0, b%nx_(1) +1

        this%m12%f1( 1, i1) = -csi*(2*this%inv112%f1(1,i1)*b%f1(1, i1) - 7*this%inv212%f1(1,i1)*this%e12%f1(1, i1))
        this%m12%f1( 2, i1) = -csi*(2*this%inv112%f1(1,i1)*b%f1(2, i1) - 7*this%inv212%f1(1,i1)*this%e12%f1(2, i1))
        this%m12%f1( 3, i1) = -csi*(2*this%inv112%f1(1,i1)*b%f1(3, i1) - 7*this%inv212%f1(1,i1)*this%e12%f1(3, i1))
        enddo

        do i1 = 0, b%nx_(1) +1

        this%m12%f1( 1, i1) = 0.5*(this%m12%f1(1, i1) + this%mcopy%f1(1,i1))
        this%m12%f1( 2, i1) = 0.5*(this%m12%f1(2, i1) + this%mcopy%f1(2,i1))
        this%m12%f1( 3, i1) = 0.5*(this%m12%f1(3, i1) + this%mcopy%f1(3,i1))
        enddo
    !
        do i1 = 0, e%nx_(1)

        this%p%f1( 1, i1) = csi*(2*this%inv1%f1(1,i1)*dummyx(i1) + 7*this%inv2%f1(1,i1)*this%b12%f1(1, i1))
        this%p%f1( 2, i1) = csi*(2*this%inv1%f1(1,i1)*dummyy(i1) + 7*this%inv2%f1(1,i1)*this%b12%f1(2, i1))
        this%p%f1( 3, i1) = csi*(2*this%inv1%f1(1,i1)*dummyz(i1) + 7*this%inv2%f1(1,i1)*this%b12%f1(3, i1))
            end do

    ! ! este end do é do loop iterativo
    end do


    do i1 = 0, e%nx_(1)
        e%f1(1,i1) = dummyx(i1)
        e%f1(2,i1) = dummyy(i1)
        e%f1(3,i1) = dummyz(i1)
            end do




end subroutine nl_dedt_1d

subroutine nl_dedt_2d( this, e, b, csi, dt, no_co, send_msg, recv_msg)
    ! Iterative loop to advance E field with non linear corrections 2 dimensions
    implicit none

    class( t_emf_solver_yee), intent(inout) :: this
    type( t_vdf ), intent(inout) :: e,b
    real(p_k_fld), intent(inout) :: csi
    type( t_node_conf ), intent(in) :: no_co
    real(p_double), intent(in) :: dt
    type(t_vdf_msg), dimension(2), intent(inout) :: send_msg, recv_msg
    real(p_k_fld) :: dtdx1, dtdx2, dtdx1_2, dtdx2_2
    real(p_double), dimension(e%nx_(1)+1, e%nx_(2) +1) :: dummyx
    real(p_double), dimension(e%nx_(1)+1, e%nx_(2) +1) :: dummyy
    real(p_double), dimension(e%nx_(1)+1, e%nx_(2) +1) :: dummyz
    integer :: i1 = 1, i2 = 1, a = 0

    csi = this%csi
    !Lily's test
    print*, "value of csi at nl_dedt_2d is", csi
    print*,"nl_dedt_2d is starting"

    dtdx1 = real( dt/e%dx_(1), p_k_fld )
    dtdx2 = real( dt/e%dx_(2), p_k_fld )

    dtdx1_2 = real(dt/2.0_p_double/b%dx_(1), p_k_fld) !*c*c !c=1
    dtdx2_2 = real(dt/2.0_p_double/b%dx_(2), p_k_fld) !*c*c !c=1


    do a = 0, 1

            do i2 = 1, e%nx_(2) +1
            do i1 = 1 , e%nx_(1) + 1

            dummyx(i1, i2) = e%f2(1,i1, i2) - this%p%f2(1,i1, i2) + this%pcopy%f2(1,i1,i2) - dtdx2*(this%m_11%f2(3,i1,i2) &
            - this%m_11%f2(3,i1,i2-1))

            dummyy(i1, i2)= e%f2(2,i1, i2) - this%p%f2(2,i1, i2) + this%pcopy%f2(2,i1,i2) &
            + dtdx1*(this%m_11%f2(3,i1, i2) - this%m_11%f2(3,i1-1, i2))

            dummyz(i1, i2) = e%f2(3,i1, i2) - this%p%f2(3,i1, i2) + this%pcopy%f2(3,i1, i2) &
            - dtdx1*(this%m_10%f2(2,i1, i2) - this%m_10%f2(2,i1-1, i2)) + dtdx2*(this%m_01%f2(1,i1, i2) - this%m_01%f2(1,i1, i2-1))


            enddo
            enddo





        do i2 = 1, b%nx_(2)
        do i1 = 1, b%nx_(1)

        !B1
        b%f2( 1, i1, i2 ) = this%bcopy%f2( 1, i1, i2 ) &
                    - dtdx2_2 * (dummyz( i1, i2+1 ) - dummyz(i1, i2 ))

        !B2
        b%f2( 2, i1, i2 ) = this%bcopy%f2( 2, i1, i2 ) &
                    + dtdx1_2 * ( dummyz(i1+1, i2 ) - dummyz(i1, i2 ))

        !B3
        b%f2( 3, i1, i2 ) = this%bcopy%f2( 3, i1, i2 ) &
                    - dtdx1_2 * ( dummyy( i1+1, i2 ) - dummyy( i1, i2 )) &
                    + dtdx2_2 * ( dummyx( i1, i2+1 ) - dummyx( i1, i2 ))

        enddo
        enddo


        do i2 = 1, e%nx_(2) +1
            do i1 = 1 , e%nx_(1) +1

            this%p%f2( 1, i1, i2) = csi*(2*this%inv1_10%f2(1, i1, i2)*dummyx( i1, i2) + 7*this%inv2_10%f2(1, i1, i2)*this%b_part_10%f2(1, i1, i2))
            this%p%f2( 2, i1, i2) = csi*(2*this%inv1_01%f2(1, i1, i2)*dummyy( i1, i2) + 7*this%inv2_01%f2(1, i1, i2)*this%b_part_01%f2(2, i1, i2))
            this%p%f2( 3, i1, i2) = csi*(2*this%inv1_00%f2(1, i1, i2)*dummyz( i1, i2) + 7*this%inv2_00%f2(1, i1, i2)*this%b_part_00%f2(3, i1, i2))

            enddo
        enddo

        do i2 = 1, b%nx_(2)
        do i1 = 1 , b%nx_(1)

            this%m_01%f2( 1, i1, i2) = -csi*(2*this%inv1_01%f2(1,i1, i2)*b%f2(1, i1, i2) - 7*this%inv2_01%f2(1,i1, i2)*this%e_part_01%f2(1, i1, i2))
            this%m_10%f2( 2, i1, i2) = -csi*(2*this%inv1_10%f2(1,i1, i2)*b%f2(2, i1, i2) - 7*this%inv2_10%f2(1,i1, i2)*this%e_part_10%f2(2, i1, i2))
            this%m_11%f2( 3, i1, i2) = -csi*(2*this%inv1_11%f2(1,i1, i2)*b%f2(3, i1, i2) - 7*this%inv2_11%f2(1,i1, i2)*this%e_part_11%f2(3, i1, i2))

            enddo
        end do

        do i2 = 1, b%nx_(2)
            do i1 = 1 , b%nx_(1)

            this%m_01%f2( 1, i1, i2) = 0.5*(this%m_01%f2( 1, i1, i2) + this%mcopy%f2(1,i1, i2))
            this%m_10%f2( 2, i1, i2) = 0.5*(this%m_10%f2( 2, i1, i2) + this%mcopy%f2(2,i1, i2))
            this%m_11%f2( 3, i1, i2) = 0.5*(this%m_11%f2( 3, i1, i2) + this%mcopy%f2(3,i1, i2))

        enddo
        enddo


            call update_boundary(this%m_01,p_vdf_replace, no_co, send_msg, recv_msg)
        call update_boundary(this%m_10,p_vdf_replace, no_co, send_msg, recv_msg)
        call update_boundary(this%m_11,p_vdf_replace, no_co, send_msg, recv_msg)

        call update_boundary(this%p,p_vdf_replace, no_co, send_msg, recv_msg)


    ! este end do é do loop iterativo
        enddo

    do i2 = 1, e%nx_(2) +1
        do i1 = 1, e%nx_(1) +1

        e%f2(1,i1, i2) = dummyx(i1, i2)
        e%f2(2,i1, i2) = dummyy(i1, i2)
        e%f2(3,i1, i2) = dummyz(i1, i2)

            end do
    enddo
    !Lily's test
    print*,"value of e after nl_dedt is",e%f2(2,(e%nx_(2)+1)/2,(e%nx_(2)+1)/2)
    print*,"nl_dedt_2d is finished"
end subroutine nl_dedt_2d

subroutine nl_dedt_3d( this, e, b, csi, dt, no_co, send_msg, recv_msg)

    implicit none

    class( t_emf_solver_yee), intent(inout) :: this
    type( t_vdf ), intent(inout) :: e,b
    real(p_k_fld), intent(inout) :: csi
    type( t_node_conf ), intent(in) :: no_co
    real(p_double), intent(in) :: dt
    type(t_vdf_msg), dimension(2), intent(inout) :: send_msg, recv_msg
    real(p_k_fld) :: dtdx1, dtdx2, dtdx3, dtdx1_2, dtdx2_2, dtdx3_2
    real(p_double), dimension(e%nx_(1)+1, e%nx_(2) +1, e%nx_(3) +1) :: dummyx
    real(p_double), dimension(e%nx_(1)+1, e%nx_(2) +1, e%nx_(3) +1) :: dummyy
    real(p_double), dimension(e%nx_(1)+1, e%nx_(2) +1, e%nx_(3) +1) :: dummyz
    integer :: i1 = 1, i2 = 1, i3 = 1, a = 0



    dtdx1 = real( dt/e%dx_(1), p_k_fld )
    dtdx2 = real( dt/e%dx_(2), p_k_fld )
    dtdx3 = real( dt/e%dx_(3), p_k_fld )
    !!!! Lily's signature should divide by 2!!!
    dtdx1_2 = real(dt/2.0_p_double/b%dx_(1), p_k_fld) !*c*c !c=1
    dtdx2_2 = real(dt/2.0_p_double/b%dx_(2), p_k_fld) !*c*c !c=1
    dtdx3_2 = real(dt/2.0_p_double/b%dx_(3), p_k_fld) !*c*c !c=1


    do a = 0, 1
        do i3 = 1, e%nx_(3) +1
                do i2 = 1, e%nx_(2) +1
                    do i1 = 1 , e%nx_(1) + 1

                    dummyx(i1, i2, i3) = e%f3(1,i1, i2, i3) - this%p%f3(1,i1, i2, i3) + this%pcopy%f3(1,i1, i2, i3) &
                - dtdx2*(this%m_110%f3(3,i1,i2, i3) - this%m_110%f3(3,i1,i2-1, i3)) &
                + dtdx3*(this%m_101%f3(2,i1,i2, i3) - this%m_101%f3(2,i1,i2, i3-1))

                        dummyy(i1, i2, i3) = e%f3(2,i1, i2, i3) - this%p%f3(2,i1, i2, i3) + this%pcopy%f3(2,i1, i2, i3) &
                    + dtdx1*(this%m_110%f3(3,i1, i2, i3) - this%m_110%f3(3,i1-1, i2, i3)) &
                    - dtdx3*(this%m_011%f3(1,i1, i2, i3) - this%m_011%f3(1,i1, i2, i3-1))

                        dummyz(i1, i2, i3) = e%f3(3,i1, i2, i3) - this%p%f3(3,i1, i2, i3) + this%pcopy%f3(3,i1, i2, i3) &
                    - dtdx1*(this%m_101%f3(2,i1, i2, i3) - this%m_101%f3(2,i1-1, i2, i3)) &
                    + dtdx2*(this%m_011%f3(1,i1, i2, i3) - this%m_011%f3(1,i1, i2-1, i3))

                enddo
            enddo
        enddo



        do i3 = 1, b%nx_(3)
            do i2 = 1, b%nx_(2)
                    do i1 = 1, b%nx_(1)

                            !B1
                            b%f3( 1, i1, i2, i3 ) = this%bcopy%f3( 1, i1, i2, i3 ) &
                - dtdx2_2 * (dummyz( i1, i2+1, i3 ) - dummyz(i1, i2, i3 )) &
                + dtdx3_2 * (dummyy( i1, i2, i3+1 ) - dummyy(i1, i2, i3 ))

                            !B2
                            b%f3( 2, i1, i2, i3 ) = this%bcopy%f3( 2, i1, i2, i3 ) &
                + dtdx1_2 * ( dummyz(i1+1, i2, i3 ) - dummyz(i1, i2, i3 )) &
                - dtdx3_2 * ( dummyx(i1, i2, i3+1 ) - dummyx(i1, i2, i3 ))

                            !B3
                            b%f3( 3, i1, i2, i3 ) = this%bcopy%f3( 3, i1, i2, i3 ) &
                - dtdx1_2 * ( dummyy( i1+1, i2, i3 ) - dummyy( i1, i2, i3 )) &
                + dtdx2_2 * ( dummyx( i1, i2+1, i3 ) - dummyx( i1, i2, i3 ))

                enddo
            enddo
            enddo


        do i3 = 1, e%nx_(3) +1
            do i2 = 1, e%nx_(2) +1
                    do i1 = 1 , e%nx_(1) +1

                        this%p%f3( 1, i1, i2, i3) = csi*(2*this%inv1_100%f3(1, i1, i2, i3)*dummyx( i1, i2, i3) + 7*this%inv2_100%f3(1, i1, i2, i3)*this%b_part_100%f3(1, i1, i2, i3))

                    this%p%f3( 2, i1, i2, i3) = csi*(2*this%inv1_010%f3(1, i1, i2, i3)*dummyy( i1, i2, i3) + 7*this%inv2_010%f3(1, i1, i2, i3)*this%b_part_010%f3(2, i1, i2, i3))

                    this%p%f3( 3, i1, i2, i3) = csi*(2*this%inv1_001%f3(1, i1, i2, i3)*dummyz( i1, i2, i3) + 7*this%inv2_001%f3(1, i1, i2, i3)*this%b_part_001%f3(3, i1, i2, i3))

                    enddo
            enddo
        enddo

        do i3 = 0, b%nx_(3)+1
            do i2 = 0, b%nx_(2)+1
                do i1 = 1 , b%nx_(1) +1

                    this%m_011%f3( 1, i1, i2, i3) = -csi*(2*this%inv1_011%f3(1,i1, i2, i3)*b%f3(1, i1, i2, i3) - 7*this%inv2_011%f3(1,i1, i2, i3)*this%e_part_011%f3(1, i1, i2, i3))
                    this%m_101%f3( 2, i1, i2, i3) = -csi*(2*this%inv1_101%f3(1,i1, i2, i3)*b%f3(2, i1, i2, i3) - 7*this%inv2_101%f3(1,i1, i2, i3)*this%e_part_101%f3(2, i1, i2, i3))
                    this%m_110%f3( 3, i1, i2, i3) = -csi*(2*this%inv1_110%f3(1,i1, i2, i3)*b%f3(3, i1, i2, i3) - 7*this%inv2_110%f3(1,i1, i2, i3)*this%e_part_110%f3(3, i1, i2, i3))

                enddo
            enddo
        enddo

        do i3 = 0, b%nx_(3)+1
            do i2 = 0, b%nx_(2)+1
                do i1 = 1 , b%nx_(1) +1

                    this%m_011%f3( 1, i1, i2, i3) = 0.5*(this%m_011%f3( 1, i1, i2, i3) + this%mcopy%f3(1,i1, i2, i3))
                    this%m_101%f3( 2, i1, i2, i3) = 0.5*(this%m_101%f3( 2, i1, i2, i3) + this%mcopy%f3(2,i1, i2, i3))
                    this%m_110%f3( 3, i1, i2, i3) = 0.5*(this%m_110%f3( 3, i1, i2, i3) + this%mcopy%f3(3,i1, i2, i3))


                enddo
            enddo
        enddo


                call update_boundary(this%m_011,p_vdf_replace, no_co, send_msg, recv_msg)
                call update_boundary(this%m_101,p_vdf_replace, no_co, send_msg, recv_msg)
                call update_boundary(this%m_110,p_vdf_replace, no_co, send_msg, recv_msg)

                call update_boundary(this%p,p_vdf_replace, no_co, send_msg, recv_msg)


    ! este end do é do loop iterativo
    end do

    do i3 = 1, e%nx_(3) +1
        do i2 = 1, e%nx_(2) +1
            do i1 = 1, e%nx_(1) +1

                e%f3(1,i1, i2, i3) = dummyx(i1, i2, i3)
                e%f3(2,i1, i2, i3) = dummyy(i1, i2, i3)
                e%f3(3,i1, i2, i3) = dummyz(i1, i2, i3)

                end do
        end do
    end do


end subroutine nl_dedt_3d

subroutine nl_dbdt_1d(this, b, e, dt)
! Final Function to re update magnetic field, selfconsistently.

      implicit none

      class( t_emf_solver_yee), intent(inout) :: this
      type( t_vdf ), intent(inout) :: e,b
      real(p_double), intent(in) :: dt
      real(p_k_fld) :: dtdx1
      integer i1

      dtdx1 = real( dt/b%dx_(1), p_k_fld ) !*c*c !c=1

      do i1 = 0, b%nx_(1)+1
        !B1
         b%f1( 1, i1 ) = this%bcopy%f1( 1, i1 )

        !B2
        b%f1( 2, i1 ) = this%bcopy%f1( 2, i1 ) &
                  + dtdx1 * ( e%f1( 3, i1+1 ) - e%f1( 3, i1 ))

        !B3
        b%f1( 3, i1 ) = this%bcopy%f1( 3, i1 ) &
                  - dtdx1 * ( e%f1( 2, i1+1 ) - e%f1( 2, i1 ))

      end do






end subroutine nl_dbdt_1d

subroutine nl_dbdt_2d(this, b, e, dt)


    implicit none

    class( t_emf_solver_yee), intent(inout) :: this
    type( t_vdf ), intent(inout) :: e,b
    real(p_double), intent(in) :: dt
    real(p_k_fld) :: dtdx1, dtdx2
    integer i1, i2

    dtdx1 = real(dt/b%dx_(1), p_k_fld) !*c*c !c=1
    dtdx2 = real(dt/b%dx_(2), p_k_fld) !*c*c !c=1
    print*, "nl_dbdt_2d is starting"

      ! version 0, vector notation, slower

      ! version 1, advance 1 cell at a time
      ! loop through i2 first

      !$omp parallel do private(i1)
      do i2 = 0, b%nx_(2)+1
        do i1 = 0, b%nx_(1)+1

          !B1
          b%f2( 1, i1, i2 ) = this%bcopy%f2( 1, i1, i2 ) &
                              - dtdx2 * ( e%f2( 3, i1, i2+1 ) - e%f2( 3, i1, i2 ))

          !B2
          b%f2( 2, i1, i2 ) = this%bcopy%f2( 2, i1, i2 ) &
                              + dtdx1 * ( e%f2( 3, i1+1, i2 ) - e%f2( 3, i1, i2 ))

          !B3
          b%f2( 3, i1, i2 ) = this%bcopy%f2( 3, i1, i2 ) &
                              - dtdx1 * ( e%f2( 2, i1+1, i2 ) - e%f2( 2, i1, i2 )) &
                              + dtdx2 * ( e%f2( 1, i1, i2+1 ) - e%f2( 1, i1, i2 ))

        enddo
      enddo
      !$omp end parallel do
      !Lily's test
      print*,"value of b after nl_dbdt is",b%f2(3,(b%nx_(2)+1)/2,(b%nx_(2)+1)/2)
      print*, "nl_dbdt_2d is finished"
    end subroutine nl_dbdt_2d

    subroutine nl_dbdt_3d(this, b, e, dt)


        implicit none

        class( t_emf_solver_yee), intent(inout) :: this
        type( t_vdf ), intent(inout) :: e,b
        real(p_double), intent(in) :: dt

        real(p_k_fld) :: dtdx1, dtdx2, dtdx3
        integer i1, i2 ,i3

        dtdx1 = real(dt/b%dx_(1), p_k_fld) !*c*c !c=1
        dtdx2 = real(dt/b%dx_(2), p_k_fld) !*c*c !c=1
        dtdx3 = real(dt/b%dx_(3), p_k_fld) !*c*c !c=1


          ! version 0, vector notation, slower

          ! version 1, advance 1 cell at a time
          ! loop through i3 first

          !$omp parallel do private(i2,i1)
          do i3 = 0, b%nx_(3)+1
            do i2 = 0, b%nx_(2)+1
              do i1 = 0, b%nx_(1)+1

                    !B1
                    b%f3( 1, i1, i2, i3) = this%bcopy%f3( 1, i1, i2, i3) &
                                    - dtdx2 * ( e%f3( 3, i1, i2+1, i3) - e%f3( 3, i1, i2, i3)) &
                                    + dtdx3 * ( e%f3( 2, i1, i2, i3+1) - e%f3( 2, i1, i2, i3))

                    !B2
                    b%f3( 2, i1, i2, i3) = this%bcopy%f3( 2, i1, i2, i3) &
                                    + dtdx1 * ( e%f3( 3, i1+1, i2, i3) - e%f3( 3, i1, i2, i3)) &
                                    - dtdx3 * ( e%f3( 1, i1, i2, i3+1) - e%f3( 1, i1, i2, i3))

                    !B3
                    b%f3( 3, i1, i2, i3) = this%bcopy%f3( 3, i1, i2, i3) &
                                    - dtdx1 * ( e%f3( 2, i1+1, i2, i3) - e%f3( 2, i1, i2, i3)) &
                                    + dtdx2 * ( e%f3( 1, i1, i2+1, i3) - e%f3( 1, i1, i2, i3))

                  enddo
              enddo
          enddo
          !$omp end parallel do



end subroutine nl_dbdt_3d

subroutine copyb(this, b ,e)

    implicit none

    class( t_emf_solver_yee), intent(inout) :: this
    type( t_vdf ), intent(inout) :: b, e
    integer :: i1 , i2 , i3
    print*,"copyb is starting to run"
    select case (p_x_dim)

      case(1)
        do i1 = 0, b%nx_(1)+1

         this%bcopy%f1( 1, i1 ) = b%f1( 1, i1 )
         this%bcopy%f1( 2, i1 ) = b%f1( 2, i1 )
         this%bcopy%f1( 3, i1 ) = b%f1( 3, i1 )
        end do

        do i1 = 1, e%nx_(1)+1

         this%ecopy%f1( 1, i1 ) = e%f1( 1, i1 )
         this%ecopy%f1( 2, i1 ) = e%f1( 2, i1 )
         this%ecopy%f1( 3, i1 ) = e%f1( 3, i1 )

         this%pcopy%f1( 1, i1 ) = this%p%f1( 1, i1 )
         this%pcopy%f1( 2, i1 ) = this%p%f1( 2, i1 )
         this%pcopy%f1( 3, i1 ) = this%p%f1( 3, i1 )
        enddo

      case(2)

      do i2 = 0, b%nx_(2) +1
        do i1 = 0, b%nx_(1)+1

         this%bcopy%f2( 1, i1 , i2) = b%f2( 1, i1 , i2)
         this%bcopy%f2( 2, i1 , i2) = b%f2( 2, i1 , i2)
         this%bcopy%f2( 3, i1 , i2) = b%f2( 3, i1 , i2)

        enddo
      enddo

      do i2 = 1, e%nx_(2) +1
        do i1 = 1, e%nx_(1)+1

         this%ecopy%f2( 1, i1 , i2) = e%f2( 1, i1 , i2)
         this%ecopy%f2( 2, i1 , i2) = e%f2( 2, i1 , i2)
         this%ecopy%f2( 3, i1 , i2) = e%f2( 3, i1 , i2)

         this%pcopy%f2( 1, i1 , i2) = this%p%f2( 1, i1 , i2)
         this%pcopy%f2( 2, i1 , i2) = this%p%f2( 2, i1 , i2)
         this%pcopy%f2( 3, i1 , i2) = this%p%f2( 3, i1 , i2)
        enddo
      enddo


      case(3)

      do i3 = 0, b%nx_(3) +1
        do i2 = 0, b%nx_(2) +1
          do i1 = 0, b%nx_(1)+1

            this%bcopy%f3( 1, i1 , i2, i3) = b%f3( 1, i1 , i2 , i3)
            this%bcopy%f3( 2, i1 , i2, i3) = b%f3( 2, i1 , i2 , i3)
            this%bcopy%f3( 3, i1 , i2, i3) = b%f3( 3, i1 , i2 , i3)
          enddo
        enddo
      enddo

      do i3 = 1, e%nx_(3) +1
        do i2 = 1, e%nx_(2) +1
          do i1 = 1, e%nx_(1)+1

            this%ecopy%f3( 1, i1 , i2, i3) = e%f3( 1, i1 , i2, i3)
            this%ecopy%f3( 2, i1 , i2, i3) = e%f3( 2, i1 , i2, i3)
            this%ecopy%f3( 3, i1 , i2, i3) = e%f3( 3, i1 , i2, i3)

            this%pcopy%f3( 1, i1 , i2, i3) = this%p%f3( 1, i1 , i2, i3)
            this%pcopy%f3( 2, i1 , i2, i3) = this%p%f3( 2, i1 , i2, i3)
            this%pcopy%f3( 3, i1 , i2, i3) = this%p%f3( 3, i1 , i2, i3)
          enddo
        enddo
      enddo

    end select
    print*,"copyb is finished"
end subroutine copyb

subroutine copymag(this, b, e)

    implicit none

    class( t_emf_solver_yee), intent(inout) :: this
    type( t_vdf ), intent( inout ) :: b, e
    integer :: i1, i2, i3
    print*,"copymag is starting"
    select case (p_x_dim)

      case(1)
        do i1 = 0, b%nx_(1)+1
         this%mcopy%f1( 1, i1 ) = this%m12%f1( 1, i1 )
         this%mcopy%f1( 2, i1 ) = this%m12%f1( 2, i1 )
         this%mcopy%f1( 3, i1 ) = this%m12%f1( 3, i1 )
        end do

      case(2)


      do i2 = 0, b%nx_(2) +1
        do i1 = 0, b%nx_(1)+1

         this%mcopy%f2( 1, i1 , i2) = this%m_01%f2( 1, i1 , i2)
         this%mcopy%f2( 2, i1 , i2) = this%m_10%f2( 2, i1 , i2)
         this%mcopy%f2( 3, i1 , i2) = this%m_11%f2( 3, i1 , i2)


        enddo
      enddo

      case(3)

      do i3 = 1, b%nx_(3) +1
        do i2 = 1, b%nx_(2) +1
          do i1 = 1, b%nx_(1)+1

             this%mcopy%f3( 1, i1 , i2, i3) = this%m_011%f3( 1, i1 , i2, i3)
             this%mcopy%f3( 2, i1 , i2, i3) = this%m_101%f3( 2, i1 , i2, i3)
             this%mcopy%f3( 3, i1 , i2, i3) = this%m_110%f3( 3, i1 , i2, i3)

          enddo
        enddo
      enddo

      end select
      print*,"copymag is finished"
end subroutine copymag

subroutine qed_interp(this, e, b, no_co, send_msg, recv_msg)
    !-----------------------------------------------------------------------------------------
        use m_vdf_define
        use m_vdf


      use m_node_conf
      use m_vdf_comm
    implicit none

     class( t_emf_solver_yee ), intent(inout) :: this
     type( t_vdf ), intent( in ) :: e, b
     type( t_node_conf ), intent(in) :: no_co
     type(t_vdf_msg), dimension(2), intent(inout) :: send_msg, recv_msg
      integer :: i1, i2, i3

      ! temporary vdf buffer for centering calculations
      type( t_vdf ) :: bufe, bufb
      call bufe%new(e, copy=.true. )
      call bufb%new(b, copy=.true. )
      !call new( bufe, this%e,.true. )
      !call new( bufb, this%b,.true. )
        print*,"qed_interp is starting to run"
      select case ( p_x_dim )

        case (1)


        case (2)

            !!!first step interpolation !!!!!!

          do i2 = 1 , e%nx_(2) +1
            do i1 = 1 , e%nx_(1) +1

              this%e_part_01%f2( 1, i1, i2 ) = 0.25*( bufe%f2( 1, i1, i2 ) + bufe%f2( 1, i1, i2+1 )+ &
                                                  bufe%f2( 1, i1-1, i2 ) + bufe%f2( 1, i1-1, i2+1 ) )

              this%e_part_10%f2( 2, i1, i2 ) = 0.25*( bufe%f2( 2, i1, i2 ) + bufe%f2( 2, i1+1 , i2 )+ &
                                                  bufe%f2( 2, i1, i2-1 ) + bufe%f2( 2, i1+1, i2-1 ) )

              this%e_part_00%f2( 2, i1, i2 ) = 0.5*( bufe%f2(2, i1, i2) + bufe%f2(2, i1, i2-1))


              this%e_part_01%f2( 3, i1, i2 ) = 0.5*( bufe%f2(3, i1, i2) + bufe%f2(3, i1, i2+1))

               !!! fields that are already in correct positions

                  this%e_part_10%f2( 1, i1, i2 ) = bufe%f2( 1, i1, i2 )
                  this%e_part_01%f2( 2, i1, i2 ) = bufe%f2( 2, i1, i2 )
                  this%e_part_00%f2( 3, i1, i2 ) = bufe%f2( 3, i1, i2 )


              this%b_part_10%f2( 1, i1, i2 ) = 0.25*( bufb%f2( 1, i1, i2 ) + bufb%f2( 1, i1+1, i2 )+ &
                                                  bufb%f2( 1, i1, i2-1 ) + bufb%f2( 1, i1+1, i2-1 ) )

              this%b_part_01%f2( 2, i1, i2 ) = 0.25*( bufb%f2( 2, i1, i2 ) + bufb%f2( 2, i1 , i2 +1)+ &
                                                  bufb%f2( 2, i1-1, i2 ) + bufb%f2( 2, i1-1, i2+1 ) )

              this%b_part_00%f2( 3, i1, i2 ) = 0.25*( bufb%f2( 3, i1, i2 ) + bufb%f2( 3, i1, i2 -1 )+ &
                                                  bufb%f2( 3, i1-1, i2 ) + bufb%f2( 3, i1-1, i2 -1 ) )



              !!! fields that are already in correct positions

                this%b_part_01%f2( 1, i1, i2 ) = bufb%f2( 1, i1, i2 )
                  this%b_part_10%f2( 2, i1, i2 ) = bufb%f2( 2, i1, i2 )


         enddo
          enddo


         do i2 = 0 , e%nx_(2) +1
            do i1 = 0 , e%nx_(1) +1

                  this%e_part_11%f2( 3, i1, i2 ) = 0.25*( bufe%f2( 3, i1, i2 ) + bufe%f2( 3, i1, i2 +1 )+ &
                                                  bufe%f2( 3, i1 +1, i2 ) + bufe%f2( 3, i1+1, i2 +1 ) )


                this%e_part_11%f2( 1, i1, i2 ) = 0.5*( bufe%f2(1, i1, i2) + bufe%f2(1, i1, i2+1))
                this%e_part_11%f2( 2, i1, i2 ) = 0.5*( bufe%f2(2, i1, i2) + bufe%f2(2, i1+1, i2))


                this%b_part_11%f2( 1, i1, i2 ) = 0.5*( bufb%f2(1, i1, i2) + bufb%f2(1, i1+1, i2))
                this%b_part_11%f2( 2, i1, i2 ) = 0.5*( bufb%f2(2, i1, i2) + bufb%f2(2, i1, i2+1))


                this%b_part_11%f2( 3, i1, i2 ) = bufb%f2( 3, i1, i2 )
            enddo
          enddo




      call update_boundary(this%e_part_11,p_vdf_replace, no_co, send_msg, recv_msg)
      call update_boundary(this%e_part_01,p_vdf_replace, no_co, send_msg, recv_msg)
      call update_boundary(this%e_part_10,p_vdf_replace, no_co, send_msg, recv_msg)
      call update_boundary(this%e_part_00,p_vdf_replace, no_co, send_msg, recv_msg)

      call update_boundary(this%b_part_11,p_vdf_replace, no_co, send_msg, recv_msg)
      call update_boundary(this%b_part_01,p_vdf_replace, no_co, send_msg, recv_msg)
      call update_boundary(this%b_part_10,p_vdf_replace, no_co, send_msg, recv_msg)
      call update_boundary(this%b_part_00,p_vdf_replace, no_co, send_msg, recv_msg)

       !!call this%e_part_11%update_boundary(p_vdf_replace, no_co, send_msg, recv_msg)
       !!call this%e_part_01%update_boundary(p_vdf_replace, no_co, send_msg, recv_msg)
       !!call this%e_part_10%update_boundary(p_vdf_replace, no_co, send_msg, recv_msg)
       !!call this%e_part_00%update_boundary(p_vdf_replace, no_co, send_msg, recv_msg)

       !!call this%b_part_11%update_boundary(p_vdf_replace, no_co, send_msg, recv_msg)
       !!call this%b_part_01%update_boundary(p_vdf_replace, no_co, send_msg, recv_msg)
       !!call this%b_part_10%update_boundary(p_vdf_replace, no_co, send_msg, recv_msg)
       !!call this%b_part_00%update_boundary(p_vdf_replace, no_co, send_msg, recv_msg)
        case (3)

                !!!first step interpolation !!!!!!

             do i3 = lbound( bufe%f3, 4 ) + 1, ubound( bufe%f3, 4 )-1
                 do i2 = lbound( bufe%f3, 3 ) + 1, ubound( bufe%f3, 3 )-1
                    do i1 = lbound( bufe%f3, 2 ) + 1, ubound( bufe%f3, 2 )-1

                        this%e_part_011%f3( 1, i1, i2, i3 ) = 0.125*( bufe%f3( 1, i1, i2, i3 ) + bufe%f3( 1, i1-1, i2, i3 )+ &
                                                      bufe%f3( 1, i1, i2+1, i3 ) + bufe%f3( 1, i1-1, i2+1, i3 )+ &
                                                      bufe%f3( 1, i1, i2, i3+1 ) + bufe%f3( 1, i1-1, i2, i3+1 )+ &
                                                      bufe%f3( 1, i1, i2+1, i3+1 ) + bufe%f3( 1, i1-1, i2+1, i3+1 ))

                          this%e_part_101%f3( 2, i1, i2, i3 ) = 0.125*( bufe%f3( 2, i1, i2, i3 ) + bufe%f3( 2, i1+1 , i2, i3 )+ &
                                                      bufe%f3( 2, i1, i2-1, i3 ) + bufe%f3( 2, i1+1, i2-1, i3 )+ &
                                                      bufe%f3( 2, i1, i2, i3+1 ) + bufe%f3( 2, i1+1 , i2, i3+1)+ &
                                                      bufe%f3( 2, i1, i2-1, i3+1 ) + bufe%f3( 2, i1+1, i2-1, i3+1 ))

                          this%e_part_110%f3( 3, i1, i2, i3 ) = 0.125*( bufe%f3( 3, i1, i2, i3 ) + bufe%f3( 3, i1, i2+1, i3 )+ &
                                                      bufe%f3( 3, i1+1, i2, i3 ) + bufe%f3( 3, i1+1, i2+1, i3 )+ &
                                                      bufe%f3( 3, i1, i2, i3-1 ) + bufe%f3( 3, i1, i2+1, i3-1 )+ &
                                                      bufe%f3( 3, i1+1, i2, i3-1 ) + bufe%f3( 3, i1+1, i2+1, i3-1 ))

                  !!! fields that are already in correct positions

                          this%e_part_100%f3( 1, i1, i2, i3 ) = bufe%f3( 1, i1, i2, i3 )
                          this%e_part_010%f3( 2, i1, i2, i3 ) = bufe%f3( 2, i1, i2, i3 )
                          this%e_part_001%f3( 3, i1, i2, i3 ) = bufe%f3( 3, i1, i2, i3 )

                    enddo
                enddo
            enddo

            do i3 = lbound( bufb%f3, 4 ) + 1, ubound( bufb%f3, 4 )-1
                do i2 = lbound( bufb%f3, 3 ) + 1, ubound( bufb%f3, 3 )-1
                    do i1 = lbound( bufb%f3, 2 ) + 1, ubound( bufb%f3, 2 )-1

                          this%b_part_100%f3( 1, i1, i2, i3 ) = 0.125*( bufb%f3( 1, i1, i2, i3 ) + bufb%f3( 1, i1+1, i2, i3 )+ &
                                                      bufb%f3( 1, i1, i2-1, i3 ) + bufb%f3( 1, i1+1, i2-1, i3 )+ &
                                                      bufb%f3( 1, i1, i2, i3-1 ) + bufb%f3( 1, i1+1, i2, i3-1 )+ &
                                                      bufb%f3( 1, i1, i2-1, i3-1 ) + bufb%f3( 1, i1+1, i2-1, i3-1 ))

                          this%b_part_010%f3( 2, i1, i2, i3 ) = 0.125*( bufb%f3( 2, i1, i2, i3 ) + bufb%f3( 2, i1 , i2+1, i3)+ &
                                                      bufb%f3( 2, i1-1, i2, i3 ) + bufb%f3( 2, i1-1, i2+1, i3 )+ &
                                                      bufb%f3( 2, i1, i2, i3-1 ) + bufb%f3( 2, i1 , i2+1, i3-1)+ &
                                                      bufb%f3( 2, i1-1, i2, i3-1 ) + bufb%f3( 2, i1-1, i2+1, i3-1 ))

                          this%b_part_001%f3( 3, i1, i2, i3 ) = 0.125*( bufb%f3( 3, i1, i2, i3 ) + bufb%f3( 3, i1, i2-1, i3 )+ &
                                                      bufb%f3( 3, i1-1, i2, i3 ) + bufb%f3( 3, i1-1, i2-1, i3 )+ &
                                                      bufb%f3( 3, i1, i2, i3+1 ) + bufb%f3( 3, i1, i2-1, i3+1 )+ &
                                                      bufb%f3( 3, i1-1, i2, i3+1 ) + bufb%f3( 3, i1-1, i2-1, i3+1 ))


                    enddo
                  enddo
            enddo

            do i3 = lbound( bufb%f3, 4 ) +1, ubound( bufb%f3, 4 )-1
                do i2 = lbound( bufb%f3, 3 ) +1, ubound( bufb%f3, 3 )-1
                    do i1 = lbound( bufb%f3, 2 )+1, ubound( bufb%f3, 2 )-1

                   !!! fields that are already in correct positions

                        this%b_part_011%f3( 1, i1, i2, i3 ) = bufb%f3( 1, i1, i2, i3 )
                          this%b_part_101%f3( 2, i1, i2, i3 ) = bufb%f3( 2, i1, i2, i3 )
                          this%b_part_110%f3( 3, i1, i2, i3 ) = bufb%f3( 3, i1, i2, i3 )

                    enddo
                  enddo
            enddo

                 !!!!!! Second step interpolation !!!!!!
                 !! Note: this is written in such a way so that one may change the interpolation
                 !! scheme by which the first step is performed without major implications below.

                 !!!! Electric field inerpolations !!!!

                do i3 = lbound( bufe%f3, 4 ) + 1, ubound( bufe%f3, 4 )-1
                    do i2 = lbound( bufe%f3, 3 ) + 1, ubound( bufe%f3, 3 )-1
                        do i1 = lbound( bufe%f3, 2 ) + 1, ubound( bufe%f3, 2 )-1

                              this%e_part_111%f3( 1, i1, i2, i3 ) = 0.25*( bufe%f3(1, i1, i2, i3) + bufe%f3(1, i1, i2+1, i3)+ &
                                                                 bufe%f3(1, i1, i2, i3+1) + bufe%f3(1, i1, i2+1, i3+1))

                            this%e_part_111%f3( 2, i1, i2, i3 ) = 0.25*( bufe%f3(2, i1, i2, i3) + bufe%f3(2, i1+1, i2, i3)+ &
                                                                        bufe%f3(2, i1, i2, i3+1) + bufe%f3(2, i1+1, i2, i3+1))

                            this%e_part_111%f3( 3, i1, i2, i3 ) = 0.25*( bufe%f3(3, i1, i2, i3) + bufe%f3(3, i1+1, i2, i3)+ &
                                                                        bufe%f3(3, i1, i2+1, i3) + bufe%f3(3, i1+1, i2+1, i3))


                    enddo
                  enddo
              enddo

                 !!!! Magnetic field Interpolations !!!!

                do i3 = lbound( bufb%f3, 4 ) + 1, ubound( bufb%f3, 4 ) -1
                    do i2 = lbound( bufb%f3, 3 ) + 1, ubound( bufb%f3, 3 ) -1
                        do i1 = lbound( bufb%f3, 2 ) + 1, ubound( bufb%f3, 2 ) -1

                            this%b_part_111%f3( 1, i1, i2, i3 ) = 0.5*( bufb%f3(1, i1, i2, i3) + bufb%f3(1, i1+1, i2, i3))

                            this%b_part_111%f3( 2, i1, i2, i3 ) = 0.5*( bufb%f3(2, i1, i2, i3) + bufb%f3(2, i1, i2+1, i3))

                            this%b_part_111%f3( 3, i1, i2, i3 ) = 0.5*( bufb%f3(3, i1, i2, i3) + bufb%f3(3, i1, i2, i3+1))

                enddo
              enddo
            enddo


          call update_boundary(this%e_part_111,p_vdf_replace, no_co, send_msg, recv_msg)
          call update_boundary(this%e_part_011,p_vdf_replace, no_co, send_msg, recv_msg)
          call update_boundary(this%e_part_101,p_vdf_replace, no_co, send_msg, recv_msg)
          call update_boundary(this%e_part_110,p_vdf_replace, no_co, send_msg, recv_msg)
          call update_boundary(this%e_part_100,p_vdf_replace, no_co, send_msg, recv_msg)
          call update_boundary(this%e_part_010,p_vdf_replace, no_co, send_msg, recv_msg)
          call update_boundary(this%e_part_001,p_vdf_replace, no_co, send_msg, recv_msg)

          call update_boundary(this%b_part_111,p_vdf_replace, no_co, send_msg, recv_msg)
          call update_boundary(this%b_part_100,p_vdf_replace, no_co, send_msg, recv_msg)
          call update_boundary(this%b_part_010,p_vdf_replace, no_co, send_msg, recv_msg)
          call update_boundary(this%b_part_001,p_vdf_replace, no_co, send_msg, recv_msg)
          call update_boundary(this%b_part_011,p_vdf_replace, no_co, send_msg, recv_msg)
          call update_boundary(this%b_part_101,p_vdf_replace, no_co, send_msg, recv_msg)
          call update_boundary(this%b_part_110,p_vdf_replace, no_co, send_msg, recv_msg)


           !call this%e_part_111%update_boundary(p_vdf_replace, no_co, send_msg, recv_msg)
           !call this%e_part_011%update_boundary(p_vdf_replace, no_co, send_msg, recv_msg)
           !call this%e_part_101%update_boundary(p_vdf_replace, no_co, send_msg, recv_msg)
           !call this%e_part_110%update_boundary(p_vdf_replace, no_co, send_msg, recv_msg)
           !call this%e_part_100%update_boundary(p_vdf_replace, no_co, send_msg, recv_msg)
           !call this%e_part_010%update_boundary(p_vdf_replace, no_co, send_msg, recv_msg)
           !call this%e_part_001%update_boundary(p_vdf_replace, no_co, send_msg, recv_msg)

           !call this%b_part_111%update_boundary(p_vdf_replace, no_co, send_msg, recv_msg)
           !call this%b_part_100%update_boundary(p_vdf_replace, no_co, send_msg, recv_msg)
           !call this%b_part_010%update_boundary(p_vdf_replace, no_co, send_msg, recv_msg)
           !call this%b_part_001%update_boundary(p_vdf_replace, no_co, send_msg, recv_msg)
           !call this%b_part_011%update_boundary(p_vdf_replace, no_co, send_msg, recv_msg)
           !call this%b_part_101%update_boundary(p_vdf_replace, no_co, send_msg, recv_msg)
           !call this%b_part_110%update_boundary(p_vdf_replace, no_co, send_msg, recv_msg)

          end select

        call bufe % cleanup()
        call bufb % cleanup()


        print*,"qed_interp is finished"
end subroutine qed_interp

subroutine advance_yee( this, e, b, jay, dt, bnd_con, no_co,send_msg, recv_msg)

    use m_vdf_comm
    use m_node_conf, only : t_node_conf
    implicit none

    class( t_emf_solver_yee ), intent(inout) :: this
    class( t_vdf ), intent( inout ) :: e, b, jay
    class( t_emf_bound ), intent(inout) :: bnd_con
    real(p_double), intent(in) :: dt
    type( t_node_conf ), intent(in) :: no_co
    real(p_double) :: dt_b, dt_e
    type(t_vdf_msg), dimension(2), intent(inout) :: send_msg, recv_msg
    real(p_double) :: csi
    csi=this%csi
    dt_b = dt / 2.0_p_double
    dt_e = dt
  print*, "value of csi in advance subroutine is", csi
    ! Advance B half time step
    call this % dbdt( b, e, dt_b )
    print*,"starting bnd_con%update_boundary_b "
    call bnd_con%update_boundary_b( e, b, step = 1 )
    print*,"starting copyb"
    call copyb(this,b, e)

    ! Advance E one full time step
    print*,"starting dedt"
    call this % dedt( e, b, jay, dt_e )
    print*,"starting bnd_con%update_boundary_e"
    call bnd_con%update_boundary_e( e, b )

    ! Advance B another half time step
    print*,"starting dbdt"
    call this % dbdt( b, e, dt_b )
    print*,"starting bnd_con%update_boundary_b "
    call bnd_con%update_boundary_b( e, b, step = 2 )

    ! Qed procedures
    print*,"starting qed_interp"
  call qed_interp(this,e, b, no_co, send_msg, recv_msg)
  print*,"starting invariant"
  call invariant(this,e, b, no_co, send_msg, recv_msg)
  print*,"starting define_pm"
  call define_pm(this,e, b, csi, no_co, send_msg, recv_msg)

    ! Advance E using non-linearities
  print*,"starting nldedt"
  call this%nldedt(e, b, csi, dt, no_co, send_msg, recv_msg)
  print*,"starting bnd_con%update_boundary_b "
  call bnd_con%update_boundary_e( e, b )

    ! Advance B using non-linearities
  print*,"starting nldbdt"
  call this%nldbdt(b, e, dt_b)
  print*,"starting bnd_con%update_boundary_e"
  call bnd_con%update_boundary_b(e, b, step = 2 )
  print*,"starting copymag"
  call copymag(this,b, e)

end subroutine advance_yee

end module m_emf_solver_yee
