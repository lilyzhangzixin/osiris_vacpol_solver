# 0 "emf/diagnostics/os-emf-diag-define.f03"
# 0 "<built-in>"
# 0 "<command-line>"
# 1 "emf/diagnostics/os-emf-diag-define.f03"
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
# 2 "emf/diagnostics/os-emf-diag-define.f03" 2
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
# 3 "emf/diagnostics/os-emf-diag-define.f03" 2

module m_emf_diag

  use stringutil
  use m_diagnostic_utilities
  use m_vdf_define
  use m_parameters
  use m_boosted_diag

  implicit none

  private

  integer, public :: diag_emf_ev = 0, diag_emf_boost_ev, diag_emf_boost_extract_ev

!-------------------------------------------------------------------------------
! Diagnostics class definition
!-------------------------------------------------------------------------------
!-------Lily's added QED bits------
character(len=11), dimension(134), parameter :: p_report_quants = &
   (/ 'e1         ', 'e2         ', 'e3         ', 'b1         ', 'b2         ', 'b3         ', &
      'ext_e1     ', 'ext_e2     ', 'ext_e3     ', 'ext_b1     ', 'ext_b2     ', 'ext_b3     ', &
      'part_e1    ', 'part_e2    ', 'part_e3    ', 'part_b1    ', 'part_b2    ', 'part_b3    ', &
      'ene_e1     ', 'ene_e2     ', 'ene_e3     ', 'ene_b1     ', 'ene_b2     ', 'ene_b3     ', &
      'ene_e      ', 'ene_b      ', 'ene_emf    ', &
      'div_e      ', 'div_b      ', 'psi        ', 'chargecons ', &
      's1         ', 's2         ', 's3         ', &
      'e1_12      ', &
      'e2_12      ', 'e3_12      ', 'b1_12      ', 'b2_12      ', 'b3_12      ', 'p1         ', &
      'p2         ', 'p3         ', 'm1_12      ', 'm2_12      ', 'm3_12      ', 'inv1_00    ', &
      'inv1_11    ', 'inv2_00    ', 'inv2_11    ', 'inv1_01    ', 'inv1_10    ', &
      'inv2_01    ', 'inv2_10    ', 'e1_part_11 ', 'e2_part_11 ', 'e3_part_11 ', &
      'e1_part_01 ', 'e2_part_01 ', 'e3_part_01 ', &
      'e1_part_10 ', 'e2_part_10 ', 'e3_part_10 ', &
      'e1_part_00 ', 'e2_part_00 ', 'e3_part_00 ', &
      'm1_01      ', 'm2_01      ', 'm3_01      ', &
      'm1_10      ', 'm2_10      ', 'm3_10      ', &
      'm1_11      ', 'm2_11      ', 'm3_11      ', &
      'e1_part_011', 'e2_part_011', 'e3_part_011', &
      'e1_part_101', 'e2_part_101', 'e3_part_101', &
      'e1_part_110', 'e2_part_110', 'e3_part_110', &
      'e1_part_111', 'e2_part_111', 'e3_part_111', &
      'b1_part_100', 'b2_part_100', 'b3_part_100', &
      'b1_part_010', 'b2_part_010', 'b3_part_010', &
      'b1_part_001', 'b2_part_001', 'b3_part_001', &
      'b1_part_111', 'b2_part_111', 'b3_part_111', &
      'inv1_100   ', 'inv2_100   ', &
      'inv1_010   ', 'inv2_010   ', &
      'inv1_001   ', 'inv2_001   ', &
      'inv1_011   ', 'inv2_011   ', &
      'inv1_101   ', 'inv2_101   ', &
      'inv1_110   ', 'inv2_110   ', &
      'inv1_111   ', 'inv2_111   ', &
      'm1_011     ', 'm2_011     ', 'm3_011     ', &
      'm1_101     ', 'm2_101     ', 'm3_101     ', &
      'm1_110     ', 'm2_110     ', 'm3_110     ', &
      'b1_part_01 ', 'b2_part_01 ', 'b3_part_01 ', &
      'b1_part_10 ', 'b2_part_10 ', 'b3_part_10 ', &
      'b1_part_00 ', 'b2_part_00 ', 'b3_part_00 ', &
      'b1_part_11 ', 'b2_part_11 ', 'b3_part_11 ' /)
!-------end------

character(len=8), dimension(6), parameter :: p_boosted_report_quants = &
   (/ 'e1_boost', 'e2_boost', 'e3_boost', 'b1_boost', 'b2_boost', 'b3_boost' /)

integer, parameter, public :: p_e1 = 1, p_e2 = 2, p_e3 = 3
integer, parameter, public :: p_b1 = 4, p_b2 = 5, p_b3 = 6
integer, parameter, public :: p_ext_e1 = 7, p_ext_e2 = 8, p_ext_e3 = 9
integer, parameter, public :: p_ext_b1 = 10, p_ext_b2 = 11, p_ext_b3 = 12
integer, parameter, public :: p_part_e1 = 13, p_part_e2 = 14, p_part_e3 = 15
integer, parameter, public :: p_part_b1 = 16, p_part_b2 = 17, p_part_b3 = 18
integer, parameter, public :: p_ene_e1 = 19, p_ene_e2 = 20, p_ene_e3 = 21
integer, parameter, public :: p_ene_b1 = 22, p_ene_b2 = 23, p_ene_b3 = 24
integer, parameter, public :: p_ene_e = 25, p_ene_b = 26, p_ene_emf = 27
integer, parameter, public :: p_div_e = 28, p_div_b = 29
integer, parameter, public :: p_psi = 30, p_charge_cons = 31, p_s1 = 32, p_s2 = 33, p_s3 = 34


integer, parameter :: p_max_diag_len = 12
!-------Lily's added QED bits------
! PGC specific diagnostics
!integer, parameter, public :: p_a_mod = 35 , p_fp1 = 36 , p_fp2 = 37 , p_fp3 = 38 , p_chi = 39
!qed diagnostics
integer, parameter, public :: p_e1_12 = 35, p_e2_12 = 36, p_e3_12 = 37
integer, parameter, public :: p_b1_12 = 38, p_b2_12 = 39, p_b3_12 = 40
integer, parameter, public :: p_p1 = 41, p_p2 = 42, p_p3 = 43
integer, parameter, public :: p_m1_12 = 44, p_m2_12 = 45, p_m3_12 = 46
integer, parameter, public :: p_inv1_00 = 47, p_inv1_11 = 48, p_inv2_00 = 49, p_inv2_11 =50
integer, parameter, public :: p_inv1_01 = 51, p_inv1_10 = 52, p_inv2_01 = 53, p_inv2_10 =54
integer, parameter, public :: p_e1_part_11 = 55, p_e2_part_11 = 56, p_e3_part_11 = 57
integer, parameter, public :: p_e1_part_01 = 58, p_e2_part_01 = 59, p_e3_part_01 = 60
integer, parameter, public :: p_e1_part_10 = 61, p_e2_part_10 = 62, p_e3_part_10 = 63
integer, parameter, public :: p_e1_part_00 = 64, p_e2_part_00 = 65, p_e3_part_00 = 66
integer, parameter, public :: p_m1_01 = 67 , p_m2_01 = 68 , p_m3_01 = 69
integer, parameter, public :: p_m1_10 = 70 , p_m2_10 = 71 , p_m3_10 = 72
integer, parameter, public :: p_m1_11 = 73 , p_m2_11 = 74 , p_m3_11 = 75

integer, parameter, public :: p_e1_part_011 = 76, p_e2_part_011 = 77, p_e3_part_011 = 78
integer, parameter, public :: p_e1_part_101 = 79, p_e2_part_101 = 80, p_e3_part_101 = 81
integer, parameter, public :: p_e1_part_110 = 82, p_e2_part_110 = 83, p_e3_part_110 = 84
integer, parameter, public :: p_e1_part_111 = 85, p_e2_part_111 = 86, p_e3_part_111 = 87
integer, parameter, public :: p_b1_part_100 = 88, p_b2_part_100 = 89, p_b3_part_100 = 90
integer, parameter, public :: p_b1_part_010 = 91, p_b2_part_010 = 92, p_b3_part_010 = 93
integer, parameter, public :: p_b1_part_001 = 94, p_b2_part_001 = 95, p_b3_part_001 = 96
integer, parameter, public :: p_b1_part_111 = 97, p_b2_part_111 = 98, p_b3_part_111 = 99
integer, parameter, public :: p_inv1_100 = 100, p_inv2_100 = 101, p_inv1_010 = 102, p_inv2_010 =103, p_inv1_001 = 104, p_inv2_001 = 105, p_inv1_011 =106
integer, parameter, public :: p_inv2_011 = 107, p_inv1_101 = 108, p_inv2_101 = 109, p_inv1_110 =110, p_inv2_110 = 111, p_inv1_111 = 112, p_inv2_111 =113
integer, parameter, public :: p_m1_011 = 114 , p_m2_011 = 115 , p_m3_011 = 116
integer, parameter, public :: p_m1_101 = 117 , p_m2_101 = 118 , p_m3_101 = 119
integer, parameter, public :: p_m1_110 = 120 , p_m2_110 = 121 , p_m3_110 = 122

integer, parameter, public :: p_b1_part_01 = 123, p_b2_part_01 = 124, p_b3_part_01 = 125
integer, parameter, public :: p_b1_part_10 = 126, p_b2_part_10 = 127, p_b3_part_10 = 128
integer, parameter, public :: p_b1_part_00 = 129, p_b2_part_00 = 130, p_b3_part_00 = 131
integer, parameter, public :: p_b1_part_11 = 132, p_b2_part_11 = 133, p_b3_part_11 = 134
!-------end------


!-----------------------------------------------------------------------------------------
type :: t_diag_emf

  ! Normal diagnostics
  character( len = p_max_diag_len ), dimension(:), pointer :: report_quants => null()
  character( len = p_max_diag_len ), dimension(:), pointer :: boosted_report_quants => null()

  type(t_vdf_report), pointer :: reports

  ! boost stuff
  class(t_boosted_diag), pointer :: boosted_diag => null()
  logical :: if_use_boosted_diag

  ! Total integrated field energy
  integer :: ndump_fac_ene_int

  ! Charge conservation test
  integer :: ndump_fac_charge_cons

  ! precision of diagnostics
  integer :: prec = p_diag_prec

contains

  procedure :: restart_write => restart_write_diag_emf
  procedure :: restart_read => restart_read_diag_emf
  procedure :: allocate_objs => allocate_objs_diag_emf
  procedure :: avail_report_quants => avail_report_quants_emf
  procedure :: init_report_quants => init_report_quants_emf
  procedure :: init => init_diag_emf
  procedure :: read_input => read_input_diag_emf
  procedure :: cleanup => cleanup_diag_emf
  procedure :: quant_offset => quant_offset_diag_emf

end type t_diag_emf
!-----------------------------------------------------------------------------------------

  public :: t_diag_emf

 contains

!-----------------------------------------------------------------------------------------
function quant_offset_diag_emf( this )

  class( t_diag_emf ), intent(in) :: this
  integer :: quant_offset_diag_emf

  ! This is only relevant for subclasses extending the number of available
  ! diagnostic quantities
  quant_offset_diag_emf = 0

end function quant_offset_diag_emf
!-----------------------------------------------------------------------------------------



!-----------------------------------------------------------------------------------------
subroutine restart_write_diag_emf( this, restart_handle )

  use m_restart

  implicit none

  class ( t_diag_emf ), intent(in) :: this
  type( t_restart_handle ), intent(inout) :: restart_handle

  if( this%if_use_boosted_diag ) then
    call this % boosted_diag % restart_write( restart_handle )
  endif

end subroutine restart_write_diag_emf
!-----------------------------------------------------------------------------------------



!-----------------------------------------------------------------------------------------
subroutine restart_read_diag_emf( this, restart_handle )

  use m_restart

  implicit none

  class ( t_diag_emf ), intent(inout) :: this
  type( t_restart_handle ), intent(in) :: restart_handle

  if( this%if_use_boosted_diag ) then
    call this % boosted_diag % restart_read( restart_handle )
  endif

end subroutine restart_read_diag_emf
!-----------------------------------------------------------------------------------------



!-----------------------------------------------------------------------------------------
! Initialize individual diagnostics
!-----------------------------------------------------------------------------------------
subroutine init_diag_emf( this, no_ext_fld, part_fld_alloc, interpolation )

  use m_logprof

  implicit none

  class( t_diag_emf ), intent(inout) :: this
  logical, intent(in) :: no_ext_fld
  logical, intent(in) :: part_fld_alloc
  integer, intent(in) :: interpolation

  type(t_vdf_report), pointer :: report
  integer, parameter :: izero = ichar('0')
  real(p_double) :: interp_offset

  select case( interpolation )
  case( p_linear, p_cubic )
    interp_offset = 0.0_p_double
  case( p_quadratic, p_quartic )
    interp_offset = 0.5_p_double
  case default
    interp_offset = 0.0_p_double
    write(err_buf__,*) 'Interpolation value not supported';call err__("emf/diagnostics/os-emf-diag-define.f03",240)
    call abort_program(p_err_invalid)
  end select

  ! Normal reports
  report => this%reports
  do
    if ( .not. associated( report ) ) exit

    ! Set default units for all diagnostics
    report%xname = (/'x1', 'x2', 'x3'/)
    report%xlabel = (/'x_1', 'x_2', 'x_3'/)
    report%xunits = (/'c / \omega_p', 'c / \omega_p', 'c / \omega_p'/)

    ! these are just dummy values for now
    report%time_units = '1 / \omega_p'
    report%dt = 1.0

    ! all field quantities are aligned in time
    report%offset_t = 0.0_p_double

    report%fileLabel = ''
    report%basePath = trim(path_mass) // 'FLD' // p_dir_sep

    ! Set specific diagnostic parameters
    select case ( report%quant )
      case ( p_e1, p_e2, p_e3 )
        report%label = 'E_'//char(izero + 1 + report%quant - p_e1)
        report%units = 'm_e c \omega_p e^{-1}'
        report%offset_x = (/ 0.0_p_double, 0.0_p_double, 0.0_p_double /) + interp_offset
        report%offset_x(report%quant-p_e1+1) = report%offset_x(report%quant-p_e1+1) + 0.5_p_double
      case ( p_b1, p_b2, p_b3 )
        report%label = 'B_'//char(izero + 1 + report%quant - p_b1)
        report%units = 'm_e c \omega_p e^{-1}'
        report%offset_x = (/ 0.5_p_double, 0.5_p_double, 0.5_p_double /) + interp_offset
        report%offset_x(report%quant-p_b1+1) = report%offset_x(report%quant-p_b1+1) - 0.5_p_double
      case ( p_ext_e1, p_ext_e2, p_ext_e3 )
        if ( no_ext_fld ) then
if (mpi_node()==0) print *,'(*warning*) External field diagnostic requested, but external fields not in use'
          report%ndump = 0
        else
          report%label = 'E_'//char(izero + 1 + report%quant - p_ext_e1)//'^{ext}'
          report%units = 'm_e c \omega_p e^{-1}'
          report%offset_x = (/ 0.0_p_double, 0.0_p_double, 0.0_p_double /) + interp_offset
          report%offset_x(report%quant-p_ext_e1+1) = report%offset_x(report%quant-p_ext_e1+1) + 0.5_p_double
        endif

      case ( p_ext_b1, p_ext_b2, p_ext_b3 )
        if ( no_ext_fld ) then
          if (mpi_node()==0) print *,'(*warning*) External field diagnostic requested, but external fields'
          if (mpi_node()==0) print *,'            not in use.'
          report%ndump = 0
        else
          report%label = 'B_'//char(izero + 1 + report%quant - p_ext_b1)//'^{ext}'
          report%units = 'm_e c \omega_p e^{-1}'
          report%offset_x = (/ 0.5_p_double, 0.5_p_double, 0.5_p_double /) + interp_offset
          report%offset_x(report%quant-p_ext_b1+1) = report%offset_x(report%quant-p_ext_b1+1) - 0.5_p_double
        endif

      case ( p_part_e1, p_part_e2, p_part_e3 )
        if ( .not. part_fld_alloc ) then
          if (mpi_node()==0) print *,'(*warning*) Particle fields diagnostic requested, but external/smoothed'
          if (mpi_node()==0) print *,'            fields are not in use. Use main field diagnostics instead.'
          report%ndump = 0
        else
          report%label = 'E_'//char(izero + 1 + report%quant - p_part_e1)//'^{part}'
          report%units = 'm_e c \omega_p e^{-1}'
          report%offset_x = (/ 0.0_p_double, 0.0_p_double, 0.0_p_double /) + interp_offset
          report%offset_x(report%quant-p_part_e1+1) = report%offset_x(report%quant-p_part_e1+1) + 0.5_p_double
        endif

      case ( p_part_b1, p_part_b2, p_part_b3 )
        if ( .not. part_fld_alloc ) then
          if (mpi_node()==0) print *,'(*warning*) Particle fields diagnostic requested, but external/smoothed'
          if (mpi_node()==0) print *,'            fields are not in use.'
          report%ndump = 0
        else
          report%label = 'B_'//char(izero + 1 + report%quant - p_part_b1)//'^{part}'
          report%units = 'm_e c \omega_p e^{-1}'
          report%offset_x = (/ 0.5_p_double, 0.5_p_double, 0.5_p_double /) + interp_offset
          report%offset_x(report%quant-p_part_b1+1) = report%offset_x(report%quant-p_part_b1+1) - 0.5_p_double
        endif

      case ( p_ene_e1, p_ene_e2, p_ene_e3 )
        report%label = 'E_'//char(izero + 1 + report%quant - p_ene_e1)//'^2'
        report%units = 'm_e^2 c^2 \omega_p^2 e^{-2}'
        report%offset_x = (/ 0.0_p_double, 0.0_p_double, 0.0_p_double /) + interp_offset
        report%offset_x(report%quant-p_ene_e1+1) = report%offset_x(report%quant-p_ene_e1+1) + 0.5_p_double

      case ( p_ene_b1, p_ene_b2, p_ene_b3 )
        report%label = 'B_'//char(izero + 1 + report%quant - p_ene_b1)//'^2'
        report%units = 'm_e^2 c^2 \omega_p^2 e^{-2}'
        report%offset_x = (/ 0.5_p_double, 0.5_p_double, 0.5_p_double /) + interp_offset
        report%offset_x(report%quant-p_ene_b1+1) = report%offset_x(report%quant-p_ene_b1+1) - 0.5_p_double

      case ( p_ene_e )
        report%label = 'E^2'
        report%units = 'm_e^2 c^2 \omega_p^2 e^{-2}'

      case ( p_ene_b )
        report%label = 'B^2'
        report%units = 'm_e^2 c^2 \omega_p^2 e^{-2}'

      case ( p_ene_emf )
        report%label = 'E^2 + B^2'
        report%units = 'm_e^2 c^2 \omega_p^2 e^{-2}'

      case ( p_div_e )
        report%label = '\bf{\nabla}\cdot\bf{E}'
        report%units = 'm_e c \omega_p e^{-1}'
        report%offset_x = (/ 0.0_p_double, 0.0_p_double, 0.0_p_double /) + interp_offset

      case ( p_div_b )
        report%label = '\bf{\nabla}\cdot\bf{B}'
        report%units = 'm_e c \omega_p e^{-1}'
        report%offset_x = (/ 0.5_p_double, 0.5_p_double, 0.5_p_double /) + interp_offset

      case ( p_charge_cons )

        report%label = '\bf{\nabla}\cdot\bf{E} - \rho'
        report%units = 'm_e c \omega_p e^{-1}'
        report%offset_x = (/ 0.0_p_double, 0.0_p_double, 0.0_p_double /) + interp_offset

        ! this diagnostic overrides some default parameters
        report%basePath = trim(path_mass) // 'CHARGECONS' // p_dir_sep
        report%prec = 8
        report%ndump = this%ndump_fac_charge_cons

      case ( p_psi )
        report%label = '\Psi_x'
        report%units = 'a.u.'
        ! aligned with e1
        report%offset_x = (/ 0.5_p_double, 0.0_p_double, 0.0_p_double /) + interp_offset

      case ( p_s1, p_s2, p_s3 )
        report%label = 'S_'//char(izero + 1 + report%quant - p_s1)
        report%units = 'm_e^2 c^2 \omega_p^2 e^{-2}'
        report%offset_x = (/ 0.0_p_double, 0.0_p_double, 0.0_p_double /) + interp_offset


      !-------Lily's added QED bits------

     case ( p_e1_12, p_e2_12, p_e3_12 )
        report%label = 'E12_' //char(izero + 1 + report%quant - p_e1_12)
        report%units = 'm_e c \omega_p e^{-1}'

      case ( p_b1_12, p_b2_12, p_b3_12 )
        report%label = 'B12_'//char(izero + 1 + report%quant - p_b1_12)
        report%units = 'm_e c \omega_p e^{-1}'

     case ( p_p1, p_p2, p_p3 )
    report%label = 'P_'//char(izero + 1 + report%quant - p_p1)
        report%units = 'A.U.'

     case ( p_m1_12, p_m2_12, p_m3_12 )

    report%label = 'M12_'//char(izero + 1 + report%quant - p_m1_12)
        report%units = 'A.U.'

      case ( p_inv1_00)

    report%label = 'Inv1_00_'//char(izero + 1 + report%quant - p_inv1_00)
        report%units = 'A.U.'

      case ( p_inv1_11)

    report%label = 'Inv1_11'//char(izero + 1 + report%quant - p_inv1_11)
        report%units = 'A.U.'

       case ( p_inv2_00)

    report%label = 'Inv2_00'//char(izero + 1 + report%quant - p_inv2_00)
        report%units = 'A.U.'

       case ( p_inv2_11)

    report%label = 'Inv2_11'//char(izero + 1 + report%quant - p_inv2_11)
        report%units = 'A.U.'

        case ( p_inv1_10)

    report%label = 'Inv1_10'//char(izero + 1 + report%quant - p_inv1_10)
        report%units = 'A.U.'

         case ( p_inv1_01)

    report%label = 'Inv1_01'//char(izero + 1 + report%quant - p_inv1_01)
        report%units = 'A.U.'

        case ( p_inv2_10)

    report%label = 'Inv2_10'//char(izero + 1 + report%quant - p_inv2_10)
        report%units = 'A.U.'

        case ( p_inv2_01)

    report%label = 'Inv2_01'//char(izero + 1 + report%quant - p_inv2_01)
        report%units = 'A.U.'

        case ( p_e1_part_11, p_e2_part_11, p_e3_part_11)

    report%label = 'Einterp'//char(izero + 1 + report%quant - p_e1_part_11)
        report%units = 'A.U.'

        case ( p_e1_part_01, p_e2_part_01, p_e3_part_01)

    report%label = 'Einterp'//char(izero + 1 + report%quant - p_e1_part_01)
        report%units = 'A.U.'

        case ( p_e1_part_10, p_e2_part_10, p_e3_part_10)

    report%label = 'Einterp'//char(izero + 1 + report%quant - p_e1_part_10)
        report%units = 'A.U.'

        case ( p_e1_part_00, p_e2_part_00, p_e3_part_00)

    report%label = 'Einterp'//char(izero + 1 + report%quant - p_e1_part_00)
        report%units = 'A.U.'

        case ( p_m1_01 , p_m2_01 , p_m3_01 )

      report%label = 'M_'//char(izero + 1 + report%quant - p_m1_01)
        report%units = 'A.U.'

        case ( p_m1_10 , p_m2_10 , p_m3_10 )

      report%label = 'M_'//char(izero + 1 + report%quant - p_m1_10)
        report%units = 'A.U.'

        case ( p_m1_11 , p_m2_11 , p_m3_11 )

      report%label = 'M_'//char(izero + 1 + report%quant - p_m1_11)
        report%units = 'A.U.'

        case ( p_e1_part_011, p_e2_part_011, p_e3_part_011)

    report%label = 'Einterp'//char(izero + 1 + report%quant - p_e1_part_011)
        report%units = 'A.U.'

        case ( p_e1_part_101, p_e2_part_101, p_e3_part_101)

    report%label = 'Einterp'//char(izero + 1 + report%quant - p_e1_part_101)
        report%units = 'A.U.'

        case ( p_e1_part_110, p_e2_part_110, p_e3_part_110)

    report%label = 'Einterp'//char(izero + 1 + report%quant - p_e1_part_110)
        report%units = 'A.U.'

        case ( p_e1_part_111, p_e2_part_111, p_e3_part_111)

    report%label = 'Einterp'//char(izero + 1 + report%quant - p_e1_part_111)
        report%units = 'A.U.'

        case ( p_b1_part_100, p_b2_part_100, p_b3_part_100)

    report%label = 'Binterp'//char(izero + 1 + report%quant - p_b1_part_100)
        report%units = 'A.U.'

        case ( p_b1_part_010, p_b2_part_010, p_b3_part_010)

    report%label = 'Binterp'//char(izero + 1 + report%quant - p_b1_part_010)
        report%units = 'A.U.'

        case ( p_b1_part_001, p_b2_part_001, p_b3_part_001)

    report%label = 'Binterp'//char(izero + 1 + report%quant - p_b1_part_001)
        report%units = 'A.U.'

        case ( p_b1_part_111, p_b2_part_111, p_b3_part_111)

    report%label = 'Binterp'//char(izero + 1 + report%quant - p_b1_part_111)
        report%units = 'A.U.'

        case ( p_m1_011 , p_m2_011 , p_m3_011 )

      report%label = 'M_'//char(izero + 1 + report%quant - p_m1_011)
        report%units = 'A.U.'

        case ( p_m1_101 , p_m2_101 , p_m3_101 )

      report%label = 'M_'//char(izero + 1 + report%quant - p_m1_101)
        report%units = 'A.U.'

        case ( p_m1_110 , p_m2_110 , p_m3_110 )

      report%label = 'M_'//char(izero + 1 + report%quant - p_m1_110)
        report%units = 'A.U.'

        case ( p_inv1_100)

      report%label = 'Inv1_100_'//char(izero + 1 + report%quant - p_inv1_100)
          report%units = 'A.U.'

        case ( p_inv1_010)

      report%label = 'Inv1_010'//char(izero + 1 + report%quant - p_inv1_010)
          report%units = 'A.U.'

        case ( p_inv1_001)

       report%label = 'Inv1_001_'//char(izero + 1 + report%quant - p_inv1_001)
            report%units = 'A.U.'

        case ( p_inv1_011)

       report%label = 'Inv1_011'//char(izero + 1 + report%quant - p_inv1_011)
            report%units = 'A.U.'

        case ( p_inv1_101)

        report%label = 'Inv1_101_'//char(izero + 1 + report%quant - p_inv1_101)
              report%units = 'A.U.'

        case ( p_inv1_110)

        report%label = 'Inv1_110'//char(izero + 1 + report%quant - p_inv1_110)
              report%units = 'A.U.'

        case ( p_inv1_111)

        report%label = 'Inv1_111'//char(izero + 1 + report%quant - p_inv1_111)
                    report%units = 'A.U.'

        case ( p_inv2_100)

        report%label = 'Inv2_100_'//char(izero + 1 + report%quant - p_inv2_100)
                      report%units = 'A.U.'

        case ( p_inv2_010)

        report%label = 'Inv2_010'//char(izero + 1 + report%quant - p_inv2_010)
                      report%units = 'A.U.'

        case ( p_inv2_001)

        report%label = 'Inv2_001_'//char(izero + 1 + report%quant - p_inv2_001)
                        report%units = 'A.U.'

        case ( p_inv2_011)

        report%label = 'Inv2_011'//char(izero + 1 + report%quant - p_inv2_011)
                        report%units = 'A.U.'

        case ( p_inv2_101)

        report%label = 'Inv2_101_'//char(izero + 1 + report%quant - p_inv2_101)
                          report%units = 'A.U.'

        case ( p_inv2_110)

        report%label = 'Inv2_110'//char(izero + 1 + report%quant - p_inv2_110)
                          report%units = 'A.U.'

        case ( p_inv2_111)

        report%label = 'Inv2_111'//char(izero + 1 + report%quant - p_inv2_111)
                                report%units = 'A.U.'

        case ( p_b1_part_01, p_b2_part_01, p_b3_part_01)

        report%label = 'Binterp'//char(izero + 1 + report%quant - p_b1_part_01)
                                report%units = 'A.U.'

        case ( p_b1_part_10, p_b2_part_10, p_b3_part_10)

        report%label = 'Binterp'//char(izero + 1 + report%quant - p_b1_part_10)
                                report%units = 'A.U.'

        case ( p_b1_part_00, p_b2_part_00, p_b3_part_00)

        report%label = 'Binterp'//char(izero + 1 + report%quant - p_b1_part_00)
                                report%units = 'A.U.'

        case ( p_b1_part_11, p_b2_part_11, p_b3_part_11)

        report%label = 'Binterp'//char(izero + 1 + report%quant - p_b1_part_11)
                                report%units = 'A.U.'

      !-------end------

      case default
        ! unknown diagnostic belonging to subclass, will be handled later
        ! print *, 'In setup_diag_emf, unknown report = ', report % name
        continue

    end select

    ! process next report
    report => report % next
  enddo

  if (diag_emf_ev==0) then
    diag_emf_ev = create_event('EMF diagnostics')
    if( this%if_use_boosted_diag ) then
      diag_emf_boost_extract_ev = create_event('boosted EMF diag extract portion')
      diag_emf_boost_ev = create_event('boosted EMF diag write portion')
    endif
  endif

end subroutine init_diag_emf
!-----------------------------------------------------------------------------------------

!-----------------------------------------------------------------------------------------
subroutine read_input_diag_emf( this, input_file, gamma )
!-----------------------------------------------------------------------------------------
! read necessary information from inputdec
!-----------------------------------------------------------------------------------------

  use m_input_file
  use m_vdf_report

  implicit none

  class( t_diag_emf ), intent(inout) :: this
  class( t_input_file ), intent(inout) :: input_file
  real(p_double), intent(in) :: gamma

  integer :: ndump_fac
  integer :: ndump_fac_ave
  integer :: ndump_fac_lineout

  integer :: ndump_fac_ene_int
  integer :: ndump_fac_charge_cons

  integer :: prec

  integer :: n_tavg
  integer, dimension(p_x_dim) :: n_ave


  character( len = p_max_reports_len ), dimension( p_max_reports ) :: reports

  namelist /nl_diag_emf/ ndump_fac, ndump_fac_ave, ndump_fac_lineout, &
                         ndump_fac_ene_int, ndump_fac_charge_cons, &
                         prec, n_tavg, n_ave, reports

  integer, dimension( p_n_report_type ) :: ndump_fac_all
  integer :: ierr

  ndump_fac = 0
  ndump_fac_ave = 0
  ndump_fac_lineout = 0

  ndump_fac_ene_int = 0
  ndump_fac_charge_cons = 0

  prec = p_single
  n_ave = -1
  n_tavg = -1

  reports = "-"

  ! Get namelist text from input file
  call get_namelist( input_file, "nl_diag_emf", ierr )

  if (ierr == 0) then
    read (input_file%nml_text, nml = nl_diag_emf, iostat = ierr)
    if (ierr /= 0) then
      print *, "Error reading diag_emf parameters"
      print *, "aborting..."
      stop
    endif
  else
    if (ierr < 0) then
      print *, "Error reading diag_emf parameters"
      print *, "aborting..."
      stop
    else
      if (disp_out(input_file)) then
        if (mpi_node()==0) print *," - no diagnostics specified"
      endif
    endif
  endif

  ndump_fac_all(p_full) = ndump_fac
  ndump_fac_all(p_savg) = ndump_fac_ave
  ndump_fac_all(p_senv) = ndump_fac_ave
  ndump_fac_all(p_line) = ndump_fac_lineout
  ndump_fac_all(p_slice) = ndump_fac_lineout

  this%ndump_fac_ene_int = ndump_fac_ene_int
  this%ndump_fac_charge_cons = ndump_fac_charge_cons

  ! get list of available diagnostics
  call this % init_report_quants( )

  ! Initialize reports
  call new( this % reports, reports, this % report_quants, &
            ndump_fac_all, n_ave, n_tavg, prec, &
            p_x_dim, ierr )
  if ( ierr /= 0 ) then
     print *, "(*error*) Invalid report"
     print *, "(*error*) aborting..."
     stop
  endif

  ! handle boosted diagnostics
  ! this initializes this%if_use_boosted_diag to .false. if there is no boosted_diag namelist.
  call this % boosted_diag % read_input( input_file, this%boosted_report_quants, gamma, &
                                         p_boosted_fields, this%if_use_boosted_diag )

end subroutine read_input_diag_emf
!-----------------------------------------------------------------------------------------


!-----------------------------------------------------------------------------------------
subroutine allocate_objs_diag_emf( this )

  implicit none

  class( t_diag_emf ), intent( inout ) :: this

  if ( .not. associated( this%boosted_diag ) ) then
    allocate( this%boosted_diag )
  endif

end subroutine allocate_objs_diag_emf
!-----------------------------------------------------------------------------------------


!-----------------------------------------------------------------------------------------
subroutine cleanup_diag_emf(this)

  use m_vdf_report

  implicit none

  class( t_diag_emf ), intent( inout ) :: this

  ! cleanup reports
  call cleanup( this%reports )

  deallocate( this % report_quants )

  deallocate( this % boosted_report_quants )

  call this % boosted_diag % cleanup()
  deallocate( this % boosted_diag )

end subroutine cleanup_diag_emf
!-----------------------------------------------------------------------------------------


!-----------------------------------------------------------------------------------------
function avail_report_quants_emf( this )

  class( t_diag_emf ), intent(in) :: this

  integer :: avail_report_quants_emf

  avail_report_quants_emf = size( p_report_quants )

end function avail_report_quants_emf


subroutine init_report_quants_emf( this )

  class( t_diag_emf ), intent(inout) :: this

  ! print *, '[diag-emf] In init_report_quants_emf'

  if ( .not. associated( this % report_quants ) ) then
    allocate( this % report_quants( this % avail_report_quants( ) ) )
  endif

  ! A subclass may have a larger set of diagnostics
  this % report_quants( 1 : size( p_report_quants ) ) = p_report_quants


  ! Boosted diagnostic reports
  if ( .not. associated( this % boosted_report_quants ) ) then
    allocate( this % boosted_report_quants( size(p_boosted_report_quants) ) )
  endif

  ! A subclass may have a larger set of diagnostics
  this % boosted_report_quants( 1 : size( p_boosted_report_quants ) ) = p_boosted_report_quants

end subroutine init_report_quants_emf


end module m_emf_diag
