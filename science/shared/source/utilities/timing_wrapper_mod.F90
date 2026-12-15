!-----------------------------------------------------------------------------
! (C) Crown copyright Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
!-----------------------------------------------------------------------------
!> @brief Wrapper around the LFRic Core timing_mod initialisation and
!>        finalisation.
!> @details This module provides runtime-configurable per-component LPROF
!>          flags so dependency repositories (e.g. jules, casim, socrates,
!>          ukca) can switch their profiler calipers on and off in the same way
!>          as the UM. Support for further profilers can be added alongside
!>          VERNIER.
module timing_wrapper_mod

  use timing_mod, only: init_timing, final_timing

  implicit none

  private
  public :: initialise_timing, finalise_timing
  public :: lprof_casim, lprof_jules, lprof_socrates, lprof_ukca

#ifdef VERNIER
  ! Set at runtime by initialise_timing
  logical :: lprof_casim    = .false.
  logical :: lprof_jules    = .false.
  logical :: lprof_socrates = .false.
  logical :: lprof_ukca     = .false.
#else
  logical, parameter :: lprof_casim = .false.
  logical, parameter :: lprof_jules = .false.
  logical, parameter :: lprof_socrates = .false.
  logical, parameter :: lprof_ukca = .false.
#endif

contains

  !> @brief Initialise timing_mod and then set the LPROF variant flags.
  !> @param[in] communicator        LFRic mpi communicator
  !> @param[in] lsubroutine_timers  Runtime logical controlling timer use
  !> @param[in] time_casim          Runtime logical controlling CASIM timings
  !> @param[in] time_jules          Runtime logical controlling JULES timings
  !> @param[in] time_socrates       Runtime logical controlling SOCRATES timings
  !> @param[in] time_ukca           Runtime logical controlling UKCA timings
  subroutine initialise_timing( communicator, lsubroutine_timers, &
                                time_casim, time_jules, time_socrates, &
                                time_ukca )

    use lfric_mpi_mod, only: lfric_comm_type

    implicit none

    type( lfric_comm_type ), intent(in) :: communicator
    logical,                 intent(in) :: lsubroutine_timers
    logical,                 intent(in) :: time_casim, time_jules
    logical,                 intent(in) :: time_socrates, time_ukca

    call init_timing( communicator, lsubroutine_timers )

#ifdef VERNIER
    lprof_casim    = time_casim
    lprof_jules    = time_jules
    lprof_socrates = time_socrates
    lprof_ukca     = time_ukca
#endif

  end subroutine initialise_timing

  !> @brief Turn off the LPROF variant flags and finalise timing_mod.
  subroutine finalise_timing()

    implicit none

#ifdef VERNIER
    lprof_casim    = .false.
    lprof_jules    = .false.
    lprof_socrates = .false.
    lprof_ukca     = .false.
#endif

    call final_timing()

  end subroutine finalise_timing

end module timing_wrapper_mod
