SUBROUTINE p_init

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-17  Time: 12:37:30

! *****************************************************************************

! P_INIT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 24-MAR-2003:  CREATED
! 02-JAN-2027:  JL ALLOW FOR OPENMP THREADS

! DESCRIPTION
! -----------
! CARRIES OUT INITIALISATION OF PARALLEL TASKS
! USING MPI

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use mpi
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
INTEGER :: ierror,iprovd


! BEGIN
! =====

! =============================================================================

! INITIALISE MPI
! WITH OPENMP ANY THREAD MAY STOP THE RUN, BUT ONLY ONE AT A TIME CALLS MPI
CALL mpi_init_thread(mpi_thread_serialized,iprovd,ierror)

! =============================================================================


RETURN
END SUBROUTINE p_init
