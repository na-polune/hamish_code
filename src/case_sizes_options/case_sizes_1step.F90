MODULE case_sizes

! *****************************************************************************

! CASE_SIZES
! ==========

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! MAXIMUM ARRAY SIZES THAT DEPEND ON THE CASE
! ONE-STEP CHEMISTRY
! ALL OTHER GLOBAL DATA IS IN COM_HAMISH

! *****************************************************************************

IMPLICIT NONE

! MAX NO OF CELLS ON EACH PROCESSOR: INTERIOR PLUS HALO
INTEGER, PARAMETER :: nsizmx = 256000

! MAX NO OF SPECIES
INTEGER, PARAMETER :: nspcmx = 2

! MAX NO OF REACTION STEPS
INTEGER, PARAMETER :: nstpmx = 1

! MAX NUMBER OF PROCESSORS
INTEGER, PARAMETER :: npromx = 12288

! MAX STENCIL SIZE IN THE SOLVER, AND DURING CONSTRUCTION
INTEGER, PARAMETER :: ncstmx = 200
INTEGER, PARAMETER :: ntstmx = 500

END MODULE case_sizes
