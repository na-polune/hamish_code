SUBROUTINE dmstep

! *****************************************************************************

! DMSTEP
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 13-JUN-2024:  CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! DYNAMIC MEMORY ALLOCATION
! REALLOCATION PRIOR TO RESUMPTION OF RK STEPPING

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========


! LOCAL DATA
! ==========
INTEGER istat


! =============================================================================

! BEGIN
! =====

! =============================================================================

! RHS VARIABLES
ALLOCATE(drhs(ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for drhs.',4)

ALLOCATE(erhs(ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for erhs.',4)

ALLOCATE(urhs(ncomp,ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for urhs.',4)

ALLOCATE(yrhs(nspec,ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for yrhs.',4)

! =============================================================================

! PRIMITIVE VARIABLES
ALLOCATE(dsor(ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for dsor.',4)

ALLOCATE(esor(ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for esor.',4)

ALLOCATE(usor(ncomp,ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for usor.',4)

ALLOCATE(ysor(nspec,ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for ysor.',4)

! =============================================================================

! ERROR ARRAYS
ALLOCATE(derr(ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for derr.',4)

ALLOCATE(eerr(ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for eerr.',4)

ALLOCATE(uerr(ncomp,ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for uerr.',4)

ALLOCATE(yerr(nspec,ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for yerr.',4)

! =============================================================================

! SAVED-SOLUTION VARIABLES
ALLOCATE(dsav(ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for dsav.',4)

ALLOCATE(esav(ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for esav.',4)

ALLOCATE(usav(ncomp,ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for usav.',4)

ALLOCATE(ysav(nspec,ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for ysav.',4)

! =============================================================================

! CELL FACE VALUES AND FLUXES
! THE CELL FACE TABLE IS ALLOCATED IN SUBROUTINE CFHTAB
ALLOCATE(yeface(nspec,ngpfac,2,iefhwm), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for yeface.',4)
ALLOCATE(ydface(nspec,ngpfac,2,iefhwm), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for ydface.',4)
ALLOCATE(ymface(nspec,ngpfac,2,iefhwm), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for ymface.',4)

ALLOCATE(ueface(ncomp,ngpfac,2,iefhwm), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for ueface.',4)
ALLOCATE(udface(ncomp,ngpfac,2,iefhwm), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for udface.',4)

ALLOCATE(deface(ngpfac,2,iefhwm), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for deface.',4)
ALLOCATE(dmface(ngpfac,2,iefhwm), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for dmface.',4)

ALLOCATE(teface(ngpfac,2,iefhwm), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for teface.',4)
ALLOCATE(tdface(ngpfac,2,iefhwm), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for tdface.',4)
ALLOCATE(tmface(ngpfac,2,iefhwm), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for tmface.',4)

ALLOCATE(peface(ngpfac,2,iefhwm), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for peface.',4)
ALLOCATE(pdface(ngpfac,2,iefhwm), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for pdface.',4)
ALLOCATE(pmface(ngpfac,2,iefhwm), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for pmface.',4)

ALLOCATE(cpface(ngpfac,2,iefhwm), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for cpface.',4)
ALLOCATE(rgface(ngpfac,2,iefhwm), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for rgface.',4)

ALLOCATE(yfface(nspec,iefhwm), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for yfface.',4)
ALLOCATE(ufface(ncomp,iefhwm), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for ufface.',4)
ALLOCATE(dfface(iefhwm), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for dfface.',4)
ALLOCATE(efface(iefhwm), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for efface.',4)

! =============================================================================

! 2ND ORDER ERROR TERM OF EVERY CELL
ALLOCATE(pcsqrc(5+nspec,ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('dmstep','allocation failure for pcsqrc.',4)

! =============================================================================


RETURN
END SUBROUTINE dmstep
