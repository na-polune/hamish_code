SUBROUTINE dmrefn

! *****************************************************************************

! DMREFN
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
! DEALLOCATION PRIOR TO REFINEMENT/DEREFINEMENT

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

! 2ND ORDER ERROR TERM OF EVERY CELL
DEALLOCATE(pcsqrc, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for pcsqrc.',4)

! =============================================================================

! CELL FACE TABLE, VALUES AND FLUXES
DEALLOCATE(efface, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for efface.',4)
DEALLOCATE(dfface, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for dfface.',4)
DEALLOCATE(ufface, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for ufface.',4)
DEALLOCATE(yfface, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for yfface.',4)

DEALLOCATE(rgface, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for rgface.',4)
DEALLOCATE(cpface, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for cpface.',4)

DEALLOCATE(pmface, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for pmface.',4)
DEALLOCATE(pdface, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for pdface.',4)
DEALLOCATE(peface, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for peface.',4)

DEALLOCATE(tmface, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for tmface.',4)
DEALLOCATE(tdface, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for tdface.',4)
DEALLOCATE(teface, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for teface.',4)

DEALLOCATE(dmface, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for dmface.',4)
DEALLOCATE(deface, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for deface.',4)

DEALLOCATE(udface, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for udface.',4)
DEALLOCATE(ueface, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for ueface.',4)

DEALLOCATE(ymface, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for ymface.',4)
DEALLOCATE(ydface, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for ydface.',4)
DEALLOCATE(yeface, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for yeface.',4)

DEALLOCATE(nfdirn, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for nfdirn.',4)
DEALLOCATE(neface, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for neface.',4)

! =============================================================================

! SAVED-SOLUTION VARIABLES
DEALLOCATE(ysav, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for ysav.',4)

DEALLOCATE(usav, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for usav.',4)

DEALLOCATE(esav, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for esav.',4)

DEALLOCATE(dsav, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for dsav.',4)

! =============================================================================

! ERROR ARRAYS
DEALLOCATE(yerr, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for yerr.',4)

DEALLOCATE(uerr, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for uerr.',4)

DEALLOCATE(eerr, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for eerr.',4)

DEALLOCATE(derr, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for derr.',4)

! =============================================================================

! PRIMITIVE VARIABLES
DEALLOCATE(ysor, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for ysor.',4)

DEALLOCATE(usor, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for usor.',4)

DEALLOCATE(esor, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for esor.',4)

DEALLOCATE(dsor, STAT=istat)
IF(istat /= 0)CALL erhand('dmrefn','deallocation failure for dsor.',4)

! =============================================================================


RETURN
END SUBROUTINE dmrefn
