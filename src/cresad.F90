SUBROUTINE cresad

! *****************************************************************************

! CRESAD
! ======

! CHANGE RECORD
! -------------
! 02-JAN-2027:  JL CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! POLYNOMIAL RECONSTRUCTION IN EACH CELL
! ADAPTIVE INTERVALS
! ADDS TOGETHER THE 2ND ORDER ERROR TERMS FOUND BY CRESUM
! IN A FIXED ORDER, SO THAT THE SUM DOES NOT DEPEND ON THE NUMBER OF THREADS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
INTEGER :: jcell,jrncel


! BEGIN
! =====

! =============================================================================

IF(irkstp == nrkstp)THEN

! INTERIOR CELLS
  DO jcell = 1, ncell
    CALL addcel(jcell)
  END DO

! FACE NEIGHBOUR HALO CELLS, EACH COUNTED ONCE
  DO jrncel = 1, nrncel
    jcell = nrnloc(jrncel)
    IF(jrncel > 1)THEN
      IF(nrnloc(jrncel-1) == jcell)CYCLE
    END IF
    CALL addcel(jcell)
  END DO

END IF

! =============================================================================


RETURN


CONTAINS


SUBROUTINE addcel(icell)

INTEGER, INTENT(IN) :: icell
INTEGER :: jspec

pcsqrd = pcsqrd + pcsqrc(1,icell)
pcsqru(1) = pcsqru(1) + pcsqrc(2,icell)
pcsqru(2) = pcsqru(2) + pcsqrc(3,icell)
pcsqru(3) = pcsqru(3) + pcsqrc(4,icell)
pcsqre = pcsqre + pcsqrc(5,icell)
DO jspec = 1, nspec
  pcsqry(jspec) = pcsqry(jspec) + pcsqrc(5+jspec,icell)
END DO

END SUBROUTINE addcel


END SUBROUTINE cresad
