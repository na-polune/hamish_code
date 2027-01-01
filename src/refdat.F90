SUBROUTINE refdat(ninddr,nindrr,nrstat,ncocel,nsphys,n2dref,n2refn)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! REFDAT
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-JUN-2010:  CREATED
! 25-APR-2015:  RSC REWRITTEN FOR WENO
! 12-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 02-APR-2025:  RSC BUG FIX BASE LEVEL
! 01-JAN-2027:  JL WORKING MEMORY PASSED AS AN ARGUMENT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES DATA FOR REFINEMENT/DEREFINEMENT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
use cell_work
! -----------------------------------------------------------------------------


! PARAMETER
! =========
DOUBLE PRECISION :: chitol
PARAMETER(chitol = 1.0D-5)


! ARGUMENTS
! =========
INTEGER, INTENT(OUT) :: ninddr(nsphys),nindrr(nsphys)
INTEGER, INTENT(OUT) :: nrstat(nsphys),ncocel(nsphys)
INTEGER, INTENT(IN)  :: nsphys
INTEGER, INTENT(OUT) :: n2dref,n2refn


! LOCAL DATA
! ==========
TYPE(cell_work_type) :: wk
DOUBLE PRECISION :: errref
INTEGER :: minddr(nsizmx),mindrr(nsizmx)
INTEGER :: jcell,jspec
INTEGER :: icdref,icrefn
INTEGER :: mindex


! BEGIN
! =====

! =============================================================================

! INITIALISE THE REFINEMENT CRITERIA ACCUMULATORS
erdref = zero
eruref(1) = zero
eruref(2) = zero
eruref(3) = zero
ereref = zero
ertref = zero
erpref = zero
DO jspec = 1,nspec
  eryref(jspec) = zero
END DO
ermref = zero

! =============================================================================

! ZERO THE COUNTERS
n2dref = 0
n2refn = 0
icdref = 0
icrefn = 0

! =============================================================================

! TEMPERATURE, PRESSURE AND PRIMITIVE VARIABLES
CALL temprm

! =============================================================================

! LOOP OVER ALL CELLS
! -------------------
DO jcell = 1, ncell

! INITIALISE CELL REFINEMENT STATUS CODE
  nrstat(jcell) = nrnull

! INITIALISE OLD CELL INDEX LIST
  ncocel(jcell) = jcell

! =============================================================================

! CELL INDEX
  wk%icell = jcell

! =============================================================================

! RECONSTRUCTION
! --------------
  IF(nrepol(wk%icell) > 0)CALL creres(wk)
  IF(nrepol(wk%icell) <= 0)CALL creref(wk)

! =============================================================================

! EVALUATE DE/REFINEMENT CRITERIA
! -------------------------------
  CALL refcel(wk)

! =============================================================================

! FIND THE MAXIMUM VALUE
! ----------------------
  errref = erdref
  mindex = -4
  IF(eruref(1) > errref)THEN
    errref = eruref(1)
    mindex = -1
  END IF
  IF(eruref(2) > errref)THEN
    errref = eruref(2)
    mindex = -2
  END IF
  IF(eruref(3) > errref)THEN
    errref = eruref(3)
    mindex = -3
  END IF
  IF(ertref > errref)THEN
    errref = ertref
    mindex = -6
  END IF
  DO jspec = 1, nspec
    IF(eryref(jspec) > errref)THEN
      errref = eryref(jspec)
      mindex = jspec
    END IF
  END DO
  IF(erpref > errref)THEN
    errref = erpref
    mindex = -5
  END IF
  IF(ereref > errref)THEN
    errref = ereref
    mindex = -7
  END IF
  IF(ermref > errref)THEN
    errref = ermref
    mindex = -8
  END IF

! =============================================================================

! EVALUATE DEREFINEMENT CRITERIA
! ------------------------------
! RSC 02-APR-2025 BUG FIX BASE LEVEL
! RSC 02-SEP-2025 INTRODUCE MIN REFINEMENT LEVEL
!  IF(nlevel(jcell) > nlevbq)THEN
  IF(nlevel(jcell) > MAX(nmlmin,nblevl))THEN

    IF(errref < ddetol)THEN
      icdref = icdref + 1
      ninddr(icdref) = jcell
      minddr(icdref) = mindex
    END IF

  END IF

! =============================================================================

! EVALUATE REFINEMENT CRITERIA
! ----------------------------
! RSC 02-SEP-2025 INTRODUCE MAX REFINEMENT LEVEL
!  IF(nlevel(jcell) < nlevrq)THEN
!  IF(hcsize(nlevel(jcell)) > 5.0D-6)THEN
!  IF(hcsize(nlevel(jcell)) > 2.5D-6)THEN
!  IF(hcsize(nlevel(jcell)) > 2.0D-6)THEN
  IF(nlevel(jcell) < nmlmax)THEN

    IF(errref > dretol)THEN
      icrefn = icrefn + 1
      nindrr(icrefn) = jcell
      mindrr(icrefn) = mindex
    END IF

  END IF

! =============================================================================

END DO
! END OF LOOP OVER CELLS

! FINAL NUMBERS TO DE/REFINE
n2dref = icdref
n2refn = icrefn

! =============================================================================


RETURN
END SUBROUTINE refdat
