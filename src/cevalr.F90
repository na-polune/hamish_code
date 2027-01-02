SUBROUTINE cevalr(wk,cxsgn,cysgn,czsgn,deval,ueval,eeval,yeval)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CEVALR
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 19-SEP-2014:  CREATED
! 01-JAN-2027:  JL WORKING MEMORY PASSED AS AN ARGUMENT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! POLYNOMIAL EVALUATION
! FOR ALL QUANTITIES
! FOR CELL REFINEMENT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
use cell_work
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
TYPE(cell_work_type), INTENT(IN) :: wk
DOUBLE PRECISION, INTENT(IN)  :: cxsgn
DOUBLE PRECISION, INTENT(IN)  :: cysgn
DOUBLE PRECISION, INTENT(IN)  :: czsgn
DOUBLE PRECISION, INTENT(OUT) :: deval
DOUBLE PRECISION, INTENT(OUT) :: ueval(ncmpmx)
DOUBLE PRECISION, INTENT(OUT) :: eeval
DOUBLE PRECISION, INTENT(OUT) :: yeval(nspcmx)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: pmonom(npcfmx)
DOUBLE PRECISION :: store1,store2,store3,store4
INTEGER :: nkpoly,ipcoef,iucomp,iyspec


! BEGIN
! =====

ASSOCIATE(pcoefy => wk%pcoefy, pcoefu => wk%pcoefu, pcoefd => wk%pcoefd,  &
          pcoefe => wk%pcoefe)

! =============================================================================

! BUILD THE MONOMIALS
! -------------------
store1 = qrtr
pmonom(1) = cxsgn*store1
pmonom(2) = zero
store2 = store1*store1
store3 = half*store2
pmonom(3) = cxsgn*store3

pmonom(4) = cysgn*store1
pmonom(5) = cxsgn*cysgn*store2
pmonom(6) = zero
store4 = thrd*store2
pmonom(7) = cysgn*store4
pmonom(8) = cxsgn*store4
pmonom(9) = cysgn*store3

pmonom(10) = czsgn*store1
pmonom(11) = cxsgn*czsgn*store2
pmonom(12) = cysgn*czsgn*store2
pmonom(13) = zero
pmonom(14) = czsgn*store4
pmonom(15) = cxsgn*cysgn*czsgn*store1*store2
pmonom(16) = cxsgn*store4
pmonom(17) = czsgn*store4
pmonom(18) = cysgn*store4
pmonom(19) = czsgn*store3

nkpoly = npcac4

! =============================================================================

! ASSEMBLE THE POLYNOMIAL
! -----------------------

! DENSITY
! -------

! SUM ALL THE TERMS
deval = pcoefd(0)
DO ipcoef = 1, nkpoly

  deval = deval + pcoefd(ipcoef)*pmonom(ipcoef)

END DO
! SUM ALL THE TERMS

! -----------------------------------------------------------------------------

! VELOCITY
! --------
DO iucomp = 1,ncomp

! SUM ALL THE TERMS
  ueval(iucomp) = pcoefu(0,iucomp)
  DO ipcoef = 1, nkpoly

    ueval(iucomp) = ueval(iucomp) + pcoefu(ipcoef,iucomp)*pmonom(ipcoef)

  END DO
! SUM ALL THE TERMS

END DO

! -----------------------------------------------------------------------------

! INTERNAL ENERGY
! ---------------

! SUM ALL THE TERMS
eeval = pcoefe(0)
DO ipcoef = 1, nkpoly

  eeval = eeval + pcoefe(ipcoef)*pmonom(ipcoef)

END DO
! SUM ALL THE TERMS

! -----------------------------------------------------------------------------

! SPECIES MASS FRACTION
! ---------------------
DO iyspec = 1,nspec

! SUM ALL THE TERMS
  yeval(iyspec) = pcoefy(0,iyspec)
  DO ipcoef = 1, nkpoly

    yeval(iyspec) = yeval(iyspec) + pcoefy(ipcoef,iyspec)*pmonom(ipcoef)

  END DO
! SUM ALL THE TERMS

END DO

! =============================================================================


END ASSOCIATE

RETURN
END SUBROUTINE cevalr
