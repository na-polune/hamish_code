SUBROUTINE cevall(wk,xloc,yloc,zloc,deval,ueval,eeval,yeval)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CEVALL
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
DOUBLE PRECISION, INTENT(IN)  :: xloc
DOUBLE PRECISION, INTENT(IN)  :: yloc
DOUBLE PRECISION, INTENT(IN)  :: zloc
DOUBLE PRECISION, INTENT(OUT) :: deval
DOUBLE PRECISION, INTENT(OUT) :: ueval(ncmpmx)
DOUBLE PRECISION, INTENT(OUT) :: eeval
DOUBLE PRECISION, INTENT(OUT) :: yeval(nspcmx)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: pmonom(npcfmx)
DOUBLE PRECISION :: store1,store2,store3,store4
DOUBLE PRECISION :: fornow
INTEGER :: nkpoly,ipcoef,iyspec


! BEGIN
! =====

ASSOCIATE(pcoefy => wk%pcoefy, pcoefu => wk%pcoefu, pcoefd => wk%pcoefd,  &
          pcoefe => wk%pcoefe)

! =============================================================================

! BUILD THE MONOMIALS
! -------------------
pmonom(1) = xloc
store1 = xloc*xloc
pmonom(2) = store1
pmonom(3) = store1*xloc

pmonom(4) = yloc
store4 = yloc*xloc
pmonom(5) = store4
store2 = yloc*yloc
pmonom(6) = store2
pmonom(7) = store1*yloc
pmonom(8) = store2*xloc
pmonom(9) = store2*yloc

pmonom(10) = zloc
pmonom(11) = zloc*xloc
pmonom(12) = zloc*yloc
store3 = zloc*zloc
pmonom(13) = store3
pmonom(14) = store1*zloc
pmonom(15) = store4*zloc
pmonom(16) = store3*xloc
pmonom(17) = store2*zloc
pmonom(18) = store3*yloc
pmonom(19) = store3*zloc

! =============================================================================

! ASSEMBLE THE POLYNOMIAL
! -----------------------
nkpoly = npcac4

! -----------------------------------------------------------------------------

! DENSITY, VELOCITY, INTERNAL ENERGY
! ----------------------------------

! SUM ALL THE TERMS
deval = pcoefd(0)
ueval(1) = pcoefu(0,1)
ueval(2) = pcoefu(0,2)
ueval(3) = pcoefu(0,3)
eeval = pcoefe(0)
DO ipcoef = 1, nkpoly

  fornow = pmonom(ipcoef)
  deval = deval + pcoefd(ipcoef)*fornow
  ueval(1) = ueval(1) + pcoefu(ipcoef,1)*fornow
  ueval(2) = ueval(2) + pcoefu(ipcoef,2)*fornow
  ueval(3) = ueval(3) + pcoefu(ipcoef,3)*fornow
  eeval = eeval + pcoefe(ipcoef)*fornow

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
END SUBROUTINE cevall
