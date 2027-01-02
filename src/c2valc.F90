SUBROUTINE c2valc(wk,xloc,yloc,zloc,d2val,u2val,e2val,y2val)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! C2VALC
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 24-FEB-2021:  CREATED
! 01-JAN-2027:  JL WORKING MEMORY PASSED AS AN ARGUMENT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! POLYNOMIAL EVALUATION
! FOR ALL SECOND DERIVATIVES OF CONSERVED QUANTITIES
! IN ALL DIRECTIONS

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
DOUBLE PRECISION, INTENT(OUT) :: d2val(ncmpmx,ncmpmx)
DOUBLE PRECISION, INTENT(OUT) :: u2val(ncmpmx,ncmpmx,ncmpmx)
DOUBLE PRECISION, INTENT(OUT) :: e2val(ncmpmx)
DOUBLE PRECISION, INTENT(OUT) :: y2val(nspcmx,ncmpmx)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: pmonom(npcfmx)
INTEGER :: iyspec


! BEGIN
! =====

ASSOCIATE(pcodfy => wk%pcodfy, pcodfu => wk%pcodfu, pcodfd => wk%pcodfd,  &
          pcodfe => wk%pcodfe)

! =============================================================================

! BUILD THE MONOMIALS
! -------------------
pmonom(1) = xloc
pmonom(2) = yloc
pmonom(3) = zloc

! =============================================================================

! ASSEMBLE THE POLYNOMIAL FOR THE SECOND DERIVATIVES
! -----------------------

! DENSITY
! -------
! XX-DERIVATIVE
d2val(1,1) = (pcodfd(2)  + pcodfd(3)*pmonom(1)*three  &
                         + pcodfd(7)*pmonom(2)  &
                         + pcodfd(14)*pmonom(3))*two

! YY-DERIVATIVE
d2val(2,2) = (pcodfd(6)  + pcodfd(8)*pmonom(1)  &
                         + pcodfd(9)*pmonom(2)*three  &
                         + pcodfd(17)*pmonom(3))*two

! ZZ-DERIVATIVE
d2val(3,3) = (pcodfd(13) + pcodfd(16)*pmonom(1)  &
                         + pcodfd(18)*pmonom(2)  &
                         + pcodfd(19)*pmonom(3)*three)*two

! XY-DERIVATIVE
d2val(1,2) =  pcodfd(5)  + pcodfd(7)*pmonom(1)*two  &
                         + pcodfd(8)*pmonom(2)*two  &
                         + pcodfd(15)*pmonom(3)

! XZ-DERIVATIVE
d2val(1,3) =  pcodfd(11) + pcodfd(14)*pmonom(1)*two  &
                         + pcodfd(15)*pmonom(2)  &
                         + pcodfd(16)*pmonom(3)*two

! YZ-DERIVATIVE
d2val(2,3) =  pcodfd(12) + pcodfd(15)*pmonom(1)  &
                         + pcodfd(17)*pmonom(2)*two  &
                         + pcodfd(18)*pmonom(3)*two

! YX,ZX,ZY-DERIVATIVES
d2val(2,1) = d2val(1,2)
d2val(3,1) = d2val(1,3)
d2val(3,2) = d2val(2,3)

! -----------------------------------------------------------------------------

! U-VELOCITY
! --------
! XX-DERIVATIVE
u2val(1,1,1) = (pcodfu(2,1)  + pcodfu(3,1)*pmonom(1)*three  &
                             + pcodfu(7,1)*pmonom(2)  &
                             + pcodfu(14,1)*pmonom(3))*two

! YY-DERIVATIVE
u2val(2,2,1) = (pcodfu(6,1)  + pcodfu(8,1)*pmonom(1)  &
                             + pcodfu(9,1)*pmonom(2)*three  &
                             + pcodfu(17,1)*pmonom(3))*two

! ZZ-DERIVATIVE
u2val(3,3,1) = (pcodfu(13,1) + pcodfu(16,1)*pmonom(1)  &
                             + pcodfu(18,1)*pmonom(2)  &
                             + pcodfu(19,1)*pmonom(3)*three)*two

! XY-DERIVATIVE
u2val(2,1,1) =  pcodfu(5,1)  + pcodfu(7,1)*pmonom(1)*two  &
                             + pcodfu(8,1)*pmonom(2)*two  &
                             + pcodfu(15,1)*pmonom(3)

! XZ-DERIVATIVE
u2val(3,1,1) =  pcodfu(11,1) + pcodfu(14,1)*pmonom(1)*two  &
                             + pcodfu(15,1)*pmonom(2)  &
                             + pcodfu(16,1)*pmonom(3)*two

! YZ-DERIVATIVE
u2val(3,2,1) =  pcodfu(12,1) + pcodfu(15,1)*pmonom(1)  &
                             + pcodfu(17,1)*pmonom(2)*two  &
                             + pcodfu(18,1)*pmonom(3)*two

! YX,ZX,ZY-DERIVATIVES
u2val(1,2,1) = u2val(2,1,1)
u2val(1,3,1) = u2val(3,1,1)
u2val(2,3,1) = u2val(3,2,1)

! -----------------------------------------------------------------------------

! V-VELOCITY
! --------
! XX-DERIVATIVE
u2val(1,1,2) = (pcodfu(2,2)  + pcodfu(3,2)*pmonom(1)*three  &
                             + pcodfu(7,2)*pmonom(2)  &
                             + pcodfu(14,2)*pmonom(3))*two

! YY-DERIVATIVE
u2val(2,2,2) = (pcodfu(6,2)  + pcodfu(8,2)*pmonom(1)  &
                             + pcodfu(9,2)*pmonom(2)*three  &
                             + pcodfu(17,2)*pmonom(3))*two

! ZZ-DERIVATIVE
u2val(3,3,2) = (pcodfu(13,2) + pcodfu(16,2)*pmonom(1)  &
                             + pcodfu(18,2)*pmonom(2)  &
                             + pcodfu(19,2)*pmonom(3)*three)*two

! XY-DERIVATIVE
u2val(2,1,2) =  pcodfu(5,2)  + pcodfu(7,2)*pmonom(1)*two  &
                             + pcodfu(8,2)*pmonom(2)*two  &
                             + pcodfu(15,2)*pmonom(3)

! XZ-DERIVATIVE
u2val(3,1,2) =  pcodfu(11,2) + pcodfu(14,2)*pmonom(1)*two  &
                             + pcodfu(15,2)*pmonom(2)  &
                             + pcodfu(16,2)*pmonom(3)*two

! YZ-DERIVATIVE
u2val(3,2,2) =  pcodfu(12,2) + pcodfu(15,2)*pmonom(1)  &
                             + pcodfu(17,2)*pmonom(2)*two  &
                             + pcodfu(18,2)*pmonom(3)*two

! YX,ZX,ZY-DERIVATIVES
u2val(1,2,2) = u2val(2,1,2)
u2val(1,3,2) = u2val(3,1,2)
u2val(2,3,2) = u2val(3,2,2)

! -----------------------------------------------------------------------------

! W-VELOCITY
! --------
! XX-DERIVATIVE
u2val(1,1,3) = (pcodfu(2,3)  + pcodfu(3,3)*pmonom(1)*three  &
                             + pcodfu(7,3)*pmonom(2)  &
                             + pcodfu(14,3)*pmonom(3))*two

! YY-DERIVATIVE
u2val(2,2,3) = (pcodfu(6,3)  + pcodfu(8,3)*pmonom(1)  &
                             + pcodfu(9,3)*pmonom(2)*three  &
                             + pcodfu(17,3)*pmonom(3))*two

! ZZ-DERIVATIVE
u2val(3,3,3) = (pcodfu(13,3) + pcodfu(16,3)*pmonom(1)  &
                             + pcodfu(18,3)*pmonom(2)  &
                             + pcodfu(19,3)*pmonom(3)*three)*two

! XY-DERIVATIVE
u2val(2,1,3) =  pcodfu(5,3)  + pcodfu(7,3)*pmonom(1)*two  &
                             + pcodfu(8,3)*pmonom(2)*two  &
                             + pcodfu(15,3)*pmonom(3)

! XZ-DERIVATIVE
u2val(3,1,3) =  pcodfu(11,3) + pcodfu(14,3)*pmonom(1)*two  &
                             + pcodfu(15,3)*pmonom(2)  &
                             + pcodfu(16,3)*pmonom(3)*two

! YZ-DERIVATIVE
u2val(3,2,3) =  pcodfu(12,3) + pcodfu(15,3)*pmonom(1)  &
                             + pcodfu(17,3)*pmonom(2)*two  &
                             + pcodfu(18,3)*pmonom(3)*two

! YX,ZX,ZY-DERIVATIVES
u2val(1,2,3) = u2val(2,1,3)
u2val(1,3,3) = u2val(3,1,3)
u2val(2,3,3) = u2val(3,2,3)

! -----------------------------------------------------------------------------

! INTERNAL ENERGY
! ---------------
! XX-DERIVATIVE
e2val(1) = (pcodfe(2)  + pcodfe(3)*pmonom(1)*three  &
                       + pcodfe(7)*pmonom(2)  &
                       + pcodfe(14)*pmonom(3))*two

! YY-DERIVATIVE
e2val(2) = (pcodfe(6)  + pcodfe(8)*pmonom(1)  &
                       + pcodfe(9)*pmonom(2)*three  &
                       + pcodfe(17)*pmonom(3))*two

! ZZ-DERIVATIVE
e2val(3) = (pcodfe(13) + pcodfe(16)*pmonom(1)  &
                       + pcodfe(18)*pmonom(2)  &
                       + pcodfe(19)*pmonom(3)*three)*two

! -----------------------------------------------------------------------------

! SPECIES MASS FRACTION
! ---------------------
DO iyspec = 1,nspec

! XX-DERIVATIVE
  y2val(iyspec,1) = (pcodfy(2,iyspec)  + pcodfy(3,iyspec)*pmonom(1)*three  &
                                       + pcodfy(7,iyspec)*pmonom(2)  &
                                       + pcodfy(14,iyspec)*pmonom(3))*two

! YY-DERIVATIVE
  y2val(iyspec,2) = (pcodfy(6,iyspec)  + pcodfy(8,iyspec)*pmonom(1)  &
                                       + pcodfy(9,iyspec)*pmonom(2)*three  &
                                       + pcodfy(17,iyspec)*pmonom(3))*two

! ZZ-DERIVATIVE
  y2val(iyspec,3) = (pcodfy(13,iyspec) + pcodfy(16,iyspec)*pmonom(1)  &
                                       + pcodfy(18,iyspec)*pmonom(2)  &
                                       + pcodfy(19,iyspec)*pmonom(3)*three)*two

END DO

! =============================================================================


END ASSOCIATE

RETURN
END SUBROUTINE c2valc
