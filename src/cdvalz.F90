SUBROUTINE cdvalz(wk,xloc,yloc,zloc,ddval,udval,edval,ydval)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CDVALZ
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 27-SEP-2014:  CREATED
! 01-JAN-2027:  JL WORKING MEMORY PASSED AS AN ARGUMENT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! POLYNOMIAL EVALUATION
! FOR ALL DERIVATIVES
! IN Z FOR FLUX EVALUATION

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
DOUBLE PRECISION, INTENT(OUT) :: ddval(ncmpmx)
DOUBLE PRECISION, INTENT(OUT) :: udval(ncmpmx,ncmpmx)
DOUBLE PRECISION, INTENT(OUT) :: edval
DOUBLE PRECISION, INTENT(OUT) :: ydval(nspcmx)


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
pmonom(2) = xloc*xloc

pmonom(3) = yloc
pmonom(4) = yloc*xloc
pmonom(5) = yloc*yloc

pmonom(6) = zloc
pmonom(7) = zloc*xloc
pmonom(8) = zloc*yloc
pmonom(9) = zloc*zloc

! =============================================================================

! ASSEMBLE THE POLYNOMIAL FOR THE DERIVATIVES
! -----------------------

! DENSITY
! -------
! X-DERIVATIVE
ddval(1) = pcodfd(1) + pcodfd(2)*pmonom(1)*two  &
                     + pcodfd(3)*pmonom(2)*three  &
                     + pcodfd(5)*pmonom(3)  &
                     + pcodfd(7)*pmonom(4)*two  &
                     + pcodfd(8)*pmonom(5)  &
                     + pcodfd(11)*pmonom(6)  &
                     + pcodfd(14)*pmonom(7)*two  &
                     + pcodfd(15)*pmonom(8)  &
                     + pcodfd(16)*pmonom(9)

! Y-DERIVATIVE
ddval(2) = pcodfd(4) + pcodfd(5)*pmonom(1)  &
                     + pcodfd(6)*pmonom(3)*two  &
                     + pcodfd(7)*pmonom(2)  &
                     + pcodfd(8)*pmonom(4)*two  &
                     + pcodfd(9)*pmonom(5)*three  &
                     + pcodfd(12)*pmonom(6)  &
                     + pcodfd(15)*pmonom(7)  &
                     + pcodfd(17)*pmonom(8)*two  &
                     + pcodfd(18)*pmonom(9)

! Z-DERIVATIVE
ddval(3) = pcodfd(10) + pcodfd(11)*pmonom(1)  &
                      + pcodfd(12)*pmonom(3)  &
                      + pcodfd(13)*pmonom(6)*two  &
                      + pcodfd(14)*pmonom(2)  &
                      + pcodfd(15)*pmonom(4)  &
                      + pcodfd(16)*pmonom(7)*two  &
                      + pcodfd(17)*pmonom(5)  &
                      + pcodfd(18)*pmonom(8)*two  &
                      + pcodfd(19)*pmonom(9)*three

! -----------------------------------------------------------------------------

! VELOCITY
! --------
! DUDX,DUDZ
udval(1,1) = pcodfu(1,1) + pcodfu(2,1)*pmonom(1)*two  &
                         + pcodfu(3,1)*pmonom(2)*three  &
                         + pcodfu(5,1)*pmonom(3)  &
                         + pcodfu(7,1)*pmonom(4)*two  &
                         + pcodfu(8,1)*pmonom(5)  &
                         + pcodfu(11,1)*pmonom(6)  &
                         + pcodfu(14,1)*pmonom(7)*two  &
                         + pcodfu(15,1)*pmonom(8)  &
                         + pcodfu(16,1)*pmonom(9)

udval(1,3) = pcodfu(10,1) + pcodfu(11,1)*pmonom(1)  &
                          + pcodfu(12,1)*pmonom(3)  &
                          + pcodfu(13,1)*pmonom(6)*two  &
                          + pcodfu(14,1)*pmonom(2)  &
                          + pcodfu(15,1)*pmonom(4)  &
                          + pcodfu(16,1)*pmonom(7)*two  &
                          + pcodfu(17,1)*pmonom(5)  &
                          + pcodfu(18,1)*pmonom(8)*two  &
                          + pcodfu(19,1)*pmonom(9)*three

! DVDY,DVDZ
udval(2,2) = pcodfu(4,2) + pcodfu(5,2)*pmonom(1)  &
                         + pcodfu(6,2)*pmonom(3)*two  &
                         + pcodfu(7,2)*pmonom(2)  &
                         + pcodfu(8,2)*pmonom(4)*two  &
                         + pcodfu(9,2)*pmonom(5)*three  &
                         + pcodfu(12,2)*pmonom(6)  &
                         + pcodfu(15,2)*pmonom(7)  &
                         + pcodfu(17,2)*pmonom(8)*two  &
                         + pcodfu(18,2)*pmonom(9)

udval(2,3) = pcodfu(10,2) + pcodfu(11,2)*pmonom(1)  &
                          + pcodfu(12,2)*pmonom(3)  &
                          + pcodfu(13,2)*pmonom(6)*two  &
                          + pcodfu(14,2)*pmonom(2)  &
                          + pcodfu(15,2)*pmonom(4)  &
                          + pcodfu(16,2)*pmonom(7)*two  &
                          + pcodfu(17,2)*pmonom(5)  &
                          + pcodfu(18,2)*pmonom(8)*two  &
                          + pcodfu(19,2)*pmonom(9)*three

! DWDX,DWDY,DWDZ
udval(3,1) = pcodfu(1,3) + pcodfu(2,3)*pmonom(1)*two  &
                         + pcodfu(3,3)*pmonom(2)*three  &
                         + pcodfu(5,3)*pmonom(3)  &
                         + pcodfu(7,3)*pmonom(4)*two  &
                         + pcodfu(8,3)*pmonom(5)  &
                         + pcodfu(11,3)*pmonom(6)  &
                         + pcodfu(14,3)*pmonom(7)*two  &
                         + pcodfu(15,3)*pmonom(8)  &
                         + pcodfu(16,3)*pmonom(9)

udval(3,2) = pcodfu(4,3) + pcodfu(5,3)*pmonom(1)  &
                         + pcodfu(6,3)*pmonom(3)*two  &
                         + pcodfu(7,3)*pmonom(2)  &
                         + pcodfu(8,3)*pmonom(4)*two  &
                         + pcodfu(9,3)*pmonom(5)*three  &
                         + pcodfu(12,3)*pmonom(6)  &
                         + pcodfu(15,3)*pmonom(7)  &
                         + pcodfu(17,3)*pmonom(8)*two  &
                         + pcodfu(18,3)*pmonom(9)

udval(3,3) = pcodfu(10,3) + pcodfu(11,3)*pmonom(1)  &
                          + pcodfu(12,3)*pmonom(3)  &
                          + pcodfu(13,3)*pmonom(6)*two  &
                          + pcodfu(14,3)*pmonom(2)  &
                          + pcodfu(15,3)*pmonom(4)  &
                          + pcodfu(16,3)*pmonom(7)*two  &
                          + pcodfu(17,3)*pmonom(5)  &
                          + pcodfu(18,3)*pmonom(8)*two  &
                          + pcodfu(19,3)*pmonom(9)*three

! DUDY,DVDX NOT REQUIRED HERE
udval(1,2) = zero
udval(2,1) = zero

! -----------------------------------------------------------------------------

! INTERNAL ENERGY
! ---------------
! Z-DERIVATIVE
edval = pcodfe(10) + pcodfe(11)*pmonom(1)  &
                   + pcodfe(12)*pmonom(3)  &
                   + pcodfe(13)*pmonom(6)*two  &
                   + pcodfe(14)*pmonom(2)  &
                   + pcodfe(15)*pmonom(4)  &
                   + pcodfe(16)*pmonom(7)*two  &
                   + pcodfe(17)*pmonom(5)  &
                   + pcodfe(18)*pmonom(8)*two  &
                   + pcodfe(19)*pmonom(9)*three

! -----------------------------------------------------------------------------

! SPECIES MASS FRACTION
! ---------------------
! Z-DERIVATIVES
DO iyspec = 1,nspec

  ydval(iyspec) = pcodfy(10,iyspec) + pcodfy(11,iyspec)*pmonom(1)  &
                                    + pcodfy(12,iyspec)*pmonom(3)  &
                                    + pcodfy(13,iyspec)*pmonom(6)*two  &
                                    + pcodfy(14,iyspec)*pmonom(2)  &
                                    + pcodfy(15,iyspec)*pmonom(4)  &
                                    + pcodfy(16,iyspec)*pmonom(7)*two  &
                                    + pcodfy(17,iyspec)*pmonom(5)  &
                                    + pcodfy(18,iyspec)*pmonom(8)*two  &
                                    + pcodfy(19,iyspec)*pmonom(9)*three

END DO

! =============================================================================


END ASSOCIATE

RETURN
END SUBROUTINE cdvalz
