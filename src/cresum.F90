SUBROUTINE cresum(wk)

! *****************************************************************************

! CRESUM
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 31-MAR-2025:  CREATED
! 01-JAN-2027:  JL WORKING MEMORY PASSED AS AN ARGUMENT
! 02-JAN-2027:  JL STORE THE ERROR TERM OF EACH CELL

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! POLYNOMIAL RECONSTRUCTION IN EACH CELL
! ADAPTIVE INTERVALS
! FINDS THE 2ND ORDER ERROR TERM OF ONE CELL
! THE CELLS ARE ADDED TOGETHER IN CRESAD

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
use cell_work
! -----------------------------------------------------------------------------


! ARGUMENT
! ========
TYPE(cell_work_type), INTENT(IN) :: wk


! LOCAL DATA
! ==========
DOUBLE PRECISION :: ccsize,celvol
INTEGER :: jspec,jlevel


! BEGIN
! =====

ASSOCIATE(icell => wk%icell, pcoefy => wk%pcoefy, pcoefu => wk%pcoefu,  &
          pcoefd => wk%pcoefd, pcoefe => wk%pcoefe)

! =============================================================================

IF(irkstp == nrkstp)THEN
        
  jlevel = nlevel(icell)
  ccsize = hcsize(jlevel)
  celvol = ccsize*ovxphr
  IF(ndims >= 2)celvol = celvol*ccsize*ovyphr
  IF(ndims == 3)celvol = celvol*ccsize*ovzphr
!  celvol = one

!! POLYNOMIAL ERROR TERMS
!! ----------------------
!! VOLUME AVERAGE ERROR
!  pcsumd = pcsumd + (pcoefd(2) + pcoefd(6) + pcoefd(13))*celvol
!  pcsumu(1) = pcsumu(1) + (pcoefu(2,1) + pcoefu(6,1) + pcoefu(13,1))*celvol
!  pcsumu(2) = pcsumu(2) + (pcoefu(2,2) + pcoefu(6,2) + pcoefu(13,2))*celvol
!  pcsumu(3) = pcsumu(3) + (pcoefu(2,3) + pcoefu(6,3) + pcoefu(13,3))*celvol
!  pcsume = pcsume + (pcoefe(2) + pcoefe(6) + pcoefe(13))*celvol
!  DO jspec = 1, nspec
!    pcsumy(jspec) = pcsumy(jspec) +(pcoefy(2,jspec)  &
!                                  + pcoefy(6,jspec)  &
!                                  + pcoefy(13,jspec))*celvol
!  END DO

! POLYNOMIAL ERROR TERMS
! ----------------------
! VOLUME AVERAGE ERROR SQUARED
  pcsqrc(1,icell) = (pcoefd(2)*pcoefd(2)  &
                  + pcoefd(6)*pcoefd(6)  &
                  + pcoefd(13)*pcoefd(13))*celvol
  pcsqrc(2,icell) = (pcoefu(2,1)*pcoefu(2,1)  &
                        + pcoefu(6,1)*pcoefu(6,1)  &
                        + pcoefu(13,1)*pcoefu(13,1))*celvol
  pcsqrc(3,icell) = (pcoefu(2,2)*pcoefu(2,2)  &
                        + pcoefu(6,2)*pcoefu(6,2)  &
                        + pcoefu(13,2)*pcoefu(13,2))*celvol
  pcsqrc(4,icell) = (pcoefu(2,3)*pcoefu(2,3)  &
                        + pcoefu(6,3)*pcoefu(6,3)  &
                        + pcoefu(13,3)*pcoefu(13,3))*celvol
  pcsqrc(5,icell) = (pcoefe(2)*pcoefe(2)  &
                  + pcoefe(6)*pcoefe(6)  &
                  + pcoefe(13)*pcoefe(13))*celvol
  DO jspec = 1, nspec
    pcsqrc(5+jspec,icell) = (pcoefy(2,jspec)*pcoefy(2,jspec)  &
                                  + pcoefy(6,jspec)*pcoefy(6,jspec)  &
                                  + pcoefy(13,jspec)*pcoefy(13,jspec))*celvol
  END DO

END IF

! =============================================================================


END ASSOCIATE

RETURN
END SUBROUTINE cresum
