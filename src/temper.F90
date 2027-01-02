SUBROUTINE temper(jcell,deval,ueval,eeval,yeval,teval)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! TEMPER
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 11-MAR-2017:  CREATED
! 22-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 01-JAN-2027:  JL CELL INDEX PASSED AS AN ARGUMENT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES TEMPERATURE AND PRIMITIVE VARIABLES

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: toltmp = 1.0E-6
INTEGER, PARAMETER :: ntitrs = 100


! ARGUMENTS
! =========
INTEGER, INTENT(IN) :: jcell
DOUBLE PRECISION, INTENT(IN)     :: deval
DOUBLE PRECISION, INTENT(IN OUT) :: ueval(ncmpmx)
DOUBLE PRECISION, INTENT(IN OUT) :: eeval
DOUBLE PRECISION, INTENT(IN OUT) :: yeval(nspcmx)
DOUBLE PRECISION, INTENT(OUT)    :: teval


! LOCAL DATA
! ==========
DOUBLE PRECISION :: tcoeff(0:nctmax),tderiv(1:nctmax)
DOUBLE PRECISION :: tempor,tfpoly,tdpoly,deltmp
DOUBLE PRECISION :: ukuk,ovdens
INTEGER :: itint,ititrs
INTEGER :: jspec,jcp


! BEGIN
! =====

! =============================================================================

! SINGLE POINT ONLY

! =============================================================================

! KINETIC ENERGY
ovdens = one/deval
ukuk = half*(ueval(1)*ueval(1)  &
     +       ueval(2)*ueval(2)  &
     +       ueval(3)*ueval(3))*ovdens

! =============================================================================

! INITIALISE COEFFICIENTS OF TEMPERATURE POLYNOMIAL AND ITS DERIVATIVE
tcoeff = zero
tcoeff(0) = ukuk - eeval

! =============================================================================

! LOCATE EXISTING TEMPERATURE IN AN INTERVAL
! CP POLYNOMIALS FITTED TO A SINGLE INTERVAL
itint = 1

! =============================================================================

! TEMPERATURE POLYNOMIAL
DO jspec = 1,nspec

! COEFFICIENTS OF TEMPERATURE POLYNOMIAL AND ITS DERIVATIVE
  DO jcp = 1, nctcof
    tcoeff(jcp) = tcoeff(jcp) + yeval(jspec)*amastt(jcp,jspec)
    tderiv(jcp) = REAL(jcp)*tcoeff(jcp)
  END DO
  jcp = ncenth(itint,jspec)
  tcoeff(0) = tcoeff(0) + yeval(jspec)*amastt(jcp,jspec)

END DO
! END OF TEMPERATURE POLYNOMIAL

! =============================================================================

! INITIAL GUESS FOR TEMPERATURE
tempor = trun(jcell)

! =============================================================================

! SOLVE FOR TEMPERATURE USING NEWTON-RAPHSON
! ---------------------
ititrs = 1
DO WHILE (ititrs < ntitrs)

! EVALUATE TEMPERATURE POLYNOMIAL AND ITS DERIVATIVE
  tfpoly = tcoeff(nctcof)
  tdpoly = tderiv(nctcof)
  DO jcp = nctcm1,1,-1
    tfpoly = tcoeff(jcp) + tfpoly*tempor
    tdpoly = tderiv(jcp) + tdpoly*tempor
  END DO
  tfpoly = tcoeff(0) + tfpoly*tempor

! EVALUATE TEMPERATURE CORRECTION
  deltmp = tfpoly/tdpoly

  IF(ABS(deltmp) <= toltmp)EXIT

  tempor = tempor - deltmp
  ititrs = ititrs + 1

END DO

IF(ititrs == ntitrs)THEN

! ERROR CONDITION - T iteration failed to converge
  WRITE(6,'(3I7)')itime,irkstp,jcell
  WRITE(6,'(5(1PE12.4))')deval,ueval(1),ueval(2),ueval(3),eeval
  WRITE(6,'(16(1PE12.4))')(yeval(jspec),jspec=1,nspec)
  WRITE(6,'(I5,1PE12.4)')ititrs,tempor

  CALL erhand('temper','T iteration failed to converge.',4)

END IF
      
! =============================================================================

! SET THE NEW TEMPERATURE
teval = tempor

! =============================================================================

! EVALUATE THE PRIMITIVE VARIABLES
ueval(1) = ueval(1)*ovdens
ueval(2) = ueval(2)*ovdens
ueval(3) = ueval(3)*ovdens
eeval = eeval*ovdens
DO jspec = 1,nspec
  yeval(jspec) = yeval(jspec)*ovdens
END DO

! =============================================================================


RETURN
END SUBROUTINE temper
