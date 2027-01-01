SUBROUTINE tempop(tout,pout)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! TEMPOP
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 16-MAR-2008:  CREATED
! 22-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 01-JAN-2027:  JL WORKING MEMORY PASSED AS AN ARGUMENT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES TEMPERATURE AND PRESSURE
! VERSION FOR RESULTS OUTPUT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
use cell_work
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: toltmp = 1.0E-6
INTEGER, PARAMETER :: ntitrs = 100


! ARGUMENTS
! ==========
DOUBLE PRECISION, INTENT(OUT) :: tout(nsizmx)
DOUBLE PRECISION, INTENT(OUT) :: pout(nsizmx)


! LOCAL DATA
! ==========
TYPE(cell_work_type) :: wk
DOUBLE PRECISION :: tcoeff(0:nctmax),tderiv(1:nctmax)
DOUBLE PRECISION :: tempor,tfpoly,tdpoly,deltmp
DOUBLE PRECISION :: ukuk,rgcmix
DOUBLE PRECISION :: yeval(nspcmx)
DOUBLE PRECISION :: ueval(ncmpmx)
DOUBLE PRECISION :: deval,eeval
DOUBLE PRECISION :: xloc,yloc,zloc
INTEGER :: itint,ititrs
INTEGER :: jcell,jspec,jcp


! BEGIN
! =====

! =============================================================================

! REFERENCE PRESSURE
prefer = prin

! =============================================================================

! PARALLEL TRANSFER
CALL parfer

! =============================================================================

! SAVE THE CONSERVED QUANTITIES
! INCLUDING HALO CELLS
DO jcell = 1, ncell+nrcell
  dsor(jcell) = drhs(jcell)
  usor(1,jcell) = urhs(1,jcell)
  usor(2,jcell) = urhs(2,jcell)
  usor(3,jcell) = urhs(3,jcell)
  esor(jcell) = erhs(jcell)
  DO jspec = 1, nspec
    ysor(jspec,jcell) = yrhs(jspec,jcell)
  END DO
END DO

! =============================================================================

! RUN THROUGH ALL CELLS
DO jcell = 1, ncell

! =============================================================================

! RECONSTRUCTION
  wk%icell = jcell
  IF(nrepol(wk%icell) > 0)CALL crestr(wk)
  IF(nrepol(wk%icell) <= 0)CALL crepol(wk)

! AT CELL CENTRE
  xloc = zero
  yloc = zero
  zloc = zero
  CALL cevall(wk,xloc,yloc,zloc,deval,ueval,eeval,yeval)

! =============================================================================

! KINETIC ENERGY
  ukuk = half*(ueval(1)*ueval(1)  &
       +       ueval(2)*ueval(2)  &
       +       ueval(3)*ueval(3))/deval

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

!   CONSTRUCT COEFFICIENTS OF TEMPERATURE POLYNOMIAL AND ITS DERIVATIVE
    DO jcp = 1, nctcof
      tcoeff(jcp) = tcoeff(jcp) + yeval(jspec)*amastt(jcp,jspec)
      tderiv(jcp) = REAL(jcp)*tcoeff(jcp)
    END DO
    jcp = ncenth(itint,jspec)
    tcoeff(0) = tcoeff(0) + yeval(jspec)*amastt(jcp,jspec)

!   ===========================================================================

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

!   EVALUATE TEMPERATURE POLYNOMIAL AND ITS DERIVATIVE
    tfpoly = tcoeff(nctcof)
    tdpoly = tderiv(nctcof)
    DO jcp = nctcm1,1,-1
      tfpoly = tcoeff(jcp) + tfpoly*tempor
      tdpoly = tderiv(jcp) + tdpoly*tempor
    END DO
    tfpoly = tcoeff(0) + tfpoly*tempor

!   EVALUATE TEMPERATURE CORRECTION
    deltmp = tfpoly/tdpoly

!   CHECK FOR CONVERGENCE
    IF(ABS(deltmp) <= toltmp)EXIT

    tempor = tempor - deltmp
    ititrs = ititrs + 1

  END DO

  IF(ititrs == ntitrs)THEN

!   ERROR CONDITION - T iteration failed to converge'
    CALL erhand('TEMPOP','T iteration failed to converge.',4)

  END IF

! =============================================================================

! SET THE NEW TEMPERATURE FOR OUTPUT
  tout(jcell) = tempor

! =============================================================================

! EVALUATE PRESSURE FOR OUTPUT
  rgcmix = zero
  DO jspec = 1,nspec
    rgcmix = rgcmix + yeval(jspec)*rgspec(jspec)
  END DO
  pout(jcell) = rgcmix*tempor - prefer

! =============================================================================

END DO
! END OF RUN THROUGH ALL CELLS

! =============================================================================


RETURN
END SUBROUTINE tempop
