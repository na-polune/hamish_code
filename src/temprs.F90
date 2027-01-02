SUBROUTINE temprs

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! TEMPRS
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 16-MAR-2008:  CREATED
! 22-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 02-JAN-2027:  JL OPENMP

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES TEMPERATURE
! FOR RESTORING THE INITIAL GUESS AFTER (DE)REFINEMENT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
DOUBLE PRECISION :: toltmp
PARAMETER(toltmp = 1.0E-6)
INTEGER :: ntitrs
PARAMETER(ntitrs = 100)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: tcoeff(0:nctmax),tderiv(1:nctmax)
DOUBLE PRECISION :: tempor,tfpoly,tdpoly,deltmp
DOUBLE PRECISION :: ukuk
INTEGER :: itint,ititrs
INTEGER :: jcell,jspec,jcp


! BEGIN
! =====

! =============================================================================

! RUN THROUGH ALL CELLS
!$OMP PARALLEL DO DEFAULT(SHARED) SCHEDULE(STATIC)  &
!$OMP PRIVATE(tcoeff,tderiv,tempor,tfpoly,tdpoly,deltmp,ukuk,  &
!$OMP itint,ititrs,jspec,jcp)
DO jcell = 1, ncell+nrcell

! =============================================================================

! KINETIC ENERGY
  ukuk = half*(urhs(1,jcell)*urhs(1,jcell)  &
       +       urhs(2,jcell)*urhs(2,jcell)  &
       +       urhs(3,jcell)*urhs(3,jcell))/drhs(jcell)

! =============================================================================

! INITIALISE COEFFICIENTS OF TEMPERATURE POLYNOMIAL AND ITS DERIVATIVE
  tcoeff = zero
  tcoeff(0) = ukuk - erhs(jcell)

! =============================================================================

! LOCATE EXISTING TEMPERATURE IN AN INTERVAL
! CP POLYNOMIALS FITTED TO A SINGLE INTERVAL
  itint = 1

! =============================================================================

! TEMPERATURE POLYNOMIAL
  DO jspec = 1,nspec

!   COEFFICIENTS OF TEMPERATURE POLYNOMIAL AND ITS DERIVATIVE
    DO jcp = 1, nctcof
      tcoeff(jcp) = tcoeff(jcp) + yrhs(jspec,jcell)*amastt(jcp,jspec)
      tderiv(jcp) = REAL(jcp)*tcoeff(jcp)
    END DO
    jcp = ncenth(itint,jspec)
    tcoeff(0) = tcoeff(0) + yrhs(jspec,jcell)*amastt(jcp,jspec)

  END DO
! END OF TEMPERATURE POLYNOMIAL

! =============================================================================

! INITIAL GUESS FOR TEMPERATURE
  tempor = trin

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

    IF(ABS(deltmp) <= toltmp)EXIT

    tempor = tempor - deltmp
    ititrs = ititrs + 1

  END DO

  IF(ititrs == ntitrs)THEN

!   ERROR CONDITION - T iteration failed to converge
    CALL erhand('TEMPRS','T iteration failed to converge.',4)

  END IF

! =============================================================================

! SET THE NEW TEMPERATURE
  trun(jcell) = tempor

! =============================================================================

END DO
!$OMP END PARALLEL DO
! END OF RUN THROUGH ALL CELLS

! =============================================================================


RETURN
END SUBROUTINE temprs
