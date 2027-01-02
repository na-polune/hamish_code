SUBROUTINE rklast

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! RKLAST
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 01-APR-2008:  CREATED
! 02-JAN-2027:  JL OPENMP

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES FINAL SOLUTION VALUES IN ERK SCHEME
! BY DOING A LINEAR COMBINATION OF LEFT- AND RIGHT-HAND SIDES

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
DOUBLE PRECISION :: rklhsc,rkerrc
DOUBLE PRECISION :: fornow,ocsize
INTEGER :: jcell,jspec,ilevl


! BEGIN
! =====

! =============================================================================

! FINAL ERK SUBSTEP
! =================

! -----------------------------------------------------------------------------
! NOTE: ALL ERK ERROR ARRAYS ARE INITIALISED TO ZERO IN SUBROUTINE ADAPTT
! -----------------------------------------------------------------------------

! LOOP OVER ALL CELLS
! -------------------
!$OMP PARALLEL DO DEFAULT(SHARED) SCHEDULE(STATIC)  &
!$OMP PRIVATE(rklhsc,rkerrc,fornow,ocsize,jspec,ilevl)
DO jcell = 1, ncell

! =============================================================================

! SCALING
! -------
  ilevl = nlevel(jcell)
  ocsize = ovsize(ilevl)
  rklhsc = rklhs(nrkstp)*ocsize
  rkerrc = rkerr(nrkstp)*ocsize

! =============================================================================

! CONTINUITY
! ----------
  derr(jcell) = derr(jcell) + rkerrc*drhs(jcell)

  fornow = rksav(nrkstp)*dsav(jcell) + rkrun(nrkstp)*drun(jcell)
  drun(jcell) = fornow + rklhsc*drhs(jcell)
  drhs(jcell) = drun(jcell)

! -----------------------------------------------------------------------------

! U-MOMENTUM
! ----------
  uerr(1,jcell) = uerr(1,jcell) + rkerrc*urhs(1,jcell)

  fornow = rksav(nrkstp)*usav(1,jcell)+rkrun(nrkstp)*urun(1,jcell)
  urun(1,jcell) = fornow + rklhsc*urhs(1,jcell)
  urhs(1,jcell) = urun(1,jcell)

! -----------------------------------------------------------------------------

! V-MOMENTUM
! ----------
  uerr(2,jcell) = uerr(2,jcell) + rkerrc*urhs(2,jcell)

  fornow = rksav(nrkstp)*usav(2,jcell)+rkrun(nrkstp)*urun(2,jcell)
  urun(2,jcell) = fornow + rklhsc*urhs(2,jcell)
  urhs(2,jcell) = urun(2,jcell)

! -----------------------------------------------------------------------------

! W-MOMENTUM
! ----------
  uerr(3,jcell) = uerr(3,jcell) + rkerrc*urhs(3,jcell)

  fornow = rksav(nrkstp)*usav(3,jcell)+rkrun(nrkstp)*urun(3,jcell)
  urun(3,jcell) = fornow + rklhsc*urhs(3,jcell)
  urhs(3,jcell) = urun(3,jcell)

! -----------------------------------------------------------------------------

! ENERGY
! ------
  eerr(jcell) = eerr(jcell) + rkerrc*erhs(jcell)

  fornow = rksav(nrkstp)*esav(jcell) + rkrun(nrkstp)*erun(jcell)
  erun(jcell) = fornow + rklhsc*erhs(jcell)
  erhs(jcell) = erun(jcell)

! -----------------------------------------------------------------------------

! SPECIES MASS FRACTIONS
! ----------------------
  DO jspec = 1,nspec

    yerr(jspec,jcell) = yerr(jspec,jcell) + rkerrc*yrhs(jspec,jcell)

    fornow = rksav(nrkstp)*ysav(jspec,jcell) + rkrun(nrkstp)*yrun(jspec,jcell)
    yrun(jspec,jcell) = fornow + rklhsc*yrhs(jspec,jcell)
    yrhs(jspec,jcell) = yrun(jspec,jcell)

  END DO

! =============================================================================

END DO
!$OMP END PARALLEL DO
! END OF LOOP OVER CELLS

! =============================================================================


RETURN
END SUBROUTINE rklast
