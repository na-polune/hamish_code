SUBROUTINE rkstep

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! RKSTEP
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
! COMPUTES INTERMEDIATE SOLUTION VALUES IN ERK SCHEME
! BY DOING LINEAR COMBINATIONS OF LEFT- AND RIGHT-HAND SIDES

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
DOUBLE PRECISION :: rklhsc,rkrhsc,rkerrc
DOUBLE PRECISION :: fornow,ocsize
INTEGER :: jcell,jspec,ilevl


! BEGIN
! =====

! =============================================================================

! ERK SUBSTEP
! ===========

! -----------------------------------------------------------------------------
! NOTE: ALL ERK ERROR ARRAYS ARE INITIALISED TO ZERO IN SUBROUTINE ADAPTT
! -----------------------------------------------------------------------------

! LOOP OVER ALL CELLS
! -------------------
!$OMP PARALLEL DO DEFAULT(SHARED) SCHEDULE(STATIC)  &
!$OMP PRIVATE(rklhsc,rkrhsc,rkerrc,fornow,ocsize,jspec,ilevl)
DO jcell = 1, ncell

! =============================================================================

! SCALING
! -------
  ilevl = nlevel(jcell)
  ocsize = ovsize(ilevl)
  rklhsc = rklhs(irkstp)*ocsize
  rkrhsc = rkrhs(irkstp)*ocsize
  rkerrc = rkerr(irkstp)*ocsize

! =============================================================================

! CONTINUITY
! ----------
  derr(jcell) = derr(jcell) + rkerrc*drhs(jcell)

  fornow = rksav(irkstp)*dsav(jcell) + rkrun(irkstp)*drun(jcell)
  drun(jcell) = fornow + rklhsc*drhs(jcell)
  drhs(jcell) = fornow + rkrhsc*drhs(jcell)

! -----------------------------------------------------------------------------

! U-MOMENTUM
! ----------
  uerr(1,jcell) = uerr(1,jcell) + rkerrc*urhs(1,jcell)

  fornow = rksav(irkstp)*usav(1,jcell)+rkrun(irkstp)*urun(1,jcell)
  urun(1,jcell) = fornow + rklhsc*urhs(1,jcell)
  urhs(1,jcell) = fornow + rkrhsc*urhs(1,jcell)

! -----------------------------------------------------------------------------

! V-MOMENTUM
! ----------
  uerr(2,jcell) = uerr(2,jcell) + rkerrc*urhs(2,jcell)

  fornow = rksav(irkstp)*usav(2,jcell)+rkrun(irkstp)*urun(2,jcell)
  urun(2,jcell) = fornow + rklhsc*urhs(2,jcell)
  urhs(2,jcell) = fornow + rkrhsc*urhs(2,jcell)

! -----------------------------------------------------------------------------

! W-MOMENTUM
! ----------
  uerr(3,jcell) = uerr(3,jcell) + rkerrc*urhs(3,jcell)

  fornow = rksav(irkstp)*usav(3,jcell)+rkrun(irkstp)*urun(3,jcell)
  urun(3,jcell) = fornow + rklhsc*urhs(3,jcell)
  urhs(3,jcell) = fornow + rkrhsc*urhs(3,jcell)

! -----------------------------------------------------------------------------

! ENERGY
! ------
  eerr(jcell) = eerr(jcell) + rkerrc*erhs(jcell)

  fornow = rksav(irkstp)*esav(jcell) + rkrun(irkstp)*erun(jcell)
  erun(jcell) = fornow + rklhsc*erhs(jcell)
  erhs(jcell) = fornow + rkrhsc*erhs(jcell)

! -----------------------------------------------------------------------------

! SPECIES MASS FRACTIONS
! ----------------------
  DO jspec = 1,nspec

    yerr(jspec,jcell) = yerr(jspec,jcell) + rkerrc*yrhs(jspec,jcell)

    fornow = rksav(irkstp)*ysav(jspec,jcell) + rkrun(irkstp)*yrun(jspec,jcell)
    yrun(jspec,jcell) = fornow + rklhsc*yrhs(jspec,jcell)
    yrhs(jspec,jcell) = fornow + rkrhsc*yrhs(jspec,jcell)

  END DO

! =============================================================================

END DO
!$OMP END PARALLEL DO
! END OF LOOP OVER CELLS

! =============================================================================


RETURN
END SUBROUTINE rkstep
