SUBROUTINE rhscel

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! RHSCEL
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 03-FEB-2008:  CREATED
! 11-AUG-2014:  RSC REWRITTEN FOR WENO
! 29-AUG-2024:  RSC UPDATED FOR EXTRA PERFORMANCE
! 28-FEB-2025:  RSC RENO+ IMPLEMENTATION
! 02-SEP-2025:  RSC INTRODUCE ADAPTIVE INTERVALS
! 01-JAN-2027:  JL SKIP FACES NORMAL TO INACTIVE DIRECTIONS
! 01-JAN-2027:  JL WORKING MEMORY PASSED AS AN ARGUMENT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES RIGHT-HAND-SIDES FOR TIME INTEGRATION OF ALL PDEs
! INCLUDES MULTIPLE SCALARS AND MULTI-STEP CHEMISTRY

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
use cell_work
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
TYPE(cell_work_type) :: wk
INTEGER :: ifcode(nfacmx)
INTEGER :: jcell,jspec,jrncel,jface,iscode
INTEGER :: iocell


! BEGIN
! =====

! =============================================================================

! REINITIALISE TEMPERATURE IN ALL CELLS
CALL temprs

! RUN THROUGH ALL CELLS


! INCLUDING HALO CELLS
DO jcell = 1, ncell+nrcell

! SAVE THE CONSERVED QUANTITIES
  dsor(jcell) = drhs(jcell)
  usor(1,jcell) = urhs(1,jcell)
  usor(2,jcell) = urhs(2,jcell)
  usor(3,jcell) = urhs(3,jcell)
  esor(jcell) = erhs(jcell)
  DO jspec = 1,nspec
    ysor(jspec,jcell) = yrhs(jspec,jcell)
  END DO

! REINITIALISE THE RHS ACCUMULATORS
  drhs(jcell) = zero
  urhs(1,jcell) = zero
  urhs(2,jcell) = zero
  urhs(3,jcell) = zero
  erhs(jcell) = zero
  DO jspec = 1, nspec
    yrhs(jspec,jcell) = zero
  END DO

! REINITIALISE THE CELL FACE INDEX ARRAY
  DO jface = 1, nface
    neface(jface,jcell) = 0
  END DO

END DO
! END OF RUN THROUGH ALL CELLS

! RSC ADAPTIVE INTERVALS
IF(fladnt)CALL cresin

! REINITIALISE THE CELL FACE FREE SLOT STACK
nfstak(1) = 0
istack = 1

! =============================================================================

! LOOP OVER ALL CELLS
! -------------------
DO jcell = 1, ncell

! =============================================================================

! CELL INDEX
  wk%icell = jcell

! CELL FACE STATUS CODES
  iscode = nscode(wk%icell)
  ifcode(nfwest) = MOD(iscode,nsbase)
  iscode = iscode/nsbase
  ifcode(nfeast) = MOD(iscode,nsbase)
  iscode = iscode/nsbase
  ifcode(nfsuth) = MOD(iscode,nsbase)
  iscode = iscode/nsbase
  ifcode(nfnrth) = MOD(iscode,nsbase)
  iscode = iscode/nsbase
  ifcode(nflowr) = MOD(iscode,nsbase)
  iscode = iscode/nsbase
  ifcode(nfuppr) = MOD(iscode,nsbase)

! =============================================================================

! RECONSTRUCTION
! --------------
  IF(nrepol(wk%icell) > 0)CALL crestr(wk)
  IF(nrepol(wk%icell) <= 0)CALL crepol(wk)
! RSC ADAPTIVE INTERVALS
  IF(fladnt)CALL cresum(wk)
! RSC RENO+ IMPLEMENTATION
  IF(flteno)CALL crspol(wk)
  CALL cevlgp(wk,ifcode)

! =============================================================================

! SOURCE TERMS
! ------------
  CALL csterm(wk)

! =============================================================================

! CELL FACE FLUXES
! ----------------
  IF(nscode(jcell) == nclean)THEN

!   ===========================================================================

!   CLEAN CELL
!   ----------
!   ONLY THE FACES NORMAL TO ACTIVE DIRECTIONS
    DO jface = 1, 2*ndims
      CALL cfluxf(wk,jface)
    END DO

!   ===========================================================================

  ELSE IF(nscode(jcell) > nclean)THEN

!   ===========================================================================

!   CELL WITH SIZE TRANSITION OR BC
!   -------------------------------

!   RUN THROUGH ALL FACES
    DO jface = 1, nface

!     -------------------------------------------------------------------------

!     IN AN INACTIVE DIRECTION A CLEAN CELL IS ITS OWN NEIGHBOUR
!     SO THE FLUXES CANCEL
      IF(jface > 2*ndims .AND. ifcode(jface) == nclean)CYCLE

      IF(ifcode(jface) == nclean)THEN

!       EVALUATE CLEAN CELL FACE FLUXES
        CALL cfluxf(wk,jface)

      ELSE IF(ifcode(jface) == n2htoh)THEN

!       EVALUATE CELL FACE FLUXES FOR 2H TO H SIZE TRANSITION
        CALL c2h2hf(wk,jface)

      ELSE IF(ifcode(jface) >= nhto2h)THEN

!       EVALUATE CELL FACE FLUXES FOR H TO 2H SIZE TRANSITION
        CALL ch22hf(wk,jface,ifcode)

      ELSE IF(ifcode(jface) >= nbcond)THEN

!       EVALUATE CELL FACE FLUXES FOR BOUNDARY FACE
        CALL cflbcf(wk,jface,ifcode)

      ELSE

!       ERROR CONDITION - invalid cell face code
        CALL erhand('RHSCEL','invalid cell face code.',4)

      END IF

!     -------------------------------------------------------------------------

    END DO
!   END OF RUN THROUGH ALL FACES

!   ===========================================================================

  ELSE

!   ===========================================================================

!   ERROR CONDITION - invalid cell status code
!   ---------------
    CALL erhand('RHSCEL','invalid cell status code.',4)

!   ===========================================================================

  END IF
! END OF CELL STATUS CODE

! =============================================================================

END DO
! END OF LOOP OVER CELLS

! =============================================================================

! DEAL WITH REMAINING CELL FACE FLUXES
! ------------------------------------

! INITIALISE PREVIOUS CELL INDEX
iocell = 0

! LOOP OVER FACE NEIGHBOUR HALO CELLS
! -----------------------------------
DO jrncel = 1, nrncel

! =============================================================================

! CELL INDEXING
  jcell = nrnloc(jrncel)
  wk%icell = jcell

! CHECK PREVIOUS CELL
  IF(wk%icell /= iocell)THEN

!   CELL FACE STATUS CODES
    iscode = nscode(wk%icell)
    ifcode(nfwest) = MOD(iscode,nsbase)
    iscode = iscode/nsbase
    ifcode(nfeast) = MOD(iscode,nsbase)
    iscode = iscode/nsbase
    ifcode(nfsuth) = MOD(iscode,nsbase)
    iscode = iscode/nsbase
    ifcode(nfnrth) = MOD(iscode,nsbase)
    iscode = iscode/nsbase
    ifcode(nflowr) = MOD(iscode,nsbase)
    iscode = iscode/nsbase
    ifcode(nfuppr) = MOD(iscode,nsbase)

!   RECONSTRUCTION
!   --------------
    IF(nrepol(wk%icell) > 0)CALL crestr(wk)
    IF(nrepol(wk%icell) <= 0)CALL crepol(wk)
!   RSC ADAPTIVE INTERVALS
    IF(fladnt)CALL cresum(wk)
!   RSC RENO+ IMPLEMENTATION
    IF(flteno)CALL crspol(wk)
    CALL cevlgp(wk,ifcode)

!   PREVIOUS CELL INDEX
    iocell = wk%icell

  END IF

! FACE INDEXING
  jface = nrnfac(jrncel)

! CELL FACE STATUS CODE
  ifcode(jface) = nrncod(jrncel)

! -----------------------------------------------------------------------------

  IF(ifcode(jface) == nclean)THEN

!   EVALUATE CLEAN CELL FACE FLUXES
    CALL cfluxf(wk,jface)

  ELSE IF(ifcode(jface) == n2htoh)THEN

!   EVALUATE CELL FACE FLUXES FOR 2H TO H SIZE TRANSITION
    CALL c2h2hf(wk,jface)

  ELSE IF(ifcode(jface) >= nhto2h)THEN

!   EVALUATE CELL FACE FLUXES FOR H TO 2H SIZE TRANSITION
    CALL ch22hf(wk,jface,ifcode)

  ELSE IF(ifcode(jface) >= nbcond)THEN

!   EVALUATE CELL FACE FLUXES FOR BOUNDARY FACE
    CALL cflbcf(wk,jface,ifcode)

  ELSE

!   ERROR CONDITION - invalid cell face code
    CALL erhand('RHSCEL','invalid cell face code.',4)

  END IF

! -----------------------------------------------------------------------------

END DO
! END OF LOOP OVER FACE NEIGHBOUR HALO CELLS

! =============================================================================


RETURN
END SUBROUTINE rhscel
