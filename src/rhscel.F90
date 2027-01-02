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
! 02-JAN-2027:  JL CELL FACE FLUXES IN A SEPARATE LOOP
! 02-JAN-2027:  JL OPENMP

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
INTEGER :: jcell,jspec,jrncel,jface,jeface,iscode


! BEGIN
! =====

! =============================================================================

! REINITIALISE TEMPERATURE IN ALL CELLS
CALL temprs

! RSC ADAPTIVE INTERVALS
IF(fladnt)CALL cresin

! =============================================================================

! THE CELLS AND FACES IN EACH OF THE LOOPS BELOW ARE INDEPENDENT
! EACH THREAD HAS ITS OWN WORKING MEMORY, WHICH STARTS AT ZERO
!$OMP PARALLEL DEFAULT(SHARED)  &
!$OMP PRIVATE(ifcode,jcell,jspec,jrncel,jface,jeface,iscode)  &
!$OMP FIRSTPRIVATE(wk)

! RUN THROUGH ALL CELLS
! INCLUDING HALO CELLS
!$OMP DO SCHEDULE(STATIC)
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

END DO
!$OMP END DO
! END OF RUN THROUGH ALL CELLS

! =============================================================================

! LOOP OVER ALL CELLS
! -------------------
!$OMP DO SCHEDULE(GUIDED)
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

! STORE THE CELL FACE VALUES
! --------------------------
  CALL cfstor(wk)

! =============================================================================

! BOUNDARY FACE FLUXES
! --------------------
  DO jface = 1, nface
    IF(ifcode(jface) >= nbcond .AND. ifcode(jface) < nhto2h)  &
        CALL cflbcf(wk,jface,ifcode)
  END DO

! =============================================================================

END DO
!$OMP END DO
! END OF LOOP OVER CELLS

! =============================================================================

! STORE THE CELL FACE VALUES OF THE FACE NEIGHBOUR HALO CELLS
! -----------------------------------------------------------

! LOOP OVER FACE NEIGHBOUR HALO CELLS
! -----------------------------------
!$OMP DO SCHEDULE(GUIDED)
DO jrncel = 1, nrncel

! =============================================================================

! CELL INDEXING
  jcell = nrnloc(jrncel)

! THE LIST IS SORTED: TAKE EACH CELL ONLY ONCE
  IF(jrncel > 1)THEN
    IF(nrnloc(jrncel-1) == jcell)CYCLE
  END IF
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

! RECONSTRUCTION
! --------------
  IF(nrepol(wk%icell) > 0)CALL crestr(wk)
  IF(nrepol(wk%icell) <= 0)CALL crepol(wk)
! RSC ADAPTIVE INTERVALS
  IF(fladnt)CALL cresum(wk)
! RSC RENO+ IMPLEMENTATION
  IF(flteno)CALL crspol(wk)
  CALL cevlgp(wk,ifcode)

! STORE THE CELL FACE VALUES
  CALL cfstor(wk)

! =============================================================================

END DO
!$OMP END DO
! END OF LOOP OVER FACE NEIGHBOUR HALO CELLS

! =============================================================================

! CELL FACE FLUXES
! ----------------
! EVERY FACE IS INDEPENDENT OF ALL THE OTHERS
!$OMP DO SCHEDULE(STATIC)
DO jeface = 1, iefhwm
  CALL cfluxf(jeface)
END DO
!$OMP END DO

! ADD THE FLUXES TO THE CELLS
! ---------------------------
! EVERY CELL IS INDEPENDENT OF ALL THE OTHERS
!$OMP DO SCHEDULE(STATIC)
DO jcell = 1, ncell
  CALL cfsumm(jcell)
END DO
!$OMP END DO

!$OMP END PARALLEL

! =============================================================================

! RSC ADAPTIVE INTERVALS
IF(fladnt)CALL cresad

! =============================================================================


RETURN
END SUBROUTINE rhscel
