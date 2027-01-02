SUBROUTINE creres(wk)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CRERES
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 11-NOV-2018:  CREATED
! 31-OCT-2020:  RSC REVISED STORAGE OF STENCILS
! 23-JUL-2024:  RSC UPDATED FOR EXTRA PERFORMANCE
! 01-JAN-2027:  JL WORKING MEMORY PASSED AS AN ARGUMENT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! POLYNOMIAL RECONSTRUCTION IN EACH CELL
! FOR REFINEMENT/DEREFINEMENT CRITERIA
! USING STORED MOORE-PENROSE PSEUDO-INVERSE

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
DOUBLE PRECISION :: tolsvd
PARAMETER(tolsvd = 1.0D-5)


! ARGUMENT
! ========
TYPE(cell_work_type), INTENT(INOUT) :: wk


! LOCAL DATA
! ==========
DOUBLE PRECISION :: ampinv(ncstmx,npcfmx)
DOUBLE PRECISION :: bvectr(ncstmx)
DOUBLE PRECISION :: yfcent,ufcent
DOUBLE PRECISION :: dfcent,efcent
DOUBLE PRECISION :: tfcent,pfcent
INTEGER :: nslocl(ncstmx)
INTEGER :: njsten,nkpoly
INTEGER :: jscell,jcsten,jkpoly,jcomp,jspec
INTEGER :: invndx,jstinv


! BEGIN
! =====

ASSOCIATE(icell => wk%icell, pcoefy => wk%pcoefy, pcoefu => wk%pcoefu,  &
          pcoefd => wk%pcoefd, pcoefe => wk%pcoefe, pcoeft => wk%pcoeft,  &
          pcoefp => wk%pcoefp, pcodfy => wk%pcodfy, pcodfu => wk%pcodfu,  &
          pcodfd => wk%pcodfd, pcodfe => wk%pcodfe, pcodft => wk%pcodft,  &
          pcodfp => wk%pcodfp)

! =============================================================================

! PRELIMINARIES
! -------------
invndx = nrepol(icell)
njsten = nosstn(icell)
nkpoly = npcac4

! LOCAL COPY OF STENCIL
jscell = nisstn(icell)
DO jcsten = 1, njsten
  nslocl(jcsten) = nssten(jscell)
  jscell = jscell + 1
END DO

! LOCAL COPY OF MOORE-PENROSE PSEUDO-INVERSE
jstinv = nistnv(invndx)
DO jkpoly = 1, nkpoly
  DO jcsten = 1, njsten
    ampinv(jcsten,jkpoly) = amplib(jstinv)
    jstinv = jstinv + 1
  END DO
END DO

! -----------------------------------------------------------------------------

! EVALUATE THE POLYNOMIAL COEFFICIENTS
! ------------------------------------

! DENSITY
! -------
dfcent = dsor(icell)
DO jcsten = 1, njsten
  jscell = nslocl(jcsten)
  bvectr(jcsten) = dsor(jscell) - dfcent
END DO
pcoefd(1:nkpoly) = MATMUL(bvectr(1:njsten),ampinv(1:njsten,1:nkpoly))
pcoefd(0) = dfcent - twlfth*(pcoefd(2) + pcoefd(6) + pcoefd(13))
pcodfd(0:nkpoly) = pcoefd(0:nkpoly)

! -----------------------------------------------------------------------------

! VELOCITY
! --------
DO jcomp = 1,ncomp

  ufcent = usor(jcomp,icell)
  DO jcsten = 1, njsten
    jscell = nslocl(jcsten)
    bvectr(jcsten) = usor(jcomp,jscell) - ufcent
  END DO
  pcoefu(1:nkpoly,jcomp) = MATMUL(bvectr(1:njsten),ampinv(1:njsten,1:nkpoly))
  pcoefu(0,jcomp) = ufcent  &
      - twlfth*(pcoefu(2,jcomp) + pcoefu(6,jcomp) + pcoefu(13,jcomp))
  pcodfu(0:nkpoly,jcomp) = pcoefu(0:nkpoly,jcomp)

END DO

! -----------------------------------------------------------------------------

! INTERNAL ENERGY
! ---------------
efcent = esor(icell)
DO jcsten = 1, njsten
  jscell = nslocl(jcsten)
  bvectr(jcsten) = esor(jscell) - efcent
END DO
pcoefe(1:nkpoly) = MATMUL(bvectr(1:njsten),ampinv(1:njsten,1:nkpoly))
pcoefe(0) = efcent - twlfth*(pcoefe(2) + pcoefe(6) + pcoefe(13))
pcodfe(0:nkpoly) = pcoefe(0:nkpoly)

! -----------------------------------------------------------------------------

! TEMPERATURE
! -----------
tfcent = trun(icell)
DO jcsten = 1, njsten
  jscell = nslocl(jcsten)
  bvectr(jcsten) = trun(jscell) - tfcent
END DO
pcoeft(1:nkpoly) = MATMUL(bvectr(1:njsten),ampinv(1:njsten,1:nkpoly))
pcoeft(0) = tfcent - twlfth*(pcoeft(2) + pcoeft(6) + pcoeft(13))
pcodft(0:nkpoly) = pcoeft(0:nkpoly)

! -----------------------------------------------------------------------------

! PRESSURE
! --------
pfcent = prun(icell)
DO jcsten = 1, njsten
  jscell = nslocl(jcsten)
  bvectr(jcsten) = prun(jscell) - pfcent
END DO
pcoefp(1:nkpoly) = MATMUL(bvectr(1:njsten),ampinv(1:njsten,1:nkpoly))
pcoefp(0) = pfcent - twlfth*(pcoefp(2) + pcoefp(6) + pcoefp(13))
pcodfp(0:nkpoly) = pcoefp(0:nkpoly)

! -----------------------------------------------------------------------------

! SPECIES MASS FRACTION
! ---------------------
DO jspec = 1, nspec

  yfcent = ysor(jspec,icell)
  DO jcsten = 1, njsten
    jscell = nslocl(jcsten)
    bvectr(jcsten) = ysor(jspec,jscell) - yfcent
  END DO
  pcoefy(1:nkpoly,jspec) = MATMUL(bvectr(1:njsten),ampinv(1:njsten,1:nkpoly))
  pcoefy(0,jspec) = yfcent  &
      - twlfth*(pcoefy(2,jspec) + pcoefy(6,jspec) + pcoefy(13,jspec))
  pcodfy(0:nkpoly,jspec) = pcoefy(0:nkpoly,jspec)

END DO

! =============================================================================


END ASSOCIATE

RETURN
END SUBROUTINE creres
