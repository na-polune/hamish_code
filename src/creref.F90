SUBROUTINE creref(wk)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CREREF
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 13-JUN-2017:  CREATED
! 31-OCT-2020:  RSC REVISED STORAGE FOR STENCILS
! 06-MAR-2022:  RSC BUG FIX ZERO DOMAIN LENGTH
! 28-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 24-JUL-2024:  RSC UPDATED FOR EXTRA PERFORMANCE
! 02-DEC-2024:  RSC BUG FIX GLOBAL DOMAIN LENGTH
! 01-JAN-2027:  JL WORKING MEMORY PASSED AS AN ARGUMENT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! POLYNOMIAL RECONSTRUCTION IN EACH CELL
! FOR REFINEMENT/DEREFINEMENT CRITERIA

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
! RSC BUG FIX ZERO DOMAIN LENGTH
DOUBLE PRECISION :: gdltol
PARAMETER(gdltol = 1.0D-10)


! ARGUMENT
! ========
TYPE(cell_work_type), INTENT(INOUT) :: wk


! LOCAL DATA
! ==========
DOUBLE PRECISION :: amatrx(ncstmx,npcfmx)
DOUBLE PRECISION :: vmatrx(npcfmx,npcfmx)
DOUBLE PRECISION :: bvectr(ncstmx)
DOUBLE PRECISION :: wvectr(npcfmx),owvect(npcfmx)
DOUBLE PRECISION :: tvectr(npcfmx)
DOUBLE PRECISION :: xcentc,ycentc,zcentc,ccsize,ocsize
DOUBLE PRECISION :: xstenc,ystenc,zstenc,cssize
DOUBLE PRECISION :: hcterm,hsterm,hsxtra,hsdiff
DOUBLE PRECISION :: store1,store2,store3,store4
DOUBLE PRECISION :: dfcent,ufcent,efcent,tfcent,pfcent,yfcent
DOUBLE PRECISION :: thresh,wvcmax
INTEGER :: nslocl(ncstmx)
INTEGER :: njsten,nkpoly
INTEGER :: jclevl,jcsten,jscell,jslevl,jcomp,jspec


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

! CENTRAL CELL COORDINATES AND SIZE
xcentc = xyzcen(1,icell)
ycentc = xyzcen(2,icell)
zcentc = xyzcen(3,icell)
jclevl = nlevel(icell)
ccsize = hcsize(jclevl)
ocsize = ovsize(jclevl)

! CENTRAL CELL SIZE TERM
hcterm = twlfth

! =============================================================================

! POLYNOMIAL COEFFICIENTS
! -----------------------

! ASSEMBLE THE COEFFICIENT MATRIX
! -------------------------------

! STENCIL SIZE AND NUMBER OF POLYNOMIAL COEFFICIENTS
njsten = nosstn(icell)
nkpoly = npcac4

! LOCAL COPY OF STENCIL
jscell = nisstn(icell)
DO jcsten = 1, njsten
  nslocl(jcsten) = nssten(jscell)
  jscell = jscell + 1
END DO

! FOURTH ORDER

! RUN THROUGH THE STENCIL
DO jcsten = 1, njsten

! STENCIL CELL COORDINATES AND SIZE
! RSC BUG FIX ZERO DOMAIN LENGTH
! RSC BUG FIX GLOBAL DOMAIN LENGTH
  jscell = nslocl(jcsten)
  xstenc = xyzcen(1,jscell) - xcentc
!  xstenc = xstenc - xgdlen*nint(xstenc/xgdlen)
  xstenc = xstenc - xgphyr*nint(xstenc/xgphyr)
  xstenc = xstenc*ocsize
  ystenc = xyzcen(2,jscell) - ycentc
!  ystenc = ystenc - ygdlen*nint(ystenc/(ygdlen + gdltol))
  ystenc = ystenc - ygphyr*nint(ystenc/(ygphyr + gdltol))
  ystenc = ystenc*ocsize
  zstenc = xyzcen(3,jscell) - zcentc
!  zstenc = zstenc - zgdlen*nint(zstenc/(zgdlen + gdltol))
  zstenc = zstenc - zgphyr*nint(zstenc/(zgphyr + gdltol))
  zstenc = zstenc*ocsize
  jslevl = nlevel(jscell)
  cssize = hcsize(jslevl)*ocsize

! STENCIL CELL SIZE TERMS
  hsterm = twlfth*cssize*cssize
  hsxtra = two*hsterm
  hsdiff = hsterm - hcterm

! COEFFICIENT MATRIX ELEMENTS
  amatrx(jcsten,1) = xstenc
  store1 = xstenc*xstenc
  amatrx(jcsten,2) = store1 + hsdiff
  store1 = store1 + hsterm
  amatrx(jcsten,3) = (store1 + hsxtra)*xstenc

  amatrx(jcsten,4) = ystenc
  store4 = ystenc*xstenc
  amatrx(jcsten,5) = store4
  store2 = ystenc*ystenc
  amatrx(jcsten,6) = store2 + hsdiff
  amatrx(jcsten,7) = store1*ystenc
  store2 = store2 + hsterm
  amatrx(jcsten,8) = store2*xstenc
  amatrx(jcsten,9) = (store2 + hsxtra)*ystenc

  amatrx(jcsten,10) = zstenc
  amatrx(jcsten,11) = zstenc*xstenc
  amatrx(jcsten,12) = zstenc*ystenc
  store3 = zstenc*zstenc
  amatrx(jcsten,13) = store3 + hsdiff
  amatrx(jcsten,14) = store1*zstenc
  amatrx(jcsten,15) = store4*zstenc
  store3 = store3 + hsterm
  amatrx(jcsten,16) = store3*xstenc
  amatrx(jcsten,17) = store2*zstenc
  amatrx(jcsten,18) = store3*ystenc
  amatrx(jcsten,19) = (store3 + hsxtra)*zstenc

END DO
! RUN THROUGH THE STENCIL

! -----------------------------------------------------------------------------

! COMPUTE THE MOORE-PENROSE PSEUDO-INVERSE
! ----------------------------------------

! SINGULAR VALUE DECOMPOSITION
CALL svdcmp(amatrx,njsten,nkpoly,ncstmx,npcfmx,wvectr,vmatrx)

! -----------------------------------------------------------------------------

! EDIT THE SINGULAR VALUES, GIVEN A TOLERANCE
! ------------------------
wvcmax = MAXVAL(wvectr(1:nkpoly))
thresh = tolsvd*wvcmax
owvect(1:nkpoly) = zero
WHERE (wvectr(1:nkpoly) >= thresh) owvect(1:nkpoly) = one/wvectr(1:nkpoly)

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

tvectr(1:nkpoly) = MATMUL(bvectr(1:njsten),amatrx(1:njsten,1:nkpoly))
tvectr(1:nkpoly) = tvectr(1:nkpoly)*owvect(1:nkpoly)

pcoefd(1:nkpoly) = MATMUL(vmatrx(1:nkpoly,1:nkpoly),tvectr(1:nkpoly))
pcoefd(0) = dfcent - twlfth*(pcoefd(2) + pcoefd(6) + pcoefd(13))
pcodfd(0:nkpoly) = pcoefd(0:nkpoly)

! -----------------------------------------------------------------------------

! VELOCITY
! --------
DO jcomp = 1, ncomp

  ufcent = usor(jcomp,icell)
  DO jcsten = 1, njsten
    jscell = nslocl(jcsten)
    bvectr(jcsten) = usor(jcomp,jscell) - ufcent
  END DO

  tvectr(1:nkpoly) = MATMUL(bvectr(1:njsten),amatrx(1:njsten,1:nkpoly))
  tvectr(1:nkpoly) = tvectr(1:nkpoly)*owvect(1:nkpoly)

  pcoefu(1:nkpoly,jcomp) = MATMUL(vmatrx(1:nkpoly,1:nkpoly),tvectr(1:nkpoly))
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

tvectr(1:nkpoly) = MATMUL(bvectr(1:njsten),amatrx(1:njsten,1:nkpoly))
tvectr(1:nkpoly) = tvectr(1:nkpoly)*owvect(1:nkpoly)

pcoefe(1:nkpoly) = MATMUL(vmatrx(1:nkpoly,1:nkpoly),tvectr(1:nkpoly))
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

tvectr(1:nkpoly) = MATMUL(bvectr(1:njsten),amatrx(1:njsten,1:nkpoly))
tvectr(1:nkpoly) = tvectr(1:nkpoly)*owvect(1:nkpoly)

pcoeft(1:nkpoly) = MATMUL(vmatrx(1:nkpoly,1:nkpoly),tvectr(1:nkpoly))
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

tvectr(1:nkpoly) = MATMUL(bvectr(1:njsten),amatrx(1:njsten,1:nkpoly))
tvectr(1:nkpoly) = tvectr(1:nkpoly)*owvect(1:nkpoly)

pcoefp(1:nkpoly) = MATMUL(vmatrx(1:nkpoly,1:nkpoly),tvectr(1:nkpoly))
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

  tvectr(1:nkpoly) = MATMUL(bvectr(1:njsten),amatrx(1:njsten,1:nkpoly))
  tvectr(1:nkpoly) = tvectr(1:nkpoly)*owvect(1:nkpoly)

  pcoefy(1:nkpoly,jspec) = MATMUL(vmatrx(1:nkpoly,1:nkpoly),tvectr(1:nkpoly))
  pcoefy(0,jspec) = yfcent  &
      - twlfth*(pcoefy(2,jspec) + pcoefy(6,jspec) + pcoefy(13,jspec))
  pcodfy(0:nkpoly,jspec) = pcoefy(0:nkpoly,jspec)

END DO

! =============================================================================


END ASSOCIATE

RETURN
END SUBROUTINE creref
