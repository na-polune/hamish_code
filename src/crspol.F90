SUBROUTINE crspol(wk)

! *****************************************************************************

! CRSPOL
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 28-FEB-2025:  CREATED
! 01-JAN-2027:  JL WORKING MEMORY PASSED AS AN ARGUMENT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! RENO+ IMPLEMENTATION
! POLYNOMIAL RECONSTRUCTION IN EACH CELL
! FOR SECTORAL STENCILS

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
DOUBLE PRECISION, PARAMETER :: gdltol = 1.0D-10
DOUBLE PRECISION, PARAMETER :: tolsvd = 1.0D-5
DOUBLE PRECISION, PARAMETER :: smitol = 1.0D-20
DOUBLE PRECISION, PARAMETER :: smftol = 1.0D-5
!DOUBLE PRECISION, PARAMETER :: smitol = 1.0D-10
DOUBLE PRECISION, PARAMETER :: ctspow = 6.0D0
!DOUBLE PRECISION, PARAMETER :: ctspar = 1.0D-5
DOUBLE PRECISION, PARAMETER :: ctspar = 1.0D-6
!DOUBLE PRECISION, PARAMETER :: ctspar = 1.0D-7
DOUBLE PRECISION, PARAMETER :: ctlpar = 1.0D4
!DOUBLE PRECISION, PARAMETER :: bigfac = 1.0D5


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
DOUBLE PRECISION :: pcoloc(0:npcfmx)
DOUBLE PRECISION :: smindy(nspcmx,0:nfacmx)
DOUBLE PRECISION :: smindu(ncmpmx,0:nfacmx)
DOUBLE PRECISION :: smindd(0:nfacmx),sminde(0:nfacmx)
DOUBLE PRECISION :: weigty(nspcmx,0:nfacmx)
DOUBLE PRECISION :: weigtu(ncmpmx,0:nfacmx)
DOUBLE PRECISION :: weigtd(0:nfacmx),weigte(0:nfacmx),weigtm(0:nfacmx)
DOUBLE PRECISION :: ctlmda(0:nfacmx)
DOUBLE PRECISION :: wtsumy(nspcmx)
DOUBLE PRECISION :: wtsumu(ncmpmx)
DOUBLE PRECISION :: wtsumd,wtsume,wtsumm
DOUBLE PRECISION :: taufac
DOUBLE PRECISION :: xcentc,ycentc,zcentc,ccsize,ocsize
DOUBLE PRECISION :: xstenc,ystenc,zstenc
DOUBLE PRECISION :: dfcent,ufcent,efcent,yfcent
DOUBLE PRECISION :: thresh,wvcmax
DOUBLE PRECISION :: fornow
DOUBLE PRECISION :: smdtol,smutol,smetol,smytol
INTEGER :: nslocc(ncstmx,nfacmx)
INTEGER :: njstec(nfacmx)
INTEGER :: njsten,nkpoly
INTEGER :: jclevl,jcsten,jscell,jcomp,jspec
INTEGER :: jkpoly,jkpol1,jkpol2,jndsmi
INTEGER :: issect,jsecno,ngamsm
INTEGER :: jsecin,nsecin


! BEGIN
! =====

ASSOCIATE(icell => wk%icell, pcoefy => wk%pcoefy, pcoefu => wk%pcoefu,  &
          pcoefd => wk%pcoefd, pcoefe => wk%pcoefe, pcosfy => wk%pcosfy,  &
          pcosfu => wk%pcosfu, pcosfd => wk%pcosfd, pcosfe => wk%pcosfe)

! =============================================================================

! SMOOTHNESS INDICATOR NORMALISING FACTORS
smdtol = smftol*drin*drin
smutol = smftol*1.0D5
smetol = smftol*erin*erin
smytol = smftol

! SMOOTHNESS INDICATORS
smindd = zero
smindu = zero
sminde = zero
smindy = zero

! CENTRAL STENCIL
DO jndsmi = 1, nndsm4

  jkpol1 = indsm4(1,jndsmi)
  jkpol2 = indsm4(2,jndsmi)
  smindd(0) = smindd(0) + bsimat(jndsmi)*pcoefd(jkpol1)*pcoefd(jkpol2)
  DO jcomp = 1, ncomp
    smindu(jcomp,0) = smindu(jcomp,0)  &
                    + bsimat(jndsmi)*pcoefu(jkpol1,jcomp)*pcoefu(jkpol2,jcomp)
  END DO
  sminde(0) = sminde(0) + bsimat(jndsmi)*pcoefe(jkpol1)*pcoefe(jkpol2)
  DO jspec = 1, nspec
    smindy(jspec,0) = smindy(jspec,0)  &
                    + bsimat(jndsmi)*pcoefy(jkpol1,jspec)*pcoefy(jkpol2,jspec)
  END DO

END DO

! =============================================================================

! SECTORAL STENCILS
! -----------------

! CENTRAL CELL COORDINATES AND SIZE
xcentc = xyzcen(1,icell)
ycentc = xyzcen(2,icell)
zcentc = xyzcen(3,icell)
jclevl = nlevel(icell)
ccsize = hcsize(jclevl)
ocsize = ovsize(jclevl)

! -----------------------------------------------------------------------------

! LOCAL COPY OF SECTORAL STENCILS
njsten = nosstn(icell)
jscell = nisstn(icell)
njstec = 0
DO jcsten = 1, njsten
  issect = int(nssect(jscell),kind=int8)
  issect = nsctbl(issect)
  DO WHILE (issect > 0)
    jsecno = MOD(issect,nstbas)
    njstec(jsecno) = njstec(jsecno) + 1
    nslocc(njstec(jsecno),jsecno) = nssten(jscell)
    issect = issect/nstbas
  END DO
  jscell = jscell + 1
END DO

! -----------------------------------------------------------------------------

! RUN THROUGH THE SECTORS
jsecin = 0
DO jsecno = 1, nface

! CHECK SECTORAL STENCIL SIZE
  njsten = njstec(jsecno)
  IF(njsten >= njsec2)THEN

!   SECTOR INDEX
    jsecin = jsecin + 1
    
!   SECOND ORDER
    nkpoly = npcac2

!   RUN THROUGH THE SECTORAL STENCIL
    DO jcsten = 1, njsten

      jscell = nslocc(jcsten,jsecno)
      xstenc = xyzcen(1,jscell) - xcentc
      xstenc = xstenc - xgphyr*nint(xstenc/xgphyr)
      xstenc = xstenc*ocsize
      ystenc = xyzcen(2,jscell) - ycentc
      ystenc = ystenc - ygphyr*nint(ystenc/(ygphyr + gdltol))
      ystenc = ystenc*ocsize
      zstenc = xyzcen(3,jscell) - zcentc
      zstenc = zstenc - zgphyr*nint(zstenc/(zgphyr + gdltol))
      zstenc = zstenc*ocsize

!     COEFFICIENT MATRIX ELEMENTS
      amatrx(jcsten,1) = xstenc
      amatrx(jcsten,2) = ystenc
      amatrx(jcsten,3) = zstenc

    END DO
!   RUN THROUGH THE SECTORAL STENCIL
  
!   ---------------------------------------------------------------------------

!   SINGULAR VALUE DECOMPOSITION
    CALL svdcmp(amatrx,njsten,nkpoly,ncstmx,npcfmx,wvectr,vmatrx)

!   ---------------------------------------------------------------------------

!   EDIT THE SINGULAR VALUES, GIVEN A TOLERANCE
    wvcmax = MAXVAL(wvectr(1:nkpoly))
    thresh = tolsvd*wvcmax
    owvect(1:nkpoly) = zero
    WHERE (wvectr(1:nkpoly) >= thresh) owvect(1:nkpoly) = one/wvectr(1:nkpoly)

!   ---------------------------------------------------------------------------

!   DENSITY
!   -------
    dfcent = dsor(icell)
    DO jcsten = 1, njsten
      jscell = nslocc(jcsten,jsecno)
      bvectr(jcsten) = dsor(jscell) - dfcent
    END DO

    tvectr(1:nkpoly) = MATMUL(bvectr(1:njsten),amatrx(1:njsten,1:nkpoly))
    tvectr(1:nkpoly) = tvectr(1:nkpoly)*owvect(1:nkpoly)

    pcoloc(1:nkpoly) = MATMUL(vmatrx(1:nkpoly,1:nkpoly),tvectr(1:nkpoly))
    pcoloc(0) = dfcent
    pcosfd(0:nkpoly,jsecin) = pcoloc(0:nkpoly)

    smindd(jsecin) = DOT_PRODUCT(pcoloc(1:nkpoly),pcoloc(1:nkpoly))

!   ---------------------------------------------------------------------------

!   VELOCITY
!   --------
    DO jcomp = 1, ncomp

      ufcent = usor(jcomp,icell)
      DO jcsten = 1, njsten
        jscell = nslocc(jcsten,jsecno)
        bvectr(jcsten) = usor(jcomp,jscell) - ufcent
      END DO

      tvectr(1:nkpoly) = MATMUL(bvectr(1:njsten),amatrx(1:njsten,1:nkpoly))
      tvectr(1:nkpoly) = tvectr(1:nkpoly)*owvect(1:nkpoly)

      pcoloc(1:nkpoly) = MATMUL(vmatrx(1:nkpoly,1:nkpoly),tvectr(1:nkpoly))
      pcoloc(0) = ufcent
      pcosfu(0:nkpoly,jcomp,jsecin) = pcoloc(0:nkpoly)

      smindu(jcomp,jsecin) = DOT_PRODUCT(pcoloc(1:nkpoly),pcoloc(1:nkpoly))

    END DO

!   ---------------------------------------------------------------------------

!   INTERNAL ENERGY
!   ---------------
    efcent = esor(icell)
    DO jcsten = 1, njsten
      jscell = nslocc(jcsten,jsecno)
      bvectr(jcsten) = esor(jscell) - efcent
    END DO

    tvectr(1:nkpoly) = MATMUL(bvectr(1:njsten),amatrx(1:njsten,1:nkpoly))
    tvectr(1:nkpoly) = tvectr(1:nkpoly)*owvect(1:nkpoly)

    pcoloc(1:nkpoly) = MATMUL(vmatrx(1:nkpoly,1:nkpoly),tvectr(1:nkpoly))
    pcoloc(0) = efcent
    pcosfe(0:nkpoly,jsecin) = pcoloc(0:nkpoly)

    sminde(jsecin) = DOT_PRODUCT(pcoloc(1:nkpoly),pcoloc(1:nkpoly))

!   ---------------------------------------------------------------------------

!   SPECIES MASS FRACTION
!   ---------------------
    DO jspec = 1, nspec

      yfcent = ysor(jspec,icell)
      DO jcsten = 1, njsten
        jscell = nslocc(jcsten,jsecno)
        bvectr(jcsten) = ysor(jspec,jscell) - yfcent
      END DO

      tvectr(1:nkpoly) = MATMUL(bvectr(1:njsten),amatrx(1:njsten,1:nkpoly))
      tvectr(1:nkpoly) = tvectr(1:nkpoly)*owvect(1:nkpoly)

      pcoloc(1:nkpoly) = MATMUL(vmatrx(1:nkpoly,1:nkpoly),tvectr(1:nkpoly))
      pcoloc(0) = yfcent
      pcosfy(0:nkpoly,jspec,jsecin) = pcoloc(0:nkpoly)

      smindy(jspec,jsecin) = DOT_PRODUCT(pcoloc(1:nkpoly),pcoloc(1:nkpoly))

    END DO

!   ---------------------------------------------------------------------------

  END IF
! CHECK SECTORAL STENCIL SIZE

END DO
! RUN THROUGH THE SECTORS
nsecin = jsecin

! =============================================================================

! NORMALISE THE SMOOTHNESS INDICATORS
DO jsecno = 0, nsecin
  fornow = smindd(jsecno)
  smindd(jsecno) = fornow*fornow/(fornow + smdtol)
  DO jcomp = 1, ncomp
    fornow = smindu(jcomp,jsecno)
    smindu(jcomp,jsecno) = fornow*fornow/(fornow + smutol)
  END DO
  fornow = sminde(jsecno)
  sminde(jsecno) = fornow*fornow/(fornow + smetol)
  DO jspec = 1, nspec
    fornow = smindy(jspec,jsecno)
    smindy(jspec,jsecno) = fornow*fornow/(fornow + smytol)
  END DO
END DO

! CTENO
weigtd = zero
weigtu = zero
weigte = zero
weigty = zero

taufac = one/(ctlpar*REAL(nsecin))
ctlmda = taufac
ctlmda(0) = one - one/ctlpar
DO jsecno = 0, nsecin

  weigtd(jsecno) = EXP(-ctspow*LOG(smindd(jsecno) + smitol))
  weigtd(jsecno) = ctlmda(jsecno)*weigtd(jsecno)

  DO jcomp = 1, ncomp
    weigtu(jcomp,jsecno) = EXP(-ctspow*LOG(smindu(jcomp,jsecno) + smitol))
    weigtu(jcomp,jsecno) = ctlmda(jsecno)*weigtu(jcomp,jsecno)
  END DO

  weigte(jsecno) = EXP(-ctspow*LOG(sminde(jsecno) + smitol))
  weigte(jsecno) = ctlmda(jsecno)*weigte(jsecno)

  DO jspec = 1, nspec
    weigty(jspec,jsecno) = EXP(-ctspow*LOG(smindy(jspec,jsecno) + smitol))
    weigty(jspec,jsecno) = ctlmda(jsecno)*weigty(jspec,jsecno)
  END DO

END DO

!! CTENOZ
!taufac = one/(ctlpar*REAL(nsecin))
!ctlmda = taufac
!ctlmda(0) = one - one/ctlpar
!DO jsecno = 0, nsecin
!
!  taufac = zero
!  DO ksecno = 1, nface
!    taufac = taufac + ABS(smindd(ksecno) - smindd(0))
!  END DO
!  taufac = taufac/REAL(nface)
!  taufac = taufac + smitol
!  taufac = taufac**ctspow
!  weigtd(jsecno) = one + taufac/(smindd(jsecno) + smitol)
!  weigtd(jsecno) = ctlmda(jsecno)*weigtd(jsecno)
!
!  DO jcomp = 1, ncomp
!    taufac = zero
!    DO ksecno = 1, nface
!      taufac = taufac + ABS(smindu(jcomp,ksecno) - smindu(jcomp,0))
!    END DO
!    taufac = taufac/REAL(nface)
!    taufac = taufac + smitol
!    taufac = taufac**ctspow
!    weigtu(jcomp,jsecno) = one + taufac/(smindu(jcomp,jsecno) + smitol)
!    weigtu(jcomp,jsecno) = ctlmda(jsecno)*weigtu(jcomp,jsecno)
!  END DO
!
!  taufac = zero
!  DO ksecno = 1, nface
!    taufac = taufac + ABS(sminde(ksecno) - sminde(0))
!  END DO
!  taufac = taufac/REAL(nface)
!  taufac = taufac + smitol
!  taufac = taufac**ctspow
!  weigte(jsecno) = one + taufac/(sminde(jsecno) + smitol)
!  weigte(jsecno) = ctlmda(jsecno)*weigte(jsecno)
!
!  DO jspec = 1, nspec
!    taufac = zero
!    DO ksecno = 1, nface
!      taufac = taufac + ABS(smindy(jspec,ksecno) - smindy(jspec,0))
!    END DO
!    taufac = taufac/REAL(nface)
!    taufac = taufac + smitol
!    taufac = taufac**ctspow
!    weigty(jspec,jsecno) = one + taufac/(smindy(jspec,jsecno) + smitol)
!    weigty(jspec,jsecno) = ctlmda(jsecno)*weigty(jspec,jsecno)
!  END DO
!
!END DO

wtsumd = SUM(weigtd(0:nsecin))
DO jcomp = 1, ncomp
  wtsumu(jcomp) = SUM(weigtu(jcomp,0:nsecin))
END DO
wtsume = SUM(weigte(0:nsecin))
DO jspec = 1, nspec
  wtsumy(jspec) = SUM(weigty(jspec,0:nsecin))
END DO

! -----------------------------------------------------------------------------

! RIGOROUS TRUNCATION
taufac = ctspar*wtsumd
WHERE(weigtd(0:nsecin) <  taufac)weigtd(0:nsecin) = zero
WHERE(weigtd(0:nsecin) >= taufac)weigtd(0:nsecin) = one

DO jcomp = 1, ncomp
  weigtm(0:nsecin) = weigtu(jcomp,0:nsecin)
  taufac = ctspar*wtsumu(jcomp)
  WHERE(weigtm(0:nsecin) <  taufac)weigtm(0:nsecin) = zero
  WHERE(weigtm(0:nsecin) >= taufac)weigtm(0:nsecin) = one
  weigtu(jcomp,0:nsecin) = weigtm(0:nsecin)
END DO

taufac = ctspar*wtsume
WHERE(weigte(0:nsecin) <  taufac)weigte(0:nsecin) = zero
WHERE(weigte(0:nsecin) >= taufac)weigte(0:nsecin) = one

DO jspec = 1, nspec
  weigtm(0:nsecin) = weigty(jspec,0:nsecin)
  taufac = ctspar*wtsumy(jspec)
  WHERE(weigtm(0:nsecin) <  taufac)weigtm(0:nsecin) = zero
  WHERE(weigtm(0:nsecin) >= taufac)weigtm(0:nsecin) = one
  weigty(jspec,0:nsecin) = weigtm(0:nsecin)
END DO

! -----------------------------------------------------------------------------

! CHECK SMOOTHNESS OF CENTRAL STENCIL
!wtsumm = weigtd(0)
wtsumm = weigtd(0) + weigte(0)
wtsumm = wtsumm + SUM(weigtu(1:ncomp,0))
wtsumm = wtsumm + SUM(weigty(1:nspec,0))
ngamsm = NINT(wtsumm)
  
! -----------------------------------------------------------------------------

IF(ngamsm < 2+ncomp+nspec)THEN

! CENTRAL STENCIL IS NOT SMOOTH: USE SECTORAL STENCILS
  weigtd(0) = zero

! FIND THE WORST-CASE SET OF SECTORAL STENCILS
! EVALUATE TENO WEIGHTS
  DO jsecno = 1, nsecin
    wtsumm = one
    wtsumm = MIN(wtsumm,weigtd(jsecno))
    DO jcomp = 1,ncomp
      wtsumm = MIN(wtsumm,weigtu(jcomp,jsecno))
    END DO
    wtsumm = MIN(wtsumm,weigte(jsecno))
    DO jspec = 1,nspec
      wtsumm = MIN(wtsumm,weigty(jspec,jsecno))
    END DO
    weigtd(jsecno) = wtsumm
  END DO

! -----------------------------------------------------------------------------

! EVALUATE TENO COEFFICIENTS
  pcoefd = zero
  pcoefu = zero
  pcoefe = zero
  pcoefy = zero

  DO jsecno = 1, nsecin

    DO jkpol2 = 1, npcac2
      jkpoly = nkpmap(jkpol2)
      pcoefd(jkpoly) = pcoefd(jkpoly) + weigtd(jsecno)*pcosfd(jkpol2,jsecno)
    END DO

    DO jcomp = 1, ncomp
      DO jkpol2 = 1, npcac2
        jkpoly = nkpmap(jkpol2)
        pcoefu(jkpoly,jcomp) = pcoefu(jkpoly,jcomp)  &
                             + weigtd(jsecno)*pcosfu(jkpol2,jcomp,jsecno)
      END DO
    END DO

    DO jkpol2 = 1, npcac2
      jkpoly = nkpmap(jkpol2)
      pcoefe(jkpoly) = pcoefe(jkpoly) + weigtd(jsecno)*pcosfe(jkpol2,jsecno)
    END DO

    DO jspec = 1, nspec
      DO jkpol2 = 1, npcac2
        jkpoly = nkpmap(jkpol2)
        pcoefy(jkpoly,jspec) = pcoefy(jkpoly,jspec)  &
                             + weigtd(jsecno)*pcosfy(jkpol2,jspec,jsecno)
      END DO
    END DO

  END DO

! APPLY THE LIMITER
  CALL crelim(wk)
  
!! SWITCH TO 1ST ORDER
!  pcoefd = zero
!  pcoefu = zero
!  pcoefe = zero
!  pcoefy = zero

! CENTRAL COEFFICIENTS
  pcoefd(0) = dsor(icell)
  pcoefu(0,1:ncomp) = usor(1:ncomp,icell)
  pcoefe(0) = esor(icell)
  pcoefy(0,1:nspec) = ysor(1:nspec,icell)

! -----------------------------------------------------------------------------

END IF
! CHECK SMOOTHNESS OF CENTRAL STENCIL

! =============================================================================


END ASSOCIATE

RETURN
END SUBROUTINE crspol
