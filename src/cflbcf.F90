SUBROUTINE cflbcf(wk,iface,ifcode)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CFLBCF
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 06-MAY-2009:  CREATED
! 11-JUN-2020:  RSC MODIFIED FOR NSCBC INFLOW
! 31-JUL-2020:  RSC MODIFIED FOR MIXTURE AVERAGED TRANSPORT
! 24-FEB-2021:  RSC MODIFIED FOR NSCBC DIFFUSION TERMS
! 28-MAR-2021:  RSC MODIFIED FOR NSCBC REACTION TERMS
! 06-MAR-2022:  RSC BUG FIX INITIALISE LOCAL ARRAYS
! 15-JUN-2023:  RSC BUG FIX SORET EFFECT
! 21-JUN-2023:  RSC BUG FIX SORET EFFECT
! 31-MAR-2026:  RSC BUG FIX SORET EFFECT
! 01-JAN-2027:  JL WORKING MEMORY PASSED AS AN ARGUMENT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES CELL FACE FLUXES FOR ALL PDEs
! INCLUDES MULTIPLE SCALARS AND MULTI-STEP CHEMISTRY
! CELL FACE WITH BOUNDARY CONDITIONS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
use cell_work
! -----------------------------------------------------------------------------


! PARAMETER
! =========
DOUBLE PRECISION, PARAMETER :: uesafe = 1.0D-10


! ARGUMENTS
! =========
TYPE(cell_work_type), INTENT(IN) :: wk
INTEGER, INTENT(IN) :: iface
INTEGER, INTENT(IN) :: ifcode(nfacmx)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: ygradn(nspcmx,ncmpmx)
DOUBLE PRECISION :: diffgr(nspcmx,ncmpmx),tdrogr(nspcmx,ncmpmx)
DOUBLE PRECISION :: dtilde(nspcmx,ncmpmx),ydifgr(nspcmx,ncmpmx)
DOUBLE PRECISION :: yevalf(nspcmx),ydifff(nspcmx)
DOUBLE PRECISION :: yevall(nspcmx),yevalr(nspcmx)
DOUBLE PRECISION :: ydvalf(nspcmx)
DOUBLE PRECISION :: y2grdn(nspcmx)
DOUBLE PRECISION :: ymvalt(nspcmx)
DOUBLE PRECISION :: yratef(nspcmx)
DOUBLE PRECISION :: yfluxf(nspcmx)
DOUBLE PRECISION :: diffmf(nspcmx),tdromf(nspcmx),dhmavt(nspcmx)
DOUBLE PRECISION :: cprtrm(nspcmx),omwrat(nspcmx)
DOUBLE PRECISION :: dymavt(nspcmx),dtldvt(nspcmx)
DOUBLE PRECISION :: hevalf(nspcmx),cpspcf(nspcmx)
DOUBLE PRECISION :: ygradu(nspcmx)
DOUBLE PRECISION :: charly(nspcmx),chrlyp(nspcmx)
DOUBLE PRECISION :: yinfty(nspcmx),tranty(nspcmx)
DOUBLE PRECISION :: vistau(ncmpmx,ncmpmx)
DOUBLE PRECISION :: udvalf(ncmpmx,ncmpmx)
DOUBLE PRECISION :: uevalf(ncmpmx)
DOUBLE PRECISION :: uevall(ncmpmx),uevalr(ncmpmx)
DOUBLE PRECISION :: ufluxf(ncmpmx)
DOUBLE PRECISION :: ugradn(ncmpmx),ugradu(ncmpmx),ugradp(ncmpmx)
DOUBLE PRECISION :: ugrad3(ncmpmx),ugrad4(ncmpmx)
DOUBLE PRECISION :: u2grdn(ncm2mx)
DOUBLE PRECISION :: uinfty(ncmpmx),uconst(ncmpmx)
DOUBLE PRECISION :: dgradn(ncmpmx),pgradn(ncmpmx),tgradn(ncmpmx)
DOUBLE PRECISION :: viscgr(ncmpmx),tcongr(ncmpmx)
DOUBLE PRECISION :: wgmavt(ncmpmx),pgmavt(ncmpmx),tgmavt(ncmpmx)
DOUBLE PRECISION :: gbcloc(ncmpmx)
DOUBLE PRECISION :: rsovsz,rsovs2,rshalf
DOUBLE PRECISION :: devall,pevall,aevall
DOUBLE PRECISION :: devalr,pevalr,aevalr
DOUBLE PRECISION :: devalf,tevalf,pevalf,eevalf,aevalf,ehvalf
DOUBLE PRECISION :: cpvlff,rgvlff,gammaf,gammm1,gamrat
DOUBLE PRECISION :: dmvalt,tmvalt,pmvalt
DOUBLE PRECISION :: tdvalf,pdvalf,wmvalf,owvalf
DOUBLE PRECISION :: t2grdn,p2grdn
DOUBLE PRECISION :: dfluxf,efluxf
DOUBLE PRECISION :: tcondf,vistrf
DOUBLE PRECISION :: viscof,vistnf,vist1f,vist2f,divucf,tauvel
DOUBLE PRECISION :: tdmavt,pdmavt,wdmavt,dhmduf,sretrm,sretbc,omsrbc
DOUBLE PRECISION :: w2mavt,owmvl2,ovpmvl,ovtmvl
DOUBLE PRECISION :: formv1,formv2
DOUBLE PRECISION :: pinfty,tinfty
DOUBLE PRECISION :: dconst,tconst,pconst,yconst
DOUBLE PRECISION :: davalf,dovalf,dasqrd,acsqrd,ovasqr,ovdens
DOUBLE PRECISION :: charli,charlx,uplusa,umnusa,ovupla,ovumna,ovuvel
DOUBLE PRECISION :: charl1,charl2,charl3,charl4,charl5
DOUBLE PRECISION :: chrl1p,chrl2p,chrl3p,chrl4p,chrl5p
DOUBLE PRECISION :: trant1,trant2,trant3,trant4,trant5
DOUBLE PRECISION :: difft1,difft2,difft3,difft4,difft5
DOUBLE PRECISION :: react1,react2,react3
DOUBLE PRECISION :: dgradu,pgradu
DOUBLE PRECISION :: ydcorr,ydcory
DOUBLE PRECISION :: csize,ocsize,ffactr
DOUBLE PRECISION :: afactr,omafct,omafcd,omafcr
INTEGER :: inext,ilevl,idirn
INTEGER :: idrp1,idrp2
INTEGER :: jcomp,kcomp
INTEGER :: jgpfac
INTEGER :: jspec,kspec,lspec


! BEGIN
! =====

ASSOCIATE(icell => wk%icell, uevalc => wk%uevalc, ygvalf => wk%ygvalf,  &
          ygradf => wk%ygradf, ymvalf => wk%ymvalf, ugvalf => wk%ugvalf,  &
          ugradf => wk%ugradf, dgvalf => wk%dgvalf, dmvalf => wk%dmvalf,  &
          tgvalf => wk%tgvalf, tgradf => wk%tgradf, tmvalf => wk%tmvalf,  &
          pgvalf => wk%pgvalf, pgradf => wk%pgradf, pmvalf => wk%pmvalf,  &
          egvalf => wk%egvalf, cpvalf => wk%cpvalf, rgvalf => wk%rgvalf,  &
          cpsvlf => wk%cpsvlf, ygradb => wk%ygradb, y2grdb => wk%y2grdb,  &
          ugradb => wk%ugradb, u2grdb => wk%u2grdb, dgradb => wk%dgradb,  &
          pgradb => wk%pgradb, tgradb => wk%tgradb, t2grdb => wk%t2grdb,  &
          p2grdb => wk%p2grdb)

! =============================================================================

! NEXT-DOOR CELL INDEX
inext = nxdoor(iface,icell)

! LEVEL, SIZE AND RECIPROCAL SIZE OF LOCAL CELL
ilevl = nlevel(icell)
csize = hcsize(ilevl)
ocsize = ovsize(ilevl)
rsovsz = rsign(iface)*ocsize
rsovs2 = rsign(iface)*two*ocsize
rshalf = rsign(iface)*half*csize

! DIRECTION INDEX
idirn = mdirn(iface)

! INITIALISE LOCAL ARRAYS
! RSC 31-MAR-2026
DO jspec = 1, nspec
  yfluxf(jspec) = zero
  ydifff(jspec) = zero
  ydvalf(jspec) = zero
  ygradu(jspec) = zero
  chrlyp(jspec) = zero
  y2grdn(jspec) = zero
  cpspcf(jspec) = zero
  omwrat(jspec) = zero
  charly(jspec) = zero
END DO
! RSC BUG FIX INITIALISE LOCAL ARRAYS
DO jcomp = 1, ncomp
  wgmavt(jcomp) = zero
  pgmavt(jcomp) = zero
  tgmavt(jcomp) = zero
END DO

! INITIALISE 2ND DERIVATIVES
u2grdn(1) = zero
u2grdn(2) = zero
u2grdn(3) = zero
u2grdn(4) = zero
u2grdn(5) = zero
t2grdn = zero
p2grdn = zero

! INITIALISE LOCAL VARABLES
tauvel = zero
difft1 = zero
difft2 = zero
difft3 = zero
difft4 = zero
difft5 = zero

! =============================================================================

! COMPUTE NEW CELL FACE VALUES
! -----------------------------
! NOTE THAT L/R DISTINCTION IS IRRELEVANT FOR BCS

! RUN THROUGH THE GAUSS POINTS
DO jgpfac = 1, ngpfac

! LOCATION OF GAUSS POINT
! RELATIVE TO CELL FACE CENTRE
  gbcloc(1) = gausfx(jgpfac,iface)
  gbcloc(2) = gausfy(jgpfac,iface)
  gbcloc(3) = gausfz(jgpfac,iface)
  gbcloc(idirn) = zero

! -----------------------------------------------------------------------------

! NEW CELL FACE VALUES
! --------------------

! CELL FACE VALUES
  devalf = dgvalf(jgpfac,iface)
  uevalf(1) = ugvalf(1,jgpfac,iface)
  uevalf(2) = ugvalf(2,jgpfac,iface)
  uevalf(3) = ugvalf(3,jgpfac,iface)
  eevalf = egvalf(jgpfac,iface)
  tevalf = tgvalf(jgpfac,iface)
  pevalf = pgvalf(jgpfac,iface)
  DO jspec = 1, nspec
    yevalf(jspec) = ygvalf(jspec,jgpfac,iface)
  END DO
  cpvlff = cpvalf(jgpfac,iface)
  rgvlff = rgvalf(jgpfac,iface)

! CELL FACE VALUES FOR MOLECULAR TRANSPORT
  dmvalt = dmvalf(jgpfac,iface)
  tmvalt = tmvalf(jgpfac,iface)
  pmvalt = pmvalf(jgpfac,iface) + prefer
  owvalf = rgvlff/rguniv
  wmvalf = one/owvalf
  DO jspec = 1, nspec
    ymvalt(jspec) = ymvalf(jspec,jgpfac,iface)
  END DO

! VISCOUS STRESS TENSOR
  vistnf = ugradf(1,jgpfac,iface)
  vist1f = ugradf(2,jgpfac,iface)
  vist2f = ugradf(3,jgpfac,iface)

! CELL FACE GRADIENTS
  tdvalf = tgradf(jgpfac,iface)
  pdvalf = pgradf(jgpfac,iface)
  DO jspec = 1, nspec
    ydvalf(jspec) = ygradf(jspec,jgpfac,iface)
  END DO

! -----------------------------------------------------------------------------

! SPEED OF SOUND
  gammaf = cpvlff/(cpvlff - rgvlff)
  gammm1 = gammaf - one
  gamrat = gammaf/gammm1
  aevalf = SQRT(gammaf*rgvlff*tevalf)

! -----------------------------------------------------------------------------

! MOLECULAR TRANSPORT COEFFICIENTS
  CALL tranco(tmvalt,pmvalt,dmvalt,cpvlff,wmvalf,ymvalt,  &
              viscof,tcondf,diffmf,tdromf)

! SORET EFFECT BC SWITCH
  sretbc = one

! =============================================================================

! APPLY BOUNDARY CONDITION
! ========================
  IF(ifcode(iface) == nsbco1)THEN

!   ---------------------------------------------------------------------------

!   BC: SUBSONIC NON-REFLECTING OUTFLOW WITH PRESSURE TRACKING
!   ----------------------------------------------------------

!   EULER BCS

!   IMPOSE PRESSURE AT INFINITY
    CALL bcpres(inext,gbcloc,rktime,pinfty,pconst)

!   IMPOSE NON-REFLECTING CONDITION ON INCOMING CHARACTERISTIC
    davalf = devalf*aevalf
    acsqrd = aevalf*aevalf
    charli = pinfty - prefer

!   EVALUATE EXTRAPOLATED CHARACTERISTICS
    charl2 = pevalf - acsqrd*devalf
    charlx = pevalf - rsign(iface)*davalf*uevalf(idirn)

!   UPDATE THE PRIMITIVE VARIABLES
    pevalf = half*(charlx + charli)
    devalf = (pevalf - charl2)/acsqrd
    uevalf(idirn) = half*(charli - charlx)*rsign(iface)/davalf

!   TEMPERATURE FROM THERMAL EOS
    CALL tempth(devalf,pevalf+prefer,yevalf,tevalf)

!   NAVIER-STOKES BCS

!   NORMAL COMPONENT OF VISCOUS STRESS TENSOR
!    VISTNF = ZERO

!   TRANSVERSE COMPONENTS OF VISCOUS STRESS TENSOR
    vist1f = zero
    vist2f = zero

!   NORMAL GRADIENT OF TEMPERATURE
    tdvalf = zero

!   NORMAL GRADIENT OF PRESSURE
    pdvalf = zero

!   NORMAL GRADIENT OF SPECIES MASS FRACTION
    DO jspec = 1, nspec
      ydvalf(jspec) = zero
    END DO

!   ---------------------------------------------------------------------------

  ELSE IF(ifcode(iface) == nsbco2)THEN

!   ---------------------------------------------------------------------------

!   BC: SUBSONIC REFLECTING OUTFLOW WITH SPECIFIED PRESSURE
!   -------------------------------------------------------

!   EULER BCS

!   IMPOSE PRESSURE AT THE BOUNDARY
    CALL bcpres(inext,gbcloc,rktime,pinfty,pconst)
    pevalf = pinfty - prefer

!   TEMPERATURE FROM THERMAL EOS
    CALL tempth(devalf,pevalf+prefer,yevalf,tevalf)

!   NAVIER-STOKES BCS

!   NORMAL COMPONENT OF VISCOUS STRESS TENSOR
!    vistnf = zero

!   TRANSVERSE COMPONENTS OF VISCOUS STRESS TENSOR
    vist1f = zero
    vist2f = zero

!   NORMAL GRADIENT OF TEMPERATURE
    tdvalf = zero

!   NORMAL GRADIENT OF PRESSURE
    pdvalf = zero

!   NORMAL GRADIENT OF SPECIES MASS FRACTION
    DO jspec = 1, nspec
      ydvalf(jspec) = zero
    END DO

!   ---------------------------------------------------------------------------

  ELSE IF(ifcode(iface) == nsbco3)THEN

!   ---------------------------------------------------------------------------

!   BC: SUBSONIC NON-REFLECTING OUTFLOW WITH VELOCITY TRACKING
!   ----------------------------------------------------------

!   EULER BCS

!   IMPOSE PRESSURE AT INFINITY
    CALL bcpres(inext,gbcloc,rktime,pinfty,pconst)

!   REFERENCE VALUES
    pinfty = pinfty - prefer
    uinfty(idirn) = uevalf(idirn)

!   IMPOSE NON-REFLECTING CONDITION ON INCOMING CHARACTERISTIC
    davalf = devalf*aevalf
    acsqrd = aevalf*aevalf
    charli = pinfty + rsign(iface)*davalf*(uevalf(idirn) - uinfty(idirn))

!   EVALUATE EXTRAPOLATED CHARACTERISTICS
    charl2 = (pevalf - pinfty) - acsqrd*devalf
    charlx = (pevalf - pinfty)  &
           - rsign(iface)*davalf*(uevalf(idirn) - uinfty(idirn))

!   UPDATE THE PRIMITIVE VARIABLES
    pevalf = pinfty + half*(charlx + charli)
    devalf = ((pevalf - pinfty) - charl2)/acsqrd
    uevalf(idirn) = uinfty(idirn) + half*(charli - charlx)*rsign(iface)/davalf

!   TEMPERATURE FROM THERMAL EOS
    CALL tempth(devalf,pevalf+prefer,yevalf,tevalf)

!   NAVIER-STOKES BCS

!   NORMAL COMPONENT OF VISCOUS STRESS TENSOR
!    vistnf = zero

!   TRANSVERSE COMPONENTS OF VISCOUS STRESS TENSOR
    vist1f = zero
    vist2f = zero

!   NORMAL GRADIENT OF TEMPERATURE
    tdvalf = zero

!   NORMAL GRADIENT OF PRESSURE
    pdvalf = zero

!   NORMAL GRADIENT OF SPECIES MASS FRACTION
    DO jspec = 1, nspec
      ydvalf(jspec) = zero
    END DO

!   ---------------------------------------------------------------------------

  ELSE IF(ifcode(iface) == nsbco4)THEN

!   ---------------------------------------------------------------------------

!   BC: NSCBC GRADIENTS

!   ----------------------------------------------------------

!   EULER BCS

!   NON-NORMAL DIRECTIONS
    idrp1 = mnvist(1,idirn)
    idrp2 = mnvist(2,idirn)

!   IMPOSE PRESSURE AT INFINITY
    CALL bcpres(inext,gbcloc,rktime,pinfty,pconst)
    pinfty = pinfty - prefer

!   TRANSVERSE TERMS WEIGHTING FACTOR
    omafct = one - aftran(iface)

!   RSC MODIFIED FOR NSCBC DIFFUSION TERMS
!   DIFFUSIVE TERMS WEIGHTING FACTOR
    omafcd = one - afdiff(iface)

!   RSC MODIFIED FOR NSCBC REACTION TERMS
!   REACTION TERMS WEIGHTING FACTOR
    omafcr = one - afreac(iface)

!   ----------------------------------------------------------

!   BOUNDARY-NORMAL GRADIENTS
    dgradn(idirn) = dgradb(idirn,jgpfac,iface)
    dgradn(idrp1) = dgradb(idrp1,jgpfac,iface)
    dgradn(idrp2) = dgradb(idrp2,jgpfac,iface)
    pgradn(idirn) = pgradb(idirn,jgpfac,iface)
    pgradn(idrp1) = pgradb(idrp1,jgpfac,iface)
    pgradn(idrp2) = pgradb(idrp2,jgpfac,iface)
    ugradn(idirn) = ugradb(idirn,idirn,jgpfac,iface)
    ugradn(idrp1) = ugradb(idrp1,idirn,jgpfac,iface)
    ugradn(idrp2) = ugradb(idrp2,idirn,jgpfac,iface)
    ugradp(idirn) = ugradb(idrp1,idrp1,jgpfac,iface)  &
                  + ugradb(idrp2,idrp2,jgpfac,iface)
    ugradp(idrp1) = ugradb(idirn,idrp1,jgpfac,iface)
    ugradp(idrp2) = ugradb(idirn,idrp2,jgpfac,iface)
    DO jspec = 1, nspec
      ygradn(jspec,idirn) = ygradb(jspec,idirn,jgpfac,iface)
      ygradn(jspec,idrp1) = ygradb(jspec,idrp1,jgpfac,iface)
      ygradn(jspec,idrp2) = ygradb(jspec,idrp2,jgpfac,iface)
    END DO

!   SONIC QUANTITIES
    davalf = devalf*aevalf
    acsqrd = aevalf*aevalf
    uplusa = uevalf(idirn) + aevalf
    umnusa = uevalf(idirn) - aevalf

!   RSC MODIFIED FOR NSCBC DIFFUSION TERMS
    IF(fldiff(iface))THEN

!     BOUNDARY-NORMAL GRADIENTS
      u2grdn(1) = u2grdb(1,jgpfac,iface)
      u2grdn(2) = u2grdb(2,jgpfac,iface)
      u2grdn(3) = u2grdb(3,jgpfac,iface)
      u2grdn(4) = u2grdb(4,jgpfac,iface)
      u2grdn(5) = u2grdb(5,jgpfac,iface)
      tgradn(idirn) = tgradb(idirn,jgpfac,iface)
      tgradn(idrp1) = tgradb(idrp1,jgpfac,iface)
      tgradn(idrp2) = tgradb(idrp2,jgpfac,iface)
      t2grdn = t2grdb(jgpfac,iface)
      p2grdn = p2grdb(jgpfac,iface)
      DO jspec = 1, nspec
        ygradn(jspec,idrp2) = ygradb(jspec,idrp2,jgpfac,iface)
        y2grdn(jspec) = y2grdb(jspec,jgpfac,iface)
        cpspcf(jspec) = cpsvlf(jspec,jgpfac,iface)
      END DO

!     VISCOUS STRESS TENSOR
      divucf = ugradb(1,1,jgpfac,iface) + ugradb(2,2,jgpfac,iface)  &
          + ugradb(3,3,jgpfac,iface)
      vistau(1,1) = two*ugradb(1,1,jgpfac,iface) - tthd*divucf
      vistau(1,2) = ugradb(1,2,jgpfac,iface) + ugradb(2,1,jgpfac,iface)
      vistau(1,3) = ugradb(1,3,jgpfac,iface) + ugradb(3,1,jgpfac,iface)
      vistau(2,1) = vistau(1,2)
      vistau(2,2) = two*ugradb(2,2,jgpfac,iface) - tthd*divucf
      vistau(2,3) = ugradb(2,3,jgpfac,iface) + ugradb(3,2,jgpfac,iface)
      vistau(3,1) = vistau(1,3)
      vistau(3,2) = vistau(2,3)
      vistau(3,3) = two*ugradb(3,3,jgpfac,iface) - tthd*divucf
      tauvel = zero
      DO kcomp = 1,ncomp
        DO jcomp = 1,ncomp
          tauvel = tauvel  &
                 + vistau(jcomp,kcomp)*ugradb(jcomp,kcomp,jgpfac,iface)
        END DO
      END DO

!     GRADIENTS OF TRANSPORT COEFFICIENTS
      CALL trancd(tmvalt,pmvalt,dmvalt,cpvlff,wmvalf,ymvalt,  &
                  tgradn,pgradn,dgradn,ygradn,viscof,tcondf,diffmf,tdromf,  &
                  viscgr,tcongr,diffgr,tdrogr)

!     DIFFUSIVE TERMS
      difft1 = fthd*u2grdn(1) + thrd*(u2grdn(4)+u2grdn(5))  &
                              + u2grdn(2) + u2grdn(3)
      difft1 = viscof*difft1  &
             + vistau(idirn,idirn)*viscgr(idirn)  &
             + vistau(idirn,idrp1)*viscgr(idrp1) &
             + vistau(idirn,idrp2)*viscgr(idrp2)
      difft2 = viscof*tauvel
      difft3 = tcondf*t2grdn  &
             + tcongr(1)*tgradn(1)  &
             + tcongr(2)*tgradn(2)  &
             + tcongr(3)*tgradn(3)
      difft4 = zero
      DO jspec = 1, nspec
        cprtrm(jspec) = gamrat*rgspec(jspec)*tmvalt
        difft4 = difft4 + cprtrm(jspec)*diffmf(jspec)*y2grdn(jspec)
      END DO
      DO jcomp = 1, ncomp
        DO jspec = 1, nspec
          difft5 = cprtrm(jspec)*diffgr(jspec,jcomp)  &
                 + diffmf(jspec)*cpspcf(jspec)*tgradn(jcomp)
          difft4 = difft4 + difft5*ygradn(jspec,jcomp)
        END DO
      END DO
      difft2 = difft2 + difft3 + difft4

!     MIXTURE AVERAGED TRANSPORT
      IF(flmavt)THEN

        DO jspec = 1, nspec
          dymavt(jspec) = diffmf(jspec)*ymvalt(jspec)
          omwrat(jspec) = one - wmolar(jspec)*owvalf
        END DO

        DO jcomp = 1, ncomp
          DO jspec = 1, nspec
            ydifgr(jspec,jcomp) = diffmf(jspec)*ygradn(jspec,jcomp)  &
                                + diffgr(jspec,jcomp)*ymvalt(jspec)
          END DO
        END DO

        owmvl2 = owvalf*owvalf
        ovpmvl = one/pmvalt
        DO jcomp = 1, ncomp
          wgmavt(jcomp) = zero
          DO jspec = 1, nspec
            wgmavt(jcomp) = wgmavt(jcomp) - ovwmol(jspec)*ygradn(jspec,jcomp)
          END DO
          wgmavt(jcomp) = wgmavt(jcomp)*owvalf
          pgmavt(jcomp) = pgradn(jcomp)*ovpmvl
          DO jspec = 1, nspec
            dtilde(jspec,jcomp) = wgmavt(jcomp) + omwrat(jspec)*pgmavt(jcomp)
          END DO
        END DO

        formv1 = zero
        DO jspec = 1, nspec
          formv1 = formv1 + ovwmol(jspec)*y2grdn(jspec)
        END DO
        w2mavt = zero
        DO jcomp = 1, ncomp
          w2mavt = w2mavt + wgmavt(jcomp)*wgmavt(jcomp)
        END DO
        w2mavt = w2mavt - wmvalf*formv1

        formv1 = zero
        formv2 = zero
        DO jcomp = 1, ncomp
          formv1 = formv1 + wgmavt(jcomp)*pgmavt(jcomp)
          formv2 = formv2 + pgmavt(jcomp)*pgmavt(jcomp)
        END DO
        formv2 = p2grdn*ovpmvl - formv2

        DO jspec = 1, nspec
          dtldvt(jspec) = w2mavt + wmolar(jspec)*formv1*owmvl2  &
                                 + omwrat(jspec)*formv2
          dtldvt(jspec) = dymavt(jspec)*dtldvt(jspec)
        END DO

        difft3 = zero
        DO jcomp = 1, ncomp
          DO jspec = 1, nspec
            dtldvt(jspec) = dtldvt(jspec)  &
                          + dtilde(jspec,jcomp)*ydifgr(jspec,jcomp)
            dtilde(jspec,jcomp) = dymavt(jspec)*dtilde(jspec,jcomp)
            difft3 = difft3 + dtilde(jspec,jcomp)*cpspcf(jspec)*tgradn(jcomp)
          END DO
          difft3 = difft3 + cprtrm(jspec)*dtldvt(jspec)
        END DO
        difft2 = difft2 + difft3

!       SORET EFFECT
!       RSC 21-JUN-2023
!       RSC 31-MAR-2026
        IF(flmsor)THEN

          formv1 = zero
          formv2 = zero
          ovtmvl = one/tmvalt
          DO jcomp = 1, ncomp
            tgmavt(jcomp) = tgradn(jcomp)*ovtmvl
            formv1 = formv1 + tgmavt(jcomp)*tgradn(jcomp)
            formv2 = formv2 + tgmavt(jcomp)*tgmavt(jcomp)
          END DO
          formv2 = t2grdn*ovtmvl - formv2

          difft4 = zero
          DO kspec = 1, nsptdr
            jspec = isptdr(kspec)
            difft4 = difft4 + dymavt(jspec)*tdromf(jspec)  &
                            *(cpspcf(jspec)*formv1 + cprtrm(jspec)*formv2)
          END DO
          DO jcomp = 1, ncomp
            DO kspec = 1, nsptdr
              jspec = isptdr(kspec)
              formv2 = zero
              DO lspec = 1, nspec
                formv1 = zero
                IF(jspec == lspec)formv1 = one
                formv1 = formv1 - wmvalf*ovwmol(lspec)*ymvalt(jspec)
                formv2 = formv2 + formv1*ygradn(lspec,jcomp)
              END DO
              formv2 = formv2*wmvalf*ovwmol(jspec)
              formv1 = tdrogr(jspec,jcomp)  &
                     + tdromf(jspec)*formv2
              difft4 = difft4 + cprtrm(jspec)*tgmavt(jcomp)  &
                              *(dymavt(jspec)*formv1  &
                     + tdromf(jspec)*ydifgr(jspec,jcomp))
            END DO
          END DO
          difft2 = difft2 + difft4

        END IF

!       DUFOUR EFFECT
        IF(flmduf)THEN

          DO kspec = 1, nsptdr
            jspec = isptdr(kspec)
            dtldvt(jspec) = dtldvt(jspec) + diffmf(jspec)*y2grdn(jspec)
          END DO
          DO jcomp = 1, ncomp
            DO kspec = 1, nsptdr
              jspec = isptdr(kspec)
              dtldvt(jspec) = dtldvt(jspec)  &
                            + diffgr(jspec,jcomp)*ygradn(jspec,jcomp)
              dtilde(jspec,jcomp) = dtilde(jspec,jcomp)  &
                                  + diffmf(jspec)*ygradn(jspec,jcomp)
            END DO
          END DO
          difft5 = zero
          DO kspec = 1, nsptdr
            jspec = isptdr(kspec)
            difft5 = difft5 + rgspec(jspec)*tmvalt*tdromf(jspec)*dtldvt(jspec)
          END DO
          DO jcomp = 1, ncomp
            DO kspec = 1, nsptdr
              jspec = isptdr(kspec)
              formv1 = tmvalt*tdrogr(jspec,jcomp)  &
                     + tdromf(jspec)*tgradn(jcomp)
              difft5 = difft5 + rgspec(jspec)*dtilde(jspec,jcomp)*formv1
            END DO
          END DO
          difft2 = difft2 + difft5

        END IF

      END IF
!     MIXTURE AVERAGED TRANSPORT

    END IF
!   NSCBC DIFFUSION TERMS

!   RSC MODIFIED FOR NSCBC REACTION TERMS
    react1 = zero
    IF(flreac(iface))THEN

      CALL enthpy(devalf,tevalf,hevalf)
      CALL chrate(dmvalt,pevalf,tmvalt,ymvalt,yratef)

      react1 = zero
      react2 = cpvlff*tmvalt*wmvalf
      DO jspec = 1, nspec
        react3 = hevalf(jspec) - react2*ovwmol(jspec)
        react1 = react1 + react3*yratef(jspec)
      END DO

    END IF
!   NSCBC REACTION TERMS

!   CHARACTERISTICS
    charl1 = half*umnusa*(pgradn(idirn) - davalf*ugradn(idirn))
    chrl2p = dgradn(idirn) - pgradn(idirn)/acsqrd
    chrl3p = ugradn(idrp1)
    chrl4p = ugradn(idrp2)
    charl5 = half*uplusa*(pgradn(idirn) + davalf*ugradn(idirn))
    DO jspec = 1, nspec
      chrlyp(jspec) = ygradn(jspec,idirn)
    END DO

!   IMPOSE NON-REFLECTING CONDITION ON INCOMING CHARACTERISTIC
!   CHECK DIRECTION
    IF(msign(iface) < 0)THEN

!     MODIFY CHARACTERISTIC L1
      charl1 = pconst*aevalf*(pevalf - pinfty)

!     RSC MODIFIED FOR NSCBC TRANSVERSE TERMS
      IF(fltran(iface))THEN

        trant1 = uevalf(idrp1)*pgradn(idrp1) &
               + uevalf(idrp2)*pgradn(idrp2)  &
               + gammaf*(pevalf+prefer)*ugradp(idirn)  &
               - davalf*(uevalf(idrp1)*ugradp(idrp1)  &
                       + uevalf(idrp2)*ugradp(idrp2))

        charl1 = charl1 - omafct*half*trant1

      END IF
!     NSCBC TRANSVERSE TERMS

!     RSC MODIFIED FOR NSCBC DIFFUSION TERMS
      IF(fldiff(iface))charl1 = charl1  &
                              + omafcd*half*(gammm1*difft2 - aevalf*difft1)

!     RSC MODIFIED FOR NSCBC REACTION TERMS
      IF(flreac(iface))charl1 = charl1 - omafcr*half*gammm1*react1

    ELSE

!     MODIFY CHARACTERISTIC L5
      charl5 = pconst*aevalf*(pevalf - pinfty)

!     RSC MODIFIED FOR NSCBC TRANSVERSE TERMS
      IF(fltran(iface))THEN

        trant5 = uevalf(idrp1)*pgradn(idrp1)  &
               + uevalf(idrp2)*pgradn(idrp2)  &
               + gammaf*(pevalf+prefer)*ugradp(idirn)  &
               + davalf*(uevalf(idrp1)*ugradp(idrp1)  &
                       + uevalf(idrp2)*ugradp(idrp2))

        charl5 = charl5 - omafct*half*trant5

      END IF
!     NSCBC TRANSVERSE TERMS

!     RSC MODIFIED FOR NSCBC DIFFUSION TERMS
      IF(fldiff(iface))charl5 = charl5  &
                              + omafcd*half*(gammm1*difft2 + aevalf*difft5)

!     RSC MODIFIED FOR NSCBC REACTION TERMS
      IF(flreac(iface))charl5 = charl5 - omafcr*half*gammm1*react1

    END IF
!   CHECK DIRECTION

!   EVALUATE UPDATED GRADIENTS
    chrl1p = charl1/umnusa
    chrl5p = charl5/uplusa
    pgradu = chrl5p + chrl1p
    ugradu(idirn) = (chrl5p - chrl1p)/davalf
    ugradu(idrp1) = chrl3p
    ugradu(idrp2) = chrl4p
    dgradu = chrl2p + pgradu/acsqrd
    DO jspec = 1, nspec
      ygradu(jspec) = chrlyp(jspec)
    END DO

!   UPDATE THE PRIMITIVE VARIABLES
    pevalf = pevalf - (pgradu - pgradn(idirn))*rshalf
    devalf = devalf - (dgradu - dgradn(idirn))*rshalf
    uevalf(idirn) = uevalf(idirn) - (ugradu(idirn) - ugradn(idirn))*rshalf

!   TEMPERATURE FROM THERMAL EOS
    CALL tempth(devalf,pevalf+prefer,yevalf,tevalf)

!   NAVIER-STOKES BCS

!   NORMAL COMPONENT OF VISCOUS STRESS TENSOR
!    vistnf = zero

!   TRANSVERSE COMPONENTS OF VISCOUS STRESS TENSOR
    vist1f = zero
    vist2f = zero

!   NORMAL GRADIENT OF TEMPERATURE
    tdvalf = zero
!    tdvalf = half*tdvalf

!   NORMAL GRADIENT OF PRESSURE
    pdvalf = zero
!    pdvalf = half*pdvalf

!!   NORMAL GRADIENT OF SPECIES MASS FRACTION
!!   RSC 31-JUL-2020 MIXTURE AVERAGED TRANSPORT
    DO jspec = 1, nspec
      ydvalf(jspec) = zero
!      ydvalf(jspec) = half*ydvalf(jspec)
    END DO

!   ---------------------------------------------------------------------------

  ELSE IF(ifcode(iface) == nsbci1)THEN

!   ---------------------------------------------------------------------------

!   BC: NSCBC SUBSONIC NON-REFLECTING INFLOW
!   ----------------------------------------

!   EULER BCS

!   NON-NORMAL DIRECTIONS
    idrp1 = mnvist(1,idirn)
    idrp2 = mnvist(2,idirn)

!   IMPOSE VELOCITY COMPONENTS AT INFINITY
    CALL bcvelc(inext,gbcloc,rktime,uinfty,uconst)

!   IMPOSE TEMPERATURE AT INFINITY
    CALL bctemp(inext,gbcloc,rktime,tinfty,tconst)

!   IMPOSE MASS FRACTIONS AT INFINITY
    CALL bcmasf(inext,gbcloc,rktime,yinfty,yconst)

!   TRANSVERSE TERMS WEIGHTING FACTOR
!    afactr = 1.0D-1
!    afactr = 9.0D-1
    afactr = one
    omafct = one - afactr

!   ----------------------------------------------------------

!   BOUNDARY-NORMAL GRADIENTS
    dgradn(idirn) = dgradb(idirn,jgpfac,iface)
    dgradn(idrp1) = dgradb(idrp1,jgpfac,iface)
    dgradn(idrp2) = dgradb(idrp2,jgpfac,iface)
    pgradn(idirn) = pgradb(idirn,jgpfac,iface)
    pgradn(idrp1) = pgradb(idrp1,jgpfac,iface)
    pgradn(idrp2) = pgradb(idrp2,jgpfac,iface)
    ugradn(idirn) = ugradb(idirn,idirn,jgpfac,iface)
    ugradn(idrp1) = ugradb(idrp1,idirn,jgpfac,iface)
    ugradn(idrp2) = ugradb(idrp2,idirn,jgpfac,iface)
    ugradp(idirn) = ugradb(idrp1,idrp1,jgpfac,iface)  &
                  + ugradb(idrp2,idrp2,jgpfac,iface)
    ugradp(idrp1) = ugradb(idirn,idrp1,jgpfac,iface)
    ugradp(idrp2) = ugradb(idirn,idrp2,jgpfac,iface)
    ugrad3(idrp1) = ugradb(idrp1,idrp1,jgpfac,iface)
    ugrad3(idrp2) = ugradb(idrp1,idrp2,jgpfac,iface)
    ugrad4(idrp1) = ugradb(idrp2,idrp1,jgpfac,iface)
    ugrad4(idrp2) = ugradb(idrp2,idrp2,jgpfac,iface)
    DO jspec = 1, nspec
      ygradn(jspec,idirn) = ygradb(jspec,idirn,jgpfac,iface)
      ygradn(jspec,idrp1) = ygradb(jspec,idrp1,jgpfac,iface)
      ygradn(jspec,idrp2) = ygradb(jspec,idrp2,jgpfac,iface)
    END DO

!   SONIC QUANTITIES
    davalf = devalf*aevalf
    dovalf = devalf/aevalf
    acsqrd = aevalf*aevalf
    dasqrd = devalf*acsqrd
    ovasqr = one/acsqrd
    ovdens = one/devalf
    uplusa = uevalf(idirn) + aevalf
    umnusa = uevalf(idirn) - aevalf
    ovupla = one/uplusa
    ovumna = one/umnusa
    ovuvel = uevalf(idirn) + uesafe
    ovuvel = ovuvel*ovuvel
    ovuvel = uevalf(idirn)/ovuvel

!   CHARACTERISTICS
    charl1 = half*umnusa*(pgradn(idirn) - davalf*ugradn(idirn))
    charl2 = uevalf(idirn)*(dgradn(idirn) - pgradn(idirn)/acsqrd)
    charl3 = uevalf(idirn)*ugradn(idrp1)
    charl4 = uevalf(idirn)*ugradn(idrp2)
    charl5 = half*uplusa*(pgradn(idirn) + davalf*ugradn(idirn))
    DO jspec = 1, nspec
      charly(jspec) = uevalf(idirn)*ygradn(jspec,idirn)
    END DO

!   IMPOSE NON-REFLECTING CONDITION ON INCOMING CHARACTERISTIC
    IF(msign(iface) < 0)THEN
      charl1 = uconst(idirn)*dasqrd*(uevalf(idirn)-uinfty(idirn))
      charl2 = tconst*dovalf*rgvlff*(tevalf - tinfty)
      charl3 = uconst(idrp1)*aevalf*(uevalf(idrp1)-uinfty(idrp1))
      charl4 = uconst(idrp2)*aevalf*(uevalf(idrp2)-uinfty(idrp2))
      trant1 = uevalf(idrp1)*pgradn(idrp1) &
             + uevalf(idrp2)*pgradn(idrp2)  &
             + gammaf*(pevalf+prefer)*ugradp(idirn)  &
             - davalf*(uevalf(idrp1)*ugradp(idrp1)  &
                     + uevalf(idrp2)*ugradp(idrp2))
      trant2 = uevalf(idrp1)*dgradn(idrp1)  &
             + uevalf(idrp2)*dgradn(idrp2)  &
             - ovasqr*(uevalf(idrp1)*pgradn(idrp1)  &
                     + uevalf(idrp2)*pgradn(idrp2))
      trant3 = uevalf(idrp1)*ugrad3(idrp1) &
             + uevalf(idrp2)*ugrad3(idrp2)  &
             + ovdens*pgradn(idrp1)
      trant4 = uevalf(idrp1)*ugrad4(idrp1)  &
             + uevalf(idrp2)*ugrad4(idrp2)  &
             + ovdens*pgradn(idrp2)
      charl1 = charl1 - omafct*half*trant1
      charl2 = charl2 - omafct*trant2
      charl3 = charl3 - omafct*trant3
      charl4 = charl4 - omafct*trant4
      DO jspec = 1, nspec
        charly(jspec) = yconst*aevalf*(yevalf(jspec)-yinfty(jspec))
        tranty(jspec) = uevalf(idrp1)*ygradn(jspec,idrp1)  &
                      + uevalf(idrp2)*ygradn(jspec,idrp2)
        charly(jspec) = charly(jspec) - omafct*tranty(jspec)
      END DO
    ELSE
      charl2 = tconst*dovalf*rgvlff*(tevalf - tinfty)
      charl3 = uconst(idrp1)*aevalf*(uevalf(idrp1)-uinfty(idrp1))
      charl4 = uconst(idrp2)*aevalf*(uevalf(idrp2)-uinfty(idrp2))
      charl5 = uconst(idirn)*dasqrd*(uevalf(idirn)-uinfty(idirn))
      trant2 = uevalf(idrp1)*dgradn(idrp1)  &
             + uevalf(idrp2)*dgradn(idrp2)  &
             - ovasqr*(uevalf(idrp1)*pgradn(idrp1)  &
                     + uevalf(idrp2)*pgradn(idrp2))
      trant3 = uevalf(idrp1)*ugrad3(idrp1)  &
             + uevalf(idrp2)*ugrad3(idrp2)  &
             + ovdens*pgradn(idrp1)
      trant4 = uevalf(idrp1)*ugrad4(idrp1)  &
             + uevalf(idrp2)*ugrad4(idrp2)  &
             + ovdens*pgradn(idrp2)
      trant5 = uevalf(idrp1)*pgradn(idrp1)  &
             + uevalf(idrp2)*pgradn(idrp2)  &
             + gammaf*(pevalf+prefer)*ugradp(idirn)  &
             + davalf*(uevalf(idrp1)*ugradp(idrp1)  &
                     + uevalf(idrp2)*ugradp(idrp2))
      charl2 = charl2 - omafct*trant2
      charl3 = charl3 - omafct*trant3
      charl4 = charl4 - omafct*trant4
      charl5 = charl5 - omafct*half*trant5
      DO jspec = 1, nspec
        charly(jspec) =yconst*aevalf*(yevalf(jspec)-yinfty(jspec))
        tranty(jspec) = uevalf(idrp1)*ygradn(jspec,idrp1)  &
                      + uevalf(idrp2)*ygradn(jspec,idrp2)
        charly(jspec) = charly(jspec) - omafct*tranty(jspec)
      END DO
    END IF
    chrl1p = charl1*ovumna
    chrl2p = charl2*ovuvel
    chrl3p = charl3*ovuvel
    chrl4p = charl4*ovuvel
    chrl5p = charl5*ovupla
    DO jspec = 1, nspec
      chrlyp(jspec) = charly(jspec)*ovuvel
    END DO

!   EVALUATE UPDATED GRADIENTS
    pgradu = chrl5p + chrl1p
    ugradu(idirn) = (chrl5p - chrl1p)/davalf
    ugradu(idrp1) = chrl3p
    ugradu(idrp2) = chrl4p
    dgradu = chrl2p + pgradu/acsqrd
    DO jspec = 1, nspec
      ygradu(jspec) = chrlyp(jspec)
    END DO

!   UPDATE THE PRIMITIVE VARIABLES
    pevalf = pevalf - (pgradu - pgradn(idirn))*rshalf
    devalf = devalf - (dgradu - dgradn(idirn))*rshalf
    uevalf(idirn) = uevalf(idirn) -(ugradu(idirn) - ugradn(idirn))*rshalf
    uevalf(idrp1) = uevalf(idrp1) -(ugradu(idrp1) - ugradn(idrp1))*rshalf
    uevalf(idrp2) = uevalf(idrp2) -(ugradu(idrp2) - ugradn(idrp2))*rshalf
    DO jspec = 1, nspec
      yevalf(jspec) = yevalf(jspec)  &
                    - (ygradu(jspec) - ygradn(jspec,idirn))*rshalf
    END DO

!   TEMPERATURE FROM THERMAL EOS
!    CALL tempth(devalf,pevalf+prefer,yevalf,tevalf)

!   NAVIER-STOKES BCS

!   NORMAL COMPONENT OF VISCOUS STRESS TENSOR
    vistnf = zero

!   TRANSVERSE COMPONENTS OF VISCOUS STRESS TENSOR
!    vist1f = zero
!    vist2f = zero

!   NORMAL GRADIENT OF TEMPERATURE
    tdvalf = zero

!   NORMAL GRADIENT OF PRESSURE
    pdvalf = zero

!   NORMAL GRADIENT OF SPECIES MASS FRACTION
    DO jspec = 1, nspec
      ydvalf(jspec) = zero
    END DO

!   ---------------------------------------------------------------------------

  ELSE IF(ifcode(iface) == nsbci2)THEN

!   ---------------------------------------------------------------------------

!   BC: SUBSONIC REFLECTING INFLOW WITH SPECIFIED VELOCITY AND TEMP
!   ---------------------------------------------------------------------

!   EULER BCS

!   IMPOSE VELOCITY COMPONENTS
    CALL bcvelc(inext,gbcloc,rktime,uevalf,uconst)

!   IMPOSE TEMPERATURE AND MASS FRACTIONS
    CALL bctemp(inext,gbcloc,rktime,tevalf,tconst)
    CALL bcmasf(inext,gbcloc,rktime,yevalf,yconst)

!   NAVIER-STOKES BCS

!   NORMAL COMPONENT OF VISCOUS STRESS TENSOR
    vistnf = zero

!   TRANSVERSE COMPONENTS OF VISCOUS STRESS TENSOR
!    vist1f = zero
!    vist2f = zero

!   NORMAL GRADIENT OF TEMPERATURE
    tdvalf = zero

!   NORMAL GRADIENT OF PRESSURE
    pdvalf = zero

!   NORMAL GRADIENT OF SPECIES MASS FRACTION
    DO jspec = 1, nspec
      ydvalf(jspec) = zero
    END DO

!   ---------------------------------------------------------------------------

  ELSE IF(ifcode(iface) == nsbci3)THEN

!   ---------------------------------------------------------------------------

!   BC: SUBSONIC REFLECTING INFLOW WITH SPECIFIED VELOCITY AND DENSITY
!   ------------------------------------------------------------------------

!   SAVE INTERIOR VALUES
    devall = devalf
    pevall = pevalf
    uevall(1) = uevalf(1)
    uevall(2) = uevalf(2)
    uevall(3) = uevalf(3)
    DO jspec = 1, nspec
      yevall(jspec) = yevalf(jspec)
    END DO
    aevall = aevalf

!   IMPOSE VELOCITY COMPONENTS
    CALL bcvelc(inext,gbcloc,rktime,uevalf,uconst)

!   IMPOSE DENSITY AND MASS FRACTIONS
    CALL bcdens(inext,gbcloc,rktime,devalf,dconst)
    CALL bcmasf(inext,gbcloc,rktime,yevalf,yconst)

!   TEMPERATURE FROM THERMAL EOS
    CALL tempth(devalf,pevalf+prefer,yevalf,tevalf)

!!   PRESSURE FROM THERMAL EOS
!    rgvlff = zero
!    DO jspec = 1, nspec
!      rgvlff = rgvlff + yevalf(jspec)*rgspec(jspec)
!    ENDDO
!    pevalf = devalf*tevalf*rgvlff
!    pevalf = pevalf - prefer

!   BOUNDARY VALUES
    devalr = devalf
    pevalr = pevalf
    uevalr(1) = uevalf(1)
    uevalr(2) = uevalf(2)
    uevalr(3) = uevalf(3)
    DO jspec = 1, nspec
      yevalr(jspec) = yevalf(jspec)
    END DO
    aevalr = SQRT(gammaf*rgvlff*tevalf)

!!    BOUNDARY RIEMANN PROBLEM
!    IF(msign(iface) > 0)THEN
!      call rieman(devall,uevall,pevall,yevall,aevall,
! +                devalr,uevalr,pevalr,yevalr,aevalr,
! +                devalf,uevalf,pevalf,yevalf,idirn)
!    ELSE
!      call rieman(devalr,uevalr,pevalr,yevalr,aevalr,
! +                devall,uevall,pevall,yevall,aevall,
! +                devalf,uevalf,pevalf,yevalf,idirn)
!    ENDIF

!   NAVIER-STOKES BCS

!   NORMAL COMPONENT OF VISCOUS STRESS TENSOR
    vistnf = zero
!    idrp1 = mnvist(1,idirn)
!    idrp2 = mnvist(2,idirn)
!    ugradp(idirn) = ugradb(idrp1,idrp1,jgpfac,iface)
! +                + ugradb(idrp2,idrp2,jgpfac,iface)
!    vistnf = -tthd*viscof*ugradp(idirn)

!   TRANSVERSE COMPONENTS OF VISCOUS STRESS TENSOR
!    vist1f = zero
!    vist2f = zero

!   NORMAL GRADIENT OF TEMPERATURE
    tdvalf = zero

!   NORMAL GRADIENT OF PRESSURE
    pdvalf = zero

!   NORMAL GRADIENT OF SPECIES MASS FRACTION
    DO jspec = 1, nspec
      ydvalf(jspec) = zero
    END DO
!    difft1 = zero
!    do jspec = 1, nspec-1
!      difft1 = difft1 + ydvalf(jspec)
!    ENDDO
!    ydvalf(nspec) = -difft1

!   ---------------------------------------------------------------------------

  ELSE IF(ifcode(iface) == nsbcw1)THEN

!   ---------------------------------------------------------------------------

!   BC: ADIABATIC WALL
!   ------------------

!   IMPOSE VELOCITY COMPONENTS
    CALL bcvelc(inext,gbcloc,rktime,uevalf,uconst)

!   NAVIER-STOKES BCS

!   NORMAL GRADIENTS OF VELOCITY
    udvalf(1,1) = zero
    udvalf(1,2) = zero
    udvalf(1,3) = zero
    udvalf(2,1) = zero
    udvalf(2,2) = zero
    udvalf(2,3) = zero
    udvalf(3,1) = zero
    udvalf(3,2) = zero
    udvalf(3,3) = zero
    udvalf(1,idirn) = (uevalc(1)-uevalf(1))*rsovs2
    udvalf(2,idirn) = (uevalc(2)-uevalf(2))*rsovs2
    udvalf(3,idirn) = (uevalc(3)-uevalf(3))*rsovs2

!   VISCOUS STRESS TENSOR
    idrp1 = mnvist(1,idirn)
    idrp2 = mnvist(2,idirn)
    divucf = udvalf(1,1) + udvalf(2,2) + udvalf(3,3)
    vistnf = two*udvalf(idirn,idirn) - tthd*divucf
    vist1f = udvalf(idrp1,idirn) + udvalf(idirn,idrp1)
    vist2f = udvalf(idrp2,idirn) + udvalf(idirn,idrp2)

!   NORMAL GRADIENT OF TEMPERATURE
    tdvalf = zero

!   NORMAL GRADIENT OF PRESSURE
    pdvalf = zero

!   NORMAL GRADIENT OF SPECIES MASS FRACTION
    DO jspec = 1, nspec
      ydvalf(jspec) = zero
    END DO

!   ---------------------------------------------------------------------------

  ELSE IF(ifcode(iface) == nsbcw2)THEN

!   ---------------------------------------------------------------------------

!   BC: ISOTHERMAL WALL
!   -------------------

!   EULER BCS

!   IMPOSE VELOCITY COMPONENTS
    CALL bcvelc(inext,gbcloc,rktime,uevalf,uconst)

!   IMPOSE TEMPERATURE
    CALL bctemp(inext,gbcloc,rktime,tevalf,tconst)

!   NAVIER-STOKES BCS

!   MOLECULAR TRANSPORT COEFFICIENTS
!   RSC 12-FEB-2021 BUG FIX TRANCO
    CALL cpmval(tevalf,ymvalt,cpvlff,rgvlff)
    CALL tranco(tevalf,pmvalt,dmvalt,cpvlff,wmvalf,ymvalt,  &
                viscof,tcondf,diffmf,tdromf)

!   NORMAL GRADIENTS OF VELOCITY
    udvalf(1,1) = zero
    udvalf(1,2) = zero
    udvalf(1,3) = zero
    udvalf(2,1) = zero
    udvalf(2,2) = zero
    udvalf(2,3) = zero
    udvalf(3,1) = zero
    udvalf(3,2) = zero
    udvalf(3,3) = zero
    udvalf(1,idirn) = (uevalc(1)-uevalf(1))*rsovs2
    udvalf(2,idirn) = (uevalc(2)-uevalf(2))*rsovs2
    udvalf(3,idirn) = (uevalc(3)-uevalf(3))*rsovs2

!   VISCOUS STRESS TENSOR
    idrp1 = mnvist(1,idirn)
    idrp2 = mnvist(2,idirn)
    divucf = udvalf(1,1) + udvalf(2,2) + udvalf(3,3)
    vistnf = two*udvalf(idirn,idirn) - tthd*divucf
    vist1f = udvalf(idrp1,idirn) + udvalf(idirn,idrp1)
    vist2f = udvalf(idrp2,idirn) + udvalf(idirn,idrp2)

!   NORMAL GRADIENT OF TEMPERATURE
    tdvalf = (trun(icell)-tevalf)*rsovs2

!   NORMAL GRADIENT OF PRESSURE
    pdvalf = zero

!   NORMAL GRADIENT OF SPECIES MASS FRACTION
    DO jspec = 1, nspec
      ydvalf(jspec) = zero
    END DO

!   SORET SWITCH
    sretbc = zero

!   ---------------------------------------------------------------------------

  ELSE IF(ifcode(iface) == nsbcw3)THEN

!   ---------------------------------------------------------------------------

!   BC: ADIABATIC SLIP WALL
!   -----------------------

!   EULER BCS

!   IMPOSE VELOCITY COMPONENTS
    uevalf(idirn) = zero

!   NAVIER-STOKES BCS

!   RSC FIX SLIP WALL BC
!   VISCOUS STRESS TENSOR
    vistnf = zero
!    vist1f = zero
!    vist2f = zero

!!    NORMAL GRADIENTS OF VELOCITY
!    udvalf(1,idirn) = zero
!    udvalf(2,idirn) = zero
!    udvalf(3,idirn) = zero

!!    VISCOUS STRESS TENSOR
!    idrp1 = mnvist(1,idirn)
!    idrp2 = mnvist(2,idirn)
!    divucf = udvalf(1,1) + udvalf(2,2) + udvalf(3,3)
!    vistnf = two*udvalf(idirn,idirn) - tthd*divucf
!    vist1f = udvalf(idrp1,idirn) + udvalf(idirn,idrp1)
!    vist2f = udvalf(idrp2,idirn) + udvalf(idirn,idrp2)

!   NORMAL GRADIENT OF TEMPERATURE
    tdvalf = zero

!   NORMAL GRADIENT OF PRESSURE
    pdvalf = zero

!   NORMAL GRADIENT OF SPECIES MASS FRACTION
    DO jspec = 1, nspec
      ydvalf(jspec) = zero
    END DO

!   ---------------------------------------------------------------------------

  ELSE

!   ---------------------------------------------------------------------------

!   ERROR CONDITION - invalid boundary condition code
!   ---------------
    CALL erhand('CFLBCF','invalid BC code.',4)

!   ---------------------------------------------------------------------------

  END IF
! END OF APPLY BOUNDARY CONDITIONS

! =============================================================================

! SPECIES ENTHALPIES AND MIXTURE INTERNAL ENERGY FROM CALORIC EOS
  CALL enthpy(devalf,tevalf,hevalf)

! MIXTURE INTERNAL ENERGY
  eevalf = uevalf(1)*uevalf(1) + uevalf(2)*uevalf(2) + uevalf(3)*uevalf(3)
  eevalf = half*eevalf
  ehvalf = zero
  DO jspec = 1, nspec
    ehvalf = ehvalf + yevalf(jspec)*hevalf(jspec)
  END DO

! -----------------------------------------------------------------------------

! VISCOUS TERMS
  vistau(1,1) = zero
  vistau(1,2) = zero
  vistau(1,3) = zero
  vistau(2,1) = zero
  vistau(2,2) = zero
  vistau(2,3) = zero
  vistau(3,1) = zero
  vistau(3,2) = zero
  vistau(3,3) = zero
  idrp1 = mnvist(1,idirn)
  idrp2 = mnvist(2,idirn)
  vistau(idirn,idirn) = viscof*vistnf
  vistau(idrp1,idirn) = viscof*vist1f
  vistau(idrp2,idirn) = viscof*vist2f
  vistrf = uevalf(1)*vistau(1,idirn)  &
         + uevalf(2)*vistau(2,idirn)  &
         + uevalf(3)*vistau(3,idirn)

! THERMAL CONDUCTIVITY TERMS
  tcondf = tcondf*tdvalf

! MASS DIFFUSIVITY TERMS
  DO jspec = 1, nspec
    ydifff(jspec) = diffmf(jspec)*ydvalf(jspec)
  END DO

! -----------------------------------------------------------------------------

! MIXTURE AVERAGED TRANSPORT
  IF(flmavt)THEN

    wdmavt = zero
    DO jspec = 1, nspec
      wdmavt = wdmavt + ovwmol(jspec)*ydvalf(jspec)
    END DO
    wdmavt = wmvalf*wdmavt

    pdmavt = pdvalf/pmvalt

    DO jspec = 1, nspec

      ydifff(jspec) = ydifff(jspec) + diffmf(jspec)*ymvalt(jspec)  &
                    *(pdmavt*(one - wmolar(jspec)*owvalf) - wdmavt)

      dhmavt(jspec) = ydifff(jspec)

    END DO

!   SORET EFFECT
!   RSC 15-JUN-2023
!   RSC 31-MAR-2026
    IF(flmsor)THEN

      tdmavt = tdvalf/tmvalt
      omsrbc = one - sretbc
      DO kspec = 1, nsptdr
        jspec = isptdr(kspec)
        sretrm = diffmf(jspec)*ymvalt(jspec)*tdromf(jspec)*tdmavt
        ydifff(jspec) = ydifff(jspec) + sretbc*sretrm
        dhmavt(jspec) = dhmavt(jspec) - omsrbc*sretrm
      END DO

    END IF

!   DUFOUR EFFECT
    IF(flmduf)THEN

      dhmduf = zero
      DO kspec = 1, nsptdr
        jspec = isptdr(kspec)
        dhmduf = dhmduf + rgspec(jspec)*tdromf(jspec)*dhmavt(jspec)
      END DO
      tcondf = tcondf + dhmduf*tmvalt

    END IF

  END IF
! MIXTURE AVERAGED TRANSPORT

! -----------------------------------------------------------------------------

! FLUXES
! ------
! MASS
  dfluxf = devalf*uevalf(idirn)

! MOMENTUM
  ufluxf(1) = dfluxf*uevalf(1) + pevalf*rdelta(1,idirn) - vistau(1,idirn)
  ufluxf(2) = dfluxf*uevalf(2) + pevalf*rdelta(2,idirn) - vistau(2,idirn)
  ufluxf(3) = dfluxf*uevalf(3) + pevalf*rdelta(3,idirn) - vistau(3,idirn)

! ENERGY
  efluxf = dfluxf*eevalf - tcondf - vistrf
  efluxf = efluxf + dfluxf*ehvalf

! SPECIES MASS FRACTION
! ALSO COMPUTE THE DIFFUSIVE CORRECTION
  ydcorr = zero
  DO jspec = 1, nspec
    yfluxf(jspec) = dfluxf*yevalf(jspec) - ydifff(jspec)
    ydcorr = ydcorr + ydifff(jspec)
  END DO

! APPLY DIFFUSIVE CORRECTION
! ENERGY EQUATION
! SPECIES ENTHALPY TRANSPORT
  DO jspec = 1, nspec
    ydcory = ydcorr*yevalf(jspec)
    yfluxf(jspec) = yfluxf(jspec) + ydcory
    efluxf = efluxf - (ydifff(jspec)-ydcory)*hevalf(jspec)
  END DO

! -----------------------------------------------------------------------------

! ADD FLUXES TO RHS ACCUMULATORS
! ------------------------------

! SCALING
  ffactr = gpflux*rsign(iface)

! LOCAL CELL ONLY
  drhs(icell) = drhs(icell) + ffactr*dfluxf
  urhs(1,icell) = urhs(1,icell) + ffactr*ufluxf(1)
  urhs(2,icell) = urhs(2,icell) + ffactr*ufluxf(2)
  urhs(3,icell) = urhs(3,icell) + ffactr*ufluxf(3)
  erhs(icell) = erhs(icell) + ffactr*efluxf
  DO jspec = 1, nspec
    yrhs(jspec,icell) = yrhs(jspec,icell) + ffactr*yfluxf(jspec)
  END DO

! -----------------------------------------------------------------------------

END DO
! END OF RUN THROUGH THE GAUSS POINTS

! =============================================================================


END ASSOCIATE

RETURN
END SUBROUTINE cflbcf
