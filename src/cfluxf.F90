SUBROUTINE cfluxf(wk,iface)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CFLUXF
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 03-MAY-2009:  CREATED
! 11-AUG-2014:  RSC REWRITTEN FOR WENO
! 31-JUL-2020:  RSC MODIFIED FOR MIXTURE AVERAGED TRANSPORT
! 15-JUN-2023:  RSC BUG FIX SORET EFFECT
! 14-JUN-2024:  RSC BUG FIX P-GRADIENT
! 24-SEP-2024:  RSC BUG FIX P-GRADIENT
! 28-FEB-2025:  RSC RENO+ IMPLEMENTATION
! 31-MAR-2026:  RSC BUG FIX SORET EFFECT
! 31-MAY-2016:  UA BUG FIX GAMMA SWAP IN RIEMANN SOLVER CALL
! 01-JAN-2027:  JL WORKING MEMORY PASSED AS AN ARGUMENT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES CELL FACE FLUXES FOR ALL PDEs
! INCLUDES MULTIPLE SCALARS AND MULTI-STEP CHEMISTRY
! CLEAN CELL FACE

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
use cell_work
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
TYPE(cell_work_type), INTENT(IN) :: wk
INTEGER, INTENT(IN) :: iface


! LOCAL DATA
! ==========
DOUBLE PRECISION :: yevall(nspcmx),yevalr(nspcmx)
DOUBLE PRECISION :: ydvall(nspcmx),ydvalr(nspcmx)
DOUBLE PRECISION :: ymvall(nspcmx),ymvalr(nspcmx)
DOUBLE PRECISION :: ymvalh(nspcmx),ydvalh(nspcmx)
DOUBLE PRECISION :: yevalf(nspcmx),ydifff(nspcmx)
DOUBLE PRECISION :: yfluxf(nspcmx)
DOUBLE PRECISION :: diffmh(nspcmx),tdromh(nspcmx),dhmavt(nspcmx)
DOUBLE PRECISION :: hevalf(nspcmx)
DOUBLE PRECISION :: vistau(ncmpmx,ncmpmx)
DOUBLE PRECISION :: uevall(ncmpmx),uevalr(ncmpmx),uevalf(ncmpmx)
DOUBLE PRECISION :: ufluxf(ncmpmx)
DOUBLE PRECISION :: devall,tevall,pevall,aevall
DOUBLE PRECISION :: devalr,tevalr,pevalr,aevalr
DOUBLE PRECISION :: dmvall,tmvall,pmvall,eevall
DOUBLE PRECISION :: dmvalr,tmvalr,pmvalr,eevalr
DOUBLE PRECISION :: tmvalh,pmvalh,dmvalh,cpvalh,wmvalh,owvalh,tdvalh
DOUBLE PRECISION :: devalf,tevalf,pevalf,eevalf,ehvalf
DOUBLE PRECISION :: cpvall,rgvall,gammal
DOUBLE PRECISION :: cpvalr,rgvalr,gammar
DOUBLE PRECISION :: tdvall,pdvall
DOUBLE PRECISION :: tdvalr,pdvalr
DOUBLE PRECISION :: dfluxf,efluxf
DOUBLE PRECISION :: tcondf,vistrf
DOUBLE PRECISION :: vistnl,vist1l,vist2l
DOUBLE PRECISION :: vistnr,vist1r,vist2r
DOUBLE PRECISION :: viscoh,tcondh
DOUBLE PRECISION :: tdmavt,pdmavt,wdmavt,dhmduf
DOUBLE PRECISION :: ydcorr,ydcory
DOUBLE PRECISION :: ocsize,ffactr
INTEGER :: inext,ilevl,idirn
INTEGER :: ieface,jeface
INTEGER :: idrp1,idrp2
INTEGER :: jgpfac
INTEGER :: jface,jspec,kspec


! BEGIN
! =====

ASSOCIATE(icell => wk%icell, ygvalf => wk%ygvalf, ygradf => wk%ygradf,  &
          ymvalf => wk%ymvalf, ugvalf => wk%ugvalf, ugradf => wk%ugradf,  &
          dgvalf => wk%dgvalf, dmvalf => wk%dmvalf, tgvalf => wk%tgvalf,  &
          tgradf => wk%tgradf, tmvalf => wk%tmvalf, pgvalf => wk%pgvalf,  &
          pgradf => wk%pgradf, pmvalf => wk%pmvalf, egvalf => wk%egvalf,  &
          cpvalf => wk%cpvalf, rgvalf => wk%rgvalf)

! =============================================================================

! NEXT-DOOR CELL INDEX
inext = nxdoor(iface,icell)

! LEVEL AND RECIPROCAL SIZE OF LOCAL CELL
ilevl = nlevel(icell)
ocsize = ovsize(ilevl)

! DIRECTION INDEX
idirn = mdirn(iface)

! INITIALISE LOCAL MASS FRACTION ACCUMULATORS
DO jspec = 1,nspec
  yfluxf(jspec) = zero
  ydifff(jspec) = zero
  ymvall(jspec) = zero
  ymvalr(jspec) = zero
  ydvall(jspec) = zero
  ydvalr(jspec) = zero
  ydvalh(jspec) = zero
END DO

! =============================================================================

! CHECK FOR PRE-EXISTING CELL FACE VALUES
! ---------------------------------------
ieface = neface(iface,icell)
jeface = 0

IF(ieface == 0)THEN

! NO PRE-EXISTING CELL FACE VALUES
! --------------------------------

! POP A FREE SLOT OFF THE FREE SLOT STACK
  IF(istack > 1)THEN
    jeface = nfstak(istack)
    istack = istack - 1
  ELSE
    jeface = nfstak(1) + 1
    nfstak(1) = jeface
  END IF

! STORE INDEX IN NEXT-DOOR CELL
  jface = mapopp(iface)
  neface(jface,inext) = jeface

! =============================================================================

! COMPUTE NEW CELL FACE VALUES
! -----------------------------
! NOTE THAT L/R DISTINCTION IS IRRELEVANT AT THIS STAGE
! USE L FOR TEMPORARY STORAGE

! RUN THROUGH THE GAUSS POINTS
  DO jgpfac = 1, ngpfac

!   ---------------------------------------------------------------------------

!   STORE PRECOMPUTED CELL FACE VALUES
    deface(jgpfac,jeface) = dgvalf(jgpfac,iface)
    ueface(1,jgpfac,jeface) = ugvalf(1,jgpfac,iface)
    ueface(2,jgpfac,jeface) = ugvalf(2,jgpfac,iface)
    ueface(3,jgpfac,jeface) = ugvalf(3,jgpfac,iface)
    eeface(jgpfac,jeface) = egvalf(jgpfac,iface)
    teface(jgpfac,jeface) = tgvalf(jgpfac,iface)
    peface(jgpfac,jeface) = pgvalf(jgpfac,iface)
    DO jspec = 1, nspec
      yeface(jspec,jgpfac,jeface) = ygvalf(jspec,jgpfac,iface)
    END DO
    cpface(jgpfac,jeface) = cpvalf(jgpfac,iface)
    rgface(jgpfac,jeface) = rgvalf(jgpfac,iface)

!   ---------------------------------------------------------------------------

!   STORE PRECOMPUTED CELL FACE VALUES FOR MOLECULAR TRANSPORT
    dmface(jgpfac,jeface) = dmvalf(jgpfac,iface)
    tmface(jgpfac,jeface) = tmvalf(jgpfac,iface)
    pmface(jgpfac,jeface) = pmvalf(jgpfac,iface)
    DO jspec = 1, nspec
      ymface(jspec,jgpfac,jeface) = ymvalf(jspec,jgpfac,iface)
    END DO

!   ---------------------------------------------------------------------------

!   STORE PRECOMPUTED CELL FACE GRADIENTS
!   RSC 24-SEP-2024 BUG FIX P-GRADIENT
    udface(1,jgpfac,jeface) = ugradf(1,jgpfac,iface)
    udface(2,jgpfac,jeface) = ugradf(2,jgpfac,iface)
    udface(3,jgpfac,jeface) = ugradf(3,jgpfac,iface)
    tdface(jgpfac,jeface) = tgradf(jgpfac,iface)
    pdface(jgpfac,jeface) = pgradf(jgpfac,iface)
    DO jspec = 1, nspec
      ydface(jspec,jgpfac,jeface) = ygradf(jspec,jgpfac,iface)
    END DO

!   ---------------------------------------------------------------------------

  END DO
! END OF RUN THROUGH THE GAUSS POINTS

! =============================================================================

ELSE

! =============================================================================

! PRE-EXISTING CELL FACE VALUES
! -----------------------------

! RUN THROUGH THE GAUSS POINTS
  DO jgpfac = 1, ngpfac

!   ---------------------------------------------------------------------------

!   GET THE CELL FACE VALUES
!   ------------------------

!   RETRIEVED VALUES
!   ----------------
!   STORED IN L

!   CELL FACE VALUES
    devall = deface(jgpfac,ieface)
    uevall(1) = ueface(1,jgpfac,ieface)
    uevall(2) = ueface(2,jgpfac,ieface)
    uevall(3) = ueface(3,jgpfac,ieface)
    eevall = eeface(jgpfac,ieface)
    tevall = teface(jgpfac,ieface)
    pevall = peface(jgpfac,ieface)
    DO jspec = 1, nspec
      yevall(jspec) = yeface(jspec,jgpfac,ieface)
    END DO
    cpvall = cpface(jgpfac,ieface)
    rgvall = rgface(jgpfac,ieface)

!   CELL FACE VALUES FOR MOLECULAR TRANSPORT
    dmvall = dmface(jgpfac,ieface)
    tmvall = tmface(jgpfac,ieface)
    pmvall = pmface(jgpfac,ieface)
    DO jspec = 1, nspec
      ymvall(jspec) = ymface(jspec,jgpfac,ieface)
    END DO

!   VISCOUS STRESS TENSOR
    vistnl = udface(1,jgpfac,ieface)
    vist1l = udface(2,jgpfac,ieface)
    vist2l = udface(3,jgpfac,ieface)

!   CELL FACE GRADIENTS
    tdvall = tdface(jgpfac,ieface)
    pdvall = pdface(jgpfac,ieface)
    DO jspec = 1, nspec
      ydvall(jspec) = ydface(jspec,jgpfac,ieface)
    END DO

!   ---------------------------------------------------------------------------

!   NEW CELL FACE VALUES
!   --------------------
!   STORED IN R

!   CELL FACE VALUES
    devalr = dgvalf(jgpfac,iface)
    uevalr(1) = ugvalf(1,jgpfac,iface)
    uevalr(2) = ugvalf(2,jgpfac,iface)
    uevalr(3) = ugvalf(3,jgpfac,iface)
    eevalr = egvalf(jgpfac,iface)
    tevalr = tgvalf(jgpfac,iface)
    pevalr = pgvalf(jgpfac,iface)
    DO jspec = 1, nspec
      yevalr(jspec) = ygvalf(jspec,jgpfac,iface)
    END DO
    cpvalr = cpvalf(jgpfac,iface)
    rgvalr = rgvalf(jgpfac,iface)

!   CELL FACE VALUES FOR MOLECULAR TRANSPORT
    dmvalr = dmvalf(jgpfac,iface)
    tmvalr = tmvalf(jgpfac,iface)
    pmvalr = pmvalf(jgpfac,iface)
    DO jspec = 1, nspec
      ymvalr(jspec) = ymvalf(jspec,jgpfac,iface)
    END DO

!   VISCOUS STRESS TENSOR
    vistnr = ugradf(1,jgpfac,iface)
    vist1r = ugradf(2,jgpfac,iface)
    vist2r = ugradf(3,jgpfac,iface)

!   CELL FACE GRADIENTS
!   RSC 14-JUN-2024 BUG FIX P-GRADIENT
    tdvalr = tgradf(jgpfac,iface)
!    pdvalr = pdface(jgpfac,iface)
    pdvalr = pgradf(jgpfac,iface)
    DO jspec = 1, nspec
      ydvalr(jspec) = ygradf(jspec,jgpfac,iface)
    END DO

!   ---------------------------------------------------------------------------

!   SPEED OF SOUND
!   RSC 28-FEB-2025
    gammal = cpvall/(cpvall - rgvall)
    gammar = cpvalr/(cpvalr - rgvalr)
!    gammal = cpvall*rgvall/(cpvall - rgvall)
!    gammar = cpvalr*rgvalr/(cpvalr - rgvalr)
    aevall = SQRT(gammal*rgvall*tevall)
    aevalr = SQRT(gammar*rgvalr*tevalr)

!   ---------------------------------------------------------------------------

!   CONVECTIVE TERMS
!   RIEMANN PROBLEM AT EACH GAUSS POINT
!   RSC 28-FEB-2025

!   CHECK L/R BASED ON COORDINATE DIRECTION AT THE FACE
    IF(msign(iface) > 0)THEN

!     L AND R ARE CORRECT
      CALL rieman(devall,uevall,pevall,yevall,gammal,aevall,  &
                  devalr,uevalr,pevalr,yevalr,gammar,aevalr,  &
                  devalf,uevalf,pevalf,yevalf,idirn)

    ELSE

!     SWAP L AND R
!     UA BUG FIX GAMMA SWAP
!      CALL rieman(devalr,uevalr,pevalr,yevalr,gammal,aevalr,  &
!                  devall,uevall,pevall,yevall,gammar,aevall,  &
!                  devalf,uevalf,pevalf,yevalf,idirn)
      CALL rieman(devalr,uevalr,pevalr,yevalr,gammar,aevalr,  &
                  devall,uevall,pevall,yevall,gammal,aevall,  &
                  devalf,uevalf,pevalf,yevalf,idirn)

    END IF

!   ---------------------------------------------------------------------------

!   TEMPERATURE FROM THERMAL EOS
    CALL tempth(devalf,pevalf+prefer,yevalf,tevalf)

!   SPECIES ENTHALPIES FROM CALORIC EOS
    CALL enthpy(devalf,tevalf,hevalf)

!   ---------------------------------------------------------------------------

!   MIXTURE INTERNAL ENERGY
    eevalf = uevalf(1)*uevalf(1) + uevalf(2)*uevalf(2)  &
        + uevalf(3)*uevalf(3)
    eevalf = half*eevalf
    ehvalf = zero
    DO jspec = 1, nspec
      ehvalf = ehvalf + yevalf(jspec)*hevalf(jspec)
    END DO

!   ---------------------------------------------------------------------------

!   MOLECULAR TRANSPORT COEFFICIENTS
    tmvalh = half*(tmvall + tmvalr)
    pmvalh = half*(pmvall + pmvalr) + prefer
    dmvalh = half*(dmvall + dmvalr)
    cpvalh = half*(cpvall + cpvalr)
    owvalh = half*(rgvall + rgvalr)/rguniv
    wmvalh = one/owvalh
    DO jspec = 1, nspec
      ymvalh(jspec) = half*(ymvall(jspec) + ymvalr(jspec))
    END DO
    CALL tranco(tmvalh,pmvalh,dmvalh,cpvalh,wmvalh,ymvalh,  &
                viscoh,tcondh,diffmh,tdromh)

!   ---------------------------------------------------------------------------

!   VISCOUS TERMS
    idrp1 = mnvist(1,idirn)
    idrp2 = mnvist(2,idirn)
    vistau(idirn,idirn) = half*viscoh*(vistnl + vistnr)
    vistau(idrp1,idirn) = half*viscoh*(vist1l + vist1r)
    vistau(idrp2,idirn) = half*viscoh*(vist2l + vist2r)
    vistrf = uevalf(1)*vistau(1,idirn)  &
           + uevalf(2)*vistau(2,idirn)  &
           + uevalf(3)*vistau(3,idirn)

!   THERMAL CONDUCTIVITY TERMS
    tdvalh = half*(tdvall + tdvalr)
    tcondf = tcondh*tdvalh

!   MASS DIFFUSIVITY TERMS
    DO jspec = 1, nspec
      ydvalh(jspec) = half*(ydvall(jspec) + ydvalr(jspec))
      ydifff(jspec) = diffmh(jspec)*ydvalh(jspec)
    END DO

!   ---------------------------------------------------------------------------

!   MIXTURE AVERAGED TRANSPORT
    IF(flmavt)THEN

      wdmavt = zero
      DO jspec = 1, nspec
        wdmavt = wdmavt + ovwmol(jspec)*ydvalh(jspec)
      END DO
      wdmavt = wmvalh*wdmavt

      pdmavt = half*(pdvall + pdvalr)/pmvalh

      DO jspec = 1, nspec

        ydifff(jspec) = ydifff(jspec) + diffmh(jspec)*ymvalh(jspec)  &
                      *(pdmavt*(one - wmolar(jspec)*owvalh) - wdmavt)

        dhmavt(jspec) = ydifff(jspec)

      END DO

!     SORET EFFECT
!     RSC 15-JUN-2023 BUG FIX
!     RSC 31-MAR-2026 BUG FIX
      IF(flmsor)THEN

        tdmavt = tdvalh/tmvalh
        DO kspec = 1, nsptdr
          jspec = isptdr(kspec)
          ydifff(jspec) = ydifff(jspec)  &
          + diffmh(jspec)*ymvalh(jspec)*tdromh(jspec)*tdmavt
        END DO

      END IF

!     DUFOUR EFFECT
      IF(flmduf)THEN

        dhmduf = zero
        DO kspec = 1, nsptdr
          jspec = isptdr(kspec)
          dhmduf = dhmduf + rgspec(jspec)*tdromh(jspec)*dhmavt(jspec)
        END DO
        tcondf = tcondf + dhmduf*tmvalh

      END IF

    END IF
!   MIXTURE AVERAGED TRANSPORT

!   ---------------------------------------------------------------------------

!   FLUXES
!   ------
!   MASS
    dfluxf = devalf*uevalf(idirn)

!   MOMENTUM
    ufluxf(1) = dfluxf*uevalf(1) + pevalf*rdelta(1,idirn) - vistau(1,idirn)
    ufluxf(2) = dfluxf*uevalf(2) + pevalf*rdelta(2,idirn) - vistau(2,idirn)
    ufluxf(3) = dfluxf*uevalf(3) + pevalf*rdelta(3,idirn) - vistau(3,idirn)

!   ENERGY
    efluxf = dfluxf*eevalf - tcondf - vistrf
    efluxf = efluxf + dfluxf*ehvalf

!   SPECIES MASS FRACTION
!   ALSO COMPUTE THE DIFFUSIVE CORRECTION
    ydcorr = zero
    DO jspec = 1, nspec
      yfluxf(jspec) = dfluxf*yevalf(jspec) - ydifff(jspec)
      ydcorr = ydcorr + ydifff(jspec)
    END DO

!   APPLY DIFFUSIVE CORRECTION
!   ENERGY EQUATION
!   SPECIES ENTHALPY TRANSPORT
    DO jspec = 1, nspec
      ydcory = ydcorr*yevalf(jspec)
      yfluxf(jspec) = yfluxf(jspec) + ydcory
      efluxf = efluxf - (ydifff(jspec)-ydcory)*hevalf(jspec)
    END DO

!   ---------------------------------------------------------------------------

!   ADD FLUXES TO RHS ACCUMULATORS
!   ------------------------------

!   SCALING
    ffactr = gpflux*rsign(iface)
    dfluxf = ffactr*dfluxf
    ufluxf(1) = ffactr*ufluxf(1)
    ufluxf(2) = ffactr*ufluxf(2)
    ufluxf(3) = ffactr*ufluxf(3)
    efluxf = ffactr*efluxf

!   LOCAL CELL
    drhs(icell) = drhs(icell) + dfluxf
    urhs(1,icell) = urhs(1,icell) + ufluxf(1)
    urhs(2,icell) = urhs(2,icell) + ufluxf(2)
    urhs(3,icell) = urhs(3,icell) + ufluxf(3)
    erhs(icell) = erhs(icell) + efluxf
    DO jspec = 1, nspec
      yfluxf(jspec) = ffactr*yfluxf(jspec)
      yrhs(jspec,icell) = yrhs(jspec,icell) + yfluxf(jspec)
    END DO

!   NEIGHBOUR
    drhs(inext) = drhs(inext) - dfluxf
    urhs(1,inext) = urhs(1,inext) - ufluxf(1)
    urhs(2,inext) = urhs(2,inext) - ufluxf(2)
    urhs(3,inext) = urhs(3,inext) - ufluxf(3)
    erhs(inext) = erhs(inext) - efluxf
    DO jspec = 1, nspec
      yrhs(jspec,inext) = yrhs(jspec,inext) - yfluxf(jspec)
    END DO

!   ---------------------------------------------------------------------------

  END DO
! END OF RUN THROUGH THE GAUSS POINTS

! -----------------------------------------------------------------------------

! PUSH A FREE SLOT ONTO THE FREE SLOT STACK
  IF(ieface < nfstak(1))THEN
    istack = istack + 1
    nfstak(istack) = ieface
  ELSE
    nfstak(1) = nfstak(1) - 1
  END IF

! FREE THE SLOT
  neface(iface,icell) = 0

! =============================================================================

END IF
! END OF CHECK FOR PRE-EXISTING CELL FACE VALUES

! =============================================================================


END ASSOCIATE

RETURN
END SUBROUTINE cfluxf
