SUBROUTINE cfluxf(jeface)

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
! 02-JAN-2027:  JL ONE ROUTINE FOR ALL INTERIOR CELL FACES
!               REPLACES C2H2HF AND CH22HF

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES THE FLUXES THROUGH ONE CELL FACE FOR ALL PDEs
! INCLUDES MULTIPLE SCALARS AND MULTI-STEP CHEMISTRY
! USES THE VALUES STORED BY CFSTOR ON BOTH SIDES OF THE FACE
! THE FLUXES ARE POSITIVE IN THE DIRECTION OF INCREASING COORDINATE
! AND ARE ADDED TO THE CELLS BY CFSUMM

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER, INTENT(IN) :: jeface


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
DOUBLE PRECISION :: dmvall,tmvall,pmvall
DOUBLE PRECISION :: dmvalr,tmvalr,pmvalr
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
INTEGER :: idirn
INTEGER :: idrp1,idrp2
INTEGER :: jgpfac
INTEGER :: jspec,kspec


! BEGIN
! =====

! =============================================================================

! DIRECTION INDEX
idirn = nfdirn(jeface)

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

! INITIALISE THE FLUXES THROUGH THE FACE
dfface(jeface) = zero
ufface(1,jeface) = zero
ufface(2,jeface) = zero
ufface(3,jeface) = zero
efface(jeface) = zero
DO jspec = 1, nspec
  yfface(jspec,jeface) = zero
END DO

! =============================================================================

! RUN THROUGH THE GAUSS POINTS
DO jgpfac = 1, ngpfac

! ---------------------------------------------------------------------------

! VALUES ON SIDE 1
! ----------------
! CELL FACE VALUES
  devall = deface(jgpfac,1,jeface)
  uevall(1) = ueface(1,jgpfac,1,jeface)
  uevall(2) = ueface(2,jgpfac,1,jeface)
  uevall(3) = ueface(3,jgpfac,1,jeface)
  tevall = teface(jgpfac,1,jeface)
  pevall = peface(jgpfac,1,jeface)
  DO jspec = 1, nspec
    yevall(jspec) = yeface(jspec,jgpfac,1,jeface)
  END DO
  cpvall = cpface(jgpfac,1,jeface)
  rgvall = rgface(jgpfac,1,jeface)

! CELL FACE VALUES FOR MOLECULAR TRANSPORT
  dmvall = dmface(jgpfac,1,jeface)
  tmvall = tmface(jgpfac,1,jeface)
  pmvall = pmface(jgpfac,1,jeface)
  DO jspec = 1, nspec
    ymvall(jspec) = ymface(jspec,jgpfac,1,jeface)
  END DO

! VISCOUS STRESS TENSOR
  vistnl = udface(1,jgpfac,1,jeface)
  vist1l = udface(2,jgpfac,1,jeface)
  vist2l = udface(3,jgpfac,1,jeface)

! CELL FACE GRADIENTS
  tdvall = tdface(jgpfac,1,jeface)
  pdvall = pdface(jgpfac,1,jeface)
  DO jspec = 1, nspec
    ydvall(jspec) = ydface(jspec,jgpfac,1,jeface)
  END DO

! VALUES ON SIDE 2
! ----------------
! CELL FACE VALUES
  devalr = deface(jgpfac,2,jeface)
  uevalr(1) = ueface(1,jgpfac,2,jeface)
  uevalr(2) = ueface(2,jgpfac,2,jeface)
  uevalr(3) = ueface(3,jgpfac,2,jeface)
  tevalr = teface(jgpfac,2,jeface)
  pevalr = peface(jgpfac,2,jeface)
  DO jspec = 1, nspec
    yevalr(jspec) = yeface(jspec,jgpfac,2,jeface)
  END DO
  cpvalr = cpface(jgpfac,2,jeface)
  rgvalr = rgface(jgpfac,2,jeface)

! CELL FACE VALUES FOR MOLECULAR TRANSPORT
  dmvalr = dmface(jgpfac,2,jeface)
  tmvalr = tmface(jgpfac,2,jeface)
  pmvalr = pmface(jgpfac,2,jeface)
  DO jspec = 1, nspec
    ymvalr(jspec) = ymface(jspec,jgpfac,2,jeface)
  END DO

! VISCOUS STRESS TENSOR
  vistnr = udface(1,jgpfac,2,jeface)
  vist1r = udface(2,jgpfac,2,jeface)
  vist2r = udface(3,jgpfac,2,jeface)

! CELL FACE GRADIENTS
  tdvalr = tdface(jgpfac,2,jeface)
  pdvalr = pdface(jgpfac,2,jeface)
  DO jspec = 1, nspec
    ydvalr(jspec) = ydface(jspec,jgpfac,2,jeface)
  END DO

! ---------------------------------------------------------------------------

! SPEED OF SOUND
! RSC 28-FEB-2025
  gammal = cpvall/(cpvall - rgvall)
  gammar = cpvalr/(cpvalr - rgvalr)
!  gammal = cpvall*rgvall/(cpvall - rgvall)
!  gammar = cpvalr*rgvalr/(cpvalr - rgvalr)
  aevall = SQRT(gammal*rgvall*tevall)
  aevalr = SQRT(gammar*rgvalr*tevalr)

! ---------------------------------------------------------------------------

! CONVECTIVE TERMS
! RIEMANN PROBLEM AT EACH GAUSS POINT
! RSC 28-FEB-2025

! L IS ALWAYS THE CELL AT THE LOWER COORDINATE
  CALL rieman(devall,uevall,pevall,yevall,gammal,aevall,  &
              devalr,uevalr,pevalr,yevalr,gammar,aevalr,  &
              devalf,uevalf,pevalf,yevalf,idirn)

! ---------------------------------------------------------------------------

! TEMPERATURE FROM THERMAL EOS
  CALL tempth(devalf,pevalf+prefer,yevalf,tevalf)

! SPECIES ENTHALPIES FROM CALORIC EOS
  CALL enthpy(devalf,tevalf,hevalf)

! ---------------------------------------------------------------------------

! MIXTURE INTERNAL ENERGY
  eevalf = uevalf(1)*uevalf(1) + uevalf(2)*uevalf(2)  &
      + uevalf(3)*uevalf(3)
  eevalf = half*eevalf
  ehvalf = zero
  DO jspec = 1, nspec
    ehvalf = ehvalf + yevalf(jspec)*hevalf(jspec)
  END DO

! ---------------------------------------------------------------------------

! MOLECULAR TRANSPORT COEFFICIENTS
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

! ---------------------------------------------------------------------------

! VISCOUS TERMS
  idrp1 = mnvist(1,idirn)
  idrp2 = mnvist(2,idirn)
  vistau(idirn,idirn) = half*viscoh*(vistnl + vistnr)
  vistau(idrp1,idirn) = half*viscoh*(vist1l + vist1r)
  vistau(idrp2,idirn) = half*viscoh*(vist2l + vist2r)
  vistrf = uevalf(1)*vistau(1,idirn)  &
         + uevalf(2)*vistau(2,idirn)  &
         + uevalf(3)*vistau(3,idirn)

! THERMAL CONDUCTIVITY TERMS
  tdvalh = half*(tdvall + tdvalr)
  tcondf = tcondh*tdvalh

! MASS DIFFUSIVITY TERMS
  DO jspec = 1, nspec
    ydvalh(jspec) = half*(ydvall(jspec) + ydvalr(jspec))
    ydifff(jspec) = diffmh(jspec)*ydvalh(jspec)
  END DO

! ---------------------------------------------------------------------------

! MIXTURE AVERAGED TRANSPORT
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

!   SORET EFFECT
!   RSC 15-JUN-2023 BUG FIX
!   RSC 31-MAR-2026 BUG FIX
    IF(flmsor)THEN

      tdmavt = tdvalh/tmvalh
      DO kspec = 1, nsptdr
        jspec = isptdr(kspec)
        ydifff(jspec) = ydifff(jspec)  &
        + diffmh(jspec)*ymvalh(jspec)*tdromh(jspec)*tdmavt
      END DO

    END IF

!   DUFOUR EFFECT
    IF(flmduf)THEN

      dhmduf = zero
      DO kspec = 1, nsptdr
        jspec = isptdr(kspec)
        dhmduf = dhmduf + rgspec(jspec)*tdromh(jspec)*dhmavt(jspec)
      END DO
      tcondf = tcondf + dhmduf*tmvalh

    END IF

  END IF
! MIXTURE AVERAGED TRANSPORT

! ---------------------------------------------------------------------------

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

! ---------------------------------------------------------------------------

! ADD TO THE FLUXES THROUGH THE FACE
! ----------------------------------
  dfface(jeface) = dfface(jeface) + gpflux*dfluxf
  ufface(1,jeface) = ufface(1,jeface) + gpflux*ufluxf(1)
  ufface(2,jeface) = ufface(2,jeface) + gpflux*ufluxf(2)
  ufface(3,jeface) = ufface(3,jeface) + gpflux*ufluxf(3)
  efface(jeface) = efface(jeface) + gpflux*efluxf
  DO jspec = 1, nspec
    yfface(jspec,jeface) = yfface(jspec,jeface) + gpflux*yfluxf(jspec)
  END DO

! ---------------------------------------------------------------------------

END DO
! END OF RUN THROUGH THE GAUSS POINTS

! =============================================================================


RETURN
END SUBROUTINE cfluxf
