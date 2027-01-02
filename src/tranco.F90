SUBROUTINE tranco(tlocal,plocal,dlocal,cplocl,wmlocl,ylocal,  &
                  vslocl,tclocl,dmlocl,tdlocl)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! TRANCO
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 28-SEP-2014:  CREATED
! 29-JUL-2020:  RSC MODIFIED FOR MIXTURE AVERAGED TRANSPORT
! 15-SEP-2020:  RSC REFITTED TRANSPORT COEFFICIENTS
! 25-MAY-2023:  RSC BUG FIX THERMAL DIFFUSION RATIO
! 29-MAR-2026:  RSC BUG FIX THERMAL DIFFUSION RATIO
! 26-MAY-2026:  RSC INITIALISE THERMAL DIFFUSION RATIO FOR CONST LE
! 01-JAN-2027:  JL REORDER LOOPS AND REMOVE REPEATED ROOTS FOR SPEED
! 02-JAN-2027:  JL ALSO RUNS ON A GPU

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES LOCAL VISCOSITY, THERMAL CONDUCTIVITY AND MASS DIFFUSIVITY

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN)  :: tlocal
DOUBLE PRECISION, INTENT(IN)  :: plocal
DOUBLE PRECISION, INTENT(IN)  :: dlocal
DOUBLE PRECISION, INTENT(IN)  :: cplocl
DOUBLE PRECISION, INTENT(IN)  :: wmlocl
DOUBLE PRECISION, INTENT(IN)  :: ylocal(nspcmx)
DOUBLE PRECISION, INTENT(OUT) :: vslocl
DOUBLE PRECISION, INTENT(OUT) :: tclocl
DOUBLE PRECISION, INTENT(OUT) :: dmlocl(nspcmx)
DOUBLE PRECISION, INTENT(OUT) :: tdlocl(nspcmx)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: dmspec(nspcmx,nspcmx)
DOUBLE PRECISION :: vsspec(nspcmx),tcspec(nspcmx)
DOUBLE PRECISION :: vsroot(nspcmx),ovroot(nspcmx)
DOUBLE PRECISION :: xmolfr(nspcmx),tdspec(nspcmx)
DOUBLE PRECISION :: thcocp,tratio,pratio,dfactr
DOUBLE PRECISION :: vssum1,vssum2,tcsum1,tcsum2,tdrsum
DOUBLE PRECISION :: fornow
INTEGER :: jspec,kspec,jcoeff


! ALSO COMPILE THIS SUBROUTINE FOR A GPU
!$OMP DECLARE TARGET

! BEGIN
! =====

! =============================================================================

! EVALUATE MIXTURE VISCOSITY, THERMAL CONDUCTIVITY AND MASS DIFFUSIVITY

! MIXTURE AVERAGED TRANSPORT GLOBAL SWITCH
IF(flmavt)THEN

! =============================================================================

! MIXTURE AVERAGED TRANSPORT
! --------------------------

! PRESSURE AND TEMPERATURE RATIOS
  pratio = pdifgb/plocal
  tratio = tlocal/tdifgb
  dfactr = dlocal*pratio*tratio*tratio

! MOLE FRACTIONS
  DO jspec = 1, nspec
    xmolfr(jspec) = ylocal(jspec)*wmlocl*ovwmol(jspec)
  END DO

! -----------------------------------------------------------------------------

! MIXTURE VISCOSITY
! -----------------
  DO jspec = 1, nspec
    fornow = viscco(ncovis,jspec)
    DO jcoeff = ncovm1,1,-1
      fornow = viscco(jcoeff,jspec) + fornow*tratio
    END DO
    vsspec(jspec) = fornow
!   ROOTS ARE TAKEN ONCE PER SPECIES, NOT ONCE PER PAIR OF SPECIES
    vsroot(jspec) = SQRT(fornow)
    ovroot(jspec) = one/vsroot(jspec)
  END DO
  vslocl = zero
  DO jspec = 1, nspec
    vssum1 = zero
    DO kspec = 1, nspec
      vssum2 = one + vsroot(jspec)*ovroot(kspec)*wilko2(kspec,jspec)
      vssum2 = vssum2*vssum2*wilko1(kspec,jspec)
      vssum1 = vssum1 + xmolfr(kspec)*vssum2
    END DO
    vslocl = vslocl + xmolfr(jspec)*vsspec(jspec)/vssum1
  END DO

! -----------------------------------------------------------------------------

! MIXTURE THERMAL CONDUCTIVITY
! ----------------------------
  tcsum1 = zero
  tcsum2 = zero
  DO jspec = 1, nspec
    fornow = condco(ncocon,jspec)
    DO jcoeff = ncocm1,1,-1
      fornow = condco(jcoeff,jspec) + fornow*tratio
    END DO
    tcspec(jspec) = fornow
    tcsum1 = tcsum1 + xmolfr(jspec)*tcspec(jspec)
    tcsum2 = tcsum2 + xmolfr(jspec)/tcspec(jspec)
  END DO
  tclocl = half*(tcsum1 + one/tcsum2)

! -----------------------------------------------------------------------------

! SPECIES DIFFUSION COEFFICIENTS
! ------------------------------
  DO jspec = 1, nspec
    DO kspec = 1, jspec
      dmspec(kspec,jspec) = diffco(ncodif,kspec,jspec)
    END DO
    DO jcoeff = ncodm1,1,-1
      DO kspec = 1, jspec
        dmspec(kspec,jspec) = diffco(jcoeff,kspec,jspec)  &
                            + dmspec(kspec,jspec)*tratio
      END DO
    END DO
  END DO
  DO jspec = 1, nspec
    DO kspec = jspec+1, nspec
      dmspec(kspec,jspec) = dmspec(jspec,kspec)
    END DO
  END DO
  DO jspec = 1, nspec
    fornow = zero
    DO kspec = 1, jspec-1
      fornow = fornow + xmolfr(kspec)*dmspec(kspec,jspec)
    END DO
    DO kspec = jspec+1, nspec
      fornow = fornow + xmolfr(kspec)*dmspec(kspec,jspec)
    END DO
    dmlocl(jspec) = dfactr*(one - ylocal(jspec))/fornow
  END DO

! -----------------------------------------------------------------------------

! INITIALISE THERMAL DIFFUSION RATIO
  DO jspec = 1, nspec
    tdlocl(jspec) = zero
  END DO

! THERMAL DIFFUSION RATIO GLOBAL SWITCH
  IF(flmtdr)THEN

!   RUN THROUGH SPECIES REQUIRED FOR THERMAL DIFFUSION RATIO
!   RSC 25-MAY-2023
!   RSC 29-MAR-2026
!    DO lspec = 1, nsptdr
!
!!     SELECTED SPECIES ONLY
!      jspec = isptdr(lspec)
!
    DO jspec = 1, nspec

!     SPECIES THERMAL DIFFUSION RATIO FROM POLYNOMIAL
      DO kspec = 1, nspec
        tdspec(kspec) = tdrcco(ncotdr,kspec,jspec)
      END DO
      DO jcoeff = ncotm1,1,-1
        DO kspec = 1, nspec
          tdspec(kspec) = tdrcco(jcoeff,kspec,jspec) + tdspec(kspec)*tratio
        END DO
      END DO

!     MIXTURE THERMAL DIFFUSION RATIO FROM COMBINATION RULE
      DO kspec = 1, nspec
        tdlocl(jspec) = tdlocl(jspec) + xmolfr(kspec)*tdspec(kspec)
      END DO

    END DO

  END IF
! THERMAL DIFFUSION RATIO GLOBAL SWITCH

! =============================================================================

ELSE

! =============================================================================

! CONSTANT LEWIS NUMBER TRANSPORT
! -------------------------------
  thcocp = alamda*EXP(rlamda*LOG(tlocal))

  vslocl = thcocp*prantl

  tclocl = thcocp*cplocl

  DO jspec = 1, nspec
    dmlocl(jspec) = thcocp*olewis(jspec)
  END DO

! RSC INITIALISE THERMAL DIFFUSION RATIO
  tdlocl = zero

! =============================================================================

END IF
! MIXTURE AVERAGED TRANSPORT GLOBAL SWITCH

! =============================================================================


RETURN
END SUBROUTINE tranco
