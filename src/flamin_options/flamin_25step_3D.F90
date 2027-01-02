SUBROUTINE flamin

! *****************************************************************************

! FLAMIN
! ======

! AUTHOR
! ------
! J.LAI

! CHANGE RECORD
! -------------
! 02-JAN-2027:  JL CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! SETS INITIAL THERMOCHEMICAL FIELD
! SMALL SPHERICAL METHANE-AIR FLAME IN A PERIODIC 3D BOX
! FOR THE 25-STEP MECHANISM: HOT PRODUCTS IN THE CENTRE

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
! FLAME RADIUS AND THICKNESS AS FRACTIONS OF THE DOMAIN SIZE
DOUBLE PRECISION, PARAMETER :: rlocat = 2.5D-1
DOUBLE PRECISION, PARAMETER :: rthick = 1.25D-1

! PRODUCT TEMPERATURE
DOUBLE PRECISION, PARAMETER :: trinp = 2.2D3

! SPECIES NUMBERS
INTEGER, PARAMETER :: jch4 = 1, jo2 = 2, jco2 = 3, jh2o = 4
INTEGER, PARAMETER :: jo = 6, joh = 7, jh = 8, jco = 11

! LARGEST MASS FRACTIONS OF INTERMEDIATE SPECIES, IN THE MIDDLE OF THE FLAME
DOUBLE PRECISION, PARAMETER :: yrmdo = 5.0D-4, yrmdoh = 2.0D-3
DOUBLE PRECISION, PARAMETER :: yrmdh = 1.0D-4, yrmdco = 2.0D-2


! FUNCTION
! ========
DOUBLE PRECISION :: erfunc
EXTERNAL erfunc


! LOCAL DATA
! ==========
DOUBLE PRECISION :: yrinp(nspcmx)
DOUBLE PRECISION :: xcoord,ycoord,zcoord,radius
DOUBLE PRECISION :: cprogr,cmiddl,rcgmix,ysumok
INTEGER(KIND=int64) :: mcrun
INTEGER :: mlevel,mx,my,mz
INTEGER :: jcell,jspec


! BEGIN
! =====

! =============================================================================

! CHECK THE MECHANISM
IF((nspec /= 16).OR.(spcsym(jch4) /= 'CH4').OR.(spcsym(jco) /= 'CO'))THEN
  CALL erhand('flamin','needs the 25-step mechanism.',4)
END IF

! PRODUCTS OF COMPLETE COMBUSTION OF THE REACTANTS IN THE CONTROL FILE
! CH4 + 2 O2 = CO2 + 2 H2O, STOICHIOMETRIC OR LEAN
yrinp = yrin
yrinp(jch4) = zero
yrinp(jo2) = yrin(jo2) - two*yrin(jch4)*wmolar(jo2)/wmolar(jch4)
yrinp(jco2) = yrin(jco2) + yrin(jch4)*wmolar(jco2)/wmolar(jch4)
yrinp(jh2o) = yrin(jh2o) + two*yrin(jch4)*wmolar(jh2o)/wmolar(jch4)
yrinp(jo2) = MAX(yrinp(jo2),zero)

! =============================================================================

DO jcell = 1,ncell

! DISTANCE FROM THE CENTRE
  CALL mcrtrv(mcrun,nmcode,nsizmx,jcell)
  mlevel = nlevel(jcell)
  CALL mccxyz(mcrun,mlevel,mx,my,mz)
  xcoord = (REAL(mx) + half)*hcsize(mlevel) - half*xgdlen
  ycoord = (REAL(my) + half)*hcsize(mlevel) - half*ygdlen
  zcoord = (REAL(mz) + half)*hcsize(mlevel) - half*zgdlen
  radius = SQRT(xcoord*xcoord + ycoord*ycoord + zcoord*zcoord)/xgdlen

! REACTION PROGRESS VARIABLE
  cprogr = half*(one - erfunc((radius-rlocat)/rthick))
  cmiddl = four*cprogr*(one-cprogr)

! SPECIES MASS FRACTIONS: THE LAST SPECIES MAKES THE SUM EQUAL TO ONE
  DO jspec = 1,nspec
    yrun(jspec,jcell) = yrin(jspec) + cprogr*(yrinp(jspec) - yrin(jspec))
  END DO
  yrun(jo,jcell) = yrmdo*cmiddl
  yrun(joh,jcell) = yrmdoh*cmiddl
  yrun(jh,jcell) = yrmdh*cmiddl
  yrun(jco,jcell) = yrmdco*cmiddl
  ysumok = zero
  DO jspec = 1,nspm1
    ysumok = ysumok + yrun(jspec,jcell)
  END DO
  yrun(nspec,jcell) = one - ysumok

! TEMPERATURE, AND DENSITY AT CONSTANT PRESSURE
  trun(jcell) = trin + cprogr*(trinp - trin)
  rcgmix = zero
  DO jspec = 1,nspec
    rcgmix = rcgmix + rgspec(jspec)*yrun(jspec,jcell)
  END DO
  drun(jcell) = prin/(rcgmix*trun(jcell))

END DO

! =============================================================================


RETURN
END SUBROUTINE flamin
