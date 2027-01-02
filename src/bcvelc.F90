SUBROUTINE bcvelc(jindex,gbcloc,btime,ubcval,uconst)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! BCVELC
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 20-JUL-2008:  CREATED
! 11-JUN-2020:  RSC MOFIFIED FOR NSCBC INFLOW
! 26-JUN-2020:  RSC/LHC INTRODUCE THIRD FOURIER-SPACE DIMENSION
! 07-APR-2021:  RSC CONSTANT INLET NORMAL VELOCITY
!                 WITH (CO)SINUSOIDAL OR GAUSSIAN Y-PROFILE
! 06-MAR-2022:  RSC BUG FIX ZERO DOMAIN LENGTH
! 02-DEC-2024:  RSC BUG FIX GLOBAL DOMAIN LENGTH
! 02-JAN-2027:  JL ALLOW FOR OPENMP THREADS

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! IMPOSES BC FOR VELOCITY COMPONENTS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: rtoler = 1.0D-8
! RSC BUG FIX ZERO DOMAIN LENGTH
DOUBLE PRECISION, PARAMETER :: gdltol = 1.0D-10


!! FUNCTION
!! ========
! DOUBLE PRECISION erfunc
! EXTERNAL erfunc


! ARGUMENTS
! =========
INTEGER, INTENT(IN)           :: jindex
DOUBLE PRECISION, INTENT(IN)  :: gbcloc(ncmpmx)
DOUBLE PRECISION, INTENT(IN)  :: btime
DOUBLE PRECISION, INTENT(OUT) :: ubcval(ncmpmx)
DOUBLE PRECISION, INTENT(OUT) :: uconst(ncmpmx)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: ubctrb(ncmpmx)
DOUBLE PRECISION :: ssumre,sdifre,ssumim,sdifim
DOUBLE PRECISION :: scosk1,ssink1,scosk2,ssink2
DOUBLE PRECISION :: bltime,cbcsiz,xcoord,ycoord,zcoord
DOUBLE PRECISION :: argmnt
! DOUBLE PRECISION bdelta,argmn1,argmn2
DOUBLE PRECISION :: rcell1,rcell2,rcell3
INTEGER :: jbcell,jbface,jbdirn,jbdrp1,jbdrp2,jblevl
INTEGER :: kmode1,kmode2,kmode3,iklist


! BEGIN
! =====

! =============================================================================

! BC CELL DATA
jbcell = nbccel(jindex)
jbface = nbcfac(jindex)
jblevl = nlevel(jbcell)
jbdirn = mdirn(jbface)
jbdrp1 = mnvist(1,jbdirn)
jbdrp2 = mnvist(2,jbdirn)

! BC TIME
bltime = btime

! BC COORDINATES
cbcsiz = hcsize(jblevl)
xcoord = bcoord(1,jindex) + gbcloc(1)*cbcsiz
ycoord = bcoord(2,jindex) + gbcloc(2)*cbcsiz
zcoord = bcoord(3,jindex) + gbcloc(3)*cbcsiz

! INITIALISE LOCAL INLET VELOCITIES
ubcval(1) = zero
ubcval(2) = zero
ubcval(3) = zero
uconst(1) = ubcnst(1,jbface)
uconst(2) = ubcnst(2,jbface)
uconst(3) = ubcnst(3,jbface)

! =============================================================================

IF(ngbprm(1,jbface) == 1)THEN

! -----------------------------------------------------------------------------

! CONSTANT INLET NORMAL VELOCITY
  ubcval(jbdirn) = ubcset(jbdirn,jbface)
  ubcval(jbdrp1) = ubcset(jbdrp1,jbface)
  ubcval(jbdrp2) = ubcset(jbdrp2,jbface)
  uconst(jbdirn) = ubcnst(jbdirn,jbface)

!! RSC CONSTANT INLET NORMAL VELOCITY WITH (CO)SINUSOIDAL Y-PROFILE
!  argmnt = zero
!  argmnt = half*ubcset(jbdirn,jbface)
!  ubcval(jbdirn) = ubcset(jbdirn,jbface)  &
!                 + argmnt*(one - COS(twopi*ycoord/ygdlen))
!  ubcval(jbdrp1) = ubcset(jbdrp1,jbface)
!  ubcval(jbdrp2) = ubcset(jbdrp2,jbface)
!  uconst(jbdirn) = ubcnst(jbdirn,jbface)

!! RSC CONSTANT INLET NORMAL VELOCITY WITH GAUSSIAN Y-PROFILE
!  argmnt = 1.0D-1
!  argmnt = argmnt*ygdlen
!  argmnt = half*(ycoord - half*ygdlen)/argmnt
!  ubcval(jbdirn) = ubcset(jbdirn,jbface)  &
!                 + ubcset(jbdirn,jbface)*EXP(-argmnt*argmnt)
!  ubcval(jbdrp1) = ubcset(jbdrp1,jbface)
!  ubcval(jbdrp2) = ubcset(jbdrp2,jbface)
!  uconst(jbdirn) = ubcnst(jbdirn,jbface)

!! RSC CONSTANT INLET NORMAL VELOCITY WITH DOUBLE ERROR FUNCTION Y-PROFILE
!  bdelta = 3.0D-1
!  bdelta = bdelta*ygdlen
!  argmn1 = ycoord/bdelta
!  argmn2 = (ygdlen - ycoord)/bdelta
!  ubcval(jbdirn) = ubcset(jbdirn,jbface)*erfunc(argmn1)*erfunc(argmn2)
!  ubcval(jbdrp1) = ubcset(jbdrp1,jbface)
!  ubcval(jbdrp2) = ubcset(jbdrp2,jbface)
!  uconst(jbdirn) = ubcnst(jbdirn,jbface)

! -----------------------------------------------------------------------------

ELSE IF(ngbprm(1,jbface) == 2)THEN

! -----------------------------------------------------------------------------

! SINUSOIDAL U-VELOCITY
  argmnt = ubcfrq(jbface)*bltime + ubcpha(jbface)
  ubcval(jbdirn) = ubcset(jbdirn,jbface) + ubcmax(jbface)*SIN(argmnt)
  ubcval(jbdrp1) = ubcset(jbdrp1,jbface)
  ubcval(jbdrp2) = ubcset(jbdrp2,jbface)
  uconst(jbdirn) = ubcnst(jbdirn,jbface)

! -----------------------------------------------------------------------------

ELSE IF(ngbprm(1,jbface) == 3)THEN

! -----------------------------------------------------------------------------

! TURBULENT VELOCITY FIELD
! PARAMETER I1=3

! LOCAL COORDINATES
! RSC BUG FIX ZERO DOMAIN LENGTH
! RSC BUG FIX GLOBAL DOMAIN LENGTH
  rcell1 = zero
  rcell2 = zero
  rcell3 = zero
  IF(jbdirn == 1)THEN
!    rcell2 = ycoord/(ygdlen + gdltol)
!    rcell3 = zcoord/(zgdlen + gdltol)
    rcell2 = ycoord/(ygphyr + gdltol)
    rcell3 = zcoord/(zgphyr + gdltol)
  ELSE IF(jbdirn == 2)THEN
!    rcell2 = xcoord/xgdlen
!    rcell3 = zcoord/(zgdlen + gdltol)
    rcell2 = xcoord/xgphyr
    rcell3 = zcoord/(zgphyr + gdltol)
  ELSE IF(jbdirn == 3)THEN
!    rcell2 = xcoord/xgdlen
!    rcell3 = ycoord/(ygdlen + gdltol)
    rcell2 = xcoord/xgphyr
    rcell3 = ycoord/(ygphyr + gdltol)
  END IF

! EVALUATE DFT
  ubctrb(1) = zero
  ubctrb(2) = zero
  ubctrb(3) = zero

! RUN THROUGH THE MODES
  DO iklist = 1, nklist

    kmode1 = kmlist(1,iklist)
    kmode2 = kmlist(2,iklist)
    kmode3 = kmlist(3,iklist)

    argmnt = twopi*REAL(kmode2)*rcell2
    scosk1 = COS(argmnt)
    ssink1 = SIN(argmnt)
    argmnt = twopi*REAL(kmode3)*rcell3
    scosk2 = COS(argmnt)
    ssink2 = SIN(argmnt)

    ssumre = scosk1*scosk2
    sdifre = ssink1*ssink2
    ssumim = scosk1*ssink2
    sdifim = ssink1*scosk2

    ubctrb(1) = ubctrb(1) + usumre(1,iklist)*ssumre  &
                          - udifre(1,iklist)*sdifre  &
                          + usumim(1,iklist)*ssumim  &
                          + udifim(1,iklist)*sdifim

    ubctrb(2) = ubctrb(2) + usumre(2,iklist)*ssumre  &
                          - udifre(2,iklist)*sdifre  &
                          + usumim(2,iklist)*ssumim  &
                          + udifim(2,iklist)*sdifim

    ubctrb(3) = ubctrb(3) + usumre(3,iklist)*ssumre  &
                          - udifre(3,iklist)*sdifre  &
                          + usumim(3,iklist)*ssumim  &
                          + udifim(3,iklist)*sdifim

  END DO

! NORMALISE
  ubcval(1) = ubctrb(1)*tovrnk
  ubcval(2) = ubctrb(2)*tovrnk
  ubcval(3) = ubctrb(3)*tovrnk

! STATISTICS
!$OMP CRITICAL (inlets)
  nbcave = nbcave + 1
  ubcave(1) = ubcave(1) + ubcval(1)
  ubcave(2) = ubcave(2) + ubcval(2)
  ubcave(3) = ubcave(3) + ubcval(3)
  ubcvar(1) = ubcvar(1) + ubcval(1)*ubcval(1)
  ubcvar(2) = ubcvar(2) + ubcval(2)*ubcval(2)
  ubcvar(3) = ubcvar(3) + ubcval(3)*ubcval(3)
!$OMP END CRITICAL (inlets)

! ADD THE MEAN INLET VELOCITY
  ubcval(jbdirn) = ubcval(jbdirn) + ubcset(jbdirn,jbface)
  ubcval(jbdrp1) = ubcval(jbdrp1) + ubcset(jbdrp1,jbface)
  ubcval(jbdrp2) = ubcval(jbdrp2) + ubcset(jbdrp2,jbface)
  uconst(jbdirn) = ubcnst(jbdirn,jbface)

! -----------------------------------------------------------------------------

ELSE

! -----------------------------------------------------------------------------

! ERROR CONDITION - ALREADY HANDLED IN BCINIT
  CONTINUE

! -----------------------------------------------------------------------------

END IF

! =============================================================================


RETURN
END SUBROUTINE bcvelc
