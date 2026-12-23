SUBROUTINE flamin

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-29  Time: 10:02:29

! *****************************************************************************

! FLAMIN
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 28-DEC-2003:  CREATED FOR SENGA2
! 31-JUL-2010:  ADOPTED FOR HAMISH
! 23-DEC-2026:  JL MORTON CODE IS NOW A 64-BIT INTEGER

! DESCRIPTION
! -----------
! SETS INITIAL THERMOCHEMICAL FIELD
! TAYLOR-GREEN VORTEX CASE

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
! TAYLOR-GREEN VORTEX VELOCITY AMPLITUDE
DOUBLE PRECISION :: utgvel
! PARAMETER(UTGVEL = 2.05D0)
PARAMETER(utgvel = 3.4789806D1)

DOUBLE PRECISION :: sxtnth
PARAMETER(sxtnth = 1.0D0/1.6D1)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: xcoord,ycoord,zcoord
DOUBLE PRECISION :: angfrx,angfry,angfrz
DOUBLE PRECISION :: xrgmnt,yrgmnt,zrgmnt
DOUBLE PRECISION :: gammar,rglocl,tketav,enstav
INTEGER(KIND=int64) :: mcrun
INTEGER :: mlevel,mx,my,mz
INTEGER :: jcell,jspec


! BEGIN
! =====

! =============================================================================

! SPECIFY INITIAL THERMOCHEMICAL FIELD HERE
! =========================================

! MIXTURE GAS CONSTANT
rglocl = zero
DO jspec = 1,nspec
  rglocl = rglocl + rgspec(jspec)*yrin(jspec)
END DO
! TIMES (CONSTANT) DENSITY
rglocl  = drin*rglocl


! SET TAYLOR-GREEN VORTEX INITIAL FIELD
! -------------------------------------
angfrx = twopi/xgdlen
angfry = twopi/ygdlen
angfrz = twopi/zgdlen

! RUN THROUGH ALL CELLS
DO jcell = 1, ncell

! LOCAL CELL-CENTRE COORDINATES
  CALL mcrtrv(mcrun,nmcode,nsizmx,jcell)
  mlevel = nlevel(jcell)
  CALL mccxyz(mcrun,mlevel,mx,my,mz)
  xcoord = (REAL(mx) + half)*hcsize(mlevel)
  ycoord = (REAL(my) + half)*hcsize(mlevel)
  zcoord = (REAL(mz) + half)*hcsize(mlevel)

  xrgmnt = angfrx*xcoord
  yrgmnt = angfry*ycoord
  zrgmnt = angfrz*zcoord

! SET TAYLOR-GREEN VORTEX VELOCITY FIELD
  urun(1,jcell) = utgvel*SIN(xrgmnt)*COS(yrgmnt)*COS(zrgmnt)
  urun(2,jcell) = -utgvel*COS(xrgmnt)*SIN(yrgmnt)*COS(zrgmnt)
  urun(3,jcell) = zero

! SET PRESSURE PROFILE ASSUMING CONSTANT DENSITY
  xrgmnt = two*xrgmnt
  yrgmnt = two*yrgmnt
  zrgmnt = two*zrgmnt
  prun(jcell) = prin + sxtnth*drin*utgvel*utgvel*  &
      (COS(xrgmnt) + COS(yrgmnt))* (COS(zrgmnt) + two)

! SET TEMPERATURE PROFILE ASSUMING CONSTANT DENSITY
  trun(jcell) = prun(jcell)/rglocl

! SET CONSTANT DENSITY
  drun(jcell) = drin

END DO

! =============================================================================

! REYNOLDS AND MACH NUMBERS
CALL cpmval(trin,yrin,gammar,rglocl)
gammar = gammar/(gammar-rglocl)
enstav = prantl*alamda*EXP(rlamda*LOG(trin))
tketav = SQRT(gammar*rglocl*trin)
IF(iproc == 0)WRITE(6,'(2(1PE15.7))')enstav,tketav
enstav = drin*utgvel*xgdlen/enstav
tketav = utgvel/tketav
IF(iproc == 0)WRITE(6,'(2(1PE15.7))')enstav,tketav

! =============================================================================

! AVERAGE TKE AND ENSTROPHY
! -------------------------
tketav = eighth*utgvel*utgvel
enstav = pi*utgvel/xgdlen
enstav = half*three*enstav*enstav
IF(iproc == 0)WRITE(11,'(2(1PE15.7))')zero,tketav
IF(iproc == 0)WRITE(12,'(2(1PE15.7))')zero,enstav

! =============================================================================


RETURN
END SUBROUTINE flamin
