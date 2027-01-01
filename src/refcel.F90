SUBROUTINE refcel(wk)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! REFCEL
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 30-JUN-2010:  CREATED
! 01-JAN-2027:  JL WORKING MEMORY PASSED AS AN ARGUMENT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES DATA FOR REFINEMENT/DEREFINEMENT
! FOR CLEAN CELLS ONLY

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
use cell_work
! -----------------------------------------------------------------------------


! PARAMETERS
DOUBLE PRECISION :: deltol,epstol
PARAMETER(deltol = 1.0D-5, epstol = 1.0D-1)
DOUBLE PRECISION :: gdltol
PARAMETER(gdltol = 1.0D-10)
DOUBLE PRECISION :: chitol
PARAMETER(chitol = 1.0D-5)


! ARGUMENT
! ========
TYPE(cell_work_type), INTENT(IN) :: wk


! LOCAL DATA
! ==========
DOUBLE PRECISION :: ycurvf(nspcmx,ncmpmx)
DOUBLE PRECISION :: ucurvf(ncmpmx,ncmpmx)
DOUBLE PRECISION :: dcurvf(ncmpmx),tcurvf(ncmpmx),pcurvf(ncmpmx)
DOUBLE PRECISION :: ecurvf(ncmpmx)
DOUBLE PRECISION :: fornow
INTEGER :: jspec


! BEGIN
! =====

ASSOCIATE(pcoefy => wk%pcoefy, pcoefu => wk%pcoefu, pcoefd => wk%pcoefd,  &
          pcoefe => wk%pcoefe, pcoeft => wk%pcoeft, pcoefp => wk%pcoefp)

! =============================================================================

! ASSEMBLE DATA FOR REFINEMENT/DEREFINEMENT
! -----------------------------------------
! USING CELL-CENTRED SECOND DERIVATIVES

! DENSITY
fornow = drin
dcurvf(1) = ABS(pcoefd(2))/fornow
dcurvf(2) = ABS(pcoefd(6))/fornow
dcurvf(3) = ABS(pcoefd(13))/fornow

! VELOCITY
fornow = one
ucurvf(1,1) = ABS(pcoefu(2,1))/fornow
ucurvf(1,2) = ABS(pcoefu(6,1))/fornow
ucurvf(1,3) = ABS(pcoefu(13,1))/fornow

fornow = one
ucurvf(2,1) = ABS(pcoefu(2,2))/fornow
ucurvf(2,2) = ABS(pcoefu(6,2))/fornow
ucurvf(2,3) = ABS(pcoefu(13,2))/fornow

fornow = one
ucurvf(3,1) = ABS(pcoefu(2,3))/fornow
ucurvf(3,2) = ABS(pcoefu(6,3))/fornow
ucurvf(3,3) = ABS(pcoefu(13,3))/fornow

! INTERNAL ENERGY
fornow = erin
ecurvf(1) = ABS(pcoefe(2))/fornow
ecurvf(2) = ABS(pcoefe(6))/fornow
ecurvf(3) = ABS(pcoefe(13))/fornow

! TEMPERATURE
fornow = trin
tcurvf(1) = ABS(pcoeft(2))/fornow
tcurvf(2) = ABS(pcoeft(6))/fornow
tcurvf(3) = ABS(pcoeft(13))/fornow

! PRESSURE
fornow = one
pcurvf(1) = ABS(pcoefp(2))/fornow
pcurvf(2) = ABS(pcoefp(6))/fornow
pcurvf(3) = ABS(pcoefp(13))/fornow

! SPECIES MASS FRACTIONS
DO jspec = 1,nspec

  fornow = one
  ycurvf(jspec,1) = ABS(pcoefy(2,jspec))/fornow
  ycurvf(jspec,2) = ABS(pcoefy(6,jspec))/fornow
  ycurvf(jspec,3) = ABS(pcoefy(13,jspec))/fornow

END DO

! =============================================================================

! DIRECTIONAL MAXIMA OF NORMALISED SECOND DERIVATIVES
! ---------------------------------------------------
erdref = two*(dcurvf(1)+dcurvf(2)+dcurvf(3))

eruref(1) = two*(ucurvf(1,1)+ucurvf(1,2)+ucurvf(1,3))
eruref(2) = two*(ucurvf(2,1)+ucurvf(2,2)+ucurvf(2,3))
eruref(3) = two*(ucurvf(3,1)+ucurvf(3,2)+ucurvf(3,3))

ereref = two*(ecurvf(1)+ecurvf(2)+ecurvf(3))

ertref = two*(tcurvf(1)+tcurvf(2)+tcurvf(3))
erpref = two*(pcurvf(1)+pcurvf(2)+pcurvf(3))

DO jspec = 1,nspec
  eryref(jspec) = two*(ycurvf(jspec,1)+ycurvf(jspec,2)+ycurvf(jspec,3))
END DO

! SCALING
erdref = MAX(erdref,zero)
eruref(1) = MAX(eruref(1),zero)
eruref(2) = MAX(eruref(2),zero)
eruref(3) = MAX(eruref(3),zero)
ereref = MAX(ereref,zero)
ertref = MAX(ertref,zero)
erpref = MAX(erpref,zero)
DO jspec = 1,nspec
  eryref(jspec) = MAX(eryref(jspec),zero)
END DO

erdref = SQRT(erdref)
eruref(1) = SQRT(eruref(1))
eruref(2) = SQRT(eruref(2))
eruref(3) = SQRT(eruref(3))
ereref = SQRT(ereref)
ertref = SQRT(ertref)
erpref = SQRT(erpref)
DO jspec = 1,nspec
  eryref(jspec) = SQRT(eryref(jspec))
END DO

! EXCLUDE PRESSURE FOR NOW
erpref = zero

! EXCLUDE VELOCITY FOR NOW
eruref(1) = zero
eruref(2) = zero
eruref(3) = zero

! EXCLUDE INTERNAL ENERGY FOR NOW
ereref = zero

! EXCLUDE EXTRA VARIABLE FOR NOW
ermref = zero

! PUMP UP THE DENSITY
erdref = erdref*sfrefd
ertref = ertref*sfreft
eruref = eruref*sfrefu(1)

! =============================================================================


END ASSOCIATE

RETURN
END SUBROUTINE refcel
