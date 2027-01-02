SUBROUTINE cfsumm(jcell)

! *****************************************************************************

! CFSUMM
! ======

! CHANGE RECORD
! -------------
! 02-JAN-2027:  JL CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! ADDS THE FLUXES THROUGH THE CELL FACES OF ONE CELL TO ITS RHS
! ONLY THIS CELL IS CHANGED, SO THE CELLS CAN BE DONE IN ANY ORDER

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER, INTENT(IN) :: jcell


! LOCAL DATA
! ==========
DOUBLE PRECISION :: ffactr
INTEGER :: jface,jfsub,jeface,jspec,iscode


! BEGIN
! =====

! =============================================================================

iscode = nscode(jcell)

! RUN THROUGH ALL FACES
DO jface = 1, nface

! THE FLUX IS POSITIVE IN THE DIRECTION OF INCREASING COORDINATE
  ffactr = rsign(jface)

! FLUXES ARE PER UNIT AREA OF THE SMALLER CELL FACE
! EACH SUBFACE COVERS A FRACTION 1/NFSUB OF THE FACE OF THIS CELL
  IF(MOD(iscode,nsbase) == n2htoh)ffactr = ffactr/REAL(nfsub,KIND=dp)
  iscode = iscode/nsbase

! RUN THROUGH ALL SUBFACES
  DO jfsub = 1, nfsub

    jeface = neface(jfsub,jface,jcell)
    IF(jeface == 0)CYCLE

    drhs(jcell) = drhs(jcell) + ffactr*dfface(jeface)
    urhs(1,jcell) = urhs(1,jcell) + ffactr*ufface(1,jeface)
    urhs(2,jcell) = urhs(2,jcell) + ffactr*ufface(2,jeface)
    urhs(3,jcell) = urhs(3,jcell) + ffactr*ufface(3,jeface)
    erhs(jcell) = erhs(jcell) + ffactr*efface(jeface)
    DO jspec = 1, nspec
      yrhs(jspec,jcell) = yrhs(jspec,jcell) + ffactr*yfface(jspec,jeface)
    END DO

  END DO
! END OF RUN THROUGH ALL SUBFACES

END DO
! END OF RUN THROUGH ALL FACES

! =============================================================================


RETURN
END SUBROUTINE cfsumm
