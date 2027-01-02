SUBROUTINE cfstor(wk)

! *****************************************************************************

! CFSTOR
! ======

! CHANGE RECORD
! -------------
! 02-JAN-2027:  JL CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! STORES THE VALUES OF ONE CELL ON ITS OWN SIDE OF EACH OF ITS CELL FACES
! NO OTHER CELL WRITES TO THE SAME PLACE, SO THE CELLS CAN BE DONE IN ANY ORDER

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


! LOCAL DATA
! ==========
INTEGER :: jface,jfsub,jeface,iside
INTEGER :: jgpfac,jgpind,jspec


! BEGIN
! =====

! =============================================================================

! RUN THROUGH ALL FACES
DO jface = 1, nface

! SIDE OF THE FACE ON WHICH THIS CELL LIES
  iside = 1
  IF(msign(jface) > 0)iside = 2

! RUN THROUGH ALL SUBFACES
! ONLY A FACE WITH SMALLER NEIGHBOURS HAS MORE THAN ONE
  DO jfsub = 1, nfsub

    jeface = neface(jfsub,jface,wk%icell)
    IF(jeface == 0)CYCLE

!   RUN THROUGH THE GAUSS POINTS
    DO jgpfac = 1, ngpfac

      jgpind = (jfsub-1)*ngpfac + jgpfac

!     CELL FACE VALUES
      deface(jgpfac,iside,jeface) = wk%dgvalf(jgpind,jface)
      ueface(1,jgpfac,iside,jeface) = wk%ugvalf(1,jgpind,jface)
      ueface(2,jgpfac,iside,jeface) = wk%ugvalf(2,jgpind,jface)
      ueface(3,jgpfac,iside,jeface) = wk%ugvalf(3,jgpind,jface)
      teface(jgpfac,iside,jeface) = wk%tgvalf(jgpind,jface)
      peface(jgpfac,iside,jeface) = wk%pgvalf(jgpind,jface)
      DO jspec = 1, nspec
        yeface(jspec,jgpfac,iside,jeface) = wk%ygvalf(jspec,jgpind,jface)
      END DO
      cpface(jgpfac,iside,jeface) = wk%cpvalf(jgpind,jface)
      rgface(jgpfac,iside,jeface) = wk%rgvalf(jgpind,jface)

!     CELL FACE VALUES FOR MOLECULAR TRANSPORT
      dmface(jgpfac,iside,jeface) = wk%dmvalf(jgpind,jface)
      tmface(jgpfac,iside,jeface) = wk%tmvalf(jgpind,jface)
      pmface(jgpfac,iside,jeface) = wk%pmvalf(jgpind,jface)
      DO jspec = 1, nspec
        ymface(jspec,jgpfac,iside,jeface) = wk%ymvalf(jspec,jgpind,jface)
      END DO

!     CELL FACE GRADIENTS
      udface(1,jgpfac,iside,jeface) = wk%ugradf(1,jgpind,jface)
      udface(2,jgpfac,iside,jeface) = wk%ugradf(2,jgpind,jface)
      udface(3,jgpfac,iside,jeface) = wk%ugradf(3,jgpind,jface)
      tdface(jgpfac,iside,jeface) = wk%tgradf(jgpind,jface)
      pdface(jgpfac,iside,jeface) = wk%pgradf(jgpind,jface)
      DO jspec = 1, nspec
        ydface(jspec,jgpfac,iside,jeface) = wk%ygradf(jspec,jgpind,jface)
      END DO

    END DO
!   END OF RUN THROUGH THE GAUSS POINTS

  END DO
! END OF RUN THROUGH ALL SUBFACES

END DO
! END OF RUN THROUGH ALL FACES

! =============================================================================


RETURN
END SUBROUTINE cfstor
