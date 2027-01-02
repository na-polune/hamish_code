SUBROUTINE cfhtab

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CFHTAB
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 08-NOV-2020:  CREATED
! 11-JUN-2024:  RSC DYNAMIC MEMORY FOR CELL FACE HASH TABLE
! 02-JAN-2027:  JL REWRITTEN TO GIVE EVERY CELL FACE ITS OWN INDEX

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! BUILDS THE CELL FACE TABLE
! EVERY FACE OR SUBFACE BETWEEN TWO CELLS GETS ONE INDEX, WHICH BOTH CELLS USE
! BOUNDARY FACES AND FACES BETWEEN TWO HALO CELLS ARE LEFT OUT

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! LOCAL DATA
! ==========
! NUMBER OF CELLS FOUND ON EACH SIDE OF EVERY CELL FACE
INTEGER, ALLOCATABLE :: nfside(:,:)
INTEGER :: jcell,jrncel,jface,jfsub,jeface,iside
INTEGER :: iscode,jfcode
INTEGER :: istat


! BEGIN
! =====

! =============================================================================

ALLOCATE(neface(nfsub,nfacmx,ncelhw), STAT=istat)
IF(istat /= 0)CALL erhand('cfhtab','allocation failure for neface.',4)

neface = 0
iefhwm = 0

! =============================================================================

! INTERIOR CELLS
DO jcell = 1, ncell

  iscode = nscode(jcell)
  IF(iscode < nclean)CALL erhand('CFHTAB','invalid cell status code.',4)

  DO jface = 1, nface

!   CELL FACE STATUS CODE
    jfcode = MOD(iscode,nsbase)
    iscode = iscode/nsbase

!   IN AN INACTIVE DIRECTION A CLEAN CELL IS ITS OWN NEIGHBOUR
!   SO THE FLUXES CANCEL
    IF(jface > 2*ndims .AND. jfcode == nclean)CYCLE

    CALL addfac

  END DO

END DO

! HALO CELLS: ONLY THE FACES SHARED WITH INTERIOR CELLS
DO jrncel = 1, nrncel

  jcell = nrnloc(jrncel)
  jface = nrnfac(jrncel)
  jfcode = nrncod(jrncel)

  CALL addfac

END DO

! =============================================================================

! DIRECTION OF EVERY CELL FACE
! AND CHECK THAT IT HAS EXACTLY ONE CELL ON EACH SIDE
ALLOCATE(nfdirn(iefhwm), STAT=istat)
IF(istat /= 0)CALL erhand('cfhtab','allocation failure for nfdirn.',4)
ALLOCATE(nfside(2,iefhwm), STAT=istat)
IF(istat /= 0)CALL erhand('cfhtab','allocation failure for nfside.',4)

nfside = 0
DO jcell = 1, ncelhw
  DO jface = 1, nface
    iside = 1
    IF(msign(jface) > 0)iside = 2
    DO jfsub = 1, nfsub
      jeface = neface(jfsub,jface,jcell)
      IF(jeface == 0)CYCLE
      nfdirn(jeface) = mdirn(jface)
      nfside(iside,jeface) = nfside(iside,jeface) + 1
    END DO
  END DO
END DO
IF(ANY(nfside /= 1))  &
    CALL erhand('CFHTAB','cell face without one cell on each side.',4)

DEALLOCATE(nfside)

! =============================================================================


RETURN


CONTAINS


SUBROUTINE addfac

! -----------------------------------------------------------------------------
! ADDS ONE FACE OF ONE CELL TO THE TABLE
! USES JCELL, JFACE AND JFCODE
! -----------------------------------------------------------------------------

INTEGER :: jnext,kface,ksub


! NEXT-DOOR CELL, AND THE SAME FACE AS SEEN FROM IT
jnext = nxdoor(jface,jcell)
kface = mapopp(jface)

! SUBFACE OF THE NEXT-DOOR CELL: ONLY ONE FOR CELLS OF EQUAL SIZE
ksub = 1

IF(jfcode >= nhto2h .AND. jfcode /= n2htoh)THEN

! LARGER NEIGHBOUR: THIS CELL COVERS ONE OF ITS SUBFACES
  ksub = jfcode - nhto2h + 1

ELSE IF(jfcode == n2htoh .OR. jfcode >= nbcond)THEN

! SMALLER NEIGHBOURS ADD THE SUBFACES THEMSELVES, AS ABOVE
! BOUNDARY FACES ARE NOT IN THE TABLE
  RETURN

ELSE IF(jfcode /= nclean)THEN

  CALL erhand('CFHTAB','invalid cell face code.',4)

END IF

IF(neface(1,jface,jcell) == 0)THEN
  iefhwm = iefhwm + 1
  neface(1,jface,jcell) = iefhwm
  neface(ksub,kface,jnext) = iefhwm
END IF

END SUBROUTINE addfac


END SUBROUTINE cfhtab
