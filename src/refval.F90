SUBROUTINE refval(nrstat,ncocel,nsphys)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! REFVAL
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 12-JUN-2014:  CREATED
! 12-JUN-2024:  RSC UPDATED MEMORY MANAGEMENT
! 01-JAN-2027:  JL WORKING MEMORY PASSED AS AN ARGUMENT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! UPDATE THE CELL VALUES FOLLOWING THE DE/REFINEMENT PROCESS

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
INTEGER, INTENT(IN) :: nrstat(nsphys),ncocel(nsphys)
INTEGER, INTENT(IN) :: nsphys


! LOCAL DATA
! ==========
TYPE(cell_work_type) :: wk
DOUBLE PRECISION :: yrefin(nspcmx,0:7)
DOUBLE PRECISION :: urefin(ncmpmx,0:7)
DOUBLE PRECISION :: drefin(0:7),erefin(0:7)
DOUBLE PRECISION :: yeval(nspcmx)
DOUBLE PRECISION :: ueval(ncmpmx)
DOUBLE PRECISION :: deval,eeval
DOUBLE PRECISION :: cxsgn,cysgn,czsgn

INTEGER :: jofcel(0:7)
INTEGER :: jcell,jsort,jspec,jocell,jofset,kofset
LOGICAL :: fldrtn,flrpar


! BEGIN
! =====

! =============================================================================

! REFINEMENT FLAGS
fldrtn = .false.
flrpar = .false.

! INITIALISE INDICES
jsort = 0
jofset = 0

! USE THE INDIRECTION LIST TO SORT THE CELL DATA
DO jcell = 1, ncell

! -----------------------------------------------------------------------------

! CHECK THE CELL REFINEMENT STATUS CODE
  IF(nrstat(jcell) == nrnull)THEN

!   ---------------------------------------------------------------------------

!   CELL UNCHANGED

!   RESTORE THE UNREFINED CELL VALUES
    jsort = ncocel(jcell)
    drun(jcell) = drhs(jsort)
    urun(1,jcell) = urhs(1,jsort)
    urun(2,jcell) = urhs(2,jsort)
    urun(3,jcell) = urhs(3,jsort)
    erun(jcell) = erhs(jsort)
    DO jspec = 1,nspec
      yrun(jspec,jcell) = yrhs(jspec,jsort)
    END DO

!   ---------------------------------------------------------------------------

  ELSE IF(nrstat(jcell) == nrdpar)THEN

!   ---------------------------------------------------------------------------

!   DEREFINED PARENT CELL

!   AVERAGE THE DEREFINED CELL VALUES

!   PARENT CELL
    jsort = ncocel(jcell)
    drun(jcell) = drhs(jsort)
    urun(1,jcell) = urhs(1,jsort)
    urun(2,jcell) = urhs(2,jsort)
    urun(3,jcell) = urhs(3,jsort)
    erun(jcell) = erhs(jsort)
    DO jspec = 1,nspec
      yrun(jspec,jcell) = yrhs(jspec,jsort)
    END DO

!   CHILD CELLS
    DO jofset = 1, nofset

      jocell = jsort + jofset
      drun(jcell) = drun(jcell) + drhs(jocell)
      urun(1,jcell) = urun(1,jcell) + urhs(1,jocell)
      urun(2,jcell) = urun(2,jcell) + urhs(2,jocell)
      urun(3,jcell) = urun(3,jcell) + urhs(3,jocell)
      erun(jcell) = erun(jcell) + erhs(jocell)
      DO jspec = 1,nspec
        yrun(jspec,jcell) = yrun(jspec,jcell) + yrhs(jspec,jocell)
      END DO

    END DO

!   AVERAGE PARENT CELL VALUE
    drun(jcell) = drun(jcell)*drefav
    urun(1,jcell) = urun(1,jcell)*drefav
    urun(2,jcell) = urun(2,jcell)*drefav
    urun(3,jcell) = urun(3,jcell)*drefav
    erun(jcell) = erun(jcell)*drefav
    DO jspec = 1,nspec
      yrun(jspec,jcell) = yrun(jspec,jcell)*drefav
    END DO

!   ---------------------------------------------------------------------------

  ELSE IF(nrstat(jcell) == nrdrtn)THEN

!   ---------------------------------------------------------------------------

!   RETAINED CELL

!   RESTORE THE ORIGINAL UNREFINED CELL VALUES
    jsort = ncocel(jcell)
    jofset = 0
    drun(jcell) = drhs(jsort)
    urun(1,jcell) = urhs(1,jsort)
    urun(2,jcell) = urhs(2,jsort)
    urun(3,jcell) = urhs(3,jsort)
    erun(jcell) = erhs(jsort)
    DO jspec = 1,nspec
      yrun(jspec,jcell) = yrhs(jspec,jsort)
    END DO

    fldrtn = .true.

!   ---------------------------------------------------------------------------

  ELSE IF(nrstat(jcell) == nrrpar)THEN

!   ---------------------------------------------------------------------------

!   REFINED PARENT CELL

!   GENERATE NEW CELL VALUES

!   NEW CELL OFFSET
    jofset = 0
    jofcel(jofset) = jcell

!   CELL INDEX
    wk%icell = ncocel(jcell)

!   RECONSTRUCTION
    CALL crepor(wk)

!   EVALUATE THE POLYNOMIAL
    cxsgn = offsgn(1,jofset)
    cysgn = offsgn(2,jofset)
    czsgn = offsgn(3,jofset)

    CALL cevalr(wk,cxsgn,cysgn,czsgn,deval,ueval,eeval,yeval)

    drefin(jofset) = deval
    urefin(1,jofset) = ueval(1)
    urefin(2,jofset) = ueval(2)
    urefin(3,jofset) = ueval(3)
    erefin(jofset) = eeval
    DO jspec = 1,nspec
      yrefin(jspec,jofset) = yeval(jspec)
    END DO

    flrpar = .true.

!   ---------------------------------------------------------------------------

  ELSE IF(nrstat(jcell) == nrrchl)THEN

!   ---------------------------------------------------------------------------

!   REFINED CHILD CELL

!   NEW CELL
    IF(flrpar)THEN

!     GENERATE NEW CELL VALUES

!     NEW CELL OFFSET
      jofset = jofset + 1
      jofcel(jofset) = jcell

!     EVALUATE THE POLYNOMIAL
      cxsgn = offsgn(1,jofset)
      cysgn = offsgn(2,jofset)
      czsgn = offsgn(3,jofset)

      CALL cevalr(wk,cxsgn,cysgn,czsgn,deval,ueval,eeval,yeval)

      drefin(jofset) = deval
      urefin(1,jofset) = ueval(1)
      urefin(2,jofset) = ueval(2)
      urefin(3,jofset) = ueval(3)
      erefin(jofset) = eeval
      DO jspec = 1,nspec
        yrefin(jspec,jofset) = yeval(jspec)
      END DO

!     LAST NEW CELL
      IF(jofset == nofset)THEN

!       UPDATE CELL VALUES
        DO kofset = 0, nofset

          jocell = jofcel(kofset)
          drun(jocell) = drefin(kofset)
          urun(1,jocell) = urefin(1,kofset)
          urun(2,jocell) = urefin(2,kofset)
          urun(3,jocell) = urefin(3,kofset)
          erun(jocell) = erefin(kofset)
          DO jspec = 1,nspec
            yrun(jspec,jocell) = yrefin(jspec,kofset)
          END DO

        END DO

        flrpar = .false.

      END IF

    ELSE IF(fldrtn)THEN

!     RESTORE THE ORIGINAL UNREFINED CELL VALUES
      jofset = jofset + 1
      jocell = jsort + jofset

      drun(jcell) = drhs(jocell)
      urun(1,jcell) = urhs(1,jocell)
      urun(2,jcell) = urhs(2,jocell)
      urun(3,jcell) = urhs(3,jocell)
      erun(jcell) = erhs(jocell)
      DO jspec = 1,nspec
        yrun(jspec,jcell) = yrhs(jspec,jocell)
      END DO

      IF(jofset == nofset)fldrtn = .false.

    ELSE

!     ERROR STATUS
      CALL erhand('REFVAL','refined child cell status error.',4)

    END IF

!   ---------------------------------------------------------------------------

  ELSE

!   ---------------------------------------------------------------------------

!   ERROR STATUS
    CALL erhand('REFVAL','cell refinement status code error.',4)

!   ---------------------------------------------------------------------------

  END IF

! -----------------------------------------------------------------------------

END DO

! =============================================================================


RETURN
END SUBROUTINE refval
