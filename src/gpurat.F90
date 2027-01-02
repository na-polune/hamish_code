SUBROUTINE gpurat(npoint,deval,peval,teval,yeval,yrate)

! *****************************************************************************

! GPURAT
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
! EVALUATES CHEMICAL REACTION RATES ON A GPU FOR A LIST OF POINTS
! RUNS ON THE CPU IF THERE IS NO GPU
! ARRAYS THAT ARE ALREADY ON THE GPU ARE NOT COPIED

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! ARGUMENTS
! =========
INTEGER, INTENT(IN)           :: npoint
DOUBLE PRECISION, INTENT(IN)  :: deval(npoint)
DOUBLE PRECISION, INTENT(IN)  :: peval(npoint)
DOUBLE PRECISION, INTENT(IN)  :: teval(npoint)
DOUBLE PRECISION, INTENT(IN)  :: yeval(nspcmx,npoint)
DOUBLE PRECISION, INTENT(OUT) :: yrate(nspcmx,npoint)


! LOCAL DATA
! ==========
INTEGER :: jpoint


! INTERFACE
! =========
! NEEDED TO CALL THE SUBROUTINE ON A GPU
INTERFACE
  SUBROUTINE chrate(deval,peval,teval,yeval,yrate)
    use case_sizes, ONLY: nspcmx
    DOUBLE PRECISION, INTENT(IN)  :: deval,peval,teval
    DOUBLE PRECISION, INTENT(IN)  :: yeval(nspcmx)
    DOUBLE PRECISION, INTENT(OUT) :: yrate(nspcmx)
!$OMP DECLARE TARGET
  END SUBROUTINE chrate
END INTERFACE


! BEGIN
! =====

! =============================================================================

!$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO  &
!$OMP MAP(TO:deval,peval,teval,yeval) MAP(FROM:yrate)
DO jpoint = 1,npoint

  CALL chrate(deval(jpoint),peval(jpoint),teval(jpoint),  &
              yeval(1,jpoint),yrate(1,jpoint))

END DO
!$OMP END TARGET TEAMS DISTRIBUTE PARALLEL DO

! =============================================================================


RETURN
END SUBROUTINE gpurat
