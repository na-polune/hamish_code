SUBROUTINE gputrn(npoint,teval,peval,deval,cpeval,wmeval,yeval,  &
                  vseval,tceval,dmeval,tdeval)

! *****************************************************************************

! GPUTRN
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
! EVALUATES MOLECULAR TRANSPORT COEFFICIENTS ON A GPU FOR A LIST OF POINTS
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
DOUBLE PRECISION, INTENT(IN)  :: teval(npoint)
DOUBLE PRECISION, INTENT(IN)  :: peval(npoint)
DOUBLE PRECISION, INTENT(IN)  :: deval(npoint)
DOUBLE PRECISION, INTENT(IN)  :: cpeval(npoint)
DOUBLE PRECISION, INTENT(IN)  :: wmeval(npoint)
DOUBLE PRECISION, INTENT(IN)  :: yeval(nspcmx,npoint)
DOUBLE PRECISION, INTENT(OUT) :: vseval(npoint)
DOUBLE PRECISION, INTENT(OUT) :: tceval(npoint)
DOUBLE PRECISION, INTENT(OUT) :: dmeval(nspcmx,npoint)
DOUBLE PRECISION, INTENT(OUT) :: tdeval(nspcmx,npoint)


! LOCAL DATA
! ==========
INTEGER :: jpoint


! INTERFACE
! =========
! NEEDED TO CALL THE SUBROUTINE ON A GPU
INTERFACE
  SUBROUTINE tranco(tlocal,plocal,dlocal,cplocl,wmlocl,ylocal,  &
                    vslocl,tclocl,dmlocl,tdlocl)
    use case_sizes, ONLY: nspcmx
    DOUBLE PRECISION, INTENT(IN)  :: tlocal,plocal,dlocal
    DOUBLE PRECISION, INTENT(IN)  :: cplocl,wmlocl
    DOUBLE PRECISION, INTENT(IN)  :: ylocal(nspcmx)
    DOUBLE PRECISION, INTENT(OUT) :: vslocl,tclocl
    DOUBLE PRECISION, INTENT(OUT) :: dmlocl(nspcmx)
    DOUBLE PRECISION, INTENT(OUT) :: tdlocl(nspcmx)
!$OMP DECLARE TARGET
  END SUBROUTINE tranco
END INTERFACE


! BEGIN
! =====

! =============================================================================

!$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO  &
!$OMP MAP(TO:teval,peval,deval,cpeval,wmeval,yeval)  &
!$OMP MAP(FROM:vseval,tceval,dmeval,tdeval)
DO jpoint = 1,npoint

  CALL tranco(teval(jpoint),peval(jpoint),deval(jpoint),  &
              cpeval(jpoint),wmeval(jpoint),yeval(1,jpoint),  &
              vseval(jpoint),tceval(jpoint),  &
              dmeval(1,jpoint),tdeval(1,jpoint))

END DO
!$OMP END TARGET TEAMS DISTRIBUTE PARALLEL DO

! =============================================================================


RETURN
END SUBROUTINE gputrn
