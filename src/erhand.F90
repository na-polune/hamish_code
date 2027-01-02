SUBROUTINE erhand(crname,cerdes,isever)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! ERHAND
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 28-MAY-2009:  CREATED
! 22-AUG-2024:  UPDATE FIND EOF
! 02-JAN-2027:  JL ALLOW FOR OPENMP THREADS

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! ERROR HANDLER

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
INTEGER, PARAMETER :: ndesmx = 50
CHARACTER (LEN=1), PARAMETER :: chterm = '.'


! ARGUMENTS
! =========
CHARACTER (LEN=6), INTENT(IN) :: crname
CHARACTER (LEN=*), INTENT(IN) :: cerdes
INTEGER, INTENT(IN)           :: isever


! LOCAL DATA
! ==========
INTEGER :: ircode,isevrr,lendes


! BEGIN
! =====

! ONE THREAD AT A TIME
!$OMP CRITICAL (errors)

! =============================================================================

! SET INTERNAL VALUES OF ERROR AND SEVERITY CODES
ircode = 0
isevrr = isever

! =============================================================================

! FIND THE END OF THE ERROR DESCRIPTOR
lendes = 0
DO WHILE (lendes < ndesmx)
  lendes = lendes + 1
  IF(cerdes(lendes:lendes) == chterm)EXIT
END DO
lendes = lendes - 1

! =============================================================================

! CHECK ERROR COUNTERS FROM PREVIOUS CALLS
IF(jminor >= mminor)THEN
  isevrr = nfatal
  ircode = 48
END IF
IF(jwarnn >= mwarnn)THEN
  isevrr = nfatal
  ircode = 49
END IF
IF(jsever >= msever)THEN
  isevrr = nfatal
  ircode = 50
END IF

! =============================================================================

IF(isevrr == nminor)THEN

! -----------------------------------------------------------------------------

! MINOR ERROR
! -----------
! RECORD THE OCCURRENCE OF THE ERROR AND CARRY ON
  jminor = jminor + 1

! -----------------------------------------------------------------------------

ELSE IF(isevrr > nminor)THEN

! -----------------------------------------------------------------------------

! MORE SEVERE ERROR
! -----------------
! OPEN THE REPORT FILE TO REPORT THE ERROR
  OPEN(UNIT=ncrept,FILE=fnrept,STATUS='OLD',FORM='FORMATTED')

! FIND EOF
  DO
    READ(ncrept,'(A)',END=1000)
  END DO
  1000 BACKSPACE(ncrept)

! -----------------------------------------------------------------------------

  IF(isevrr == nwarnn)THEN

!   ---------------------------------------------------------------------------

!   WARNING
!   -------
    jwarnn = jwarnn + 1

    WRITE(ncrept,9100)crname,iproc,cerdes(1:lendes)
    WRITE(ncrept,*)

!   ----------------------------------------------------------------------------

  ELSE IF(isevrr == nsever)THEN

!   ---------------------------------------------------------------------------

!   ERROR
!   -----
    jsever = jsever + 1

    WRITE(ncrept,9200)crname,iproc,cerdes(1:lendes)
    WRITE(ncrept,*)

!   ---------------------------------------------------------------------------

  ELSE IF(isevrr == nfatal)THEN

!   ---------------------------------------------------------------------------

!   FATAL ERROR
!   -----------
!   REPORT THE ERROR

!   STANDARD OUT
    WRITE(6,9300)crname,iproc,cerdes(1:lendes)
    WRITE(6,*)

!   REPORT FILE
    WRITE(ncrept,9300)crname,iproc,cerdes(1:lendes)
    WRITE(ncrept,*)

    WRITE(ncrept,*)'hamish: abnormal termination of program'
    WRITE(ncrept,*)'---------------------------------------'

!   ABORT ALL PROCESSES USING MPI
    CALL p_abrt(ircode)
    CALL p_stop
    STOP

!   ---------------------------------------------------------------------------

  END IF

! -----------------------------------------------------------------------------

! CLOSE THE REPORT FILE
  CLOSE(ncrept)

END IF

!$OMP END CRITICAL (errors)

! =============================================================================

! FORMATS
9100  FORMAT('hamish: ',A6,': proc ',I5,': warning: ',A)
9200  FORMAT('hamish: ',A6,': proc ',I5,': error: ',A)
9300  FORMAT('hamish: ',A6,': proc ',I5,': fatal: ',A)

! ========================================================================r


RETURN
END SUBROUTINE erhand
