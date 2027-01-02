SUBROUTINE starth

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STARTH
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 11-JUN-2008:  CREATED
! 31-JUL-2020:  RSC MODIFIED FOR MIXTURE AVERAGED TRANSPORT
! 02-JAN-2027:  JL REPORT THE NUMBER OF OPENMP THREADS

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! CARRIES OUT INITIAL PARALLEL DOMAIN DECOMPOSITION

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
!$ use omp_lib
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
! FILENAME COMPONENTS
CHARACTER (LEN=4) :: pncont,pnchem,pndiff,pnradn
CHARACTER (LEN=4) :: pnsten,pnbcio,pnrept,pnstat
CHARACTER (LEN=4) :: pnreso,pntime
CHARACTER (LEN=4) :: pndmpi,pndmpo
CHARACTER (LEN=4) :: pnxdat,pnxres
PARAMETER(pncont = 'cont', pnchem = 'chem', pndiff = 'diff',  &
          pnradn = 'radn', pnsten = 'sten', pnbcio = 'bcio',  &
          pnrept = 'rept', pnstat = 'stat', pnreso = 'reso', pntime = 'time')
PARAMETER(pndmpi = 'dmpi', pndmpo = 'dmpo')
PARAMETER(pnxdat = '.dat', pnxres = '.res')

! REPORT FILE LINE LENGTH
INTEGER :: lenlin
PARAMETER(lenlin = 79)


! LOCAL DATA
! ===========
INTEGER :: nthrds
!$ INTEGER :: lenthr
INTEGER :: ic
CHARACTER (LEN=1) :: pnflag


! BEGIN
! =====

! =============================================================================

! INITIALISE PARALLEL MESSAGE PASSING
! ===================================
! INITIALISE MPI
CALL p_init

! GET THE NUMBER OF PROCESSORS NPROC
! AND THE LOCAL PROCESSOR ID IPROC: IPROC = 0 TO NPROC-1
CALL p_size(nproc,iproc)
nprm1 = nproc - 1
ovproc = one/REAL(nproc)

! USE ONE OPENMP THREAD ON EACH PROCESSOR UNLESS OMP_NUM_THREADS IS SET
nthrds = 1
!$ CALL GET_ENVIRONMENT_VARIABLE('OMP_NUM_THREADS',LENGTH=lenthr)
!$ IF(lenthr == 0)CALL omp_set_num_threads(1)
!$ nthrds = omp_get_max_threads()

! =============================================================================

! SET UP FILE I/O
! ===============

! BUILD THE FILENAMES
WRITE(fnproc,'(I6.6)')iproc
fnxdat = pnxdat
fnxres = pnxres
fncont = pncont//fnxdat
fnchem = pnchem//fnxdat
fndiff = pndiff//fnxdat
fnradn = pnradn//fnxdat
fnsten = pnsten//fnxdat
fnbcio = pnbcio//fnproc//fnxdat
fnrept = pnrept//fnxres
fnstat = pnstat//fnxres
fnrest = pnreso
fntime = pntime//fnxres
irflag = 0
idflag = 0
WRITE(pnflag,'(I1)')idflag
fndmpo(1) = pndmpi//fnproc//pnflag//fnxdat
idflag = 1
WRITE(pnflag,'(I1)')idflag
fndmpo(2) = pndmpi//fnproc//pnflag//fnxdat
idtime = -1

! =============================================================================

! WRITE THE INITIAL REPORT
! ------------------------
IF(iproc == 0)THEN

! SET UP SEPARATOR LINES
  DO ic = 1,lenlin
    clstar(ic:ic) = '*'
    cldash(ic:ic) = '-'
  END DO

  OPEN(UNIT=ncrept,FILE=fnrept,STATUS='NEW',FORM='FORMATTED')

! WRITE A HEADER
  WRITE(ncrept,9000)clstar
  WRITE(ncrept,9010)
  WRITE(ncrept,9020)
  WRITE(ncrept,9010)
  WRITE(ncrept,9030)
  WRITE(ncrept,9010)
  WRITE(ncrept,9040)
  WRITE(ncrept,9010)
  WRITE(ncrept,9000)clstar
  WRITE(ncrept,*)
  WRITE(ncrept,9050)nproc,nthrds
  WRITE(ncrept,*)

  WRITE(ncrept,*)'==========='
  WRITE(ncrept,*)'REPORT FILE'
  WRITE(ncrept,*)'==========='
  WRITE(ncrept,*)

  WRITE(ncrept,9000)cldash

  WRITE(ncrept,*)
  WRITE(ncrept,'(" Number of processors: Max:     ",I8)')npromx
  WRITE(ncrept,'("                       Actual:  ",I8)')nproc
  WRITE(ncrept,*)

  WRITE(ncrept,9000)cldash

  CLOSE(ncrept)

END IF

! =============================================================================

! INITIALISE THE ERROR HANDLER
CALL erinit

! =============================================================================

RETURN

! =============================================================================

! FORMATS FOR REPORT FILE HEADER
9000  FORMAT(a79)
9010  FORMAT('**',75X,'**')
9020  FORMAT('**',18X,'DIRECT NUMERICAL SIMULATION CODE HAMISH', 18X,'**')
9030  FORMAT('**',31X,'Stewart Cant',32X,'**')
9040  FORMAT('**',16X,'Cambridge University Engineering Department', 16X,'**')
9050  FORMAT(' Processes: ',I6,'   OpenMP threads for each process: ',I4)

! =============================================================================

END SUBROUTINE starth
