PROGRAM gputrial

! *****************************************************************************

! GPUTRIAL
! ========

! AUTHOR
! ------
! J.LAI

! CHANGE RECORD
! -------------
! 02-JAN-2027:  JL CREATED

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! TRIAL OF CHEMICAL REACTION RATES AND MOLECULAR TRANSPORT ON A GPU
! READS THE CASE IN THE CURRENT DIRECTORY, LIKE HAMISH, AND TAKES THE STATE OF
! ITS CELLS. REPEATS THEM TO MAKE A LIST OF POINTS OF THE REQUIRED LENGTH.
! COMPARES RESULTS AND TIMES ON THE CPU AND ON THE GPU. DOES NO TIME STEPS.
! RUN ON ONE PROCESS. OPTIONAL ARGUMENT: NUMBER OF POINTS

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
! DEFAULT NUMBER OF POINTS, AND TIMES TO REPEAT EACH MEASUREMENT
INTEGER, PARAMETER :: npdflt = 200000
INTEGER, PARAMETER :: nrepet = 5

! LARGEST ACCEPTED DIFFERENCE RELATIVE TO THE LARGEST VALUE OF A QUANTITY
DOUBLE PRECISION, PARAMETER :: diftol = 1.0D-10


! LOCAL DATA
! ==========
! STATE AT EACH POINT
DOUBLE PRECISION, ALLOCATABLE :: deval(:),peval(:),teval(:)
DOUBLE PRECISION, ALLOCATABLE :: cpeval(:),wmeval(:),yeval(:,:)
! RESULTS FROM THE CPU AND FROM THE GPU
DOUBLE PRECISION, ALLOCATABLE :: yrcpu(:,:),yrgpu(:,:)
DOUBLE PRECISION, ALLOCATABLE :: vscpu(:),vsgpu(:),tccpu(:),tcgpu(:)
DOUBLE PRECISION, ALLOCATABLE :: dmcpu(:,:),dmgpu(:,:)
DOUBLE PRECISION, ALLOCATABLE :: tdcpu(:,:),tdgpu(:,:)
! TIMES: FIRST INDEX 1 = REACTION RATES, 2 = MOLECULAR TRANSPORT
! SECOND INDEX 1 = CPU, 2 = GPU WITH COPIES, 3 = GPU WITHOUT COPIES
DOUBLE PRECISION :: timing(2,3)
DOUBLE PRECISION :: tstart,rgmix,difmax
INTEGER :: npoint,jpoint,jcell,jspec,jrepet,istat
LOGICAL :: flhost
CHARACTER (LEN=20) :: string


! INTERFACE
! =========
! NEEDED TO CALL THE SUBROUTINES ON A GPU
INTERFACE
  SUBROUTINE chrate(deval,peval,teval,yeval,yrate)
    use case_sizes, ONLY: nspcmx
    DOUBLE PRECISION, INTENT(IN)  :: deval,peval,teval
    DOUBLE PRECISION, INTENT(IN)  :: yeval(nspcmx)
    DOUBLE PRECISION, INTENT(OUT) :: yrate(nspcmx)
!$OMP DECLARE TARGET
  END SUBROUTINE chrate
END INTERFACE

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

! READ THE CASE
! -------------
CALL starth
CALL indata
IF(nproc > 1)CALL erhand('gputrial','use one process.',4)

npoint = npdflt
IF(COMMAND_ARGUMENT_COUNT() > 0)THEN
  CALL GET_COMMAND_ARGUMENT(1,string)
  READ(string,*,IOSTAT=istat)npoint
  IF((istat /= 0).OR.(npoint < 1))THEN
    CALL erhand('gputrial','number of points not valid.',4)
  END IF
END IF

ALLOCATE(deval(npoint),peval(npoint),teval(npoint),  &
         cpeval(npoint),wmeval(npoint),yeval(nspcmx,npoint),  &
         yrcpu(nspcmx,npoint),yrgpu(nspcmx,npoint),  &
         vscpu(npoint),vsgpu(npoint),tccpu(npoint),tcgpu(npoint),  &
         dmcpu(nspcmx,npoint),dmgpu(nspcmx,npoint),  &
         tdcpu(nspcmx,npoint),tdgpu(nspcmx,npoint), STAT=istat)
IF(istat /= 0)CALL erhand('gputrial','allocation failure.',4)

! =============================================================================

! SET THE STATE AT EACH POINT
! ---------------------------
yeval = zero
DO jpoint = 1,npoint
  jcell = MOD(jpoint-1,ncell) + 1
  deval(jpoint) = drun(jcell)
  teval(jpoint) = trun(jcell)
  DO jspec = 1,nspec
    yeval(jspec,jpoint) = yrun(jspec,jcell)/drun(jcell)
  END DO
  CALL cpmval(teval(jpoint),yeval(1,jpoint),cpeval(jpoint),rgmix)
  peval(jpoint) = deval(jpoint)*rgmix*teval(jpoint)
  wmeval(jpoint) = rguniv/rgmix
END DO

! =============================================================================

! IS THERE A GPU?
! ---------------
flhost = .true.
!$OMP TARGET MAP(TOFROM:flhost)
!$ flhost = omp_is_initial_device()
!$OMP END TARGET

CALL gpusnd

! =============================================================================

! CPU, ON OMP_NUM_THREADS CORES
! -----------------------------
timing = HUGE(one)
DO jrepet = 1,nrepet

  tstart = clock()
!$OMP PARALLEL DO SCHEDULE(STATIC)
  DO jpoint = 1,npoint
    CALL chrate(deval(jpoint),peval(jpoint),teval(jpoint),  &
                yeval(1,jpoint),yrcpu(1,jpoint))
  END DO
!$OMP END PARALLEL DO
  timing(1,1) = MIN(timing(1,1),clock()-tstart)

  tstart = clock()
!$OMP PARALLEL DO SCHEDULE(STATIC)
  DO jpoint = 1,npoint
    CALL tranco(teval(jpoint),peval(jpoint),deval(jpoint),  &
                cpeval(jpoint),wmeval(jpoint),yeval(1,jpoint),  &
                vscpu(jpoint),tccpu(jpoint),  &
                dmcpu(1,jpoint),tdcpu(1,jpoint))
  END DO
!$OMP END PARALLEL DO
  timing(2,1) = MIN(timing(2,1),clock()-tstart)

END DO

! =============================================================================

! GPU, COPYING THE DATA THERE AND BACK EVERY TIME
! -----------------------------------------------
DO jrepet = 1,nrepet

  tstart = clock()
  CALL gpurat(npoint,deval,peval,teval,yeval,yrgpu)
  timing(1,2) = MIN(timing(1,2),clock()-tstart)

  tstart = clock()
  CALL gputrn(npoint,teval,peval,deval,cpeval,wmeval,yeval,  &
              vsgpu,tcgpu,dmgpu,tdgpu)
  timing(2,2) = MIN(timing(2,2),clock()-tstart)

END DO

! GPU, WITH THE DATA ALREADY THERE
! --------------------------------
! CLEAR THE RESULTS SO THAT THE COMPARISON USES THE ONES FROM THIS PART
yrgpu = zero
vsgpu = zero
tcgpu = zero
dmgpu = zero
tdgpu = zero

!$OMP TARGET DATA MAP(TO:deval,peval,teval,cpeval,wmeval,yeval)  &
!$OMP MAP(FROM:yrgpu,vsgpu,tcgpu,dmgpu,tdgpu)
DO jrepet = 1,nrepet

  tstart = clock()
  CALL gpurat(npoint,deval,peval,teval,yeval,yrgpu)
  timing(1,3) = MIN(timing(1,3),clock()-tstart)

  tstart = clock()
  CALL gputrn(npoint,teval,peval,deval,cpeval,wmeval,yeval,  &
              vsgpu,tcgpu,dmgpu,tdgpu)
  timing(2,3) = MIN(timing(2,3),clock()-tstart)

END DO
!$OMP END TARGET DATA

! =============================================================================

! REPORT
! ------
WRITE(6,'("GPU trial: ",I9," points from ",I9," cells")')npoint,ncell
IF(flhost)THEN
  WRITE(6,'(A)')'GPU trial: no GPU found, the GPU version ran on the CPU'
ELSE
  WRITE(6,'(A)')'GPU trial: the GPU version ran on a GPU'
END IF
WRITE(6,*)
WRITE(6,'(A)')'Shortest time in seconds     CPU    GPU+copies    GPU only'
WRITE(6,'("  reaction rates  ",3(2X,1PE11.3))')(timing(1,jcell),jcell=1,3)
WRITE(6,'("  transport       ",3(2X,1PE11.3))')(timing(2,jcell),jcell=1,3)
WRITE(6,*)
WRITE(6,'(A)')'Largest difference relative to the largest value'

difmax = zero
DO jspec = 1,nspec
  CALL differ('rate '//spcsym(jspec),yrcpu(jspec,:),yrgpu(jspec,:))
  CALL differ('diff '//spcsym(jspec),dmcpu(jspec,:),dmgpu(jspec,:))
  CALL differ('tdr  '//spcsym(jspec),tdcpu(jspec,:),tdgpu(jspec,:))
END DO
CALL differ('viscosity',vscpu,vsgpu)
CALL differ('conductivity',tccpu,tcgpu)

WRITE(6,*)
! WRITTEN SO THAT NAN COUNTS AS A DIFFERENCE
IF(difmax <= diftol)THEN
  WRITE(6,'(A)')'GPU trial: results agree'
ELSE
  WRITE(6,'(A)')'GPU trial: RESULTS DIFFER'
END IF

CALL finish

! =============================================================================


CONTAINS

! =============================================================================

DOUBLE PRECISION FUNCTION clock()

! ELAPSED TIME IN SECONDS
INTEGER(KIND=int64) :: icount,irate

CALL SYSTEM_CLOCK(icount,irate)
clock = DBLE(icount)/DBLE(irate)

END FUNCTION clock

! =============================================================================

SUBROUTINE differ(cqname,valcpu,valgpu)

! REPORTS THE LARGEST DIFFERENCE IN ONE QUANTITY AND UPDATES DIFMAX
CHARACTER (LEN=*), INTENT(IN) :: cqname
DOUBLE PRECISION, INTENT(IN)  :: valcpu(:),valgpu(:)
DOUBLE PRECISION :: scale,diffce
INTEGER :: jvalue

scale = MAXVAL(ABS(valcpu))
diffce = zero
DO jvalue = 1,SIZE(valcpu)
! WRITTEN SO THAT NAN COUNTS AS A DIFFERENCE
  IF(.NOT.(ABS(valgpu(jvalue)-valcpu(jvalue)) <= diffce*scale))THEN
    IF(scale > zero)THEN
      diffce = ABS(valgpu(jvalue)-valcpu(jvalue))/scale
    ELSE
      diffce = one
    END IF
    IF(diffce /= diffce)EXIT
  END IF
END DO
WRITE(6,'(2X,A,T26,1PE11.3,"   largest value ",1PE11.3)')cqname,diffce,scale
IF((difmax == difmax).AND..NOT.(diffce <= difmax))difmax = diffce

END SUBROUTINE differ

! =============================================================================

END PROGRAM gputrial
