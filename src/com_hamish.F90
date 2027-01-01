MODULE com_hamish

! Code converted using TO_F90 by Alan Miller
! Date: 2024-05-27  Time: 16:12:14

use data_types
! SIZES TO SET FOR EACH CASE
use case_sizes

! INTERNAL SIZES---------------------------------------------------------------

! MAX SIZE OF STENCILS
! MAX AVERAGE STENCIL SIZE
INTEGER :: navsmx
PARAMETER(navsmx = 50)

! MAX NUMBER OF COEFFICIENTS FOR POLYNOMIAL RECONSTRUCTION
INTEGER :: npcfmx
PARAMETER(npcfmx = 19)

! MAX NUMBER OF STORED INVERSE MATRICES
INTEGER :: ninvmx,nstrmx,nampmx
PARAMETER(ninvmx = 317, nstrmx = 16256, nampmx = 308865)

! MAX NUMBER OF STORED DYNAMIC STENCILS
INTEGER :: ndynmx
PARAMETER(ndynmx = 1)

! MAX NUMBER OF LEVELS IN OCTREE
INTEGER :: nlevmx
PARAMETER(nlevmx = 18)

! MAX SIZE OF CELL INDEX CODES
INTEGER :: niocmx
PARAMETER(niocmx = 20)

! MAX NUMBER OF DIMENSIONS, OCTANTS, VELOCITY COMPONENTS, FACES
INTEGER :: ndimax,nocsmx,ncmpmx,nfacmx
PARAMETER(ndimax = 3, nocsmx = 8, ncmpmx = 3, nfacmx = 6)

! MAX NO OF GAUSS POINTS
INTEGER :: ng3dmx,ng2dmx,ngpfmx
PARAMETER(ng3dmx = 8, ng2dmx = 4, ngpfmx = 16)

! INTERNAL SIZES---------------------------------------------------------------
! DERIVED SIZES----------------------------------------------------------------

! MAX SIZE OF LOCAL STENCIL STORAGE ARRAY
INTEGER :: nsstmx
PARAMETER(nsstmx = navsmx*nsizmx)

! MAX SIZE OF OCTREE ARRAY
! SET DYNAMICALLY IN SUBROUTINE PARDOM
INTEGER :: noctmx

! MAX SIZE OF PARTITION INTERVAL TABLE
INTEGER :: ntlsiz
PARAMETER(ntlsiz = npromx+1)

! MAX SIZE OF SMOOTHNESS INDICATOR STORAGE ARRAY
INTEGER :: nndsmx
PARAMETER(nndsmx = 37)

! MAX SIZE OF SECTORAL STENCIL CODE ARRAYS
! BASE FOR SECTORAL STENCIL CODES
INTEGER :: nscomx,nsctmx,nstbas
PARAMETER(nscomx = 26, nsctmx = 342, nstbas = 7)

! HSIZES-----------------------------------------------------------------------
! DYNAMICALLY ALLOCATED ARRAYS-------------------------------------------------

TYPE stntyp
  INTEGER, DIMENSION(:), POINTER :: stencl
END TYPE

! TIME-STEPPING RHS TERMS
REAL(KIND=dp), DIMENSION(:,:), ALLOCATABLE :: yrhs
REAL(KIND=dp), DIMENSION(:,:), ALLOCATABLE :: urhs
REAL(KIND=dp), DIMENSION(:), ALLOCATABLE :: drhs,erhs

! PRIMITIVE VARIABLES
REAL(KIND=dp), DIMENSION(:,:), ALLOCATABLE :: ysor
REAL(KIND=dp), DIMENSION(:,:), ALLOCATABLE :: usor
REAL(KIND=dp), DIMENSION(:), ALLOCATABLE :: dsor,esor

! TIME-STEPPING ERROR ARRAYS
REAL(KIND=dp), DIMENSION(:,:), ALLOCATABLE :: yerr
REAL(KIND=dp), DIMENSION(:,:), ALLOCATABLE :: uerr
REAL(KIND=dp), DIMENSION(:), ALLOCATABLE :: derr,eerr

! TIME-STEPPING SAVED-SOLUTION ARRAYS
REAL(KIND=dp), DIMENSION(:,:), ALLOCATABLE :: ysav
REAL(KIND=dp), DIMENSION(:,:), ALLOCATABLE :: usav
REAL(KIND=dp), DIMENSION(:), ALLOCATABLE :: dsav,esav

! CELL FACE STACK
INTEGER, DIMENSION(:,:), ALLOCATABLE :: neface
REAL(KIND=dp), DIMENSION(:,:,:), ALLOCATABLE :: yeface,ydface,ymface
REAL(KIND=dp), DIMENSION(:,:,:), ALLOCATABLE :: ueface,udface
REAL(KIND=dp), DIMENSION(:,:), ALLOCATABLE :: deface,dmface
REAL(KIND=dp), DIMENSION(:,:), ALLOCATABLE :: teface,tdface,tmface
REAL(KIND=dp), DIMENSION(:,:), ALLOCATABLE :: peface,pdface,pmface
REAL(KIND=dp), DIMENSION(:,:), ALLOCATABLE :: eeface
REAL(KIND=dp), DIMENSION(:,:), ALLOCATABLE :: cpface,rgface
INTEGER, DIMENSION(:), ALLOCATABLE :: nfstak

! BOUNDARY CONDITION ARRAYS
REAL(KIND=dp), DIMENSION(:,:), ALLOCATABLE :: bcoord
INTEGER, DIMENSION(:), ALLOCATABLE :: nbccel,nbcfac

! STENCIL STORAGE ARRAYS
INTEGER, DIMENSION(:), ALLOCATABLE :: nssten
INTEGER, DIMENSION(:), ALLOCATABLE :: nisstn
INTEGER, DIMENSION(:), ALLOCATABLE :: nosstn
INTEGER(KIND=int8), DIMENSION(:), ALLOCATABLE :: nssect

! CELL GLOBAL DATA
INTEGER, DIMENSION(:,:), ALLOCATABLE :: nxdoor
INTEGER, DIMENSION(:), ALLOCATABLE :: nscode,nrepol,nlevel
INTEGER, DIMENSION(:), ALLOCATABLE :: nrcloc,nrrloc
INTEGER, DIMENSION(:), ALLOCATABLE :: nrnloc,nrnfac,nrncod

! CELL CENTRE COORDINATES
REAL(KIND=dp), DIMENSION(:,:), ALLOCATABLE :: xyzcen

! DYNAMICALLY ALLOCATED ARRAYS-------------------------------------------------
! QUASI-STATICALLY ALLOCATED ARRAYS--------------------------------------------

! PRINCIPAL VARIABLES
REAL(KIND=dp), DIMENSION(:,:), ALLOCATABLE :: yrun
REAL(KIND=dp), DIMENSION(:,:), ALLOCATABLE :: urun
REAL(KIND=dp), DIMENSION(:), ALLOCATABLE :: drun,erun

! SECONDARY VARIABLES
REAL(KIND=dp), DIMENSION(:), ALLOCATABLE :: srun,prun,trun

! MORTON CODE ARRAY
INTEGER(KIND=int64), DIMENSION(:), ALLOCATABLE :: nmcode

! QUASI-STATICALLY ALLOCATED ARRAYS--------------------------------------------
! CHEMIC-----------------------------------------------------------------------

! PARAMETERS
! ==========
! THERMODYNAMIC DATA
! MAX NO OF TEMPERATURE INTERVALS, THERMO POLYNOMIAL COEFFICIENTS
INTEGER :: ntinmx,ncofmx
PARAMETER(ntinmx = 2, ncofmx = 11)
! MAX NO OF TEMPERATURE COEFFICIENTS, DITTO MINUS ONE
INTEGER :: nctmax,nctmm1
PARAMETER(nctmax = 9, nctmm1 = nctmax-1)

! CHEMICAL RATE DATA
! MAX NO OF THIRD BODIES
INTEGER :: nbdymx
PARAMETER(nbdymx = 100)
! MAX SIZE OF STEP SPECIES-LIST, STEP REACTANT-LIST
INTEGER :: nssmax,nrsmax
PARAMETER(nssmax = 10, nrsmax = 10)
! MAX NO OF LINDEMANN STEPS
INTEGER :: nllmax, nplmax
PARAMETER(nllmax = 100, nplmax = 20)

! TRANSPORT COEFFICIENTS
DOUBLE PRECISION :: alamdc,rlamda,tlamda
PARAMETER(alamdc = 2.58D-5, rlamda = 7.0D-1, tlamda = 2.98D2)
DOUBLE PRECISION :: prantl
PARAMETER(prantl = 7.0D-1)

! UNIVERSAL GAS CONSTANT
DOUBLE PRECISION :: rguniv
PARAMETER(rguniv = 8.3142D3)


! CHEMICAL DATA
! =============
DOUBLE PRECISION :: amolcp(ncofmx,ntinmx,nspcmx)
DOUBLE PRECISION :: amolgb(ncofmx,ntinmx,nspcmx)
DOUBLE PRECISION :: amascp(ncofmx,ntinmx,nspcmx)
DOUBLE PRECISION :: amascv(ncofmx,ntinmx,nspcmx)
DOUBLE PRECISION :: amasct(ncofmx,ntinmx,nspcmx)
DOUBLE PRECISION :: amasce(ncofmx,ntinmx,nspcmx)
DOUBLE PRECISION :: amasch(ncofmx,ntinmx,nspcmx)
DOUBLE PRECISION :: amascs(ncofmx,ntinmx,nspcmx)
DOUBLE PRECISION :: amastt(ncofmx,nspcmx)
DOUBLE PRECISION :: tintlo(ntinmx,nspcmx),tinthi(ntinmx,nspcmx)
DOUBLE PRECISION :: diffmu(nssmax,nstpmx),diffmw(nssmax,nstpmx)
DOUBLE PRECISION :: crspec(nssmax,nstpmx),cpspec(nssmax,nstpmx)
DOUBLE PRECISION :: effy3b(nspcmx,nbdymx)
DOUBLE PRECISION :: rparam(3,nstpmx)
DOUBLE PRECISION :: rclind(4,nllmax)
DOUBLE PRECISION :: rctroe(14,nllmax)
DOUBLE PRECISION :: rcsrif(8,nllmax)
DOUBLE PRECISION :: rcothr(3,nllmax)
DOUBLE PRECISION :: rcplog(4,nplmax,nllmax)
DOUBLE PRECISION :: wmolar(nspcmx),ovwmol(nspcmx),rgspec(nspcmx)
DOUBLE PRECISION :: clewis(nspcmx),olewis(nspcmx),olewpr(nspcmx)
DOUBLE PRECISION :: prefgb,alamda

INTEGER :: nsspec(nssmax,nstpmx)
INTEGER :: nrspec(nssmax,nstpmx),npspec(nssmax,nstpmx)
INTEGER :: nrcpec(nssmax,nstpmx),npcpec(nssmax,nstpmx)
INTEGER :: ncofcp(ntinmx,nspcmx)
INTEGER :: ncpoly(ntinmx,nspcmx),ncpom1(ntinmx,nspcmx)
INTEGER :: ncenth(ntinmx,nspcmx),ncenpy(ntinmx,nspcmx)
INTEGER :: nsslen(nstpmx)
INTEGER :: nrslen(nstpmx),npslen(nstpmx)
INTEGER :: nrclen(nstpmx),npclen(nstpmx)
INTEGER :: mblist(nstpmx)
INTEGER :: mglist(nstpmx)
INTEGER :: mllist(nstpmx)
INTEGER :: mtlist(nstpmx)
INTEGER :: mslist(nstpmx)
INTEGER :: molist(nstpmx)
INTEGER :: mplist(nstpmx),ncplog(nstpmx)
INTEGER :: ntint(nspcmx)
INTEGER :: nctcof,nctcm1
INTEGER :: nspm1,nbody,ngibb,nlind,ntroe,nsrif,nothr,nplog

! MAX LENGTH OF SPECIES SYMBOL STRINGS
INTEGER :: nspstr
PARAMETER(nspstr = 16)
! SPECIES AND THIRD BODY STRINGS
CHARACTER (LEN=16) :: spcsym(nspcmx)
CHARACTER (LEN=16) :: bdysym(nspcmx)

! CHEMIC-----------------------------------------------------------------------
! DIFFUS-----------------------------------------------------------------------

! MIXTURE AVERAGED TRANSPORT

! MAX NUMBERS OF POLYNOMIAL COEFFICIENTS
! RSC 15-SEP-2020 REFITTED TRANSPORT COEFFICIENTS
INTEGER :: ndcfmx,nvcfmx,nccfmx
PARAMETER(ndcfmx = 5, nvcfmx = 5, nccfmx = 5)

! MOLECULAR TRANSPORT DATA
DOUBLE PRECISION :: diffco(ndcfmx,nspcmx,nspcmx)
DOUBLE PRECISION :: tdrcco(ndcfmx,nspcmx,nspcmx)
DOUBLE PRECISION :: wilko1(nspcmx,nspcmx),wilko2(nspcmx,nspcmx)
DOUBLE PRECISION :: viscco(nvcfmx,nspcmx)
DOUBLE PRECISION :: condco(nccfmx,nspcmx)
DOUBLE PRECISION :: pdifgb,tdifgb
DOUBLE PRECISION :: wmltdr

INTEGER :: isptdr(nspcmx)
INTEGER :: nsptdr
INTEGER :: nfmavt,nfmduf,nfmsor
INTEGER :: ncodif,ncotdr,ncovis,ncocon
INTEGER :: ncodm1,ncotm1,ncovm1,ncocm1

! CONTROL FLAGS
LOGICAL :: flmavt,flmtdr,flmsor,flmduf

! DIFFUS-----------------------------------------------------------------------
! RADIAT-----------------------------------------------------------------------

! THERMAL RADIATION TREATMENT

DOUBLE PRECISION :: stefbo
PARAMETER(stefbo = 5.67037321D-08)

INTEGER :: ncfrmx
PARAMETER(ncfrmx = 6)

DOUBLE PRECISION :: akprad(ncfrmx,nspcmx)
DOUBLE PRECISION :: foursb,trefrn,trfrth

INTEGER :: nsprid(nspcmx),nkprad(nspcmx),nkprm1(nspcmx)
INTEGER :: nsprad,nfradn

LOGICAL :: flradn

! RADIAT-----------------------------------------------------------------------
! ACSIZE-----------------------------------------------------------------------

! ACTUAL SIZES
INTEGER :: nproc,ncell,nlevl,ndims,ncomp,nface,nfsub,nspec,nstep,nvgpt,nfgpt

! ACSIZE-----------------------------------------------------------------------
! PARAMS-----------------------------------------------------------------------

! PHYSICAL AND NUMERICAL PARAMETERS

! MAXIMUM INTEGER VALUE (32-BIT SIGNED INTEGER)
INTEGER :: maxint
PARAMETER(maxint = 2147483647)

! MASS FRACTION TOLERANCE
DOUBLE PRECISION :: ytoler
PARAMETER(ytoler = 1.0E-10)

! NUMBERS
DOUBLE PRECISION :: zero,one,two,three,four,six,ten,  &
                    half,thrf,thrd,tthd,fthd,qrtr,sxth,eighth,twlfth
PARAMETER(zero=0.0D0, one=1.0D0, two=2.0D0, three=3.0D0,  &
          four=4.0D0, six=6.0D0, ten = 1.0D1)
PARAMETER(half=one/two,  thrf=three*half,  thrd=one/three,  &
          tthd=two*thrd, fthd=two*tthd,    qrtr=one/four,  &
          sxth=thrd/two, eighth=qrtr*half, twlfth=thrd*qrtr)

! FILE I/O UNIT NUMBERS
INTEGER :: nccont,ncchem,ncdiff,ncradn,  &
           ncsten,ncbcio,ncdmpi,ncdmpo,  &
           ncrept,ncreso,ncstat,nctime
PARAMETER(nccont = 1, ncchem = 2, ncdiff = 2, ncradn = 2,  &
          ncsten = 3, ncbcio = 4, ncdmpi = 4, ncdmpo = 7,  &
          ncrept = 8, ncreso = 9, ncstat = 9, nctime = 10)

! RANDOM NUMBER GENERATOR STATUS ARRAY SIZES
INTEGER :: nrnumx,nrngmx
PARAMETER(nrnumx = 100, nrngmx = 102)

! PHYSICAL AND NUMERICAL DATA
DOUBLE PRECISION :: yrin(nspcmx)
DOUBLE PRECISION :: prin,trin,srin,drin,urin,vrin,wrin,erin,arin
DOUBLE PRECISION :: prefer,patmos
DOUBLE PRECISION :: tstepi
DOUBLE PRECISION :: uprime(ncmpmx)
DOUBLE PRECISION :: xgdlen,ygdlen,zgdlen
DOUBLE PRECISION :: xgphyl,xgphyr,ygphyl,ygphyr,zgphyl,zgphyr
DOUBLE PRECISION :: ovxphr,ovyphr,ovzphr
DOUBLE PRECISION :: ovproc
DOUBLE PRECISION :: rktime,etime,tstep
DOUBLE PRECISION :: pi,rootpi,twopi,clnten,rlntwo
DOUBLE PRECISION :: rsign(nfacmx),rdelta(ncmpmx,ncmpmx)
DOUBLE PRECISION :: offsgn(ncmpmx,0:7)
INTEGER :: mpmin(ncmpmx,0:nlevmx),mpmax(ncmpmx,0:nlevmx)
INTEGER :: matinc(ncmpmx,nfacmx)
INTEGER :: mapopp(nfacmx)
INTEGER :: mcface(2,4,nfacmx)
INTEGER :: mcfcon(2,4)
INTEGER :: mcqtbl(0:7,nfacmx)
INTEGER :: mcftbl(4,nfacmx)
INTEGER :: mdirn(nfacmx),msign(nfacmx)
INTEGER :: mface(ncmpmx,2)
INTEGER :: mnvist(2,ncmpmx)
INTEGER :: icell,itime,igtime,ntime,ntime1,ntime2,nstpsw,ntensw,  &
           inturb,inmesh,inflam,itseed,  &
           nxgreq,nlevrq,nlevbq,nstmsw,nblevl,nspreq,nncode,nprm1,  &
           ntdump,ndifmt,ndofmt,nrofmt,ntrept,  &
           itstat,ntstat,ntreso,nttime,icflag,idflag,idtime,irflag,  &
           ncont1,ncont2,ncont3,ncont4,ncont5,ncont6
CHARACTER (LEN=80) :: fndmpo(2)
CHARACTER (LEN=80) :: fncont,fnchem,fndiff,fnradn
CHARACTER (LEN=80) :: fnsten,fnbcio,fnrept,fnstat
CHARACTER (LEN=80) :: fnreso,fntime
CHARACTER (LEN=80) :: cldash,clstar
CHARACTER (LEN=6) :: fnproc,fnflag
CHARACTER (LEN=4) :: fnrest,fnxdat,fnxres
LOGICAL :: flhand(nfacmx)
LOGICAL :: fladpt,fladpm
LOGICAL :: flacts
LOGICAL :: flteno,fladnt

! PARAMS-----------------------------------------------------------------------
! RUNKUT-----------------------------------------------------------------------

! RUNGE-KUTTA PARAMETERS
INTEGER :: nrkmax
PARAMETER(nrkmax = 3)

DOUBLE PRECISION :: rklhs(nrkmax),rkrhs(nrkmax)
DOUBLE PRECISION :: rksav(nrkmax),rkrun(nrkmax)
DOUBLE PRECISION :: rkerr(nrkmax),rktim(nrkmax),rkdif(nrkmax)
DOUBLE PRECISION :: rklhc(nrkmax),rkrhc(nrkmax)
DOUBLE PRECISION :: rksvc(nrkmax),rkrnc(nrkmax)
DOUBLE PRECISION :: rkerc(nrkmax),rktmc(nrkmax),rkdfc(nrkmax)
DOUBLE PRECISION :: ctmult,ctalph,ctbeta,ctgama
DOUBLE PRECISION :: errtol,errlow,trmin,trmax,tsmin,tsmax
DOUBLE PRECISION :: errold,errldr
DOUBLE PRECISION :: erdtot,erutot,ervtot,erwtot,eretot
DOUBLE PRECISION :: erdnrm,erunrm,ervnrm,erwnrm,erenrm
DOUBLE PRECISION :: erytot(nspcmx),erynrm(nspcmx)
INTEGER :: irkstp,nrkstp,nrksm1

! RUNKUT-----------------------------------------------------------------------
! TMHIST-----------------------------------------------------------------------

! TIME HISTORY
INTEGER :: nthsmx
PARAMETER(nthsmx = 10000)

DOUBLE PRECISION :: tstepx(nthsmx)
INTEGER :: itimex(nthsmx),iindix(nthsmx),ierlox(nthsmx)
INTEGER :: jerloc,jindic
INTEGER :: ittime

! TMHIST-----------------------------------------------------------------------
! PARDAT-----------------------------------------------------------------------

! PARALLEL TRANSFER ARRAY
DOUBLE PRECISION :: parray(nsizmx)

! LOCAL PROCESSOR ID
INTEGER :: iproc

! PARDAT-----------------------------------------------------------------------
! LOCTRE-----------------------------------------------------------------------

! OCTREE OCTANT ATTRIBUTE CODES
CHARACTER (LEN=1) :: chunst,chnrml,choutc,chparl,chtwig,cheror
PARAMETER(chunst = 'U', chnrml = 'N', choutc = 'O',  &
          chparl = 'P', chtwig = 'T', cheror = 'E')

! LOCAL OCTREE OCTANT ARRAYS
INTEGER, DIMENSION(:), ALLOCATABLE :: nocpar
INTEGER, DIMENSION(:,:), ALLOCATABLE :: nochld
CHARACTER (LEN=1), DIMENSION(:,:), ALLOCATABLE :: cocode

! LOCAL OCTREE HIGH WATER MARK
INTEGER :: nochwm

! LOCTRE-----------------------------------------------------------------------
! CELDAT-----------------------------------------------------------------------

! CELL STATUS PARAMETERS
INTEGER :: nsbase
INTEGER :: nclean,ncoutr,nchalo
INTEGER :: n2htoh,nhto2h,nbcond
PARAMETER(nsbase = 35)
PARAMETER(nclean = 0, ncoutr = -1, nchalo = -2)
PARAMETER(n2htoh = 34, nhto2h = 30, nbcond = 1)

! CELL FACE DISCRETISATION CODES
INTEGER :: ndnull,nd2ptc,nd3ptl,nd3ptr,nd4ptc
PARAMETER(ndnull = 0, nd2ptc = 1)
PARAMETER(nd3ptl = 2, nd3ptr = 3, nd4ptc = 4)

! CELL FACE PARAMETERS
INTEGER :: nfwest,nfeast,nfsuth,nfnrth,nflowr,nfuppr
PARAMETER(nfwest = 1, nfeast = 2,  &
          nfsuth = 3, nfnrth = 4,  &
          nflowr = 5, nfuppr = 6)

! CELL GLOBAL DATA
DOUBLE PRECISION :: hcsize(0:nlevmx),ovsize(0:nlevmx)
!INTEGER(KIND=int64) :: nmcode(nsizmx)
INTEGER :: nlvhwm

! CELDAT-----------------------------------------------------------------------
! CELSSC-----------------------------------------------------------------------

! STENCIL CONSTRUCTION DATA

! MAX NUMBER OF STENCIL AUGMENTATION RULES
INTEGER :: nlrmax
PARAMETER(nlrmax = 7)

DOUBLE PRECISION :: wvclim,vcolim
INTEGER :: npcac1,npcac2,npcac3,npcac4
INTEGER :: narstn(npcfmx)
INTEGER :: nstnst(ncmpmx)
INTEGER :: nrqmin,nrqmax
INTEGER :: nstnsf,nlrstn

! CELSSC-----------------------------------------------------------------------
! CELSEC-----------------------------------------------------------------------

INTEGER :: nsctbl(nscomx)
INTEGER(KIND=int8) :: nsctnv(nsctmx)
INTEGER :: njsec2

! CELSEC-----------------------------------------------------------------------
! CELSMI-----------------------------------------------------------------------

DOUBLE PRECISION :: bsimat(nndsmx)
INTEGER :: indsm4(2,nndsmx)
INTEGER :: nndsm4

! CELSMI-----------------------------------------------------------------------
! CELPOL-----------------------------------------------------------------------

INTEGER :: nkpmap(0:npcfmx)

! CELPOL-----------------------------------------------------------------------
! CELIND-----------------------------------------------------------------------

INTEGER(KIND=int8) :: indstn(nsizmx)

! CELIND-----------------------------------------------------------------------
! CELSTN-----------------------------------------------------------------------

! CELL STENCIL DATA

! STORED INVERSE DATA
DOUBLE PRECISION :: amplib(nampmx)
DOUBLE PRECISION :: scstor(nstrmx)
INTEGER :: nistor(ninvmx),nostor(ninvmx),nistnv(ninvmx)
INTEGER :: nmpinv

! STORED DYNAMIC STENCIL DATA
DOUBLE PRECISION :: scsdyn(ntstmx,ndynmx)
INTEGER :: nosdyn(ndynmx)
INTEGER :: nmpdyn

! CELSTN-----------------------------------------------------------------------
! REMOTE-----------------------------------------------------------------------

! REMOTE CELL DATA
INTEGER :: n2send(npromx),n2recv(npromx)
INTEGER :: ncsend(npromx),ncrecv(npromx)
INTEGER :: nrcell,nrrcel

INTEGER :: ncelp1,ncelhw

! PARTITION INTERVAL TABLE
INTEGER(KIND=int64) :: ntable(0:npromx)

! REMOTE-----------------------------------------------------------------------
! REMFAC-----------------------------------------------------------------------

! REMOTE CELL FACE DATA
INTEGER :: nrncel

! REMFAC-----------------------------------------------------------------------
! CELFAC-----------------------------------------------------------------------

! CELL FACE DATA
INTEGER :: istack,iefhwm

! CELFAC-----------------------------------------------------------------------
! CELPOL-----------------------------------------------------------------------

! CELL POLYNOMIAL COEFFICIENT DATA
DOUBLE PRECISION :: pcoefy(0:npcfmx,nspcmx)
DOUBLE PRECISION :: pcoefu(0:npcfmx,ncmpmx)
DOUBLE PRECISION :: pcoefd(0:npcfmx),pcoefe(0:npcfmx)
DOUBLE PRECISION :: pcoeft(0:npcfmx),pcoefp(0:npcfmx)

DOUBLE PRECISION :: pcosfy(0:npcfmx,nspcmx,nfacmx)
DOUBLE PRECISION :: pcosfu(0:npcfmx,ncmpmx,nfacmx)
DOUBLE PRECISION :: pcosfd(0:npcfmx,nfacmx),pcosfe(0:npcfmx,nfacmx)
DOUBLE PRECISION :: pcosft(0:npcfmx,nfacmx),pcosfp(0:npcfmx,nfacmx)

DOUBLE PRECISION :: pcodfy(0:npcfmx,nspcmx)
DOUBLE PRECISION :: pcodfu(0:npcfmx,ncmpmx)
DOUBLE PRECISION :: pcodfd(0:npcfmx),pcodfe(0:npcfmx)
DOUBLE PRECISION :: pcodft(0:npcfmx),pcodfp(0:npcfmx)

! CELPOL-----------------------------------------------------------------------
! CGPLOC-----------------------------------------------------------------------

! CELL GAUSS POINT LOCATION DATA
DOUBLE PRECISION :: gausfx(ng2dmx,nfacmx),gausfy(ng2dmx,nfacmx)
DOUBLE PRECISION :: gausfz(ng2dmx,nfacmx)
DOUBLE PRECISION :: gausvx(ng3dmx),gausvy(ng3dmx),gausvz(ng3dmx)
DOUBLE PRECISION :: subfax(ng2dmx,nfacmx),subfay(ng2dmx,nfacmx)
DOUBLE PRECISION :: subfaz(ng2dmx,nfacmx)

! CGPLOC-----------------------------------------------------------------------
! CGPHYD-----------------------------------------------------------------------

! CELL GAUSS POINT PHYSICAL DATA
! RSC 24-FEB-2021 MODIFIED FOR NSCBC DIFFUSION TERMS
INTEGER :: ncm2mx
PARAMETER(ncm2mx = 5)

DOUBLE PRECISION :: ygradb(nspcmx,ncmpmx,ngpfmx,nfacmx)
DOUBLE PRECISION :: y2grdb(nspcmx,ngpfmx,nfacmx)
DOUBLE PRECISION :: ygvalf(nspcmx,ngpfmx,nfacmx)
DOUBLE PRECISION :: ygradf(nspcmx,ngpfmx,nfacmx)
DOUBLE PRECISION :: ymvalf(nspcmx,ngpfmx,nfacmx)
DOUBLE PRECISION :: cpsvlf(nspcmx,ngpfmx,nfacmx)
DOUBLE PRECISION :: ugvalf(ncmpmx,ngpfmx,nfacmx)
DOUBLE PRECISION :: ugradf(ncmpmx,ngpfmx,nfacmx)
DOUBLE PRECISION :: ugradb(ncmpmx,ncmpmx,ngpfmx,nfacmx)
DOUBLE PRECISION :: u2grdb(ncm2mx,ngpfmx,nfacmx)
DOUBLE PRECISION :: dgradb(ncmpmx,ngpfmx,nfacmx)
DOUBLE PRECISION :: pgradb(ncmpmx,ngpfmx,nfacmx)
DOUBLE PRECISION :: tgradb(ncmpmx,ngpfmx,nfacmx)
DOUBLE PRECISION :: t2grdb(ngpfmx,nfacmx),p2grdb(ngpfmx,nfacmx)
DOUBLE PRECISION :: dgvalf(ngpfmx,nfacmx),dmvalf(ngpfmx,nfacmx)
DOUBLE PRECISION :: tgvalf(ngpfmx,nfacmx),tgradf(ngpfmx,nfacmx)
DOUBLE PRECISION :: tmvalf(ngpfmx,nfacmx)
DOUBLE PRECISION :: pgvalf(ngpfmx,nfacmx),pgradf(ngpfmx,nfacmx)
DOUBLE PRECISION :: pmvalf(ngpfmx,nfacmx)
DOUBLE PRECISION :: egvalf(ngpfmx,nfacmx),emvalf(ngpfmx,nfacmx)
DOUBLE PRECISION :: cpvalf(ngpfmx,nfacmx),rgvalf(ngpfmx,nfacmx)
DOUBLE PRECISION :: ygvals(nspcmx,ng3dmx)
DOUBLE PRECISION :: ugvals(ncmpmx,ng3dmx)
DOUBLE PRECISION :: dgvals(ng3dmx),tgvals(ng3dmx),pgvals(ng3dmx)
DOUBLE PRECISION :: cpvals(ng3dmx),rgvals(ng3dmx)
DOUBLE PRECISION :: yevalc(nspcmx)
DOUBLE PRECISION :: uevalc(ncmpmx)
DOUBLE PRECISION :: devalc,tevalc,pevalc
DOUBLE PRECISION :: gpfvol,gpflux
INTEGER :: ngpfac,ngpvol

! CGPHYD-----------------------------------------------------------------------
! CELREF-----------------------------------------------------------------------

! CELL REFINEMENT STATUS PARAMETERS
INTEGER :: nrnull,nrdpar,nrdchl,nrdrtn,nrrpar,nrrchl
PARAMETER(nrnull = 0, nrdpar = 1, nrdchl = 2, nrdrtn = 3,  &
          nrrpar = 4, nrrchl = 5)

! CELL REFINEMENT DATA
DOUBLE PRECISION :: eryref(nspcmx)
DOUBLE PRECISION :: eruref(ncmpmx)
DOUBLE PRECISION :: erdref,ereref,erpref,ertref,ermref

DOUBLE PRECISION :: erynrf(nspcmx)
DOUBLE PRECISION :: erunrf(ncmpmx)
DOUBLE PRECISION :: erdnrf,erenrf,erpnrf,ertnrf

DOUBLE PRECISION :: sfrefy(nspcmx)
DOUBLE PRECISION :: sfrefu(ncmpmx)
DOUBLE PRECISION :: sfrefd,sfreft,sfrefs
DOUBLE PRECISION :: ddetol,dretol

DOUBLE PRECISION :: drefav
INTEGER :: nofset,nofsp1

DOUBLE PRECISION :: ctmint,ctmxnt
INTEGER :: ntmint,nmlmin,nmlmax
INTEGER :: intime

! CELREF-----------------------------------------------------------------------
! CELADP-----------------------------------------------------------------------

! CELL ADAPTION INTERVAL DATA
DOUBLE PRECISION :: pcnrmy(nspcmx),pcsumy(nspcmx),pcsqry(nspcmx)
DOUBLE PRECISION :: pcnrmu(ncmpmx),pcsumu(ncmpmx),pcsqru(ncmpmx)
DOUBLE PRECISION :: pcnrmd,pcnrme,pcsumd,pcsume,pcsqrd,pcsqre
DOUBLE PRECISION :: pcritn

! CELADP-----------------------------------------------------------------------
! ESPCOM-----------------------------------------------------------------------

! COMMON DATA FOR TURBULENCE GENERATOR
! ------------------------------------

! GENERAL TURBULENCE PARAMETERS
! -----------------------------
! NUMBER OF TURBULENCE PARAMETERS
INTEGER :: nsparm
PARAMETER(nsparm = 7)

! SPECTRUM PARAMETERS
DOUBLE PRECISION :: sparam(nsparm)

! ESPCOM-----------------------------------------------------------------------
! NSBCCP-----------------------------------------------------------------------

! BC TYPE PARAMETERS
INTEGER :: nsnull,nsperi,  &
           nsbci1,nsbci2,nsbci3,nsbci4,  &
           nsbco1,nsbco2,nsbco3,nsbco4,  &
           nsbcw1,nsbcw2,nsbcw3,nsbcw4
PARAMETER(nsnull = 0,  nsperi = 1,  &
          nsbci1 = 11, nsbci2 = 12, nsbci3 = 13, nsbci4 = 14,  &
          nsbco1 = 21, nsbco2 = 22, nsbco3 = 23, nsbco4 = 24,  &
          nsbcw1 = 25, nsbcw2 = 26, nsbcw3 = 27, nsbcw4 = 28)

! BC NUMBER OF PARAMETERS
INTEGER :: nbcpri,nbcprr
PARAMETER(nbcpri = 5, nbcprr = 5)

! GLOBAL BC TYPE VARIABLES
INTEGER :: nglobc(nfacmx)

! BC DATA
! RSC 11-JUN-2020 MODIFIED FOR NSCBC INFLOW
! RSC 24-FEB-2021 NSCBC TRANSVERSE, REACTION AND DIFFUSION TERMS
DOUBLE PRECISION :: ybcset(nspcmx,nfacmx)
DOUBLE PRECISION :: rgbpry(nspcmx,nfacmx)
DOUBLE PRECISION :: rgbprm(nbcprr,nfacmx)
DOUBLE PRECISION :: rgbprc(nbcprr,nfacmx)
DOUBLE PRECISION :: ubcset(ncmpmx,nfacmx),ubcnst(ncmpmx,nfacmx)
DOUBLE PRECISION :: ubcmax(nfacmx),ubcfrq(nfacmx),ubcpha(nfacmx)
DOUBLE PRECISION :: pbcset(nfacmx),pbcnst(nfacmx)
DOUBLE PRECISION :: dbcset(nfacmx),dbcnst(nfacmx)
DOUBLE PRECISION :: tbcset(nfacmx),tbcnst(nfacmx),ybcnst(nfacmx)
DOUBLE PRECISION :: aftran(nfacmx),afreac(nfacmx),afdiff(nfacmx)
INTEGER :: ngbpry(nspcmx,nfacmx)
INTEGER :: ngbprm(nbcpri,nfacmx)
INTEGER :: nbcspc(nfacmx)
INTEGER :: nbcval
LOGICAL :: fltran(nfacmx),fldiff(nfacmx),flreac(nfacmx)

! TURBULENT INLET BC STORAGE SIZE PARAMETER
INTEGER :: nkinmx
PARAMETER(nkinmx = 1000)

! TURBULENT INLET BC DATA
DOUBLE PRECISION :: uoppre(ncmpmx,nkinmx,2),uopmre(ncmpmx,nkinmx,2)
DOUBLE PRECISION :: uoppim(ncmpmx,nkinmx,2),uopmim(ncmpmx,nkinmx,2)
DOUBLE PRECISION :: uompre(ncmpmx,nkinmx,2),uommre(ncmpmx,nkinmx,2)
DOUBLE PRECISION :: uompim(ncmpmx,nkinmx,2),uommim(ncmpmx,nkinmx,2)
DOUBLE PRECISION :: suppre(ncmpmx,nkinmx),supmre(ncmpmx,nkinmx)
DOUBLE PRECISION :: suppim(ncmpmx,nkinmx),supmim(ncmpmx,nkinmx)
DOUBLE PRECISION :: sumpre(ncmpmx,nkinmx),summre(ncmpmx,nkinmx)
DOUBLE PRECISION :: sumpim(ncmpmx,nkinmx),summim(ncmpmx,nkinmx)
DOUBLE PRECISION :: usumre(ncmpmx,nkinmx),udifre(ncmpmx,nkinmx)
DOUBLE PRECISION :: usumim(ncmpmx,nkinmx),udifim(ncmpmx,nkinmx)
DOUBLE PRECISION :: ubcave(ncmpmx),ubcvar(ncmpmx)
DOUBLE PRECISION :: tovrnk
DOUBLE PRECISION :: gsigma,tincor,omtcor
INTEGER :: kmlist(3,nkinmx)
INTEGER :: nklist
INTEGER :: ibseed
INTEGER :: nbcave
LOGICAL :: flntrb

! NSBCCP-----------------------------------------------------------------------
! ERHNDL-----------------------------------------------------------------------

! ERROR SEVERITY CODES
INTEGER :: nminor,nwarnn,nsever,nfatal
PARAMETER(nminor = 1, nwarnn = 2, nsever = 3, nfatal = 4)

! ERROR COUNTER MAX VALUES
INTEGER :: mminor,mwarnn,msever
PARAMETER(mminor = 100, mwarnn = 20, msever = 5)

! ERROR COUNTERS
INTEGER :: jminor,jwarnn,jsever

! ERHNDL-----------------------------------------------------------------------

END MODULE com_hamish
