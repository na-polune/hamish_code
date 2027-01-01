SUBROUTINE stncon

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! STNCON
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 18-AUG-2014:  CREATED
! 31-OCT-2020:  RSC REVISED STORAGE FOR STENCILS
! 30-NOV-2022:  RSC UPDATED STENCIL CONSTRUCTION
! 11-JUL-2024:  RSC UPDATED MEMORY MANAGEMENT
! 15-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 22-AUG-2024:  RSC REFORMULATED FOR EXTRA PERFORMANCE
! 28-FEB-2025:  RSC RENO+ IMPLEMENTATION
! 15-JUL-2025:  RSC BUG FIX FACE NEIGHBOUR STENCIL COMPLETION
! 01-JAN-2027:  JL BUG FIX INTEGER SIZE OF IREPOL

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! STENCIL CONNECTIVITY FOR POLYNOMIAL RECONSTRUCTION

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! =============================================================================

! GLOBAL PARAMETERS
! -----------------
! nsizmx : max number of cells on this processor
! nlevmx : max number of cell levels
! noctmx : max size of octree arrays
! ncmpmx : max number of components (physical dimensions)
! nfacmx : max number of faces per cell
! ncstmx : max number of cells in the stencil
! nlrmax : max number of stencil augmentation rules
! nsperi : BC code for periodic boundary
! nclean,n2htoh,nhto2h,nbcond : cell face codes
! nsbase : cell face code base index
! chtwig,chnrml,chparl : octree branch codes

! =============================================================================

! GLOBAL DATA
! -----------
! nssten(dynamic) : stencil storage array
! nisstn(dynamic) : start index of each stencil
! nosstn(dynamic) : number of cells in each stencil

! nmcode(nsizmx) : list of M-codes for every cell

! xyzcen(ncmpmx,dynamic) : cell-centre coordinates for every cell
! nlevel(dynamic) : cell level for every cell
! nrepol(dynamic) : stencil indicator for every cell
! nrcloc(dynamic) : halo cell indirection list for parallel receives
! nrrloc(dynamic) : halo cell indirection list for parallel sends
! nrnloc(dynamic) : face neighbour halo cell list
! nrnfac(dynamic) : face neighbour halo cell face index list
! nrncod(dynamic) : face neighbour halo cell status code
! nrncel : number of face neighbour halo cells
! nblevl : base cell level

! ncelp1 : number of interior cells plus one on this processor
! ncelhw : high water mark for interior plus halo cells on this processor

! nochld(0:7,0:noctmx) : child array for global octree
! cocode(0:7,0:noctmx) : branch code array for global octree

! nxdoor(nfacmx,dynamic) : list of face neighbours for every cell
! nscode(dynamic) : list of face neighbour codes for every cell

! nglobc(nfacmx) : BC codes on the faces of the global domain
! bcoord(ncmpmx,dynamic) : physical coordinates of BC cell face centre
! nbccel(nbcmax) : list of BC cells
! nbcfac(nbcmax) : list of BC faces
! nbcval : number of BC cells

! ndims : number of dimensions
! nface : number of faces on each cell
! nfsub : number of sub-faces on each cell face

! hcsize(0:nlevmx) : cell size at every level 
! matinc(ncmpmx,nfacmx) : matrix of integer coordinate increments
! mapopp(nfacmx) : map of opposite faces within a cell
! mpmin(ncmpmx,nlevmx) : min integer coordinate at each level
! mpmax(ncmpmx,nlevmx) : max integer coordinate at each level
! mdirn(nfacmx) : cell face direction table
! mcftbl(4,nfacmx) : face neighbour octant table
! mcqtbl(0:7,nfacmx) : face neighbour quartet table
! mcfcon(2,4) : quartet internal neighbour table
! mcface(2,4,nfacmx) : quartet internal face table

! =============================================================================

! LOCAL PARAMETERS GLOBALLY DEFINED
! ----------------
! nsstmx : max size of the stencil storage array
! ntstmx : max number of cells in the stencil under construction

! =============================================================================

! LOCAL DATA
! -----------
! stnloc(nsizmx) : pointer array for list of cells in all temporary stencils
! layloc(nsizmx) : pointer array for list of cells in the previous layer
!                  of every temporary stencil

! xyzstn(ncmpmx,nsizmx) : local copy of cell-centre coordinates for every cell
! nostmp(nsizmx) : number of cells in every temporary stencil
! nolayr(nsizmx) : number of cells in the previous layer

! ncstmp(ntstmx) : local copy of the current temporary stencil
! nlcfac(ntstmx) : list of face codes for the current temporary stencil
! noctmp : number of cells in the current temporary stencil

! ncneed(nsizmx) : list of central cells with incomplete stencils
! nxcode(nsizmx) : list of requested remote cell M-codes
!                  for the current layer
! nhcode(nsizmx) : sorted list of requested remote cell M-codes
!                  for the current layer
! nacode(nsizmx) : list of actual remote cell M-codes
!                  for the current layer
! nrccod(nsizmx) : list of actual remote cell status codes
! nrcfac(nsizmx) : list of face codes for requested remote cells
! ncentc(nsizmx) : central cell index for every halo cell
! nlaylo(nsizmx) : halo-layer ID for every cell

! nlcode(ntstmx) : list of requested remote cell M-codes
!                  for the current central cell
! nlcell : number of requested remote cells for the current central cell
! nxcell : number of requested remote cells for the current layer
! nhcell : number of sorted requested remote cells for the current layer
! nacell : number of actual remote cells for the current layer

! ncltmp(ntstmx) : local copy of the current layer
! ncptmp(ntstmx) : local copy of the previous layers
! nplayr         : number of cells in the local copy of the current layer

! nhcpar(noctmx)       : parent array for halo-so-far octree
! nhchld(0:7,0:noctmx) : child array for halo-so-far octree
! chcode(0:7,0:noctmx) : branch code array for halo-so-far octree
! nhchwm               : high water mark for halo-so-far octree

! flrstn(0:nlrmax,nsizmx) : flags for stencil augmentation rules
! flinlh(nsizmx)          : halo-so-far in/out flags
! flconn                  : connectivity flag for the current temporary stencil

! =============================================================================


! LOCAL DATA
! ==========
! dynamic local storage for stencils and layers
TYPE(stntyp) :: stnloc(nsizmx)
TYPE(stntyp) :: layloc(nsizmx)

! local copy of stencil storage array
INTEGER :: lssten(nsstmx)
INTEGER :: lisstn(nsizmx),losstn(nsizmx)

! local workspace covering global arrays
REAL(KIND=dp) :: xyzstn(ncmpmx,nsizmx),bcostn(ncmpmx,nsizmx)
INTEGER :: lxdoor(nfacmx,nsizmx)
INTEGER :: lscode(nsizmx)
INTEGER :: levstn(nsizmx)
INTEGER(KIND=int16) :: lrepol(nsizmx)
INTEGER :: lrcloc(nsizmx),lrrloc(nsizmx)
INTEGER :: lrnloc(nsizmx),lrnfac(nsizmx),lrncod(nsizmx)
INTEGER :: lbccel(nsizmx),lbcfac(nsizmx)

! local workspace
INTEGER :: nostmp(nsizmx)
INTEGER :: nolayr(nsizmx)
INTEGER :: nlaylo(nsizmx)
INTEGER :: ncneed(nsizmx)
INTEGER(KIND=int64) :: nxcode(nsizmx),nacode(nsizmx)
INTEGER(KIND=int64) :: nhcode(nsizmx)
INTEGER :: nrcfac(nsizmx),nrccod(nsizmx)
INTEGER :: ncentc(nsizmx)
INTEGER :: nstnal(nsizmx),nlayal(nsizmx)
INTEGER :: nextra(nsizmx),nclist(nsizmx)

! large local octree workspace
INTEGER :: nhchld(0:7,0:noctmx)
INTEGER :: nhcpar(noctmx)

! local stencil workspace
INTEGER(KIND=int64) :: nlcode(ntstmx)
INTEGER :: ncstmp(ntstmx),ncltmp(ntstmx),ncptmp(ntstmx)
INTEGER :: nlcfac(ntstmx)

! local variables
REAL(KIND=dp), DIMENSION(ncmpmx) :: xyzcel
INTEGER :: mploc(ncmpmx)
INTEGER(KIND=int64) :: mcrun
INTEGER :: nhchwm
INTEGER :: iccell
INTEGER :: jcell,jface,jlevel
INTEGER :: noctmp,nlcell,nxcell,nacell,nhcell
INTEGER :: jlcell,jrcell,jrcloc,jrcold,jrncel
INTEGER :: jcsten,nsofar
INTEGER :: icpstn,nopstn,ilrstn
INTEGER :: noneed,icneed,jcneed
INTEGER :: nstart,nfinis
INTEGER :: ilayer,jlayer,jolayr,nplayr
INTEGER :: irepol
INTEGER :: levcel
INTEGER :: ntsten,nstnhw,nclnum
INTEGER :: nstini,nstinc
INTEGER :: nchwlo,nchwhi

! large local logical workspace
LOGICAL :: flrstn(0:nlrmax,nsizmx)
LOGICAL :: flinlh(nsizmx)

! local variables
LOGICAL :: flrloc(0:nlrmax)
LOGICAL :: flconn,flfnhl
LOGICAL :: flcstn

! large local octree workspace
CHARACTER (LEN=1) :: chcode(0:7,0:noctmx)


! BEGIN
! =====

! =============================================================================

! DYNAMIC MEMORY ALLOCATION
! =========================
!INITIALISE LOCAL STENCIL STORAGE SIZE ARRAY
nstnal = 0
!INITIALISE LOCAL STENCIL LAYER STORAGE SIZE ARRAY
nlayal = 0

! INITIAL SIZE OF DYNAMIC STENCIL ARRAYS
nstini = nstnst(ndims)
! SIZE INCREMENT FOR DYNAMIC STENCIL ARRAYS
nstinc = nstini

! INITIAL ALLOCATION FOR LOCAL STENCIL STORAGE
CALL stndmi(stnloc,nstnal,layloc,nlayal,nstini)

! =============================================================================

! INITIALISATION
! --------------

! INITIALISE LOCAL WORKSPACE COVERING GLOBAL ARRAYS
xyzstn = zero
bcostn = zero
lrepol = 0
lrcloc = 0
lrrloc = 0
lrnloc = 0
lrnfac = 0
lrncod = 0
lbccel = 0
lbcfac = 0

! INITIALISE CELL NEAREST-NEIGHBOUR CONNECTIVITY
! RSC 28-FEB-2025 RENO+ IMPLEMENTATION
lxdoor = 0
lscode = nclean

! INITIALISE THE NUMBER OF CELLS WITH INCOMPLETE STENCILS
noneed = ncell

! RUN THROUGH ALL CELLS
DO jcell = 1, ncell

! INITIALISE THE NUMBER OF CELLS IN THE CENTRAL STENCIL
!  nosstn(jcell) = 0

! INITIALISE THE NUMBER OF CELLS IN THE TEMPORARY STENCIL
  nostmp(jcell) = 0

! INITIALISE THE LIST OF CELLS HAVING INCOMPLETE STENCILS
  ncneed(jcell) = jcell

! INITIALISE THE NUMBER OF CELLS IN THE PREVIOUS (ZEROTH) LAYER
  nolayr(jcell) = 1

! INITIALISE THE (ONLY) CELL ID IN THE PREVIOUS (ZEROTH) LAYER
  layloc(jcell) % stencl(1) = jcell

! INITIALISE THE HALO-LAYER ID
  nlaylo(jcell) = 0

!! INITIALISE CELL NEAREST-NEIGHBOUR CONNECTIVITY
!  DO jface = 1, nface
!    lxdoor(jface,jcell) = 0
!  END DO
!  lscode(jcell) = nclean

! COMPUTE THE CELL CENTRE COORDINATES
! AND STORE THE LEVEL
  CALL mcrtrv(mcrun,nmcode,nsizmx,jcell)
  CALL mcglvl(mcrun,jlevel)
  CALL mccxyz(mcrun,jlevel,mploc(1),mploc(2),mploc(3))
  levstn(jcell) = jlevel
  xyzstn(1,jcell) = (REAL(mploc(1))+half)*hcsize(jlevel)
  xyzstn(2,jcell) = (REAL(mploc(2))+half)*hcsize(jlevel)
  xyzstn(3,jcell) = (REAL(mploc(3))+half)*hcsize(jlevel)
  IF(ndims <= 2)xyzstn(3,jcell) = half*hcsize(nblevl)
  IF(ndims == 1)xyzstn(2,jcell) = half*hcsize(nblevl)

! INITIALISE FLAGS FOR STENCIL AUGMENTATION RULES
  DO ilrstn = 0, nlrstn
    flrstn(ilrstn,jcell) = .false.
  END DO

END DO

! INITIALISE BC CELL COUNTER
nbcval = 0

! INITIALISE NUMBER OF FACE NEIGHBOUR HALO CELLS
nrncel = 0

! INITIALISE START AND FINISH INDICES FOR HALO CELLS
nrcell = 0
ncelp1 = ncell + 1
ncelhw = ncell

! INITIALISE THE HALO-SO-FAR OCTREE
CALL lhtree(nrcell,nhcode,nhcpar,nhchld,chcode,nhchwm)

! =============================================================================

! LOOP OVER LAYERS
DO ilayer = 1, nrqmax

!  ============================================================================

! INITIALISE THE REMOTE CELL COUNTERS
  nxcell = 0
  nacell = 0

! INITIALISE COUNTER FOR CELLS WITH INCOMPLETE STENCILS
  jcneed = 0

! RUN THROUGH ALL CENTRAL CELLS WITH INCOMPLETE STENCILS
  DO icneed = 1, noneed

!   CELL NUMBER OF CENTRAL CELL
    iccell = ncneed(icneed)

!   MAKE A LOCAL COPY OF THE CENTRAL CELL CENTRE COORDINATES AND LEVEL
    xyzcel(1) = xyzstn(1,iccell)
    xyzcel(2) = xyzstn(2,iccell)
    xyzcel(3) = xyzstn(3,iccell)
    levcel = levstn(iccell)

!   MAKE A LOCAL COPY OF THE STENCIL SO FAR
    DO jcsten = 1, nostmp(iccell)
      ncstmp(jcsten) = stnloc(iccell) % stencl(jcsten)
    END DO
    noctmp = nostmp(iccell)

!   MAKE A LOCAL COPY OF THE PREVIOUS LAYER
    DO jcsten = 1, nolayr(iccell)
      ncltmp(jcsten) = layloc(iccell) % stencl(jcsten)
    END DO
    nplayr = nolayr(iccell)

!   MAKE A LOCAL COPY OF THE STENCIL AUGMENTATION FLAGS
    DO ilrstn = 0, nlrstn
      flrloc(ilrstn) = flrstn(ilrstn,iccell)
    END DO

!   STORE THE NUMBER OF CELLS SO FAR
    nsofar = noctmp

!   INITIALISE THE LOCAL REMOTE CELL COUNTER
    nlcell = 0

!   INITIALISE THE CONNECTIVITY FLAG FOR THE CURRENT TEMPORARY STENCIL
    flfnhl = ilayer == 1
    flconn = ((ilayer == 2).AND.(nlaylo(iccell) == 1))
    flconn = flconn.OR.flfnhl

!   ===========================================================================

!   FIND AND PROCESS FACE NEIGHBOURS OF ALL CELLS IN THE PREVIOUS LAYER
    CALL stnlay(iccell,xyzcel,levcel,flrloc,ncltmp,nplayr,ncstmp,nsofar,  &
                nlcode,nlcell,nlcfac,flconn,nhchld,chcode,  &
                lxdoor,lscode,lrcloc,bcostn,lbccel,lbcfac)

!   ===========================================================================

!   SORT THE NEW STENCIL AND THE NEW LAYER
!   --------------------------------------

!   EXTRACT THE PREVIOUS LAYERS (ALREADY SORTED)
    DO jcsten = 1, noctmp
      ncptmp(jcsten) = ncstmp(jcsten)
    END DO
    nopstn = noctmp

!   EXTRACT THE NEW LAYER (UNSORTED)
    jolayr = 0
    DO jcsten = noctmp+1,nsofar
      jolayr = jolayr + 1
      ncltmp(jolayr) = ncstmp(jcsten)
    END DO
    nplayr = jolayr

!   ---------------------------------------------------------------------------

!   NEW STENCIL

!   SORT THE STENCIL SO FAR (BY CELL NUMBER)
    CALL sortin(ncstmp,ntstmx,nsofar)

!   REMOVE DUPLICATES
    CALL remdin(ncstmp,ntstmx,nsofar)

!   EXCLUDE THE CENTRAL CELL
    CALL remcen(ncstmp,iccell,ntstmx,nsofar)

!   CHECK FOR MAX STENCIL SIZE
    IF(nsofar > ncstmx)CALL erhand('stncon','max stencil size exceeded.',4)

!   DYNAMIC MEMORY ALLOCATION
    IF(nsofar > nstnal(iccell))  &
      CALL stndms(iccell,nsofar,stnloc,nstnal,nstinc)

!   STORE THE STENCIL SO FAR
!   EXCLUDING REMOTE CELLS
!   EXCLUDING THE CENTRAL CELL
    DO jcsten = 1,nsofar
      stnloc(iccell) % stencl(jcsten) = ncstmp(jcsten)
    END DO
    nostmp(iccell) = nsofar

!   ---------------------------------------------------------------------------

!   NEW LAYER

!   SORT THE NEW LAYER (BY CELL NUMBER)
    CALL sortin(ncltmp,ntstmx,nplayr)

!   REMOVE DUPLICATES WITHIN TNE NEW LAYER
    CALL remdin(ncltmp,ntstmx,nplayr)

!   EXCLUDE THE CENTRAL CELL
    CALL remcen(ncltmp,iccell,ntstmx,nplayr)

!   EXCLUDE DUPLICATES THAT ALREADY EXIST IN PREVIOUS LAYERS
    DO jcsten = 1, nopstn
      icpstn = ncptmp(jcsten)
      CALL remcen(ncltmp,icpstn,ntstmx,nplayr)
    END DO

!   CHECK FOR MAX LAYER SIZE
    IF(nplayr > ntstmx)  &
        CALL erhand('stncon','max stencil layer size exceeded.',4)

!   DYNAMIC MEMORY ALLOCATION
    IF(nplayr > nlayal(iccell))  &
      CALL stndms(iccell,nplayr,layloc,nlayal,nstinc)

!   STORE THE NEW LAYER
!   EXCLUDING REMOTE CELLS
!   EXCLUDING THE CENTRAL CELL
    DO jolayr = 1, nplayr
      layloc(iccell) % stencl(jolayr) = ncltmp(jolayr)
    END DO
    nolayr(iccell) = nplayr

!   ===========================================================================

!   DEAL WITH ANY REMOTE CELLS REQUIRED FOR THE CURRENT STENCIL
!   NOTE THAT REMOTE CELLS ARE IDENTIFIED BY THEIR M-CODES
    IF(nlcell > 0)THEN

!     SORT THE LIST OF REMOTE M-CODES AND FACE CODES
!     AS REQUIRED FOR THE CURRENT STENCIL
!     BY M-CODE
      CALL sortem(nlcode,nlcfac,ntstmx,nlcell)

!     REMOVE DUPLICATES
!     ONLY WHERE BOTH THE M-CODE AND THE FACE CODE ARE DUPLICATED
      CALL remdmi(nlcode,nlcfac,ntstmx,nlcell)

!     CHECK REMOTE M-CODE COUNT
      nfinis = nxcell + nlcell
      IF(nfinis > nsizmx)  &
        CALL erhand('stncon','max remote cell count exceeded.',4)

!     ADD REMOTE M-CODES REQUIRED FOR THE CURRENT STENCIL
!     TO THE GLOBAL LIST OF REMOTE M-CODES REQUIRED FOR THIS LAYER
      nstart = nxcell + 1
      CALL mcmtor(nlcode,ntstmx,nxcode,nsizmx,nstart,nfinis)

!     ADD THE CENTRAL CELL ID TO A GLOBAL LIST
!     NOTE THAT THE CENTRAL CELL ID IS THE SAME
!     FOR ALL LOCAL REMOTE CELLS IN ANY ONE LAYER
!     ADD THE FACE CODE TO A GLOBAL LIST
      DO jlcell = 1, nlcell
        jrcell = nxcell + jlcell
        ncentc(jrcell) = iccell
        nrcfac(jrcell) = nlcfac(jlcell)
      END DO

!     NUMBER OF REMOTE M-CODES REQUIRED FOR THIS LAYER
      nxcell = nxcell + nlcell

    END IF

!   ===========================================================================

  END DO
! RUN THROUGH ALL CENTRAL CELLS WITH INCOMPLETE STENCILS

! =============================================================================

! DEAL WITH REMOTE CELLS IN THE CURRENT LAYER
! -------------------------------------------

! BUILD THE INITIAL LAYER-HALO M-CODE LIST
  nhcell = nxcell
  IF(nhcell > 0)THEN

!   INITIALISE THE LAYER-HALO M-CODE LIST
!   USING THE GLOBAL LIST OF REMOTE M-CODES REQUIRED FOR THIS LAYER
    CALL mcmtrv(nhcode,nsizmx,nxcode,nsizmx,1,nxcell)

!   SORT THE INITIAL LAYER-HALO M-CODE LIST
    CALL sortmc(nhcode,nsizmx,nhcell)

!   REMOVE DUPLICATES
    CALL remdmc(nhcode,nsizmx,nhcell)

!   INITIALISE THE REMOTE CELL STATUS CODES
    DO jrcell = 1, nhcell
      nrccod(jrcell) = nclean
    END DO

  END IF

! =============================================================================

! EXCHANGE DATA ABOUT THE REMOTE CELLS IN THE CURRENT LAYER
  CALL parlay(nhcode,nrccod,nhcell)

! =============================================================================

! BUILD THE ACTUAL LAYER-HALO M-CODE LIST
! ---------------------------------------
! NOTE THAT NRCCOD NOW CONTAINS THE ACTUAL REMOTE CELL STATUS CODES
!           NHCODE AND NHCELL REMAIN UNCHANGED
  IF(nhcell > 0)THEN

!   CONSTRUCT THE ACTUAL LAYER-HALO M-CODE LIST
!   USING THE ACTUAL REMOTE CELL STATUS CODES
    CALL stnarc(nhcode,nrccod,nhcell,nacode,nacell)

!   SORT THE ACTUAL LAYER-HALO M-CODE LIST
    CALL sortmc(nacode,nsizmx,nacell)

!   REMOVE DUPLICATES
    CALL remdmc(nacode,nsizmx,nacell)

!   ===========================================================================

!   MAKE A LAYER-HALO OCTREE BASED ON THE ACTUAL LAYER-HALO M-CODE LIST
!   -------------------------------------------------------------------------
    CALL lhtree(nacell,nacode,nhcpar,nhchld,chcode,nhchwm)

!   ===========================================================================

!   SEARCH THE ACTUAL LAYER-HALO M-CODE LIST
!   ----------------------------------------
!   USING THE GLOBAL LIST OF REMOTE M-CODES REQUIRED FOR THIS LAYER
!   TO IDENTIFY ANY UNWANTED M-CODES

!   INITIALISE IN-LAYER-HALO FLAGS
    DO jrcell = 1, nacell
      flinlh(jrcell) = .false.
    END DO

!   FIND REQUIRED REMOTE M-CODES IN THE LAYER-HALO
    CALL stnlhr(nxcode,nrcfac,nxcell,nhchld,chcode,flinlh)

!   IN-LAYER-HALO FLAG NOW SET TO  "TRUE" FOR EACH REQUIRED M-CODE
!                                 "FALSE" FOR EACH UNWANTED M-CODE

!   ===========================================================================

!   SEARCH THE ACTUAL LAYER-HALO M-CODE LIST
!   ----------------------------------------
!   TO FIND ANY M-CODES ALREADY IN THE EXISTING HALO
    CALL stnexh(nhchld,chcode,flinlh)

!   ===========================================================================

!   ASSIGN NEW HALO CELLS
!   ---------------------
    CALL stnnhc(xyzstn,levstn,flinlh,nacode,nacell,ilayer,nhchld,chcode,  &
                lxdoor,lscode,nlaylo,nchwlo,nchwhi)

!   DYNAMIC MEMORY ALLOCATION
!   -------------------------
!   FOR NEW HALO CELLS
    CALL stndmh(stnloc,nstnal,layloc,nlayal,nchwlo,nchwhi,nstini)
  
!   ===========================================================================

!   ADD NEW HALO CELLS TO THE STENCILS
!   ----------------------------------
!   SCAN FOR SIZES
    CALL stnsst(nxcode,nxcell,ncentc,nrcfac,nhchld,chcode,  &
                nextra,nclist,nclnum)

!   DYNAMIC MEMORY ALLOCATION
!   -------------------------
!   FOR EXPANDED STENCILS
    CALL stndmm(stnloc,nostmp,nstnal,nclist,nclnum,nextra,nstinc)

!   FOR EXPANDED STENCIL LAYERS
    CALL stndmm(layloc,nolayr,nlayal,nclist,nclnum,nextra,nstinc)
  
!   ===========================================================================

!   USING THE GLOBAL LIST OF REMOTE M-CODES REQUIRED FOR THIS LAYER
!   RETURNS UPDATED STENCILS AND THE UPDATED NEW LAYER FOR EACH
    CALL stncst(ilayer,nxcode,nxcell,ncentc,nrcfac,nlaylo,nhchld,chcode,  &
                stnloc,nostmp,layloc,nolayr,  &
                lxdoor,lscode,lrnloc,lrnfac,lrncod)

!   ===========================================================================

!   SORT AND REMOVE DUPLICATES FROM THE UPDATED STENCILS
!   ----------------------------------------------------
!   AND THE UPDATED NEW LAYER
    nacell = nxcell

!   SORT THE LIST OF CENTRAL CELLS AND REMOVE DUPLICATES
    CALL sortin(ncentc,nsizmx,nacell)
    CALL remdin(ncentc,nsizmx,nacell)

!   ---------------------------------------------------------------------------

!   RUN THROUGH ALL STENCILS INVOLVING REMOTE CELLS
    DO jrcell = 1, nacell

!     -------------------------------------------------------------------------

!     UPDATED STENCIL
      iccell = ncentc(jrcell)
      nsofar = nostmp(iccell)
      DO jcsten = 1, nsofar
        ncstmp(jcsten) = stnloc(iccell) % stencl(jcsten)
      END DO

!     SORT THE STENCIL SO FAR (BY CELL NUMBER)
      CALL sortin(ncstmp,ntstmx,nsofar)
      CALL remdin(ncstmp,ntstmx,nsofar)

!     CHECK FOR MAX STENCIL SIZE
!      IF(nsofar > ncstmx)  &
!        CALL erhand('stncon','max updated stencil size exceeded.',4)
      IF(nsofar > ncstmx)THEN
        WRITE(6,'(2I6)')iproc,nsofar
        CALL erhand('stncon','max updated stencil size exceeded.',4)
      END IF

!     DYNAMIC MEMORY ALLOCATION
      IF(nsofar > nstnal(iccell))  &
        CALL stndms(iccell,nsofar,stnloc,nstnal,nstinc)

!     STORE THE STENCIL SO FAR
      DO jcsten = 1,nsofar
        stnloc(iccell) % stencl(jcsten) = ncstmp(jcsten)
      END DO
      nostmp(iccell) = nsofar

!     -------------------------------------------------------------------------

!     UPDATED NEW LAYER
      nplayr = nolayr(iccell)
      DO jcsten = 1, nplayr
        ncltmp(jcsten) = layloc(iccell) % stencl(jcsten)
      END DO

!     SORT THE NEW LAYER SO FAR (BY CELL NUMBER)
      CALL sortin(ncltmp,ntstmx,nplayr)
      CALL remdin(ncltmp,ntstmx,nplayr)

!     CHECK FOR MAX LAYER SIZE
      IF(nplayr > ntstmx) CALL erhand('stncon',  &
        'max updated stencil layer size exceeded.',4)

!     DYNAMIC MEMORY ALLOCATION
      IF(nplayr > nlayal(iccell))  &
        CALL stndms(iccell,nplayr,layloc,nlayal,nstinc)

!     STORE THE NEW LAYER SO FAR
      DO jcsten = 1, nplayr
        layloc(iccell) % stencl(jcsten) = ncltmp(jcsten)
      END DO
      nolayr(iccell) = nplayr

!     -------------------------------------------------------------------------

    END DO
!   RUN THROUGH ALL STENCILS INVOLVING REMOTE CELLS

!   ===========================================================================

  END IF
! DEAL WITH REMOTE CELLS IN THE CURRENT LAYER

! =============================================================================

! CHECK FOR STENCIL COMPLETION
! ----------------------------
! CHECK FOR MINIMUM NUMBER OF LAYERS
  IF(ilayer >= nrqmin)THEN

!   INITIALISE COUNTER FOR CELLS WITH INCOMPLETE STENCILS
    jcneed = 0

!   RUN THROUGH ALL CENTRAL CELLS WITH INCOMPLETE STENCILS
    DO icneed = 1, noneed

!     CELL NUMBER OF THE CENTRAL CELL
      iccell = ncneed(icneed)

!     NUMBER OF CELLS IN THE STENCIL-SO-FAR
      noctmp = nostmp(iccell)

!     MAKE A LOCAL COPY OF THE STENCIL-SO-FAR
      DO jcsten = 1,noctmp
        ncstmp(jcsten) = stnloc(iccell) % stencl(jcsten)
      END DO

!     MAKE A LOCAL COPY OF THE STENCIL AUGMENTATION FLAGS
      DO ilrstn = 0, nlrstn
        flrloc(ilrstn) = flrstn(ilrstn,iccell)
      END DO

!     CHECK FOR STENCIL COMPLETION
!     BUG FIX STENCIL COMPLETION
!     RSC 15-JUL-2025 BUG FIX FACE NEIGHBOUR STENCIL COMPLETION
      flcstn = .false.
      irepol = 0
      jlayer = ilayer
      IF(nlaylo(iccell) == 1)jlayer = ilayer - 1
      CALL stncom(iccell,flrloc,jlayer,ncstmp,noctmp,  &
                  xyzstn,levstn,irepol,flcstn)

      IF(flcstn)THEN

!       STENCIL COMPLETE
        DO jcsten = 1, noctmp
          stnloc(iccell) % stencl(jcsten) = ncstmp(jcsten)
        END DO
        nostmp(iccell) = noctmp
        lrepol(iccell) = irepol

      ELSE

!       STENCIL INCOMPLETE

!       STORE THE STENCIL AUGMENTATION FLAGS
        DO ilrstn = 0, nlrstn
          flrstn(ilrstn,iccell) = flrloc(ilrstn)
        END DO

!       SORT THE NEW LAYER SO FAR BY CELL NUMBER
        nsofar = nolayr(iccell)
        DO jcsten = 1, nsofar
          ncstmp(jcsten) = layloc(iccell) % stencl(jcsten)
        END DO
        CALL sortin(ncstmp,ntstmx,nsofar)
        CALL remdin(ncstmp,ntstmx,nsofar)
        DO jcsten = 1, nsofar
          layloc(iccell) % stencl(jcsten) = ncstmp(jcsten)
        END DO
        nolayr(iccell) = nsofar

!       UPDATE THE LIST OF CELLS WITH INCOMPLETE STENCILS
        jcneed = jcneed + 1
        ncneed(jcneed) = iccell

      END IF

    END DO
!   RUN THROUGH ALL CENTRAL CELLS WITH INCOMPLETE STENCILS

!   NUMBER OF CELLS STILL WITH INCOMPLETE STENCILS
    noneed = jcneed

  END IF
! CHECK FOR MINIMUM NUMBER OF LAYERS

! =============================================================================

! DEAL WITH THE FACE NEIGHBOUR HALO CELLS
  IF(ilayer == 1)THEN

!   SORT THE FACE NEIGHBOUR HALO CELLS
    CALL sorti3(lrnloc,lrnfac,lrncod,nsizmx,nrncel)

!   ADD TO LIST OF CELLS WITH INCOMPLETE STENCILS
    jrcold = 0
    DO jrncel = 1, nrncel
      jrcloc = lrnloc(jrncel)
      IF(jrcloc /= jrcold)THEN
        nostmp(jrcloc) = 0
        nolayr(jrcloc) = 1
        layloc(jrcloc) % stencl(1) = jrcloc
        noneed = noneed + 1
        ncneed(noneed) = jrcloc
        DO ilrstn = 0, nlrstn
          flrstn(ilrstn,jrcloc) = .false.
        END DO
        jrcold = jrcloc
      END IF
    END DO

  END IF
! DEAL WITH THE FACE NEIGHBOUR HALO CELLS

! =============================================================================

! SORT THE LIST OF CELLS WITH INCOMPLETE STENCILS AND REMOVE DUPLICATES
  CALL sortin(ncneed,nsizmx,noneed)
  CALL remdin(ncneed,nsizmx,noneed)

! =============================================================================

! MAKE AN OCTREE BASED ON THE HALO M-CODE LIST
! --------------------------------------------

! TOTAL NUMBER OF CELLS IN THE HALO-SO-FAR
  nrcell = ncelhw - ncell

! FETCH THE M-CODES FROM THE HALO-SO-FAR
  CALL mcmtrv(nhcode,nsizmx,nmcode,nsizmx,ncelp1,ncelhw)

! MAKE THE HALO-SO-FAR INDIRECTION LIST
  DO jrcell = 1, nrcell
    lrcloc(jrcell) = ncell+jrcell
  END DO

! SORT THE M-CODES
  CALL sortem(nhcode,lrcloc,nsizmx,nrcell)

! MAKE THE HALO-SO-FAR OCTREE
  CALL lhtree(nrcell,nhcode,nhcpar,nhchld,chcode,nhchwm)

! =============================================================================

END DO
! END OF LOOP OVER LAYERS
  
! =============================================================================

! CHECK FOR INCOMPLETE STENCILS
IF(noneed > 0)THEN

! ERROR CONDITION
  CALL erhand('stncon','more layers required.',3)

END IF
! CHECK NUMBER OF LAYERS

! =============================================================================

! REMOVE UNWANTED CELLS FROM THE HALO
! -----------------------------------
!  CALL stnhal(xyzstn,stnloc,nostmp,levstn,lxdoor,lscode,  &
!              lrnloc,lrnfac,lrncod,lbccel)

! =============================================================================

! EXCHANGE DATA ABOUT ALL THE HALO CELLS
! ---------------------------------------

! TOTAL NUMBER OF CELLS IN THE HALO
nrcell = ncelhw - ncell

! FETCH THE M-CODES FROM THE COMPLETE HALO
CALL mcmtrv(nacode,nsizmx,nmcode,nsizmx,ncelp1,ncelhw)

! MAKE THE HALO CELL INDIRECTION LIST
DO jrcell = 1, nrcell
  lrcloc(jrcell) = ncell+jrcell
END DO

! SORT THE M-CODES
CALL sortem(nacode,lrcloc,nsizmx,nrcell)

! EXCHANGE DATA ABOUT THE HALO CELLS
CALL parcel(nacode,lrrloc)

! =============================================================================

! ENSURE 2h-h NEIGHBOUR-CONNECTIVITY OF THE FACE NEIGHBOUR HALO CELLS
! -----------------------------------------------------------------------

! MAKE THE HALO-COMPLETED OCTREE
CALL lhtree(nrcell,nacode,nhcpar,nhchld,chcode,nhchwm)

! CONNECTIVITY OF THE HALO CELLS
CALL stnhcn(nhchld,chcode,lrcloc,lxdoor,lscode)

! CONNECTIVITY OF THE FACE NEIGHBOUR HALO CELLS
!CALL stnfnh(nhchld,chcode,lxdoor,lscode,lrnloc,lrcloc)

! =============================================================================

! REPORT ON THE STENCILS
! UNCOMMENT AS REQUIRED
! CALL stnrep(xyzstn,stnloc,nostmp,levstn,lrepol,lrnloc,lrnfac,lrncod,  &
!             lxdoor,lscode,lbccel,lbcfac,lrcloc,lrrloc)

! =============================================================================

! STORE THE STENCILS IN COMPACT FORM
! ==================================
! LOCAL COPY

! RUN THROUGH THE INTERIOR CELLS
jlcell = 1
jrcell = 0
DO jcell = 1, ncell
  jrcell = jrcell + nostmp(jcell)
  IF(jrcell > nsstmx)CALL erhand('stncon','max stencil storage exceeded.',4)
  lisstn(jcell) = jlcell
  DO jcsten = 1, nostmp(jcell)
    lssten(jlcell) = stnloc(jcell) % stencl(jcsten)
    jlcell = jlcell + 1
  END DO
  losstn(jcell) = nostmp(jcell)
END DO

! RUN THROUGH THE FACE-NEIGHBOUR CELLS
DO jrncel = 1, nrncel
  jcell = lrnloc(jrncel)
  jrcell = jrcell + nostmp(jcell)
  IF(jrcell > nsstmx)  &
      CALL erhand('stncon','max remote stencil storage exceeded.',4)
  lisstn(jcell) = jlcell
  DO jcsten = 1, nostmp(jcell)
    lssten(jlcell) = stnloc(jcell) % stencl(jcsten)
    jlcell = jlcell + 1
  END DO
  losstn(jcell) = nostmp(jcell)
END DO
ntsten = jlcell
nstnhw = jrcell

! =============================================================================

! DYNAMIC MEMORY ALLOCATION
! =========================
! FOR GLOBAL STORAGE
CALL stndmo(stnloc,layloc,nstnhw)

! DYNAMIC MEMORY ALLOCATION
! =============================================================================

! STORE THE STENCILS IN COMPACT FORM
! ==================================
! GLOBAL COPY

DO jcell = 1, ncelhw
  nisstn(jcell) = lisstn(jcell)
  nosstn(jcell) = losstn(jcell)
END DO
  
!DO jlcell = 1, ntsten
DO jlcell = 1, nstnhw
  nssten(jlcell) = lssten(jlcell)
END DO

! =============================================================================

! STORE THE CELL CONNECTIVITY DATA
! ================================

! RUN THROUGH THE INTERIOR CELLS
DO jcell = 1, ncell
  DO jface = 1, nface
    nxdoor(jface,jcell) = lxdoor(jface,jcell)
  END DO
  nscode(jcell) = lscode(jcell)
  nrepol(jcell) = lrepol(jcell)
END DO

! RUN THROUGH THE HALO CELLS
! RSC 30-APR-2025
DO jrcell = 1, nrcell
  jcell = ncell + jrcell
  DO jface = 1, nface
    nxdoor(jface,jcell) = lxdoor(jface,jcell)
  END DO
  nscode(jcell) = lscode(jcell)
END DO

! RUN THROUGH THE FACE-NEIGHBOUR CELLS
DO jrncel = 1, nrncel
  jcell = lrnloc(jrncel)
  DO jface = 1, nface
    nxdoor(jface,jcell) = lxdoor(jface,jcell)
  END DO
  nscode(jcell) = lscode(jcell)
  nrepol(jcell) = lrepol(jcell)
  nrnloc(jrncel) = lrnloc(jrncel)
  nrnfac(jrncel) = lrnfac(jrncel)
  nrncod(jrncel) = lrncod(jrncel)
END DO

! =============================================================================

! STORE THE HALO CELL INDIRECTION LISTS
DO jrcell = 1, nrcell
  nrcloc(jrcell) = lrcloc(jrcell)
END DO
DO jrcell = 1, nrrcel
  nrrloc(jrcell) = lrrloc(jrcell)
END DO

! =============================================================================

! STORE THE CELL CENTRE COORDINATES AND LEVEL
DO jcell = 1, ncelhw
  xyzcen(1,jcell) = xyzstn(1,jcell)
  xyzcen(2,jcell) = xyzstn(2,jcell)
  xyzcen(3,jcell) = xyzstn(3,jcell)
  nlevel(jcell) = levstn(jcell)
END DO

! =============================================================================

! STORE THE BOUNDARY CONDITION DATA
DO jcell = 1, nbcval
  bcoord(1,jcell) = bcostn(1,jcell)
  bcoord(2,jcell) = bcostn(2,jcell)
  bcoord(3,jcell) = bcostn(3,jcell)
  nbccel(jcell) = lbccel(jcell)
  nbcfac(jcell) = lbcfac(jcell)
END DO

! =============================================================================

! CONSTRUCT THE SECTORAL STENCILS
! RSC 28-FEB-2025 RENO+ IMPLEMENTATION
!IF(flteno)THEN
IF(ntensw /= 0)THEN
  CALL stnsec
  CALL stnsan
END IF

! =============================================================================

! REPORT ON THE COMPACT STENCILS
! UNCOMMENT AS REQUIRED
!CALL stnrcf

! =============================================================================

! FIND THE CELL FACE HASH TABLE HIGH WATER MARK
CALL cfhtab

! =============================================================================

RETURN
END SUBROUTINE stncon
