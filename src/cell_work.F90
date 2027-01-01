MODULE cell_work

! *****************************************************************************

! CELL_WORK
! =========

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! WORKING MEMORY FOR THE CALCULATIONS IN ONE CELL
! IT IS PASSED BETWEEN ROUTINES AS AN ARGUMENT, SO THAT SEVERAL CELLS CAN BE
! CALCULATED AT THE SAME TIME WITHOUT OVERWRITING EACH OTHER

! CHANGE RECORD
! -------------
! 01-JAN-2027:  JL CREATED FROM DATA PREVIOUSLY IN COM_HAMISH

! *****************************************************************************

use data_types
use com_hamish, ONLY: npcfmx,nspcmx,ncmpmx,nfacmx,ngpfmx,ng3dmx,ncm2mx,zero

IMPLICIT NONE

TYPE cell_work_type

! CELL INDEX
  INTEGER :: icell

! POLYNOMIAL COEFFICIENTS
! THESE START AT ZERO BECAUSE 1D AND 2D RUNS READ SOME THAT ARE NEVER SET
  REAL(KIND=dp) :: pcoefy(0:npcfmx,nspcmx) = zero
  REAL(KIND=dp) :: pcoefu(0:npcfmx,ncmpmx) = zero
  REAL(KIND=dp) :: pcoefd(0:npcfmx) = zero,pcoefe(0:npcfmx) = zero
  REAL(KIND=dp) :: pcoeft(0:npcfmx) = zero,pcoefp(0:npcfmx) = zero

! POLYNOMIAL COEFFICIENTS FOR SECTORAL STENCILS
  REAL(KIND=dp) :: pcosfy(0:npcfmx,nspcmx,nfacmx) = zero
  REAL(KIND=dp) :: pcosfu(0:npcfmx,ncmpmx,nfacmx) = zero
  REAL(KIND=dp) :: pcosfd(0:npcfmx,nfacmx) = zero
  REAL(KIND=dp) :: pcosfe(0:npcfmx,nfacmx) = zero

! POLYNOMIAL COEFFICIENTS FOR DIFFUSIVE TERMS
  REAL(KIND=dp) :: pcodfy(0:npcfmx,nspcmx) = zero
  REAL(KIND=dp) :: pcodfu(0:npcfmx,ncmpmx) = zero
  REAL(KIND=dp) :: pcodfd(0:npcfmx) = zero,pcodfe(0:npcfmx) = zero
  REAL(KIND=dp) :: pcodft(0:npcfmx) = zero,pcodfp(0:npcfmx) = zero

! VALUES AT THE CELL CENTRE
  REAL(KIND=dp) :: yevalc(nspcmx)
  REAL(KIND=dp) :: uevalc(ncmpmx)
  REAL(KIND=dp) :: devalc

! VALUES AT THE VOLUME GAUSS POINTS
  REAL(KIND=dp) :: ygvals(nspcmx,ng3dmx)
  REAL(KIND=dp) :: ugvals(ncmpmx,ng3dmx)
  REAL(KIND=dp) :: dgvals(ng3dmx),tgvals(ng3dmx),pgvals(ng3dmx)
  REAL(KIND=dp) :: cpvals(ng3dmx),rgvals(ng3dmx)

! VALUES AND GRADIENTS AT THE FACE GAUSS POINTS
  REAL(KIND=dp) :: ygvalf(nspcmx,ngpfmx,nfacmx)
  REAL(KIND=dp) :: ygradf(nspcmx,ngpfmx,nfacmx)
  REAL(KIND=dp) :: ymvalf(nspcmx,ngpfmx,nfacmx)
  REAL(KIND=dp) :: ugvalf(ncmpmx,ngpfmx,nfacmx)
  REAL(KIND=dp) :: ugradf(ncmpmx,ngpfmx,nfacmx)
  REAL(KIND=dp) :: dgvalf(ngpfmx,nfacmx),dmvalf(ngpfmx,nfacmx)
  REAL(KIND=dp) :: tgvalf(ngpfmx,nfacmx),tgradf(ngpfmx,nfacmx)
  REAL(KIND=dp) :: tmvalf(ngpfmx,nfacmx)
  REAL(KIND=dp) :: pgvalf(ngpfmx,nfacmx),pgradf(ngpfmx,nfacmx)
  REAL(KIND=dp) :: pmvalf(ngpfmx,nfacmx)
  REAL(KIND=dp) :: egvalf(ngpfmx,nfacmx)
  REAL(KIND=dp) :: cpvalf(ngpfmx,nfacmx),rgvalf(ngpfmx,nfacmx)

! EXTRA FACE DATA FOR BOUNDARY CONDITIONS
  REAL(KIND=dp) :: cpsvlf(nspcmx,ngpfmx,nfacmx)
  REAL(KIND=dp) :: ygradb(nspcmx,ncmpmx,ngpfmx,nfacmx)
  REAL(KIND=dp) :: y2grdb(nspcmx,ngpfmx,nfacmx)
  REAL(KIND=dp) :: ugradb(ncmpmx,ncmpmx,ngpfmx,nfacmx)
  REAL(KIND=dp) :: u2grdb(ncm2mx,ngpfmx,nfacmx)
  REAL(KIND=dp) :: dgradb(ncmpmx,ngpfmx,nfacmx)
  REAL(KIND=dp) :: pgradb(ncmpmx,ngpfmx,nfacmx)
  REAL(KIND=dp) :: tgradb(ncmpmx,ngpfmx,nfacmx)
  REAL(KIND=dp) :: t2grdb(ngpfmx,nfacmx),p2grdb(ngpfmx,nfacmx)

END TYPE cell_work_type

END MODULE cell_work
