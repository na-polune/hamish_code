SUBROUTINE celrep

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CELREP
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 24-MAY-2009:  CREATED
! 17-FEB-2021:  RSC INCREASED ROBUSTNESS
! 06-MAR-2022:  RSC BUG FIX STENCIL AVERAGE
! 22-AUG-2024:  RSC UPDATE FIND EOF

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! REPORTS THE MESH CONNECTIVITY DATA

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETER
! =========
DOUBLE PRECISION :: celtol
PARAMETER(celtol = 1.0D-10)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: rsarcv(npromx)
DOUBLE PRECISION :: rstnsz,rstnav
DOUBLE PRECISION :: rsarlo,rsarhi
INTEGER :: nccrcv(npromx),nncrcv(npromx),nhcrcv(npromx)
INTEGER :: nslrcv(npromx),nshrcv(npromx)
INTEGER :: nefrcv(npromx)
INTEGER :: ncctot,ncltot,ncrtot,ncttot
INTEGER :: nccrlo,nccrhi,nncrlo,nncrhi,nhcrlo,nhcrhi
INTEGER :: nccplo,nccphi,nncplo,nncphi,nhcplo,nhcphi
INTEGER :: nslrlo,nshrhi
INTEGER :: nslplo,nshphi,nsaplo,nsaphi
INTEGER :: nstnlo,nstnhi,nstnsz
INTEGER :: nefrlo,nefrhi
INTEGER :: nefplo,nefphi
INTEGER :: jcell,jrncel,jproc,jprop1
CHARACTER (LEN=80) :: aline
CHARACTER (LEN=42) :: bline
CHARACTER (LEN=30) :: cline


! BEGIN
! =====

! =============================================================================

! GATHER CELL INFO
CALL p_gthi(ncell, 1,nccrcv,npromx)
CALL p_gthi(nrcell,1,nncrcv,npromx)

! GATHER CELL HW INFO
CALL p_gthi(ncelhw,1,nhcrcv,npromx)

! GATHER STENCIL INFO
nstnlo = nosstn(1)
nstnhi = nstnlo
! RSC BUG FIX STENCIL AVERAGE
rstnav = zero
DO jcell = 1, ncell
  nstnsz = nosstn(jcell)
  nstnlo = MIN(nstnlo,nstnsz)
  nstnhi = MAX(nstnhi,nstnsz)
  rstnsz = REAL(nstnsz)
  rstnav = rstnav + rstnsz
END DO
DO jrncel = 1, nrncel
  jcell = nrnloc(jrncel)
  nstnsz = nosstn(jcell)
  nstnlo = MIN(nstnlo,nstnsz)
  nstnhi = MAX(nstnhi,nstnsz)
  rstnsz = REAL(nstnsz)
  rstnav = rstnav + rstnsz
END DO
rstnav = rstnav/REAL(ncell+nrncel)
CALL p_gthi(nstnlo,1,nslrcv,npromx)
CALL p_gthi(nstnhi,1,nshrcv,npromx)
CALL p_gthr(rstnav,1,rsarcv,npromx)

! GATHER CELL FACE INFO
CALL p_gthi(iefhwm,1,nefrcv,npromx)

! =============================================================================

! LOWEST-RANKED PROCESSOR ONLY
IF(iproc == 0)THEN

! =============================================================================

! PROCESS CELL INFO
  nccrlo = nccrcv(1)
  nccrhi = nccrcv(1)
  nncrlo = nncrcv(1)
  nncrhi = nncrcv(1)
  nhcrlo = nhcrcv(1)
  nhcrhi = nhcrcv(1)
  nccplo = 1
  nccphi = 1
  nncplo = 1
  nncphi = 1
  nhcplo = 1
  nhcphi = 1
  DO jproc = 1, nproc
    IF(nccrcv(jproc) < nccrlo)THEN
      nccrlo = nccrcv(jproc)
      nccplo = jproc
    END IF
    IF(nccrcv(jproc) > nccrhi)THEN
      nccrhi = nccrcv(jproc)
      nccphi = jproc
    END IF
    IF(nncrcv(jproc) < nncrlo)THEN
      nncrlo = nncrcv(jproc)
      nncplo = jproc
    END IF
    IF(nncrcv(jproc) > nncrhi)THEN
      nncrhi = nncrcv(jproc)
      nncphi = jproc
    END IF
    IF(nhcrcv(jproc) < nhcrlo)THEN
      nhcrlo = nhcrcv(jproc)
      nhcplo = jproc
    END IF
    IF(nhcrcv(jproc) > nhcrhi)THEN
      nhcrhi = nhcrcv(jproc)
      nhcphi = jproc
    END IF
  END DO

! PROCESS STENCIL INFO
  nslrlo = nslrcv(1)
  nshrhi = nshrcv(1)
  rsarlo = rsarcv(1)
  rsarhi = rsarcv(1)
  nslplo = 1
  nshphi = 1
  nsaplo = 1
  nsaphi = 1
  DO jproc = 1, nproc
    IF(nslrcv(jproc) < nslrlo)THEN
      nslrlo = nslrcv(jproc)
      nslplo = jproc
    END IF
    IF(nshrcv(jproc) > nshrhi)THEN
      nshrhi = nshrcv(jproc)
      nshphi = jproc
    END IF
    IF(rsarcv(jproc) < rsarlo)THEN
      rsarlo = rsarcv(jproc)
      nsaplo = jproc
    END IF
    IF(rsarcv(jproc) > rsarhi)THEN
      rsarhi = rsarcv(jproc)
      nsaphi = jproc
    END IF
  END DO

! PROCESS CELL FACE INFO
  nefrlo = nefrcv(1)
  nefrhi = nefrcv(1)
  nefplo = 1
  nefphi = 1
  DO jproc = 1, nproc
    IF(nefrcv(jproc) < nefrlo)THEN
      nefrlo = nefrcv(jproc)
      nefplo = jproc
    END IF
    IF(nefrcv(jproc) > nefrhi)THEN
      nefrhi = nefrcv(jproc)
      nefphi = jproc
    END IF
  END DO

! =============================================================================

! OPEN THE REPORT FILE
  OPEN(UNIT=ncrept,FILE=fnrept,STATUS='OLD',FORM='FORMATTED')

! FIND EOF
  DO
    READ(ncrept,9000,END=1000)
  END DO
  1000 BACKSPACE(ncrept)

! =============================================================================

! REPORT THE MESH CONNECTIVITY DATA
  WRITE(ncrept,*)
  WRITE(ncrept,*)'Mesh connectivity report'
  WRITE(ncrept,*)'------------------------'
  WRITE(ncrept,*)

! REPORT THE CELL SUMMARY DATA
  bline = ' Proc ID     Cells: interior        remote'
  cline = '            total'
  aline = bline//cline
  WRITE(ncrept,'(A)')aline
  ncctot = 0
  ncrtot = 0
  ncttot = 0
  DO jprop1 = 1,nproc
    ncltot = nccrcv(jprop1) + nncrcv(jprop1)
    WRITE(ncrept,9100)jprop1-1,nccrcv(jprop1),nncrcv(jprop1),ncltot
    ncctot = ncctot + nccrcv(jprop1)
    ncrtot = ncrtot + nncrcv(jprop1)
    ncttot = ncttot + ncltot
  END DO
  WRITE(ncrept,9110)
  WRITE(ncrept,9120)ncctot,ncrtot,ncttot
  WRITE(ncrept,*)

! =============================================================================

! REPORT THE MESH CONNECTIVITY DATA
  WRITE(ncrept,9200)nccrlo,nccplo
  WRITE(ncrept,9210)nccrhi,nccphi
  WRITE(ncrept,9220)nncrlo,nncplo
  WRITE(ncrept,9230)nncrhi,nncphi
  WRITE(ncrept,9240)nhcrlo,nhcplo
  WRITE(ncrept,9250)nhcrhi,nhcphi
  WRITE(ncrept,*)

! STENCIL REPORT
  WRITE(ncrept,9300)nslrlo,nslplo
  WRITE(ncrept,9310)nshrhi,nshphi
  WRITE(ncrept,9320)rsarlo,nsaplo
  WRITE(ncrept,9330)rsarhi,nsaphi
  WRITE(ncrept,*)

! CELL FACE REPORT
  WRITE(ncrept,9400)nefrlo,nefplo
  WRITE(ncrept,9410)nefrhi,nefphi
  WRITE(ncrept,*)

! =============================================================================

  WRITE(ncrept,*)
  WRITE(ncrept,*)'End of mesh connectivity report'
  WRITE(ncrept,*)'-------------------------------'
  WRITE(ncrept,*)

  WRITE(ncrept,9900)cldash
  WRITE(ncrept,*)

! =============================================================================

! CLOSE THE REPORT FILE
  CLOSE(ncrept)

! =============================================================================

END IF
! LOWEST-RANKED PROCESSOR ONLY

! =============================================================================


RETURN
9000  FORMAT(a)

9100  FORMAT(i7,9X,i12,2X,i12,5X,i12)
9110  FORMAT(18X,'----------',4X,'----------',7X,'----------')
9120  FORMAT("      Totals:",3X,i12,2X,i12,5X,i12)

9200  FORMAT(' Min no of interior cells',i10,'  on proc',i10)
9210  FORMAT(' Max no of interior cells',i10,'  on proc',i10)
9220  FORMAT(' Min no of remote cells  ',i10,'  on proc',i10)
9230  FORMAT(' Max no of remote cells  ',i10,'  on proc',i10)
9240  FORMAT(' Min total no of cells   ',i10,'  on proc',i10)
9250  FORMAT(' Max total no of cells   ',i10,'  on proc',i10)

9300  FORMAT(' Min stencil size   ',i10,'  on proc', i10)
9310  FORMAT(' Max stencil size   ',i10,'  on proc', i10)
9320  FORMAT(' Min av stencil size',f10.2,'  on proc', i10)
9330  FORMAT(' Max av stencil size',f10.2,'  on proc', i10)

9400  FORMAT(' Min number of cell faces        ',i10,'  on proc', i10)
9410  FORMAT(' Max number of cell faces        ',i10,'  on proc', i10)

9900  FORMAT(a79)

END SUBROUTINE celrep
