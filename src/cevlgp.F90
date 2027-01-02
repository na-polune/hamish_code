SUBROUTINE cevlgp(wk,ifcode)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-21  Time: 15:10:44

! *****************************************************************************

! CEVLGP
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 11-AUG-2014:  CREATED
! 11-JUN-2020:  RSC MODIFIED FOR NSCBC INFLOW
! 31-JUL-2020:  RSC MODIFIED FOR MIXTURE AVERAGED TRANSPORT
! 24-FEB-2021:  RSC MODIFIED FOR NSCBC DIFFUSION TERMS
! 01-JAN-2027:  JL SKIP FACES NORMAL TO INACTIVE DIRECTIONS
! 01-JAN-2027:  JL WORKING MEMORY PASSED AS AN ARGUMENT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! POLYNOMIAL RECONSTRUCTION IN EACH CELL
! EVALUATES THE POLYNOMIAL AT ALL GAUSS POINTS

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
use cell_work
! -----------------------------------------------------------------------------


! ARGUMENT
! ========
TYPE(cell_work_type), INTENT(INOUT) :: wk
INTEGER, INTENT(IN) :: ifcode(nfacmx)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: ydvalb(nspcmx,ncmpmx)
DOUBLE PRECISION :: ydvalc(nspcmx,ncmpmx)
DOUBLE PRECISION :: y2valb(nspcmx,ncmpmx)
DOUBLE PRECISION :: yeval(nspcmx),ydval(nspcmx)
DOUBLE PRECISION :: heval(nspcmx),cpsval(nspcmx)
DOUBLE PRECISION :: u2valb(ncmpmx,ncmpmx,ncmpmx)
DOUBLE PRECISION :: udval(ncmpmx,ncmpmx)
DOUBLE PRECISION :: udvalc(ncmpmx,ncmpmx)
DOUBLE PRECISION :: d2valb(ncmpmx,ncmpmx)
DOUBLE PRECISION :: e2valb(ncmpmx),t2valb(ncmpmx),p2valb(ncmpmx)
DOUBLE PRECISION :: ueval(ncmpmx)
DOUBLE PRECISION :: ddval(ncmpmx),pdvalb(ncmpmx)
DOUBLE PRECISION :: edvalb(ncmpmx),tdvalb(ncmpmx)
DOUBLE PRECISION :: deval,eeval,teval,peval
DOUBLE PRECISION :: edval,tdval,pdval
DOUBLE PRECISION :: cpeval,cveval,rceval
DOUBLE PRECISION :: vistnl,vist1l,vist2l,divucf
DOUBLE PRECISION :: xloc,yloc,zloc
DOUBLE PRECISION :: ocsize,o2size
INTEGER :: ilevl,idirn
INTEGER :: idrp1,idrp2
INTEGER :: jgpvol,jgpfac,jgpind
INTEGER :: jface,jfsub,jspec,jcomp,kcomp


! BEGIN
! =====

ASSOCIATE(icell => wk%icell, yevalc => wk%yevalc, uevalc => wk%uevalc,  &
          devalc => wk%devalc, ygvals => wk%ygvals, ugvals => wk%ugvals,  &
          dgvals => wk%dgvals, tgvals => wk%tgvals, pgvals => wk%pgvals,  &
          cpvals => wk%cpvals, rgvals => wk%rgvals, ygvalf => wk%ygvalf,  &
          ygradf => wk%ygradf, ymvalf => wk%ymvalf, ugvalf => wk%ugvalf,  &
          ugradf => wk%ugradf, dgvalf => wk%dgvalf, dmvalf => wk%dmvalf,  &
          tgvalf => wk%tgvalf, tgradf => wk%tgradf, tmvalf => wk%tmvalf,  &
          pgvalf => wk%pgvalf, pgradf => wk%pgradf, pmvalf => wk%pmvalf,  &
          egvalf => wk%egvalf, cpvalf => wk%cpvalf, rgvalf => wk%rgvalf,  &
          cpsvlf => wk%cpsvlf, ygradb => wk%ygradb, y2grdb => wk%y2grdb,  &
          ugradb => wk%ugradb, u2grdb => wk%u2grdb, dgradb => wk%dgradb,  &
          pgradb => wk%pgradb, tgradb => wk%tgradb, t2grdb => wk%t2grdb,  &
          p2grdb => wk%p2grdb)

! =============================================================================

! LEVEL AND RECIPROCAL SIZE OF LOCAL CELL
ilevl = nlevel(icell)
ocsize = ovsize(ilevl)

! =============================================================================

! CELL CENTRE VALUES
xloc = zero
yloc = zero
zloc = zero

! EVALUATE THE POLYNOMIAL
CALL cevall(wk,xloc,yloc,zloc,deval,ueval,eeval,yeval)

! TEMPERATURE AND PRIMITIVE VARIABLES
CALL temper(icell,deval,ueval,eeval,yeval,teval)

! MIXTURE SPECIFIC HEAT CP AND MIXTURE GAS CONSTANT
CALL cpmval(teval,yeval,cpeval,rceval)

! PRESSURE
peval = deval*rceval*teval - prefer

! STORE THE VARIABLES
devalc = deval
uevalc(1) = ueval(1)
uevalc(2) = ueval(2)
uevalc(3) = ueval(3)
trun(icell) = teval
prun(icell) = peval
DO jspec = 1, nspec
  yevalc(jspec) = yeval(jspec)
END DO

! =============================================================================

! EVALUATE THE POLYNOMIAL AT THE GAUSS POINTS
! ===========================================

! RUN THROUGH THE GAUSS POINTS FOR VOLUME INTEGRATION
DO jgpvol = 1, ngpvol

! LOCATION OF GAUSS POINT
  xloc = gausvx(jgpvol)
  yloc = gausvy(jgpvol)
  zloc = gausvz(jgpvol)

! EVALUATE THE POLYNOMIAL
  CALL cevall(wk,xloc,yloc,zloc,deval,ueval,eeval,yeval)

! TEMPERATURE AND PRIMITIVE VARIABLES
  CALL temper(icell,deval,ueval,eeval,yeval,teval)

! MIXTURE SPECIFIC HEAT CP AND MIXTURE GAS CONSTANT
  CALL cpmval(teval,yeval,cpeval,rceval)

! PRESSURE
  peval = deval*rceval*teval - prefer

! STORE THE VARIABLES
  dgvals(jgpvol) = deval
  ugvals(1,jgpvol) = ueval(1)
  ugvals(2,jgpvol) = ueval(2)
  ugvals(3,jgpvol) = ueval(3)
  tgvals(jgpvol) = teval
  pgvals(jgpvol) = peval
  DO jspec = 1, nspec
    ygvals(jspec,jgpvol) = yeval(jspec)
  END DO
  cpvals(jgpvol) = cpeval
  rgvals(jgpvol) = rceval

END DO

! -----------------------------------------------------------------------------

! RUN THROUGH ALL FACES
DO jface = 1, nface

! NO FLUXES ARE NEEDED FOR CLEAN FACES NORMAL TO INACTIVE DIRECTIONS
  IF(jface > 2*ndims .AND. ifcode(jface) == nclean)CYCLE

! -----------------------------------------------------------------------------

! DIRECTION INDEX
  idirn = mdirn(jface)

! -----------------------------------------------------------------------------

  IF(ifcode(jface) == nclean)THEN

!   ---------------------------------------------------------------------------

!   RUN THROUGH THE GAUSS POINTS FOR FACE INTEGRATION
    DO jgpfac = 1, ngpfac

!     LOCATION OF GAUSS POINT
      xloc = gausfx(jgpfac,jface)
      yloc = gausfy(jgpfac,jface)
      zloc = gausfz(jgpfac,jface)

!     CELL FACE VALUES

!     EVALUATE THE POLYNOMIAL
      CALL cevall(wk,xloc,yloc,zloc,deval,ueval,eeval,yeval)

!     TEMPERATURE AND PRIMITIVE VARIABLES
      CALL temper(icell,deval,ueval,eeval,yeval,teval)

!     MIXTURE SPECIFIC HEAT CP AND MIXTURE GAS CONSTANT
      CALL cpmval(teval,yeval,cpeval,rceval)
      cveval = cpeval - rceval

!     PRESSURE
      peval = deval*rceval*teval - prefer

!     STORE THE VARIABLES
      dgvalf(jgpfac,jface) = deval
      ugvalf(1,jgpfac,jface) = ueval(1)
      ugvalf(2,jgpfac,jface) = ueval(2)
      ugvalf(3,jgpfac,jface) = ueval(3)
      egvalf(jgpfac,jface) = eeval
      tgvalf(jgpfac,jface) = teval
      pgvalf(jgpfac,jface) = peval
      DO jspec = 1, nspec
        ygvalf(jspec,jgpfac,jface) = yeval(jspec)
      END DO
      cpvalf(jgpfac,jface) = cpeval
      rgvalf(jgpfac,jface) = rceval

!     CELL FACE VALUES FOR MOLECULAR TRANSPORT
      dmvalf(jgpfac,jface) = deval
      tmvalf(jgpfac,jface) = teval
      pmvalf(jgpfac,jface) = peval
      DO jspec = 1, nspec
        ymvalf(jspec,jgpfac,jface) = yeval(jspec)
      END DO

!     CELL FACE DERIVATIVES

!     EVALUATE THE POLYNOMIAL
      IF(idirn == 1) CALL cdvalx(wk,xloc,yloc,zloc,ddval,udval,edval,ydval)
      IF(idirn == 2) CALL cdvaly(wk,xloc,yloc,zloc,ddval,udval,edval,ydval)
      IF(idirn == 3) CALL cdvalz(wk,xloc,yloc,zloc,ddval,udval,edval,ydval)

!     DERIVATIVES OF PRIMITIVE VARIABLES
      CALL cdprim(deval,eeval,ueval,teval,yeval,cveval,rceval,  &
                  ddval,edval,udval,tdval,pdval,ydval,idirn)

!     VISCOUS STRESS TENSOR
      idrp1 = mnvist(1,idirn)
      idrp2 = mnvist(2,idirn)
      divucf = udval(1,1) + udval(2,2) + udval(3,3)
      vistnl = two*udval(idirn,idirn) - tthd*divucf
      vist1l = udval(idrp1,idirn) + udval(idirn,idrp1)
      vist2l = udval(idrp2,idirn) + udval(idirn,idrp2)
      ugradf(1,jgpfac,jface) = vistnl*ocsize
      ugradf(2,jgpfac,jface) = vist1l*ocsize
      ugradf(3,jgpfac,jface) = vist2l*ocsize

!     DIFFUSIVE TERMS
      tgradf(jgpfac,jface) = tdval*ocsize
      pgradf(jgpfac,jface) = pdval*ocsize
      DO jspec = 1, nspec
        ygradf(jspec,jgpfac,jface) = ydval(jspec)*ocsize
      END DO

    END DO
!   END OF RUN THROUGH THE GAUSS POINTS FOR FACE INTEGRATION

!   ---------------------------------------------------------------------------

  ELSE IF(ifcode(jface) == n2htoh)THEN

!   ---------------------------------------------------------------------------

!   GAUSS POINT INDEXING
    jgpind = 0

!   RUN THROUGH ALL SUBFACES
    DO jfsub = 1,nfsub

!     RUN THROUGH THE GAUSS POINTS FOR FACE INTEGRATION
      DO jgpfac = 1, ngpfac

!       LOCATION OF GAUSS POINT
        xloc = half*gausfx(jgpfac,jface) + subfax(jfsub,jface)
        yloc = half*gausfy(jgpfac,jface) + subfay(jfsub,jface)
        zloc = half*gausfz(jgpfac,jface) + subfaz(jfsub,jface)

!       CELL FACE VALUES

!       EVALUATE THE POLYNOMIAL
        CALL cevall(wk,xloc,yloc,zloc,deval,ueval,eeval,yeval)

!       TEMPERATURE AND PRIMITIVE VARIABLES
        CALL temper(icell,deval,ueval,eeval,yeval,teval)

!       MIXTURE SPECIFIC HEAT CP AND MIXTURE GAS CONSTANT
        CALL cpmval(teval,yeval,cpeval,rceval)
        cveval = cpeval - rceval

!       PRESSURE
        peval = deval*rceval*teval - prefer

!       STORE THE VARIABLES
        jgpind = jgpind + 1
        dgvalf(jgpind,jface) = deval
        ugvalf(1,jgpind,jface) = ueval(1)
        ugvalf(2,jgpind,jface) = ueval(2)
        ugvalf(3,jgpind,jface) = ueval(3)
        egvalf(jgpind,jface) = eeval
        tgvalf(jgpind,jface) = teval
        pgvalf(jgpind,jface) = peval
        DO jspec = 1, nspec
          ygvalf(jspec,jgpind,jface) = yeval(jspec)
        END DO
        cpvalf(jgpind,jface) = cpeval
        rgvalf(jgpind,jface) = rceval

!       CELL FACE VALUES FOR MOLECULAR TRANSPORT
        dmvalf(jgpind,jface) = deval
        tmvalf(jgpind,jface) = teval
        pmvalf(jgpind,jface) = peval
        DO jspec = 1, nspec
          ymvalf(jspec,jgpind,jface) = yeval(jspec)
        END DO

!       CELL FACE DERIVATIVES

!       EVALUATE THE POLYNOMIAL
        IF(idirn == 1) CALL cdvalx(wk,xloc,yloc,zloc,ddval,udval,edval,ydval)
        IF(idirn == 2) CALL cdvaly(wk,xloc,yloc,zloc,ddval,udval,edval,ydval)
        IF(idirn == 3) CALL cdvalz(wk,xloc,yloc,zloc,ddval,udval,edval,ydval)

!       DERIVATIVES OF PRIMITIVE VARIABLES
        CALL cdprim(deval,eeval,ueval,teval,yeval,cveval,rceval,  &
                    ddval,edval,udval,tdval,pdval,ydval,idirn)

!       VISCOUS STRESS TENSOR
        idrp1 = mnvist(1,idirn)
        idrp2 = mnvist(2,idirn)
        divucf = udval(1,1) + udval(2,2) + udval(3,3)
        vistnl = two*udval(idirn,idirn) - tthd*divucf
        vist1l = udval(idrp1,idirn) + udval(idirn,idrp1)
        vist2l = udval(idrp2,idirn) + udval(idirn,idrp2)
        ugradf(1,jgpind,jface) = vistnl*ocsize
        ugradf(2,jgpind,jface) = vist1l*ocsize
        ugradf(3,jgpind,jface) = vist2l*ocsize

!       DIFFUSIVE TERMS
        tgradf(jgpind,jface) = tdval*ocsize
        pgradf(jgpfac,jface) = pdval*ocsize
        DO jspec = 1, nspec
          ygradf(jspec,jgpind,jface) = ydval(jspec)*ocsize
        END DO

      END DO
!     END OF RUN THROUGH THE GAUSS POINTS FOR FACE INTEGRATION

    END DO
!   END OF RUN THROUGH ALL SUBFACES

!   ---------------------------------------------------------------------------

  ELSE IF(ifcode(jface) >= nhto2h)THEN

!   ---------------------------------------------------------------------------

!   RUN THROUGH THE GAUSS POINTS FOR FACE INTEGRATION
    DO jgpfac = 1, ngpfac

!     LOCATION OF GAUSS POINT
      xloc = gausfx(jgpfac,jface)
      yloc = gausfy(jgpfac,jface)
      zloc = gausfz(jgpfac,jface)

!     CELL FACE VALUES

!     EVALUATE THE POLYNOMIAL
      CALL cevall(wk,xloc,yloc,zloc,deval,ueval,eeval,yeval)

!     TEMPERATURE AND PRIMITIVE VARIABLES
      CALL temper(icell,deval,ueval,eeval,yeval,teval)

!     MIXTURE SPECIFIC HEAT CP AND MIXTURE GAS CONSTANT
      CALL cpmval(teval,yeval,cpeval,rceval)
      cveval = cpeval - rceval

!     PRESSURE
      peval = deval*rceval*teval - prefer

!     STORE THE VARIABLES
      dgvalf(jgpfac,jface) = deval
      ugvalf(1,jgpfac,jface) = ueval(1)
      ugvalf(2,jgpfac,jface) = ueval(2)
      ugvalf(3,jgpfac,jface) = ueval(3)
      egvalf(jgpfac,jface) = eeval
      tgvalf(jgpfac,jface) = teval
      pgvalf(jgpfac,jface) = peval
      DO jspec = 1, nspec
        ygvalf(jspec,jgpfac,jface) = yeval(jspec)
      END DO
      cpvalf(jgpfac,jface) = cpeval
      rgvalf(jgpfac,jface) = rceval

!     CELL FACE VALUES FOR MOLECULAR TRANSPORT
      dmvalf(jgpfac,jface) = deval
      tmvalf(jgpfac,jface) = teval
      pmvalf(jgpfac,jface) = peval
      DO jspec = 1, nspec
        ymvalf(jspec,jgpfac,jface) = yeval(jspec)
      END DO

!     CELL FACE DERIVATIVES

!     EVALUATE THE POLYNOMIAL
      IF(idirn == 1) CALL cdvalx(wk,xloc,yloc,zloc,ddval,udval,edval,ydval)
      IF(idirn == 2) CALL cdvaly(wk,xloc,yloc,zloc,ddval,udval,edval,ydval)
      IF(idirn == 3) CALL cdvalz(wk,xloc,yloc,zloc,ddval,udval,edval,ydval)

!     DERIVATIVES OF PRIMITIVE VARIABLES
      CALL cdprim(deval,eeval,ueval,teval,yeval,cveval,rceval,  &
                  ddval,edval,udval,tdval,pdval,ydval,idirn)

!     VISCOUS STRESS TENSOR
      idrp1 = mnvist(1,idirn)
      idrp2 = mnvist(2,idirn)
      divucf = udval(1,1) + udval(2,2) + udval(3,3)
      vistnl = two*udval(idirn,idirn) - tthd*divucf
      vist1l = udval(idrp1,idirn) + udval(idirn,idrp1)
      vist2l = udval(idrp2,idirn) + udval(idirn,idrp2)
      ugradf(1,jgpfac,jface) = vistnl*ocsize
      ugradf(2,jgpfac,jface) = vist1l*ocsize
      ugradf(3,jgpfac,jface) = vist2l*ocsize

!     DIFFUSIVE TERMS
      tgradf(jgpfac,jface) = tdval*ocsize
      pgradf(jgpfac,jface) = pdval*ocsize
      DO jspec = 1, nspec
        ygradf(jspec,jgpfac,jface) = ydval(jspec)*ocsize
      END DO

    END DO
!   END OF RUN THROUGH THE GAUSS POINTS FOR FACE INTEGRATION

!   ---------------------------------------------------------------------------

  ELSE IF(ifcode(jface) >= nbcond)THEN

!   ---------------------------------------------------------------------------

!   RUN THROUGH THE GAUSS POINTS FOR FACE INTEGRATION
    DO jgpfac = 1, ngpfac

!     LOCATION OF GAUSS POINT
      xloc = gausfx(jgpfac,jface)
      yloc = gausfy(jgpfac,jface)
      zloc = gausfz(jgpfac,jface)

!     CELL FACE VALUES

!     EVALUATE THE POLYNOMIAL
      CALL cevall(wk,xloc,yloc,zloc,deval,ueval,eeval,yeval)

!     TEMPERATURE AND PRIMITIVE VARIABLES
      CALL temper(icell,deval,ueval,eeval,yeval,teval)

!     RSC MODIFIED FOR NSCBC DIFFUSION TERMS
!     SPECIES AND MIXTURE SPECIFIC HEAT CP AND MIXTURE GAS CONSTANT
      CALL cpaval(teval,yeval,cpsval,cpeval,rceval)
      cveval = cpeval - rceval

!     RSC MODIFIED FOR NSCBC DIFFUSION TERMS
!     SPECIES ENTHALPIES
      CALL enthpy(deval,teval,heval)

!     PRESSURE
      peval = deval*rceval*teval - prefer

!     RSC MODIFIED FOR NSCBC DIFFUSION TERMS
!     STORE THE VARIABLES
      dgvalf(jgpfac,jface) = deval
      ugvalf(1,jgpfac,jface) = ueval(1)
      ugvalf(2,jgpfac,jface) = ueval(2)
      ugvalf(3,jgpfac,jface) = ueval(3)
      egvalf(jgpfac,jface) = eeval
      tgvalf(jgpfac,jface) = teval
      pgvalf(jgpfac,jface) = peval
      DO jspec = 1, nspec
        ygvalf(jspec,jgpfac,jface) = yeval(jspec)
        cpsvlf(jspec,jgpfac,jface) = cpsval(jspec)
      END DO
      cpvalf(jgpfac,jface) = cpeval
      rgvalf(jgpfac,jface) = rceval

!     CELL FACE VALUES FOR MOLECULAR TRANSPORT
      dmvalf(jgpfac,jface) = deval
      tmvalf(jgpfac,jface) = teval
      pmvalf(jgpfac,jface) = peval
      DO jspec = 1, nspec
        ymvalf(jspec,jgpfac,jface) = yeval(jspec)
      END DO

!     CELL FACE DERIVATIVES

!     EVALUATE THE POLYNOMIAL
      CALL cdvalc(wk,xloc,yloc,zloc,ddval,udval,edvalb,ydvalb)

!     RSC MODIFIED FOR NSCBC DIFFUSION TERMS
!     SAVE THE DERIVATIVES OF THE CONSERVED VARIABLES
      DO kcomp = 1, ncomp
        DO jcomp = 1, ncomp
          udvalc(jcomp,kcomp) = udval(jcomp,kcomp)
        END DO
      END DO
      DO kcomp = 1, ncomp
        DO jspec = 1, nspec
          ydvalc(jspec,kcomp) = ydvalb(jspec,kcomp)
        END DO
      END DO

!     RSC MODIFIED FOR NSCBC DIFFUSION TERMS
!     DERIVATIVES OF PRIMITIVE VARIABLES
      CALL cdprmc(deval,eeval,ueval,teval,yeval, cveval,rceval,heval,  &
                  ddval,edvalb,udval,tdvalb,pdvalb,ydvalb)

!     DERIVATIVES FOR NSCBC
      DO kcomp = 1, ncmpmx
        dgradb(kcomp,jgpfac,jface) = ddval(kcomp)*ocsize
        pgradb(kcomp,jgpfac,jface) = pdvalb(kcomp)*ocsize
        tgradb(kcomp,jgpfac,jface) = tdvalb(kcomp)*ocsize
        DO jcomp = 1, ncmpmx
          ugradb(jcomp,kcomp,jgpfac,jface) = udval(jcomp,kcomp)*ocsize
        END DO
        DO jspec = 1, nspec
          ygradb(jspec,kcomp,jgpfac,jface) = ydvalb(jspec,kcomp)*ocsize
        END DO
      END DO

!     VISCOUS STRESS TENSOR
      idrp1 = mnvist(1,idirn)
      idrp2 = mnvist(2,idirn)
      divucf = udval(1,1) + udval(2,2) + udval(3,3)
      vistnl = two*udval(idirn,idirn) - tthd*divucf
      vist1l = udval(idrp1,idirn) + udval(idirn,idrp1)
      vist2l = udval(idrp2,idirn) + udval(idirn,idrp2)
      ugradf(1,jgpfac,jface) = vistnl*ocsize
      ugradf(2,jgpfac,jface) = vist1l*ocsize
      ugradf(3,jgpfac,jface) = vist2l*ocsize

!     DIFFUSIVE TERMS
      tgradf(jgpfac,jface) = tdvalb(idirn)*ocsize
      pgradf(jgpfac,jface) = pdvalb(idirn)*ocsize
      DO jspec = 1, nspec
        ygradf(jspec,jgpfac,jface) = ydvalb(jspec,idirn)*ocsize
      END DO

!     RSC MODIFIED FOR NSCBC DIFFUSION TERMS
      IF(fldiff(jface))THEN

!       CELL FACE SECOND DERIVATIVES

!       EVALUATE THE POLYNOMIAL
        CALL c2valc(wk,xloc,yloc,zloc,d2valb,u2valb,e2valb,y2valb)

!       SECOND DERIVATIVES OF PRIMITIVE VARIABLES
        CALL c2prmc(deval,ueval,teval,yeval,ddval,udval,tdvalb,ydvalb,  &
                    udvalc,ydvalc,  &
                    cveval,rceval,heval,  &
                    d2valb,u2valb,e2valb,y2valb,t2valb,p2valb)

!       SECOND DERIVATIVES FOR NSCBC
        o2size = ocsize*ocsize
        u2grdb(1,jgpfac,jface) = u2valb(idirn,idirn,idirn)*o2size
        u2grdb(2,jgpfac,jface) = u2valb(idirn,idrp1,idrp1)*o2size
        u2grdb(3,jgpfac,jface) = u2valb(idirn,idrp2,idrp2)*o2size
        u2grdb(4,jgpfac,jface) = u2valb(idrp1,idirn,idrp1)*o2size
        u2grdb(5,jgpfac,jface) = u2valb(idrp2,idirn,idrp2)*o2size

        t2grdb(jgpfac,jface) = (t2valb(1) + t2valb(2) + t2valb(3))*o2size

        p2grdb(jgpfac,jface) = (p2valb(1) + p2valb(2) + p2valb(3))*o2size

        DO jspec = 1, nspec
          y2grdb(jspec,jgpfac,jface)  &
       = (ydvalb(jspec,1) + ydvalb(jspec,2) + ydvalb(jspec,3))*o2size
        END DO

      END IF
!     NSCBC DIFFUSION TERMS

    END DO
!   END OF RUN THROUGH THE GAUSS POINTS FOR FACE INTEGRATION

!   ---------------------------------------------------------------------------

  ELSE

!   ---------------------------------------------------------------------------

!   ERROR CONDITION - invalid cell face code
    CALL erhand('CEVLGP','invalid cell face code.',4)

!   ---------------------------------------------------------------------------

  END IF

! -----------------------------------------------------------------------------

END DO
! END OF RUN THROUGH ALL FACES

! =============================================================================


END ASSOCIATE

RETURN
END SUBROUTINE cevlgp
