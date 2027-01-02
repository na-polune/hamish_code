SUBROUTINE crelim(wk)

! *****************************************************************************

! CRELIM
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 31-MAR-2025:  CREATED
! 01-JAN-2027:  JL WORKING MEMORY PASSED AS AN ARGUMENT

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! POLYNOMIAL RECONSTRUCTION IN EACH CELL
! RENO+ IMPLEMENTATION
! BARTH-JESPERSEN-VENKATAKRISHNAN GRADIENT LIMITER

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
use cell_work
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
DOUBLE PRECISION :: dfltol,ufltol,efltol,yfltol
PARAMETER(dfltol=1.0D-20, ufltol=1.0D-20, efltol=1.0D-20, yfltol=1.0D-20)
DOUBLE PRECISION :: depskc,uepskc,eepskc,yepskc
PARAMETER(depskc=1.0D0, uepskc=1.0D0, eepskc=1.0D0, yepskc=1.0D0)
DOUBLE PRECISION :: smftol
PARAMETER(smftol=1.0D-10)
DOUBLE PRECISION :: epskkk
PARAMETER(epskkk=1.0D0)


! ARGUMENT
! ========
TYPE(cell_work_type), INTENT(INOUT) :: wk


! LOCAL DATA
! ==========
DOUBLE PRECISION :: psiy(nspcmx,ncmpmx)
DOUBLE PRECISION :: psiu(ncmpmx,ncmpmx)
DOUBLE PRECISION :: psid(ncmpmx),psie(ncmpmx)
DOUBLE PRECISION :: dfcent,ufcent,efcent,yfcent
DOUBLE PRECISION :: dfgrad,ufgrad,efgrad,yfgrad
DOUBLE PRECISION :: dfnext,ufnext,efnext,yfnext
DOUBLE PRECISION :: ddelta,udelta,edelta,ydelta
DOUBLE PRECISION :: smdtol,smutol,smetol,smytol
DOUBLE PRECISION :: argmnt,epsqrd
!DOUBLE PRECISION :: fornow
INTEGER :: inext(4)
INTEGER :: iscode,ifcode,idirn,jnext,nnext,jkpoly
INTEGER :: ilevel
INTEGER :: iface,jface
INTEGER :: jcomp,jspec


! BEGIN
! =====

ASSOCIATE(icell => wk%icell, pcoefy => wk%pcoefy, pcoefu => wk%pcoefu,  &
          pcoefd => wk%pcoefd, pcoefe => wk%pcoefe)

! =============================================================================

! INITIALISE THE LIMITERS
psid = one
psiu = one
psie = one
psiy = one

! INITIALISE THE LIMITER CONSTANTS
smdtol = smftol*drin
smutol = smftol*3.4D2
smetol = smftol*ABS(erin)
smytol = smftol
ilevel = nlevel(icell)
ddelta = depskc*hcsize(ilevel)
udelta = uepskc*hcsize(ilevel)
edelta = eepskc*hcsize(ilevel)
ydelta = yepskc*hcsize(ilevel)
epsqrd = hcsize(ilevel)
epsqrd = epskkk*epsqrd*epsqrd*epsqrd

! =============================================================================

! RUN THROUGH THE FACES
! ---------------------
iscode = nscode(icell)
DO iface = 1, nface

! FACE PARAMETERS
  idirn = mdirn(iface)

! FIND THE NEIGHBOURS
  inext(1) = nxdoor(iface,icell)
  nnext = 1
  ifcode = MOD(iscode,nsbase)
  iscode = iscode/nsbase
  IF(ifcode == n2htoh)THEN
    jface = mcface(1,1,iface)
    inext(2) = nxdoor(jface,inext(1))
    jface = mcface(2,1,iface)
    inext(3) = nxdoor(jface,inext(1))
    jface = mcface(2,2,iface)
    inext(4) = nxdoor(jface,inext(2))
    nnext = 4
  END IF
  
! DENSITY
  dfcent = dsor(icell)
  dfnext = ABS(dsor(inext(1)) - dfcent)
  DO jnext = 2, nnext
    dfnext = dfnext + ABS(dsor(inext(jnext))-dfcent)
!    dfnext = MIN(dfnext,ABS(dsor(inext(jnext))-dfcent))
  END DO
  dfnext = dfnext/REAL(nnext)
  dfgrad = ABS(half*pcoefd(nkpmap(idirn)))
  dfnext = dfnext*dfnext/(dfnext + smdtol)
  dfgrad = dfgrad*dfgrad/(dfgrad + smdtol)
  argmnt = dfnext/(dfgrad + dfltol)
  argmnt = MIN(argmnt,one)
!  fornow = argmnt*(argmnt + one)
!  argmnt = (fornow + argmnt + epsqrd)/(fornow + two + epsqrd)
  psid(idirn) = MIN(psid(idirn),argmnt)

! VELOCITY
  DO jcomp = 1, ncomp
    ufcent = usor(jcomp,icell)
    ufnext = ABS(usor(jcomp,inext(1)) - ufcent)
    DO jnext = 2, nnext
      ufnext = ufnext + ABS(usor(jcomp,inext(jnext))-ufcent)
!      ufnext = MIN(ufnext,ABS(usor(jcomp,inext(jnext))-ufcent))
    END DO
    ufnext = ufnext/REAL(nnext)
    ufgrad = ABS(half*pcoefu(nkpmap(idirn),jcomp))
    ufnext = ufnext*ufnext/(ufnext + smutol)
    ufgrad = ufgrad*ufgrad/(ufgrad + smutol)
    argmnt = ufnext/(ufgrad + ufltol)
    argmnt = MIN(argmnt,one)
!    fornow = argmnt*(argmnt + one)
!    argmnt = (fornow + argmnt + epsqrd)/(fornow + two + epsqrd)
    psiu(jcomp,idirn) = MIN(psiu(jcomp,idirn),argmnt)

  END DO

! INTERNAL ENERGY
  efcent = esor(icell)
  efnext = ABS(esor(inext(1)) - efcent)
  DO jnext = 2, nnext
    efnext = efnext + ABS(esor(inext(jnext))-efcent)
!    efnext = MIN(efnext,ABS(esor(inext(jnext))-efcent))
  END DO
  efnext = efnext/REAL(nnext)
  efgrad = ABS(half*pcoefe(nkpmap(idirn)))
  efnext = efnext*efnext/(efnext + smetol)
  efgrad = efgrad*efgrad/(efgrad + smetol)
  argmnt = efnext/(efgrad + efltol)
  argmnt = MIN(argmnt,one)
!  fornow = argmnt*(argmnt + one)
!  argmnt = (fornow + argmnt + epsqrd)/(fornow + two + epsqrd)
  psie(idirn) = MIN(psie(idirn),argmnt)

! SPECIES MASS FRACTION
  DO jspec = 1, nspec
    yfcent = ysor(jspec,icell)
    yfnext = ABS(ysor(jspec,inext(1)) - yfcent)
    DO jnext = 2, nnext
      yfnext = yfnext + ABS(ysor(jspec,inext(jnext))-yfcent)
!      yfnext = MIN(yfnext,ABS(ysor(jspec,inext(jnext))-yfcent))
    END DO
    yfnext = yfnext/REAL(nnext)
    yfgrad = ABS(half*pcoefy(nkpmap(idirn),jspec))
    yfnext = yfnext*yfnext/(yfnext + smytol)
    yfgrad = yfgrad*yfgrad/(yfgrad + smytol)
    argmnt = yfnext/(yfgrad + yfltol)
    argmnt = MIN(argmnt,one)
!    fornow = argmnt*(argmnt + one)
!    argmnt = (fornow + argmnt + epsqrd)/(fornow + two + epsqrd)
    psiy(jspec,idirn) = MIN(psiy(jspec,idirn),argmnt)

  END DO

END DO
! RUN THROUGH THE FACES

! =============================================================================

! POLYNOMIAL COEFFICIENTS
! -----------------------
DO idirn = 1,3
  jkpoly = nkpmap(idirn)
  pcoefd(jkpoly) = pcoefd(jkpoly)*psid(idirn)
  DO jcomp = 1, ncomp
    pcoefu(jkpoly,jcomp) = pcoefu(jkpoly,jcomp)*psiu(jcomp,idirn)
  END DO
  pcoefe(jkpoly) = pcoefe(jkpoly)*psie(idirn)
  DO jspec = 1, nspec
    pcoefy(jkpoly,jspec) = pcoefy(jkpoly,jspec)*psiy(jspec,idirn)
  END DO
END DO

! =============================================================================


END ASSOCIATE

RETURN
END SUBROUTINE crelim
