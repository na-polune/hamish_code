SUBROUTINE gpusnd

! *****************************************************************************

! GPUSND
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
! COPIES THE CHEMICAL AND MOLECULAR TRANSPORT DATA TO THE GPU
! CALL THIS AFTER THE DATA HAS BEEN READ, AND BEFORE GPURAT OR GPUTRN

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! BEGIN
! =====

! =============================================================================

! THE SAME LISTS AS IN COM_HAMISH
!$OMP TARGET UPDATE TO(nspec,nstep,clnten,ovwmol,effy3b,rparam,rclind,  &
!$OMP   rctroe,rcsrif,rcothr,rcplog,amolgb,ncpoly,ncpom1,  &
!$OMP   ncenth,ncenpy,diffmu,diffmw,crspec,cpspec,nsspec,  &
!$OMP   nrspec,npspec,nrcpec,npcpec,nsslen,nrslen,npslen,  &
!$OMP   nrclen,npclen,mblist,mglist,mllist,mtlist,mslist,  &
!$OMP   molist,mplist,ncplog)
!$OMP TARGET UPDATE TO(flmavt,flmtdr,pdifgb,tdifgb,viscco,condco,diffco,  &
!$OMP   tdrcco,wilko1,wilko2,ncodif,ncotdr,ncovis,ncocon,  &
!$OMP   ncodm1,ncotm1,ncovm1,ncocm1,alamda,olewis)

! =============================================================================


RETURN
END SUBROUTINE gpusnd
