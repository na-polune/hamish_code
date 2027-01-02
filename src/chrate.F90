SUBROUTINE chrate(deval,peval,teval,yeval,yrate)

! Code converted using TO_F90 by Alan Miller
! Date: 2024-03-15  Time: 16:03:21

! *****************************************************************************

! CHRATE
! ======

! AUTHOR
! ------
! R.S.CANT  --  CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT

! CHANGE RECORD
! -------------
! 04-MAR-2008:  CREATED
! 26-MAY-2023:  RSC UPDATED FOR EXTENDED TROE AND "OTHER" FORMS
! 27-SEP-2024:  RSC UPDATED FOR PLOG REACTIONS
! 02-JAN-2027:  JL ALSO RUNS ON A GPU

! DESCRIPTION
! -----------
! DNS CODE HAMISH
! COMPUTES CHEMICAL REACTION RATES
! USING MULTI-SPECIES MULTI-STEP CHEMISTRY

! *****************************************************************************


! GLOBAL DATA
! ===========
! -----------------------------------------------------------------------------
use data_types
use com_hamish
! -----------------------------------------------------------------------------


! PARAMETERS
! ==========
DOUBLE PRECISION, PARAMETER :: ysmall = 1.0D-30
DOUBLE PRECISION, PARAMETER :: ydenom = 1.0D-15


! ARGUMENTS
! =========
DOUBLE PRECISION, INTENT(IN)  :: deval
DOUBLE PRECISION, INTENT(IN)  :: peval
DOUBLE PRECISION, INTENT(IN)  :: teval
DOUBLE PRECISION, INTENT(IN)  :: yeval(nspcmx)
DOUBLE PRECISION, INTENT(OUT) :: yrate(nspcmx)


! LOCAL DATA
! ==========
DOUBLE PRECISION :: racnst,rncnst,reovrr
DOUBLE PRECISION :: rforwd,rforln,rbckwd,rbckln
DOUBLE PRECISION :: rflind,rftroe,rfsrif,rfothr
DOUBLE PRECISION :: rplogv,rplog1,rplog2,rkplg1,rkplg2,rfplog
DOUBLE PRECISION :: ovwmas,gibbsp,scoeff,ryconc,tbconc
DOUBLE PRECISION :: preduc,flcnst
DOUBLE PRECISION :: talph1,talph2,talph3,ovtst1,tstar2,ovtst3
DOUBLE PRECISION :: cfcst1,cfcst2,encst1,encst2,dtcnst
DOUBLE PRECISION :: fbroad,ftcent,trats1,trats2,trats3,cfactr,enfact
DOUBLE PRECISION :: acfsri,bcfsrm,ovcsrm,dcfsri,ecfsri
DOUBLE PRECISION :: fornow
INTEGER :: jspec,jsspec,jcp
INTEGER :: jstep,jbody
INTEGER :: jplog,jlplog,jlplm1,nlplog
INTEGER :: itint
LOGICAL :: flthrd


! INTERFACE
! =========
! NEEDED TO CALL THE SUBROUTINE ON A GPU
INTERFACE
  SUBROUTINE chothr(fbroad)
    DOUBLE PRECISION, INTENT(OUT) :: fbroad
!$OMP DECLARE TARGET
  END SUBROUTINE chothr
END INTERFACE

! ALSO COMPILE THIS SUBROUTINE FOR A GPU
!$OMP DECLARE TARGET

! BEGIN
! =====

! =============================================================================

! GLOBAL DATA
! -----------
! NSPEC total no of species
! NSTEP total no of steps
! NBODY total no of third bodies
! NGIBB total no of Gibbs steps
! NLIND total no of Lindemann steps
! NTROE total no of Troe steps
! NSRIF total no of SRI steps
! NOTHR total no of Other steps
! NPLOG total no of PLOG steps
! NSPCMX max no of species
! NSTPMX max no of steps
! NSSMAX max length of step species-list
! NRSMAX max length of step reactant- and product-lists
! NBDYMX max no of third bodies
! NLLMAX max no of Lindemann steps
! NPLMAX max no of pressure levels in a PLOG step
! RPARAM(1,NSTEP) pre-exponential factor ln(A)
! RPARAM(2,NSTEP) temperature exponent n
! RPARAM(3,NSTEP) activation energy E/R0
! NSSPEC(NSSMAX,NSTEP) is the step species-list
! NRSPEC(NRSMAX,NSTEP) is the step reactant-list
! NPSPEC(NRSMAX,NSTEP) is the step product-list
! NRCPEC(NRSMAX,NSTEP) is the step coefficient reactant-list
! NPCPEC(NRSMAX,NSTEP) is the step coefficient product-list
! NSSLEN(NSTPMX) contains the length of the species-list for each step
! NRSLEN(NSTPMX) contains the length of the reactant-list for each step
! NPSLEN(NSTPMX) contains the length of the product-list for each step
! NRCLEN(NSTPMX) contains the length of the reactant coefficient-list for
!              each step
! NPCLEN(NSTPMX) contains the length of the product coefficient-list for
!              each step
! WMOLAR(NSPCMX) molar mass of species
! OVWMOL(NSPCMX) reciprocal of molar mass of species
! DIFFMU(NSSMAX,NSTPMX) is the species delta-mu for each step
! DIFFMW(NSSMAX,NSTPMX) is the species (delta-mu times molar mass)
!                     for each step
! CRSPEC(NSSMAX,NSTPMX) is the reactant stoichiometric coefficient-list
!                     for each step
! CPSPEC(NSSMAX,NSTPMX) is the product stoichiometric coefficient-list
!                     for each step
! MBLIST(NSTPMX) contains 0 if no third body in this step
!              else contains the index number of the third body
! MGLIST(NSTPMX) contains 0 if no Gibbs function evaluation in this step
!              else contains the index number of the Gibbs step
! MLLIST(NSTPMX) contains 0 if no Lindemann rate in this step
!              else contains the index number of the Lindemann step
! MTLIST(NSTPMX) contains 0 if no Troe rate in this step
!              else contains the index number of the Troe step
! MSLIST(NSTPMX) contains 0 if no SRI rate in this step
!              else contains the index number of the SRI step
! MOLIST(NSTPMX) contains 0 if no Other rate in this step
!              else contains the index number of the Other step
! MPLIST(NSTPMX) contains 0 if no PLOG in this step
!              else contains the index number of the PLOG step
! NCPLOG(NSTPMX) number of pressure levels in a PLOG step
! EFFY3B(NSPEC,NBDYMX) contains the third-body efficiencies
! RCLIND(1,MLLIST(NSTPMX)) Lindemann rate pre-exponential factor ln(A)
! RCLIND(2,MLLIST(NSTPMX)) Lindemann rate temperature exponent n
! RCLIND(3,MLLIST(NSTPMX)) Lindemann rate activation energy E/R0
! RCLIND(4,MLLIST(NSTPMX)) Lindemann rate broadening factor
! RCTROE(1,MTLIST(NSTPMX)) Troe form rate pre-exponential factor ln(A)
! RCTROE(2,MTLIST(NSTPMX)) Troe form rate temperature exponent n
! RCTROE(3,MTLIST(NSTPMX)) Troe form rate activation energy E/R0
! RCTROE(4,MTLIST(NSTPMX)) Troe form rate temperature parameter no 1*
! RCTROE(5,MTLIST(NSTPMX)) Troe form rate temperature parameter no 2*
! RCTROE(6,MTLIST(NSTPMX)) Troe form rate temperature parameter no 3*
! RCTROE(7,MTLIST(NSTPMX)) Troe form rate temperature term const no 1
! RCTROE(8,MTLIST(NSTPMX)) Troe form rate temperature term const no 2
! RCTROE(9,MTLIST(NSTPMX)) Troe form rate temperature term const no 3
! RCTROE(10,MTLIST(NSTPMX)) Troe form rate c-const no 1
! RCTROE(11,MTLIST(NSTPMX)) Troe form rate c-const no 2
! RCTROE(12,MTLIST(NSTPMX)) Troe form rate n-const no 1
! RCTROE(13,MTLIST(NSTPMX)) Troe form rate n-const no 2
! RCTROE(14,MTLIST(NSTPMX)) Troe form rate d-const
! RCSRIF(1,MSLIST(NSTPMX)) SRI form rate pre-exponential factor ln(A)
! RCSRIF(2,MSLIST(NSTPMX)) SRI form rate temperature exponent n
! RCSRIF(3,MSLIST(NSTPMX)) SRI form rate activation energy E/R0
! RCSRIF(4,MSLIST(NSTPMX)) SRI form rate parameter a
! RCSRIF(5,MSLIST(NSTPMX)) SRI form rate parameter b
! RCSRIF(6,MSLIST(NSTPMX)) SRI form rate parameter c
! RCSRIF(7,MSLIST(NSTPMX)) SRI form rate parameter d
! RCSRIF(8,MSLIST(NSTPMX)) SRI form rate parameter e
! RCOTHR(1,MOLIST(NSTPMX)) Other form rate pre-exponential factor ln(A)
! RCOTHR(2,MOLIST(NSTPMX)) Other form rate temperature exponent n
! RCOTHR(3,MOLIST(NSTPMX)) Other form rate activation energy E/R0
! RCPLOG(1,NPLMAX,MPLIST(NSTPMX)) PLOG rate pressure level
! RCPLOG(2,NPLMAX,MPLIST(NSTPMX)) PLOG rate pre-exponential factor ln(A)
! RCPLOG(3,NPLMAX,MPLIST(NSTPMX)) PLOG rate temperature exponent n
! RCPLOG(4,NPLMAX,MPLIST(NSTPMX)) PLOG rate activation energy E/R0

! =============================================================================

! ZERO THE REACTION RATE ACCUMULATOR ARRAY
DO jspec = 1,nspec
  yrate(jspec) = zero
END DO

! =============================================================================

! RUN THROUGH ALL STEPS IN THE REACTION MECHANISM
! -----------------------------------------------

DO jstep = 1, nstep

! =============================================================================

! INCLUDE THIRD BODY CONCENTRATIONS, IF ANY
! -----------------------------------------

! SET THIRD BODY EVALUATION FLAG
  flthrd = .true.

! ZERO THE THIRD-BODY CONCENTRATION ACCUMULATOR
  tbconc = zero

! CHECK THIRD-BODY LIST
  IF(mblist(jstep) /= 0)THEN

!   GET THE INDEX OF THE THIRD BODY
    jbody = mblist(jstep)

!   USE THE THIRD-BODY SPECIES-LIST
!   AND THE THIRD-BODY EFFICIENCY LIST
!   TO GET THE THIRD-BODY CONCENTRATION
    DO jspec = 1,nspec

!     GET THE THIRD-BODY EFFICIENCY FROM THE LIST
!     AND COMBINE WITH THE RECIPROCAL MOLAR MASS
      ovwmas = ovwmol(jspec)*effy3b(jspec,jbody)

!     EVALUATE THE THIRD BODY CONCENTRATION
!     AND STORE IN TEMPORARY ARRAY
!     CONCENTRATION IS RHO*Y/WMOLAR
      tbconc = tbconc + deval*yeval(jspec)*ovwmas

    END DO
!   THIRD-BODY SPECIES-LIST

  END IF
! END OF THIRD BODY TREATMENT

! =============================================================================

! EVALUATE THE SPECIFIC REACTION RATE CONSTANT FOR THIS STEP
! ----------------------------------------------------------
  racnst = rparam(1,jstep)
  rncnst = rparam(2,jstep)
  reovrr = rparam(3,jstep)

  rforln = racnst + rncnst*LOG(teval)  &
                  - reovrr/teval

  rforwd = EXP(rforln)

! =============================================================================

! INCLUDE LINDEMANN RATE EVALUATION, IF ANY
! -----------------------------------------
  IF(mllist(jstep) /= 0)THEN

    racnst = rclind(1,mllist(jstep))
    rncnst = rclind(2,mllist(jstep))
    reovrr = rclind(3,mllist(jstep))
    flcnst = rclind(4,mllist(jstep))

!   EVALUATE K0
    rflind = racnst + rncnst*LOG(teval) - reovrr/teval
    rflind = EXP(rflind)

!   EVALUATE REDUCED PRESSURE
    preduc = tbconc*rflind/rforwd

!   EVALUATE UPDATED FORWARD RATE
    fornow = flcnst*preduc/(one+preduc)
    rforwd = rforwd*fornow
    rforln = LOG(rforwd)

!   RESET THIRD BODY EVALUATION FLAG
    flthrd = .false.

  END IF
! END OF LINDEMANN RATE TREATMENT

! =============================================================================

! INCLUDE TROE FORM RATE EVALUATION, IF ANY
! -----------------------------------------
! RSC 26-MAY-2023 EXTENDED TROE FORM
  IF(mtlist(jstep) /= 0)THEN

    racnst = rctroe(1,mtlist(jstep))
    rncnst = rctroe(2,mtlist(jstep))
    reovrr = rctroe(3,mtlist(jstep))
    ovtst1 = rctroe(4,mtlist(jstep))
    tstar2 = rctroe(5,mtlist(jstep))
    ovtst3 = rctroe(6,mtlist(jstep))
    talph1 = rctroe(7,mtlist(jstep))
    talph2 = rctroe(8,mtlist(jstep))
    talph3 = rctroe(9,mtlist(jstep))
    cfcst1 = rctroe(10,mtlist(jstep))
    cfcst2 = rctroe(11,mtlist(jstep))
    encst1 = rctroe(12,mtlist(jstep))
    encst2 = rctroe(13,mtlist(jstep))
    dtcnst = rctroe(14,mtlist(jstep))

!   EVALUATE K0
    rftroe = racnst + rncnst*LOG(teval) - reovrr/teval
    rftroe = EXP(rftroe)

!   EVALUATE REDUCED PRESSURE
    preduc = tbconc*rftroe/rforwd

!   EVALUATE FCENT
    trats1 = teval*ovtst1
    trats2 = tstar2/teval
    trats3 = teval*ovtst3
    ftcent = talph1*EXP(trats1) + talph2*EXP(trats2) + talph3*EXP(trats3)
    ftcent = LOG10(ftcent)

!   EVALUATE BROADENING FACTOR
    cfactr = cfcst1 + cfcst2*ftcent
    enfact = encst1 + encst2*ftcent
    fornow = LOG10(preduc) + cfactr
    fornow = fornow/(enfact - dtcnst*fornow)
    fornow = one + fornow*fornow
    fbroad = ftcent/fornow
    fbroad = EXP(fbroad*clnten)

!   EVALUATE UPDATED FORWARD RATE CONSTANT
    fornow = fbroad*preduc/(one+preduc)
    rforwd = rforwd*fornow
    rforln = LOG(rforwd)

!   RESET THIRD BODY EVALUATION FLAG
    flthrd = .false.

  END IF
! END OF TROE FORM RATE EVALUATION

! =============================================================================

! INCLUDE SRI FORM RATE EVALUATION, IF ANY
! ----------------------------------------
  IF(mslist(jstep) /= 0)THEN

    racnst = rcsrif(1,mslist(jstep))
    rncnst = rcsrif(2,mslist(jstep))
    reovrr = rcsrif(3,mslist(jstep))
    acfsri = rcsrif(4,mslist(jstep))
    bcfsrm = rcsrif(5,mslist(jstep))
    ovcsrm = rcsrif(6,mslist(jstep))
    dcfsri = rcsrif(7,mslist(jstep))
    ecfsri = rcsrif(8,mslist(jstep))

!   EVALUATE K0
    rfsrif = racnst + rncnst*LOG(teval) - reovrr/teval
    rfsrif = EXP(rfsrif)

!   EVALUATE REDUCED PRESURE
    preduc = tbconc*rfsrif/rforwd

!   EVALUATE FCENT
    fornow = bcfsrm/teval
    fbroad = acfsri*EXP(fornow)
    fornow = teval*ovcsrm
    fbroad = fbroad + EXP(fornow)
    fornow = LOG10(preduc)
    fornow = one/(one+LOG10(fornow))
    fbroad = dcfsri*EXP(fornow*LOG(fbroad))
    fornow = fbroad*EXP(ecfsri*LOG(teval))

!   EVALUATE UPDATED FORWARD RATE CONSTANT
    fornow = fbroad*preduc/(one+preduc)
    rforwd = rforwd*fornow
    rforln = LOG(rforwd)

!   RESET THIRD BODY EVALUATION FLAG
    flthrd = .false.

  END IF
! END OF SRI FORM RATE EVALUATION

! =============================================================================

! INCLUDE OTHER FORM RATE EVALUATION, IF ANY
! ------------------------------------------
  IF(molist(jstep) /= 0)THEN

    racnst = rcothr(1,molist(jstep))
    rncnst = rcothr(2,molist(jstep))
    reovrr = rcothr(3,molist(jstep))

!   EVALUATE K0
    rfothr = racnst + rncnst*LOG(teval) - reovrr/teval
    rfothr = EXP(rfothr)

!   EVALUATE REDUCED PRESURE
    preduc = tbconc*rfothr/rforwd

!   EVALUATE BROADENING FUNCTION USING EXTERNAL SUBROUTINE
    CALL chothr(fbroad)

!   EVALUATE UPDATED FORWARD RATE CONSTANT
    fornow = fbroad*preduc/(one+preduc)
    rforwd = rforwd*fornow
    rforln = LOG(rforwd)

!   RESET THIRD BODY EVALUATION FLAG
    flthrd = .false.

  END IF
! END OF OTHER FORM RATE EVALUATION

! =============================================================================

! INCLUDE PLOG RATE EVALUATION, IF ANY
! ------------------------------------
  IF(mplist(jstep) /= 0)THEN

    jplog = mplist(jstep)
    nlplog = ncplog(jplog)
    rplogv = LOG(peval)

    jlplog = 1
    DO WHILE (jlplog <= nlplog)
      IF(rplogv < rcplog(1,jlplog,jplog))EXIT
      jlplog = jlplog + 1
    END DO
    IF(jlplog == 1)THEN 
      racnst = rcplog(2,1,jplog)
      rncnst = rcplog(3,1,jplog)
      reovrr = rcplog(4,1,jplog)
      rfplog = racnst + rncnst*LOG(teval) - reovrr/teval
    ELSE IF(jlplog > nlplog)THEN 
      racnst = rcplog(2,nlplog,jplog)
      rncnst = rcplog(3,nlplog,jplog)
      reovrr = rcplog(4,nlplog,jplog)
      rfplog = racnst + rncnst*LOG(teval) - reovrr/teval
    ELSE
      jlplm1 = jlplog - 1

      rplog1 = rcplog(1,jlplm1,jplog)
      racnst = rcplog(2,jlplm1,jplog)
      rncnst = rcplog(3,jlplm1,jplog)
      reovrr = rcplog(4,jlplm1,jplog)
      rkplg1 = racnst + rncnst*LOG(teval) - reovrr/teval

      rplog2 = rcplog(1,jlplog,jplog)
      racnst = rcplog(2,jlplog,jplog)
      rncnst = rcplog(3,jlplog,jplog)
      reovrr = rcplog(4,jlplog,jplog)
      rkplg2 = racnst + rncnst*LOG(teval) - reovrr/teval

      fornow = (rplogv - rplog1)/(rplog2 - rplog1)
      rfplog = rkplg1 + (rkplg2 - rkplg1)*fornow
    ENDIF

!   EVALUATE K0
!   OVERRIDES EXISTING K0
    rforwd = EXP(rfplog)

  END IF
! END OF PLOG RATE EVALUATION

! =============================================================================

! USE STEP REACTANT-LIST
! ----------------------
! TO FIND REACTANT SPECIES FOR THIS STEP
! HAVING POSITIVE INTEGER STOICHIOMETRIC COEFFICIENTS

! NOTE: THIRD BODIES ARE NOT INCLUDED IN THE STEP REACTANT-LIST
! AND ARE TREATED SEPARATELY (SEE BELOW)

  DO jsspec = 1, nrslen(jstep)

!   GET THE SPECIES NUMBER FROM THE REACTANT-LIST
    jspec = nrspec(jsspec,jstep)

!   EVALUATE REACTANT CONCENTRATIONS AND MULTIPLY UP
!   CONCENTRATION IS RHO*Y/WMOLAR
    fornow = deval*MAX(yeval(jspec),zero)
    rforwd = rforwd*fornow*ovwmol(jspec)

  END DO
! END OF STEP REACTANT-LIST

! =============================================================================

! USE STEP REACTANT COEFFICIENT-LIST
! ----------------------------------
! TO FIND REACTANT SPECIES FOR THIS STEP
! HAVING NON-POSITIVE-INTEGER STOICHIOMETRIC COEFFICIENTS
! AND OBTAIN THE COEFFICIENTS

! NOTE: THIRD BODIES ARE NOT INCLUDED IN THE STEP REACTANT-LIST
! AND ARE TREATED SEPARATELY (SEE BELOW)

  IF(nrclen(jstep) > 0)THEN

    DO jsspec = 1, nrclen(jstep)

!     GET THE SPECIES NUMBER FROM THE STEP COEFFICIENT REACTANT-LIST
      jspec = nrcpec(jsspec,jstep)

!     GET THE REACTANT STOICHIOMETRIC COEFFICIENT
      scoeff = crspec(jsspec,jstep)

!     EVALUATE REACTANT CONCENTRATIONS AND MULTIPLY UP
!     CONCENTRATION IS RHO*Y/WMOLAR
      ryconc = deval*MAX(yeval(jspec),ysmall)*ovwmol(jspec)
      fornow = EXP(scoeff*LOG(ryconc))
      fornow = fornow/(one+ydenom*fornow)
      rforwd = rforwd*fornow

    END DO

  END IF
! END OF STEP REACTANT COEFFICIENT-LIST

! =============================================================================

! INCLUDE BACKWARD RATE EVALUATION, IF ANY
! ----------------------------------------
  IF(mglist(jstep) /= 0)THEN

!   ===========================================================================

!   GIBBS FUNCTION EVALUATION
!   -------------------------
    rbckln = rforln

!   RUN THROUGH ALL SPECIES FOR THIS STEP
    DO jsspec = 1, nsslen(jstep)

!     GET THE SPECIES NUMBER FROM THE STEP SPECIES-LIST
      jspec = nsspec(jsspec,jstep)

!     LOCATE TEMPERATURE IN AN INTERVAL
      itint = 1

!     CONSTRUCT GIBBS FUNCTION FROM ITS POLYNOMIAL COEFFICIENTS
      gibbsp = amolgb(ncpoly(itint,jspec),itint,jspec)
      DO jcp = ncpom1(itint,jspec),1,-1
        gibbsp = amolgb(jcp,itint,jspec) + gibbsp*teval
      END DO
      gibbsp = amolgb(ncenth(itint,jspec),itint,jspec)/teval  &
             - amolgb(ncenpy(itint,jspec),itint,jspec)*LOG(teval)  &
             - gibbsp

!     ADD GIBBS FUNCTION CONTRIBUTION TO RATE COEFFICIENT
!     USING STEP SPECIES DELTA-LIST TO GET BACKWARD RATE COEFFICIENT
      rbckln = rbckln + diffmu(jsspec,jstep)*gibbsp

    END DO
!   STEP SPECIES-LIST

!   ===========================================================================

!   FINALISE BACKWARD RATE COEFFICIENT
!   ----------------------------------
    rbckwd = EXP(rbckln)

!   ===========================================================================

!   USE STEP PRODUCT-LIST
!   ---------------------
!   TO FIND PRODUCT SPECIES FOR THIS STEP
!   HAVING POSITIVE INTEGER STOICHIOMETRIC COEFFICIENTS

!   NOTE: THIRD BODIES ARE NOT INCLUDED IN THE STEP PRODUCT-LIST
!   AND ARE TREATED SEPARATELY (SEE BELOW)

    DO jsspec = 1, npslen(jstep)

!     GET THE SPECIES NUMBER FROM THE PRODUCT-LIST
      jspec = npspec(jsspec,jstep)

!     EVALUATE PRODUCT CONCENTRATIONS AND MULTIPLY UP
!     CONCENTRATION IS RHO*Y/WMOLAR
      fornow = deval*MAX(yeval(jspec),zero)
      rbckwd = rbckwd*fornow*ovwmol(jspec)

    END DO
!   END OF STEP PRODUCT-LIST

!   ===========================================================================

!   USE STEP PRODUCT COEFFICIENT-LIST
!   ---------------------------------
!   TO FIND PRODUCT SPECIES FOR THIS STEP
!   HAVING NON-POSITIVE-INTEGER STOICHIOMETRIC COEFFICIENTS
!   AND OBTAIN THE COEFFICIENTS

!   NOTE: THIRD BODIES ARE NOT INCLUDED IN THE STEP PRODUCT-LIST
!   AND ARE TREATED SEPARATELY (SEE BELOW)

    IF(npclen(jstep) > 0)THEN

      DO jsspec = 1, npclen(jstep)

!       GET THE SPECIES NUMBER FROM THE STEP COEFFICIENT PRODUCT-LIST
        jspec = npcpec(jsspec,jstep)

!       GET THE PRODUCT STOICHIOMETRIC COEFFICIENT
        scoeff = cpspec(jsspec,jstep)

!       EVALUATE PRODUCT CONCENTRATIONS AND MULTIPLY UP
!       CONCENTRATION IS RHO*Y/WMOLAR
        ryconc = deval*MAX(yeval(jspec),ysmall)*ovwmol(jspec)
        fornow = EXP(scoeff*LOG(ryconc))
        fornow = fornow/(one+ydenom*fornow)
        rbckwd = rbckwd*fornow

      END DO

    END IF
!   END OF STEP PRODUCT COEFFICIENT-LIST

!   ===========================================================================

!   EVALUATE NET FORWARD REACTION RATE
!   ----------------------------------
    rforwd = rforwd - rbckwd

!   ===========================================================================

  END IF
! END OF BACKWARD RATE EVALUATION

! =============================================================================

! INCLUDE THIRD BODY CONCENTRATIONS, IF ANY
! -----------------------------------------
  IF(mblist(jstep) /= 0)THEN

!   INCLUDE THIRD BODY CONCENTRATION IN REACTION RATE FOR THE STEP
    IF(flthrd)rforwd = rforwd*tbconc

  END IF
! END OF THIRD BODY TREATMENT

! =============================================================================

! USE STEP SPECIES-LIST AND STEP SPECIES DELTA-LIST
! -------------------------------------------------
! TO GET DIFFERENCE OF STOICHIOMETRIC COEFFICIENTS FOR EACH SPECIES
! (ACTUALLY DELTA-MU TIMES WMOLAR)
! ADD STEP CONTRIBUTION TO TOTAL RATE FOR EACH SPECIES INVOLVED

  DO jsspec = 1, nsslen(jstep)

!   GET THE SPECIES NUMBER FROM THE STEP SPECIES-LIST
    jspec = nsspec(jsspec,jstep)

    yrate(jspec) = yrate(jspec) + rforwd*diffmw(jsspec,jstep)

  END DO
! STEP SPECIES-LIST

! =============================================================================

END DO

! END OF RUN THROUGH ALL STEPS IN THE REACTION MECHANISM
! ------------------------------------------------------

! =============================================================================


RETURN
END SUBROUTINE chrate
