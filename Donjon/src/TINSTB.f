*DECK TINSTB
      SUBROUTINE TINSTB(IPMAP,IPDEPL,TIME,BURNSTP,NCH,NB,NF,BUNDPOW,
     1 BURNAVG,BURNINS,IMPX)
*
*-----------------------------------------------------------------------
*
*Purpose:
* Compute new burnup for each bundle given either an average burnup step
* or a burning time
*
*Copyright:
* Copyright (C) 2009 Ecole Polytechnique de Montreal
*
*Author(s): 
* B. Toueg
*
*Parameters: input/output
* IPMAP   pointer to fuel-map information.
* IPDEPL  pointer to burnup information.
* TIME    time to burn
* BURNSTP average burnup step
* NCH     number of reactor channels.
* NB      number of fuel bundles.
* NF      number of fuel types.
* BUNDPOW bundle powers.
* BURNAVG average burnup.
* BURNINS instantaneous burnups.
* IMPX    printing index (=0 for no print).
*
*-----------------------------------------------------------------------
*
      USE GANLIB
*----
*  SUBROUTINE ARGUMENTS
*----
      TYPE(C_PTR) IPMAP,IPDEPL
      INTEGER NCH,NB,NF,IMPX
      REAL BUNDPOW(NCH,NB), BURNINS(NCH,NB)
      REAL TIME,BURNSTP, BURNAVG, PTOT, MASSTOT, WEIGHT
*----
*  LOCAL VARIABLES
*----
      PARAMETER(NSTATE=40,IOUT=6)
      TYPE(C_PTR) JPMAP,KPMAP
      INTEGER ISTATE(NSTATE)
      CHARACTER HSMG*131
      LOGICAL LDEPL
*----
*  ALLOCATABLE ARRAYS
*----
      INTEGER, ALLOCATABLE, DIMENSION(:) :: FLMIX,IFLRANK
      INTEGER, ALLOCATABLE, DIMENSION(:,:) :: IFLMIX
      REAL, ALLOCATABLE, DIMENSION(:) :: FLWEIGHT,FUELD
*----
*  SCRATCH STORAGE ALLOCATION
*----
      ALLOCATE(IFLMIX(NCH,NB),FLMIX(NF),FLWEIGHT(NF))
*----
*  RECOVER INFORMATION
*----
      IF(IMPX.GT.3) CALL LCMLIB(IPMAP)
*     FUEL MIX
      IFLMIX(:NCH,:NB)=0
      CALL LCMGET(IPMAP,'FLMIX',IFLMIX)
*     BURN-INST
      BURNINS(:NCH,:NB)=0.0
      CALL LCMGET(IPMAP,'BURN-INST',BURNINS)
*     FUEL INFORMATION (WEIGHT & MIX)
           CALL LCMLIB(IPMAP)
      CALL LCMLEN(IPMAP,'FUEL',LENGT,ITYP)
      LDEPL=C_ASSOCIATED(IPDEPL)
      IF(LDEPL) THEN
        LDEPL=.TRUE.
        CALL LCMGET(IPDEPL,'STATE-VECTOR',ISTATE)
        NBMIX=ISTATE(8)
        CALL LCMLEN(IPDEPL,'FUELDEN-MIX',LENGT,ITYLCM)
        IF(LENGT.EQ.0) CALL XABORT('TINSTB: NO FUELDEN-MIX RECORD.')
        ALLOCATE(FUELD(NBMIX))
        CALL LCMGET(IPDEPL,'FUELDEN-MIX',FUELD)
      ENDIF
      MAXFL=0 ! maximum fuel mix number
      JPMAP=LCMGID(IPMAP,'FUEL')
      OUT1: DO IFL=1,NF
        KPMAP=LCMGIL(JPMAP,IFL)
        CALL LCMGET(KPMAP,'MIX',FLMIX(IFL))
        MAXFL=MAX(MAXFL,FLMIX(IFL))
        CALL LCMLEN(KPMAP,'WEIGHT',LENGT,ITYLCM)
        IF(LENGT.GT.0) THEN
          CALL LCMGET(KPMAP,'WEIGHT',FLWEIGHT(IFL))
        ELSE
          IF(.NOT.LDEPL) THEN
            CALL XABORT('TINSTB: UNABLE TO SET FLWEIGHT(1).')
          ENDIF
          DO ICH=1,NCH
            DO IB=1,NB
              IF(IFLMIX(ICH,IB).EQ.IFL) THEN
                FLWEIGHT(IFL)=FUELD((IB-1)*NCH+ICH)/1.0E3
                CYCLE OUT1
              ENDIF
            ENDDO
          ENDDO
          CALL XABORT('TINSTB: UNABLE TO SET FLWEIGHT(2).')
        ENDIF
      ENDDO OUT1
      IF(MAXFL.LT.NF)THEN
        WRITE(HSMG,'(38H@TINSTB: FOUND MAX FUEL MIX NUMBER : (,I6,
     1  8H) THOUGH,I7,23H FUEL MIXES ARE DEFINED)')
        CALL XABORT(HSMG)
      ENDIF
      IF(LDEPL) DEALLOCATE(FUELD)
* the mix stored in FLMIX field of /FMAP/
* is not the rank of the fuel in FUEL Dir list of /FMAP/
      ALLOCATE(IFLRANK(MAXFL))
      IFLRANK(:MAXFL)=0
      DO IFL=1,NF
        IFLRANK(FLMIX(IFL))=IFL
      ENDDO
*----
*  COMPUTE BURNAVG, PTOT, MASSTOT, ( TIME if BURNSTEP is specified)
*----
      BURNAVG=0.
      PTOT=0.
      MASSTOT=0.
      NTOT=0
      DO ICH=1,NCH
        DO IB=1,NB
          IBD=IFLMIX(ICH,IB)
          IF(IBD.EQ.0) CYCLE
          IFL=IFLRANK(IBD)
          IF(IFL.EQ.0) CYCLE
          NTOT=NTOT+1
          WEIGHT = FLWEIGHT(IFL)
          BURNAVG=BURNAVG+BURNINS(ICH,IB)
          PTOT=PTOT+BUNDPOW(ICH,IB)
          MASSTOT=MASSTOT+WEIGHT
        ENDDO
      ENDDO
      BURNAVG=BURNAVG/REAL(NTOT)
      IF(TIME.EQ.0.)THEN
        TIME = BURNSTP*MASSTOT/PTOT
      ENDIF
      IF(IMPX.GT.0)THEN
        WRITE(IOUT,*)'@TINSTB: TOTAL POWER = ',PTOT,' kW'
        WRITE(IOUT,*)'@TINSTB: TOTAL FUEL MASS = ',MASSTOT,' kg'
        WRITE(IOUT,*)'@TINSTB: AVERAGE BURN UP BEFORE = ',
     1  BURNAVG,'MWd/t'
        WRITE(IOUT,*)'@TINSTB: INITIAL MASS OF HEAVY ELEMENT PER FUEL',
     1  ' TYPE (KG)'
        WRITE(IOUT,'(9X,1P,10E12.4)') FLWEIGHT(:NF)
      ENDIF
*----
*  COMPUTE NEW BURN-INST GIVEN TIME
*----
      BURNAVG=0.
      NTOT=0
      DO ICH=1,NCH
        DO IB=1,NB
          IBD=IFLMIX(ICH,IB)
          IF(IBD.EQ.0) CYCLE
          IFL=IFLRANK(IBD)
          IF(IFL.EQ.0) CYCLE
          NTOT=NTOT+1
          WEIGHT = FLWEIGHT(IFL)
          IF(WEIGHT.GT.0.)THEN
            BURNINS(ICH,IB)=BURNINS(ICH,IB)
     1      +(BUNDPOW(ICH,IB)/WEIGHT)*TIME
            BURNAVG=BURNAVG+BURNINS(ICH,IB)
          ELSE
            IF(IMPX.GT.0)THEN
              WRITE(IOUT,*)'@TINSTB: WARNING MIX ',
     1        IFLMIX(ICH,IB),' WEIGHS ',WEIGHT,'kg'
            ENDIF
          ENDIF
        ENDDO
      ENDDO
      BURNAVG=BURNAVG/REAL(NTOT)
      IF(IMPX.GT.0)THEN
        WRITE(IOUT,*)'@TINSTB: AVERAGE BURN UP AFTER = ',BURNAVG,'MWd/t'
      ENDIF
      CALL LCMPUT(IPMAP,'BURN-INST',NCH*NB,2,BURNINS)
*----
*  RELEASE MEMORY AND RETURN
*----
      DEALLOCATE(IFLRANK)
*----
*  SCRATCH STORAGE DEALLOCATION
*----
      DEALLOCATE(FLWEIGHT,FLMIX,IFLMIX)
      RETURN
      END
