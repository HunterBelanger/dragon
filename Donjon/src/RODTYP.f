*DECK RODTYP
      SUBROUTINE RODTYP(IPMAP,NGRP,MAXMIX)
*
*-----------------------------------------------------------------------
*
*Purpose:
* Store rod parameters in the fuelmap.
*
*Copyright:
* Copyright (C) 2017 Ecole Polytechnique de Montreal.
*
*Author(s): 
* G. Tixier
*
*Parameters: input
* IPMAP   pointer to the fuel map
* NGRP    number of rod groups
* MAXMIX  maximum number of rod mix
*
*-----------------------------------------------------------------------
*
      USE GANLIB
*----
*  SUBROUTINE ARGUMENTS
*----
      TYPE(C_PTR) IPMAP
      INTEGER NGRP,MAXMIX
*----
*  LOCAL VARIABLES
*----
      INTEGER I,J,INSM
      REAL FLOT
      TYPE(C_PTR) MPMAP
      CHARACTER TEXT*3
      DOUBLE PRECISION DFLOT
*----
*  ALLOCATABLE ARRAYS
*----
      INTEGER, ALLOCATABLE, DIMENSION(:) :: NUMMIX
      REAL, ALLOCATABLE, DIMENSION(:) :: INS
      REAL, ALLOCATABLE, DIMENSION(:,:) :: HMIX,RMIX
      CHARACTER(LEN=3), ALLOCATABLE, DIMENSION(:) ::  RNAME
*---
*  Scratch storage allocation
*---
      ALLOCATE(NUMMIX(NGRP),HMIX(NGRP,MAXMIX),RMIX(NGRP,MAXMIX),
     > INS(NGRP),RNAME(NGRP))
*
      HMIX(:NGRP,:MAXMIX)=0.0
      RMIX(:NGRP,:MAXMIX)=-999.0
      INS(:NGRP)=-1
      RNAME(:NGRP)=' '
      MPMAP=LCMGID(IPMAP,'ROD-INFO')
      CALL LCMGET(MPMAP,'INS-MAX',INSM)
      CALL REDGET(ITYP,NITMA,FLOT,TEXT,DFLOT)
      IF(ITYP.NE.3)CALL XABORT('@RODTYP: CHARACTER DATA EXPECTED.')
      DO I=1,NGRP
        J=1
        RNAME(I)=TEXT
        CALL REDGET(ITYP,NITMA,INS(I),TEXT,DFLOT)
        IF(ITYP.NE.2)CALL XABORT('@RODTYP: REAL DATA FOR INS EXPECTED.')
        IF(INS(I).GT.INSM)CALL XABORT('@RODTYP: ROD INSERTION IS '
     >   //'LARGER THAN MAXIMUM INSERTION.')
        IF(INS(I).LT.0)CALL XABORT('@RODTYP: ROD INSERTION MUST BE '
     >   //'POSITIVE.')
        CALL REDGET(ITYP,NITMA,RMIX(I,J),TEXT,DFLOT)
        IF(ITYP.NE.2)CALL XABORT('@RODTYP: REAL DATA FOR MIX EXPECTED.')
        CALL REDGET(ITYP,NITMA,FLOT,TEXT,DFLOT)
        DO WHILE (ITYP.NE.3)
          HMIX(I,J)=FLOT
          IF((J.GE.2).AND.(HMIX(I,J-1).GT.HMIX(I,J)))
     >    CALL XABORT('@RODTYP: THE LENGTH OF THE TOP MATERIAL MUST' 
     >   //'BE HIGHER THAN THE BOTTOM MATERIAL.')
          J=J+1
          CALL REDGET(ITYP,NITMA,RMIX(I,J),TEXT,DFLOT)
          IF(ITYP.NE.2)CALL XABORT('@RODTYP: REAL DATA FOR MIX EXPE'
     >    //'CTED.')
          CALL REDGET(ITYP,NITMA,FLOT,TEXT,DFLOT)
        ENDDO
        NUMMIX(I)=J
      ENDDO ! I
      CALL LCMPTC(MPMAP,'ROD-NAME',3,NGRP,RNAME)
      CALL LCMPUT(MPMAP,'ROD-INSERT',NGRP,2,INS)
      CALL LCMPUT(MPMAP,'ROD-RIN',MAXMIX*NGRP,2,RMIX)
      CALL LCMPUT(MPMAP,'ROD-NBZONE',NGRP,1,NUMMIX)
      CALL LCMPUT(MPMAP,'ROD-HEIGHT',MAXMIX*NGRP,2,HMIX)
*---
*  Scratch storage deallocation
*---
      DEALLOCATE(RNAME,INS,RMIX,HMIX,NUMMIX)
      RETURN
      END
