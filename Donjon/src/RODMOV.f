*DECK RODMOV
      SUBROUTINE RODMOV(IPMAP,NGRP)
*
*-----------------------------------------------------------------------
*
*Purpose:
* Modify rod insertion (second call).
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
*
*-----------------------------------------------------------------------
*
      USE GANLIB
*----
*  SUBROUTINE ARGUMENTS
*----
      TYPE(C_PTR) IPMAP
      INTEGER NGRP
*----
*  LOCAL VARIABLES
*----
      INTEGER I,J,NRMV
      REAL FLOT
      TYPE(C_PTR) MPMAP
      CHARACTER TEXT*3
      DOUBLE PRECISION DFLOT
*----
*  ALLOCATABLE ARRAYS
*----
      REAL, ALLOCATABLE, DIMENSION(:) :: INS,INS2
      CHARACTER(LEN=3), ALLOCATABLE, DIMENSION(:) :: RNAME,RNAME2
*---
*  Scratch storage allocation
*---
      ALLOCATE(INS(NGRP),INS2(NGRP),RNAME(NGRP),RNAME2(NGRP))
*
      MPMAP=LCMGID(IPMAP,'ROD-INFO')
      CALL LCMGTC(MPMAP,'ROD-NAME',3,NGRP,RNAME)
      CALL LCMGET(MPMAP,'ROD-INSERT',INS)
      CALL REDGET(ITYP,NRMV,FLOT,TEXT,DFLOT)
      IF(ITYP.NE.1)CALL XABORT('@RODMOV: INTEGER'
     1 //' DATA FOR GROUP NUMBER EXPECTED.')
      J=1
      CALL REDGET(ITYP,NITMA,FLOT,TEXT,DFLOT)
      IF(ITYP.NE.3)CALL XABORT('@RODMOV: CHARACTER DATA EXPECTED.')
      DO WHILE(J.LE.NGRP)
        RNAME2(J)=TEXT
        I=1
        DO WHILE (I.LE.NRMV)
          RNAME2(I)=TEXT
          IF(RNAME2(I).EQ.RNAME(J)) THEN
            CALL REDGET(ITYP,NITMA,INS2(J),TEXT,DFLOT)
            IF(ITYP.NE.2)CALL XABORT('@RODMOV: REAL DA'
     1       //'TA FOR INS EXPECTED.')
          CALL REDGET(ITYP,NITMA,FLOT,TEXT,DFLOT)
        IF(ITYP.NE.3)CALL XABORT('@RODMOV: CHARACTER DATA EXPECTED.')
            GO TO 10
          ELSE
            I=I+1
          ENDIF
        ENDDO
        INS2(J)=INS(J)
   10   J=J+1
      ENDDO
      CALL LCMPUT(MPMAP,'ROD-INSERT',NGRP,2,INS2)
*---
*  Scratch storage deallocation
*---
      DEALLOCATE(RNAME2,RNAME,INS2,INS)
      RETURN
      END
