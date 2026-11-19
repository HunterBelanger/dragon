*DECK RODMOD
      SUBROUTINE RODMOD(IPMAP,NGRP,MAXMIX,NCH,NB,NCALL,IMPX,INTROD)
*
*-----------------------------------------------------------------------
*
*Purpose:
* Modification of the rod data stored in the PARAM folder of a fuel map.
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
* NCH     number of fuel channels
* NB      number of fuel bundles per channel
* NCALL   number to distinguish first or other calls to the ROD: 
*         module
* IMPX    print flag
*
*Parameters: output
* INTROD  final value of data stored in the PARAM folder after 
*         calculation
*
*-----------------------------------------------------------------------
*
      USE GANLIB
*----
*  SUBROUTINE ARGUMENTS
*----
      INTEGER NGRP,MAXMIX,NCH,NB,NCALL,IMPX
      REAL INTROD(NCH,NB)
      TYPE(C_PTR) IPMAP
*----
*  LOCAL VARIABLES
*----
      CHARACTER(LEN=3) TEXT
      CHARACTER(LEN=131) HSMG
      INTEGER I,J,K,L,M
      REAL INI,INSM,INSS,FLOT,F1,F2,ICM,HMB,HMT,ZMI1,ZMI2
      DOUBLE PRECISION DFLOT
      TYPE(C_PTR) JPMAP,MPMAP
*----
*  ALLOCATABLE ARRAYS
*----
      INTEGER, ALLOCATABLE, DIMENSION(:) :: NUMMIX
      REAL, ALLOCATABLE, DIMENSION(:) :: INS,GEOZZ
      REAL, ALLOCATABLE, DIMENSION(:,:) :: HMIX,RMIX
      CHARACTER(LEN=3), ALLOCATABLE, DIMENSION(:) :: RNAME,RASS
*---
*  Scratch storage allocation
*---
      ALLOCATE(NUMMIX(NGRP),HMIX(NGRP,MAXMIX),RMIX(NGRP,MAXMIX),
     > INS(NGRP),RNAME(NGRP),RASS(NCH))
*---
*  Recover rod parameters
*---
      MPMAP=LCMGID(IPMAP,'ROD-INFO')
      CALL LCMGET(MPMAP,'ROD-INIT',INI)
      CALL LCMGET(MPMAP,'INS-MAX',INSM)
      CALL LCMGET(MPMAP,'STEP-CM',INSS)
      CALL LCMLEN(MPMAP,'REFL-BOTTOM',ILONG,ITYLCM)
      IF(ILONG.GT.0) THEN
        CALL LCMGET(MPMAP,'REFL-BOTTOM',NREB)
      ELSE
        NREB=0
      ENDIF
      CALL LCMGTC(MPMAP,'ROD-NAME',3,NGRP,RNAME)
      CALL LCMGET(MPMAP,'ROD-INSERT',INS)
      CALL LCMGET(MPMAP,'ROD-RIN',RMIX)
      CALL LCMGET(MPMAP,'ROD-NBZONE',NUMMIX)
      CALL LCMGET(MPMAP,'ROD-HEIGHT',HMIX)
*---
*  Recover axial meshing
*---
      JPMAP=LCMGID(IPMAP,'GEOMAP')
      CALL LCMLEN(JPMAP,'MESHZ',ILONG,ITYLCM)
      ALLOCATE(GEOZZ(ILONG))
      CALL LCMGET(JPMAP,'MESHZ',GEOZZ)
      IF(NB+NREB+1.GT.ILONG) CALL XABORT('RODMOD: GEOZZ OVERFLOW.')
*---
*  If it is the first call to the ROD: module, the rod map is stored in
*  the fuel map
*---
      IF(NCALL.EQ.1) THEN
        N=0
   10   CALL REDGET(ITYP,NITMA,FLOT,TEXT,DFLOT)
        IF(ITYP.NE.3)CALL XABORT('@RODMOD: CHARACTER DATA EXPECTED.')
        IF(TEXT.EQ.'END') GO TO 20
        IF(TEXT.EQ.'-') GO TO 10
        N=N+1
        IF(N.GT.NCH)CALL XABORT('@RODMOD: RASS OVERFLOW.')
        RASS(N)=TEXT
        GO TO 10
   20   IF(N.NE.NCH) THEN
          WRITE(HSMG,"('@RODMOD: GIVEN NUMBER OF ASSEMBLIES (',I5,
     1    ') MUST BE EQUAL TO NCH (',I5,').')") N,NCH
          CALL XABORT(HSMG)
        ENDIF
        CALL LCMPTC(MPMAP,'ROD-MAP',3,NCH,RASS)
      ENDIF
*---
*  Recover the existing rod map. Main loop over radial positions
*---
      INTROD(:NCH,:NB)=INI
      CALL LCMGTC(MPMAP,'ROD-MAP',3,NCH,RASS)
      DO I=1,NCH
        K=NB
        DO WHILE(K.GE.1) ! Loop over floors
          IF((RASS(I).EQ.'|').OR.(RASS(I).EQ.'-|-')) THEN
            ! If no control rod is defined
            INTROD(I,K)=INI
            GO TO 30
          ELSE
            ! Recover control rod information
            J=1
            DO WHILE(J.LE.NGRP)
              IF(RASS(I).EQ.RNAME(J)) THEN
                EXIT
              ELSE
                J=J+1
              ENDIF 
            ENDDO
            M=NUMMIX(J)
            DO WHILE(M.GE.1)
              IF(M.EQ.1) THEN
                ICM=INS(J)*INSS
              ELSE
                ICM=INS(J)*INSS-HMIX(J,M-1)
              ENDIF
              ! Mesh size calculations
              HMB=GEOZZ(NB+NREB+1)-GEOZZ(K+NREB)
              HMT=GEOZZ(NB+NREB+1)-GEOZZ(K+NREB+1)
              IF(ICM.LT.0.0) THEN
                M=M-1
              ELSE
                ZMI1=HMB-ICM
                IF(ZMI1.LE.0.0) THEN
                  INTROD(I,K)=RMIX(J,M)
                  EXIT
                ELSE
                  ZMI2=HMT-ICM
                  IF(ZMI2.GE.0.0) THEN
                    IF(M.EQ.1) THEN
                      INTROD(I,K)=INI
                      GO TO 30
                    ELSE
                      M=M-1
                    ENDIF
                  ELSE
                    ! Calculation of the proportion of control rod for
                    ! the mesh considered
                    F1=HMB-ICM
                    F2=GEOZZ(K+NREB+1)-GEOZZ(K+NREB)-F1
                    IF(M.EQ.1) THEN
                      INTROD(I,K)=(F2*RMIX(J,M)+F1*INI)/(F1+F2)
                      GO TO 30
                    ELSE
                      IF(M.GE.3) THEN
                        ! It is not possible to have two interfaces in
                        ! one mesh
                        IF(((INS(J)*INSS-HMIX(J,M-2)).GE.HMT).AND.
     >                     ((INS(J)*INSS-HMIX(J,M-2)).LE.HMB))
     >                  CALL XABORT('@RODMOD: IT IS NOT POSSIBLE TO HAV'
     >                  //'E A MESH WITH MORE THAN TWO INTERFACES. HMIX'
     >                  //' HAS TO BE BIGGER')
                      ENDIF
                      ! If two mixtures fill one mesh, we have to
                      ! compute a fraction of insertion for each rod
                      ! mixture
                      INTROD(I,K)=(F2*RMIX(J,M)+F1*RMIX(J,M-1))/(F1+F2)
                      EXIT
                    ENDIF
                  ENDIF
                ENDIF
              ENDIF
            ENDDO
          ENDIF
          K=K-1
        ENDDO ! K
   30   L=K-1
        ! If a control rod does not fill one mesh entirely, the meshes
        ! located at the bottom of this mesh do not contain control rod
        DO WHILE(L.GE.1)
          INTROD(I,L)=INI
          L=L-1
        ENDDO
      ENDDO ! I
*---
*  Print the rod parameters in each bundle
*---
      IF(IMPX.GT.1) THEN
        WRITE(6,"(/' RODMOD: ROD PARAMETERS IN EACH BUNDLE')")
        DO L=1,NB
          WRITE(6,"(' FLOOR',I4/' ---------'/(1X,10F10.3))") L,
     >    INTROD(:NCH,L)
        ENDDO
      ENDIF
*---
*  Scratch storage deallocation
*---
      DEALLOCATE(GEOZZ,RASS,RNAME,INS,RMIX,HMIX,NUMMIX)
      RETURN
      END
