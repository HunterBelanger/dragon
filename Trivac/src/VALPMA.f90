SUBROUTINE VALPMA(IPVAL,IPMAC,IPTRK,IPFLU,NXI,NYI,NZI,NGRP,IMPX,FLU_VOX, &
                  & NMIX,VNORM,VOLERR,IBM_MAX,VOX_XYZ)
  !
  !-----------------------------------------------------------------------
  !
  !Purpose:
  ! Interpolate the power distribution without or with GFF correction.
  !
  !Copyright:
  ! Copyright (C) 2026 Ecole Polytechnique de Montreal
  ! This library is free software; you can redistribute it and/or
  ! modify it under the terms of the GNU Lesser General Public
  ! License as published by the Free Software Foundation; either
  ! version 2.1 of the License, or (at your option) any later version
  !
  !Author(s): A. Hebert
  !
  !Parameters: input
  ! IPVAL   L_FVIEW pointer to the interpflux data structure.
  ! IPMAC   L_MACROLIB pointer to the input macrolib.
  ! IPTRK   L_TRACK pointer to the tracking.
  ! IPFLU   L_FLUX pointer to the flux.
  ! NXI     number of voxels along the X-axis.
  ! NYI     number of voxels along the Y-axis.
  ! NZI     number of voxels along the Z-axis.
  ! NGRP    number of energy groups.
  ! IMPX    print flag. Minimum printing if IMPX=0.
  ! FLU_VOX interpolated flux values in the voxels.
  ! NMIX    number of mixtures.
  ! VNORM   mixture volume normatization factors.
  !
  !Parameters: output
  ! VOLERR  maximum relative voxelization error.
  ! IBM_MAX mixture index of the hot spot.
  ! VOX_XYZ power and position of the hot spot.
  !
  !-----------------------------------------------------------------------
  !
  USE GANLIB
  IMPLICIT NONE
  !----
  !  Subroutine arguments
  !----
  TYPE(C_PTR) IPVAL,IPMAC,IPTRK,IPFLU
  INTEGER NXI,NYI,NZI,NGRP,IMPX,NMIX,IBM_MAX
  REAL FLU_VOX(NXI,NYI,NZI,NGRP),VNORM(NMIX),VOLERR,VOX_XYZ(4)
  !----
  !  Local variables
  !----
  TYPE(C_PTR) JPVAL,JPMAC,KPMAC,JPFLU
  INTEGER, PARAMETER :: NSTATE=40
  INTEGER ISTATE(NSTATE),I,J,K,IG,IMAPP,LENGT,ITYLCM,IFISS,NBFIS,NREG,NUN,IBM, &
          & IM,IDIM,NZS,IMERG,NGFF,I0,IBM_GFF
  REAL VOLDEN,SXYZ(3),PTOT,CENTER(2),XMIN,XMAX,YMIN,YMAX
  LOGICAL LTEST
  DOUBLE PRECISION FLXERR,FLXDEN,POWERR,POWDEN
  DOUBLE PRECISION, PARAMETER :: EPS=1.0E-8
  !----
  !  Allocatable arrays
  !----
  INTEGER, DIMENSION(:), ALLOCATABLE :: MAT,KFLX,ITNODE,IREMIX
  INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: MAT_VOX
  REAL, DIMENSION(:), ALLOCATABLE :: VOL,FLXD,MXI,MYI,MZI,VMIX,VOLMIX,P_GFF
  REAL, DIMENSION(:,:), ALLOCATABLE :: ZUFIS,SGD,NODE,VOL_GFF
  REAL, DIMENSION(:,:,:), ALLOCATABLE :: VOL_VOX,POW_VOX,FLUX_GFF,HFACT_GFF
  DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: TLAMB,PNORM,PMIX
  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: FNORM,FMIX
  !----
  !  Recover voxelized information
  !----
  CALL LCMGET(IPVAL,'STATE-VECTOR',ISTATE)
  IF(ISTATE(1).NE.NGRP) CALL XABORT('VALPMA: INVALID NUMBER OF ENERGY GROUPS.')
  IF(ISTATE(2).NE.NXI) CALL XABORT('VALPMA: INVALID VALUE OF NXI.')
  IF(ISTATE(3).NE.NYI) CALL XABORT('VALPMA: INVALID VALUE OF NYI.')
  IF(ISTATE(4).NE.NZI) CALL XABORT('VALPMA: INVALID VALUE OF NZI.')
  NXI=ISTATE(2)
  NYI=MAX(1,ISTATE(3))
  NZI=MAX(1,ISTATE(4))
  IMAPP=ISTATE(5)
  IF(IMAPP.GT.0) THEN
    IF(.NOT.C_ASSOCIATED(IPMAC)) CALL XABORT('VALPMA: MISSING RHS MACROLIB.')
  ENDIF
  ALLOCATE(MAT_VOX(NXI,NYI,NZI),VOL_VOX(NXI,NYI,NZI),POW_VOX(NXI,NYI,NZI), &
  & MXI(NXI),MYI(NYI),MZI(NZI))
  CALL LCMGET(IPVAL,'SXYZ',SXYZ)
  CALL LCMGET(IPVAL,'MXI',MXI)
  CALL LCMLEN(IPVAL,'MYI',LENGT,ITYLCM)
  IF(LENGT.GT.0) THEN
    CALL LCMGET(IPVAL,'MYI',MYI)
  ELSE
    MYI(1)=0.0
  ENDIF
  CALL LCMLEN(IPVAL,'MZI',LENGT,ITYLCM)
  IF(LENGT.GT.0) THEN
    CALL LCMGET(IPVAL,'MZI',MZI)
  ELSE
    MZI(1)=0.0
  ENDIF
  CALL LCMGET(IPVAL,'MATXYZ',MAT_VOX)
  !----
  !  Recover tracking information
  !----
  CALL LCMGET(IPTRK,'STATE-VECTOR',ISTATE)
  NREG=ISTATE(1)
  NUN=ISTATE(2)
  NMIX=ISTATE(4)
  ALLOCATE(VOLMIX(NMIX),VMIX(NMIX),MAT(NREG),KFLX(NREG),VOL(NREG))
  CALL LCMGET(IPTRK,'MATCOD',MAT)
  CALL LCMGET(IPTRK,'KEYFLX',KFLX)
  CALL LCMGET(IPTRK,'VOLUME',VOL)
  VOLMIX(:NMIX)=0.0
  DO K=1,NREG
    IBM=MAT(K)
    IF((IBM.EQ.0).OR.(KFLX(K).EQ.0)) CYCLE
    VOLMIX(IBM)=VOLMIX(IBM)+VOL(K)
  ENDDO
  !----
  !  Compute mixture volumes as a sum of voxels
  !----
  VMIX(:NMIX)=0.0
  DO K=1,NZI
    DO J=1,NYI
      DO I=1,NXI
        VOL_VOX(I,J,K)=0.0
        IBM=MAT_VOX(I,J,K)
        IF(IBM.EQ.0) CYCLE
        VOL_VOX(I,J,K)=SXYZ(1)*SXYZ(2)*SXYZ(3)
        IF((I.EQ.1).OR.(I.EQ.NXI)) VOL_VOX(I,J,K)=VOL_VOX(I,J,K)/2.0
        IF((J.EQ.1).OR.(J.EQ.NYI)) VOL_VOX(I,J,K)=VOL_VOX(I,J,K)/2.0
        IF((NZI.GT.1).AND.((K.EQ.1).OR.(K.EQ.NZI))) VOL_VOX(I,J,K)=VOL_VOX(I,J,K)/2.0
        VMIX(IBM)=VMIX(IBM)+VOL_VOX(I,J,K)*VNORM(IBM)
      ENDDO ! I
    ENDDO ! J
  ENDDO ! K
  VOLDEN=0.0
  VOLERR=0.0
  DO IBM=1,NMIX
    VOLERR=MAX(VOLERR,ABS(VMIX(IBM)-VOLMIX(IBM)))
    VOLDEN=MAX(VOLERR,ABS(VOLMIX(IBM)))
  ENDDO
  VOLERR=VOLERR/VOLDEN
  DEALLOCATE(VMIX,VOLMIX)
  IF(IMPX.GT.0) THEN
    WRITE(6,'(42H VALPMA: Voxelization accuracy on volumes=,1P,E12.4,2h %)') VOLERR
  ENDIF
  !----
  !  Recover flux information
  !----
  ALLOCATE(FLXD(NUN),FNORM(NMIX,NGRP),FMIX(NMIX,NGRP))
  JPFLU=LCMGID(IPFLU,'FLUX')
  FNORM(:NMIX,:NGRP)=0.0D0
  DO IG=1,NGRP
    CALL LCMGDL(JPFLU,IG,FLXD)
    DO K=1,NREG
      IBM=MAT(K)
      IF((IBM.EQ.0).OR.(KFLX(K).EQ.0)) CYCLE
      FNORM(IBM,IG)=FNORM(IBM,IG)+FLXD(KFLX(K))*VOL(K)
    ENDDO
  ENDDO
  FMIX(:NMIX,:NGRP)=0.0D0
  DO K=1,NZI
    DO J=1,NYI
      DO I=1,NXI
        IBM=MAT_VOX(I,J,K)
        IF(IBM.EQ.0) CYCLE
        FMIX(IBM,:NGRP)=FMIX(IBM,:NGRP)+FLU_VOX(I,J,K,:NGRP)*VOL_VOX(I,J,K)*VNORM(IBM)
      ENDDO ! I
    ENDDO ! J
  ENDDO ! K
  FLXERR=0.0
  FLXDEN=0.0
  DO IBM=1,NMIX
    DO IG=1,NGRP
      FLXERR=MAX(FLXERR,ABS(FMIX(IBM,IG)-FNORM(IBM,IG)))
      FLXDEN=MAX(FLXDEN,ABS(FNORM(IBM,IG)))
    ENDDO
  ENDDO
  FLXERR=FLXERR/FLXDEN
  DO K=1,NZI
    DO J=1,NYI
      DO I=1,NXI
        IBM=MAT_VOX(I,J,K)
        IF(IBM.EQ.0) CYCLE
        FLU_VOX(I,J,K,:NGRP)=FLU_VOX(I,J,K,:NGRP)*REAL(FNORM(IBM,:NGRP)/FMIX(IBM,:NGRP))
      ENDDO ! I
    ENDDO ! J
  ENDDO ! K
  DEALLOCATE(FMIX,FNORM)
  IF(IMPX.GT.0) THEN
    WRITE(6,'(42H VALPMA: Voxelization accuracy on fluxes =,1P,E12.4,2h %)') FLXERR
  ENDIF
  !----
  !  Recover macrolib information
  !----
  IF(.NOT.C_ASSOCIATED(IPMAC)) GO TO 100
  CALL LCMGET(IPMAC,'STATE-VECTOR',ISTATE)
  IF(ISTATE(2).NE.NMIX) CALL XABORT('VALMPA: INCONSISTENT NMIX.')
  NBFIS=ISTATE(4)
  NGFF=ISTATE(16)
  ALLOCATE(SGD(NMIX,NGRP),PNORM(NMIX),PMIX(NMIX))
  JPMAC=LCMGID(IPMAC,'GROUP')
  PNORM(:NMIX)=0.0D0
  DO IG=1,NGRP
    CALL LCMGDL(JPFLU,IG,FLXD)
    KPMAC=LCMGIL(JPMAC,IG)
    CALL LCMLEN(KPMAC,'H-FACTOR',LENGT,ITYLCM)
    IF(LENGT.GT.0) THEN
      CALL LCMGET(KPMAC,'H-FACTOR',SGD(1,IG))
    ELSE
      WRITE(6,'(/47H VALPMA: *** WARNING *** NO H-FACTOR FOUND ON L, &
      & 24HCM. USE NU*SIGF INSTEAD.)')
      ALLOCATE(ZUFIS(NMIX,NBFIS))
      CALL LCMGET(KPMAC,'NUSIGF',ZUFIS)
      SGD(:NMIX,IG)=0.0
      DO IFISS=1,NBFIS
        SGD(:NMIX,IG)=SGD(:NMIX,IG)+ZUFIS(:NMIX,IFISS)
      ENDDO
      DEALLOCATE(ZUFIS)
    ENDIF
    DO K=1,NREG
      IBM=MAT(K)
      IF((IBM.EQ.0).OR.(KFLX(K).EQ.0)) CYCLE
      PNORM(IBM)=PNORM(IBM)+FLXD(KFLX(K))*VOL(K)*SGD(IBM,IG)
    ENDDO
  ENDDO
  !----
  !  Compute the uncorrected power distribution
  !----
  PMIX(:NMIX)=0.0D0
  POW_VOX(:NXI,:NYI,:NZI)=0.0
  DO IG=1,NGRP
    DO K=1,NZI
      DO J=1,NYI
        DO I=1,NXI
          IBM=MAT_VOX(I,J,K)
          IF(IBM.EQ.0) CYCLE
          POW_VOX(I,J,K)=POW_VOX(I,J,K)+FLU_VOX(I,J,K,IG)*SGD(IBM,IG)
        ENDDO ! I
      ENDDO ! J
    ENDDO ! K
  ENDDO ! IG
  DEALLOCATE(SGD)
  !----
  !  Apply fine power form factors (GFF option)
  !----
  IF(IMAPP.LT.2) GO TO 90
  IF(NGFF.EQ.0) CALL XABORT('VALPMA: MISSING GFF INFORMATION IN MACROLIB.')
  CALL LCMLEN(IPMAC,'GFF',LENGT,ITYLCM)
  IF(LENGT.EQ.0) THEN
    CALL LCMLIB(IPMAC)
    CALL XABORT('VALPMA: GFF DIRECTORY EXPECTED IN MACROLIB.')
  ENDIF
  CALL LCMSIX(IPMAC,'GFF',1)
  CALL LCMLEN(IPMAC,'GFF-GEOM-LST',LENGT,ITYLCM)
  IF(LENGT.EQ.0) THEN
    CALL LCMLIB(IPMAC)
    CALL XABORT('VALPMA: GFF-GEOM-LST LIST EXPECTED IN MACROLIB.')
  ENDIF
  JPMAC=LCMGID(IPMAC,'GFF-GEOM-LST')
  ALLOCATE(VOL_GFF(NMIX,NGFF),FLUX_GFF(NMIX,NGFF,NGRP),HFACT_GFF(NMIX,NGFF,NGRP), &
  & P_GFF(NGRP))
  CALL LCMLEN(IPMAC,'VOLUME',LENGT,ITYLCM)
  IF(LENGT.NE.NMIX*NGFF) CALL XABORT('VALPMA: INVALID VOLUME LENGTH IN GFF DIRECTORY.')
  CALL LCMGET(IPMAC,'VOLUME',VOL_GFF)
  CALL LCMGET(IPMAC,'NWT0',FLUX_GFF)
  CALL LCMLEN(IPMAC,'H-FACTOR',LENGT,ITYLCM)
  IF(LENGT.GT.0) THEN
    CALL LCMGET(IPMAC,'H-FACTOR',HFACT_GFF)
  ELSE
    CALL LCMGET(IPMAC,'NFTOT',HFACT_GFF)
  ENDIF
  DO IBM=1,NMIX
    CALL LCMLEL(JPMAC,IBM,LENGT,ITYLCM)
    IF(LENGT.EQ.0) CYCLE
    KPMAC=LCMGIL(JPMAC,IBM)
    CALL LCMSIX(KPMAC,'MACRO-GEOM',1)
    CALL LCMGET(KPMAC,'STATE-VECTOR',ISTATE)
    IF(ISTATE(3).GT.1) CALL XABORT('VALPMA: NO SYMMETRIES EXPECTED.')
    IF(ISTATE(5).NE.2) CALL XABORT('VALPMA: 2D MACRO-GEOMETRY EXPECTED.')
    IDIM=ISTATE(1)
    NZS=ISTATE(2)
    IMERG=ISTATE(4)
    ALLOCATE(NODE(IDIM,NZS),IREMIX(NZS),ITNODE(NZS))
    CALL LCMGET(KPMAC,'CENTER',CENTER)
    CALL LCMGET(KPMAC,'NODE',NODE)
    CALL LCMGET(KPMAC,'ITNODE',ITNODE)
    XMIN=HUGE(XMIN) ; XMAX=-HUGE(XMAX)
    YMIN=HUGE(YMIN) ; YMAX=-HUGE(YMAX)
    DO IM=1,NZS
      IF(ITNODE(IM).EQ.1) THEN
        XMIN=MIN(XMIN,NODE(1,IM))
        XMAX=MAX(XMAX,NODE(2,IM))
        YMIN=MIN(YMIN,NODE(3,IM))
        YMAX=MAX(YMAX,NODE(4,IM))
      ELSE
        DO I0=1,ITNODE(IM)
          XMIN=MIN(XMIN,NODE(2*I0-1,IM))
          XMAX=MAX(XMAX,NODE(2*I0-1,IM))
          YMIN=MIN(YMIN,NODE(2*I0,IM))
          YMAX=MAX(YMAX,NODE(2*I0,IM))
        ENDDO
      ENDIF
    ENDDO
    IF(IMERG.EQ.0) THEN
      DO IM=1,NZS
        IREMIX(IM)=IM
      ENDDO
    ELSE
      CALL LCMGET(KPMAC,'IREMIX',IREMIX)
    ENDIF
    IF(MAXVAL(IREMIX).NE.NGFF) CALL XABORT('VALPMA: INVALID NUMBER OF GFF VALUES.')
    CALL LCMSIX(KPMAC,' ',2)
    P_GFF(:NGRP)=0.0
    DO IG=1,NGRP
      DO IM=1,NGFF
        P_GFF(IG)=P_GFF(IG)+VOL_GFF(IBM,IM)*FLUX_GFF(IBM,IM,IG)*HFACT_GFF(IBM,IM,IG)
      ENDDO
    ENDDO
    ! Scan the voxels
    DO J=1,NYI
      IF((MYI(J).LT.YMIN).OR.(MYI(J).GT.YMAX)) CYCLE
      DO I=1,NXI
        IF((MXI(I).LT.XMIN).OR.(MXI(I).GT.XMAX)) CYCLE
        DO IM=1,NZS
          IF(ITNODE(IM).EQ.1) THEN
            LTEST=(MXI(I).GE.NODE(1,IM)).AND.(MXI(I).LE.NODE(2,IM)).AND. &
                & (MYI(J).GE.NODE(3,IM)).AND.(MYI(J).LE.NODE(4,IM))
          ELSE
            ALLOCATE(TLAMB(ITNODE(IM)))
            TLAMB=VALBAR(ITNODE(IM),NODE(1,IM),MXI(I),MYI(J))
            LTEST=.TRUE.
            DO I0=1,ITNODE(IM)
              LTEST=LTEST.AND.(TLAMB(I0).GE.-EPS)
            ENDDO
            DEALLOCATE(TLAMB)
          ENDIF
          IF(.NOT.LTEST) CYCLE
          DO K=1,NZI
            IF(MAT_VOX(I,J,K).NE.IBM) CYCLE
            IBM_GFF=IREMIX(IM)
            DO IG=1,NGRP
              PTOT=VOL_GFF(IBM,IBM_GFF)*FLUX_GFF(IBM,IBM_GFF,IG)*HFACT_GFF(IBM,IBM_GFF,IG)
              IF(PTOT.NE.0.0) POW_VOX(I,J,K)=POW_VOX(I,J,K)*PTOT/P_GFF(IG)
            ENDDO
          ENDDO ! K
        ENDDO ! IM
      ENDDO ! I
    ENDDO ! J
    DEALLOCATE(ITNODE,IREMIX,NODE)
  ENDDO
  DEALLOCATE(P_GFF,HFACT_GFF,FLUX_GFF,VOL_GFF)
  CALL LCMSIX(IPMAC,' ',2)
  !----
  !  Normalize the power distributions
  !----
  90 DO K=1,NZI
    DO J=1,NYI
      DO I=1,NXI
        IBM=MAT_VOX(I,J,K)
        IF(IBM.EQ.0) CYCLE
        PMIX(IBM)=PMIX(IBM)+POW_VOX(I,J,K)*VOL_VOX(I,J,K)*VNORM(IBM)
      ENDDO ! I
    ENDDO ! J
  ENDDO ! K
  POWERR=0.0
  POWDEN=0.0
  DO IBM=1,NMIX
    POWERR=MAX(POWERR,ABS(PMIX(IBM)-PNORM(IBM)))
    POWDEN=MAX(POWDEN,ABS(PNORM(IBM)))
  ENDDO
  POWERR=POWERR/POWDEN
  DO K=1,NZI
    DO J=1,NYI
      DO I=1,NXI
        IBM=MAT_VOX(I,J,K)
        IF(IBM.EQ.0) CYCLE
        POW_VOX(I,J,K)=POW_VOX(I,J,K)*REAL(PNORM(IBM)/PMIX(IBM))
      ENDDO ! I
    ENDDO ! J
  ENDDO ! K
  DEALLOCATE(PMIX,PNORM)
  !----
  !  Print voxelization accuracy
  !----
  IF(IMPX.GT.0) THEN
    WRITE(6,'(42H VALPMA: Voxelization accuracy on fluxes =,1P,E12.4,2h %)') FLXERR
    IF(IMAPP.GT.0) WRITE(6,'(42H VALPMA: Voxelization accuracy on powers =,1P,E12.4,2h %)') POWERR
  ENDIF
  !----
  !  Find the position of the hot spot
  !----
  VOX_XYZ(:4)=0.0
  IBM_MAX=0
  IF(IMAPP.GT.0) THEN
    DO K=1,NZI
      DO J=1,NYI
        DO I=1,NXI
          IBM=MAT_VOX(I,J,K)
          IF(IBM.EQ.0) CYCLE
          IF(POW_VOX(I,J,K).GT.VOX_XYZ(1)) THEN
            VOX_XYZ(1)=POW_VOX(I,J,K)
            VOX_XYZ(2)=MXI(I)
            VOX_XYZ(3)=MYI(J)
            VOX_XYZ(4)=MZI(K)
            IBM_MAX=IBM
          ENDIF
        ENDDO ! I
      ENDDO ! J
    ENDDO ! K
    IF(IMPX.GT.0) THEN
      WRITE(6,'(25H VALPMA: Hot spot in MIX=,I12/ &
                & 19X,6Hpower=,1P,E12.4/ &
                & 16X,9Hposition=,3E12.4,4H cm.)') IBM_MAX,VOX_XYZ(:4)
    ENDIF
  ENDIF
  !----
  !  Save the voxelized flux or the voxelized power distribution
  !----
  100 DEALLOCATE(FLXD,VOL,KFLX,MAT,MZI,MYI,MXI)
  IF(IMAPP.EQ.0) THEN
    JPVAL=LCMLID(IPVAL,'FLUX',NGRP)
    DO IG=1,NGRP
      CALL LCMPDL(JPVAL,IG,NXI*NYI*NZI,2,FLU_VOX(1,1,1,IG))
    ENDDO
  ELSE IF(IMAPP.GT.0) THEN
    CALL LCMPUT(IPVAL,'POWER',NXI*NYI*NZI,2,POW_VOX)
    CALL LCMPUT(IPVAL,'POW-VOX',4,2,VOX_XYZ)
  ENDIF
  DEALLOCATE(POW_VOX,VOL_VOX,MAT_VOX)
  RETURN
  !
  CONTAINS
    FUNCTION VALBAR(N, NODE, CX, CY) RESULT(TLAMB)
      ! Compute the barycentric coordinates of (CX,CY)
      INTEGER, INTENT(IN)   :: N         ! number of vertices
      REAL, INTENT(IN)  :: NODE(2*N)     ! polygon vertex coordinates
      REAL, INTENT(IN)  :: CX, CY        ! target point coordinates
      DOUBLE PRECISION :: TLAMB(N)       ! resulting normalized weights

      DOUBLE PRECISION, ALLOCATABLE :: R(:), ALPHA(:), W(:)
      DOUBLE PRECISION :: DX, DY, DX_NEXT, DY_NEXT, DOT, CROSS, TOTAL_WEIGHT
      INTEGER  :: I, IM1, IP1

      ALLOCATE(R(N), ALPHA(N), W(N))
      TLAMB(:N) = 0.0D0
      W = 0.0D0

      ! step 1: precompute distances (R) from (CX,CY) to all vertices
      DO I = 1, N
        R(I) = SQRT((NODE(2*I-1) - CX)**2 + (NODE(2*I) - CY)**2)
            
        ! ROBUSTNESS CHECK: IF POINT IS EXACTLY ON CORNER I
        IF(R(I) < 1.0E-12) THEN
          TLAMB = 0.0D0
          TLAMB(I) = 1.0D0
          RETURN
        ENDIF
      ENDDO

      ! step 2: compute signed angles (ALPHA) between adjacent vectors using atan2
      DO I = 1, N
        IP1 = I + 1; IF(IP1 > N) IP1 = 1 ! wrap around to first vertex
            
        ! vectors from (CX,CY) to CORNER(I) and CORNER(I+1)
        DX = NODE(2*I-1) - CX
        DY = NODE(2*I) - CY
        DX_NEXT = NODE(2*IP1-1) - CX
        DY_NEXT = NODE(2*IP1) - CY

        ! dot product and 2d cross product determinant
        DOT = DX * DX_NEXT + DY * DY_NEXT
        CROSS = DX * DY_NEXT - DY * DX_NEXT

        ! ATAN2 yields the exact signed angle between vectors in [-pi, pi]
        ALPHA(I) = ATAN2(CROSS, DOT)

        ! robustness check: if point lies precisely on the segment between I and I+1
        IF(ABS(CROSS) < 1.0E-12 .AND. DOT < 0.0D0) THEN
           TLAMB = 0.0D0
           TLAMB(I) = R(IP1) / (R(I) + R(IP1))
           TLAMB(IP1) = 1.0D0 - TLAMB(I)
           RETURN
        ENDIF
      ENDDO

      ! step 3: compute unnormalized TLAMB using the tangent of half-angles
      DO I = 1, N
        IM1 = I - 1; IF(IM1 < 1) IM1 = N ! wrap around to last vertex
            
        W(I) = (TAN(ALPHA(IM1) / 2.0D0) + TAN(ALPHA(I) / 2.0D0)) / R(I)
      ENDDO

      ! step 4: normalize TLAMB to sum up to 1.0
      TOTAL_WEIGHT = SUM(W)
      IF(ABS(TOTAL_WEIGHT) > 1.0E-12) THEN
        TLAMB = W / TOTAL_WEIGHT
      ELSE
        TLAMB = 0.0D0
      ENDIF
    END FUNCTION VALBAR
      !
END SUBROUTINE VALPMA
