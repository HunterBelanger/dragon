SUBROUTINE OUTVAL(IPGEO2,IPMAC1,IPMAC2,IPVAL,NBMIX,NL,NBFIS,NGRP,NALBP, &
& NGCOND,IGCOND,ZNORM,IMPX)
  !
  !-----------------------------------------------------------------------
  !
  !Purpose:
  ! Perform an homogenization based on a voxelized flux.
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
  ! IPGEO2  L_GEOM pointer to the macrogeometry containing INTG data.
  ! IPMAC1  L_MACROLIB pointer to the input macrolib.
  ! IPMAC2  L_MACROLIB pointer to the output extended macrolib.
  ! IPVAL   L_FVIEW pointer to the interpflux data structure.
  ! NBMIX   number of material mixtures.
  ! NL      scattering anisotropy.
  ! NBFIS   number of fissionable isotopes.
  ! NGRP    total number of energy groups.
  ! NALBP   number of physical albedos.
  ! NGCOND  number of macrogroups after energy condensation.
  ! IGCOND  limit of condensed groups.
  ! ZNORM   flux normalization factor.
  ! IMPX    print parameter (equal to zero for no print).
  !
  !-----------------------------------------------------------------------
  !
  USE GANLIB
  IMPLICIT NONE
  !----
  !  Subroutine arguments
  !----
  TYPE(C_PTR) IPGEO2,IPMAC1,IPMAC2,IPVAL
  INTEGER NBMIX,NL,NBFIS,NGRP,NALBP,NGCOND,IGCOND(NGCOND),IMPX
  DOUBLE PRECISION ZNORM
  !----
  !  Local variables
  !----
  TYPE(C_PTR) JPVAL
  INTEGER, PARAMETER :: NSTATE=40
  INTEGER ISTATE(NSTATE),I,J,K,IS,JS,KS,IXLG,IYLG,IZLG,NZS,IM,IUNK,IBM,IG, &
  & IM_KEEP,NMERGE,NZS_NEW,IDIM,IC,ILONG,ITYLCM
  REAL SXYZ(3),CENTER(2)
  LOGICAL L3D,LFV
  !----
  !  Allocatable arrays
  !----
  INTEGER, DIMENSION(:), ALLOCATABLE :: ITNODE,IREMIX,MAT_VOX,IDL_VOX,IHOM_VOX
  INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: MATXYZ
  REAL, DIMENSION(:), ALLOCATABLE :: MXI,MYI,MZI,VOL_VOX
  REAL, DIMENSION(:,:), ALLOCATABLE :: FLU_VOX
  REAL, DIMENSION(:,:,:,:), ALLOCATABLE :: FLUX
  REAL, DIMENSION(:,:), ALLOCATABLE :: NODE,ZNODE
  LOGICAL, DIMENSION(:), ALLOCATABLE :: FV
  !----
  !  Recover macrogeometry
  !----
  IF(.NOT.C_ASSOCIATED(IPGEO2)) THEN
    CALL XABORT('OUTVAL: MACROGEOMETRY IS NOT DEFINED.')
  ENDIF
  CALL LCMGET(IPGEO2,'STATE-VECTOR',ISTATE)
  IF(ISTATE(1).NE.31) CALL XABORT('OUTVAL: INVALID TYPE OF MACROGEOMETRY.')
  CALL LCMSIX(IPGEO2,'MACRO-GEOM',1)
    CALL LCMGET(IPGEO2,'STATE-VECTOR',ISTATE)
    IDIM=ISTATE(1)
    NZS=ISTATE(2)
    NMERGE=ISTATE(4)
    L3D=(ISTATE(5).EQ.3)
    IF(NMERGE.GT.0) THEN
      ALLOCATE(IREMIX(NZS))
      CALL LCMGET(IPGEO2,'IREMIX',IREMIX)
    ENDIF
    ALLOCATE(FV(IDIM/2),NODE(IDIM,NZS),ITNODE(NZS))
    CALL LCMGET(IPGEO2,'ITNODE',ITNODE)
    CALL LCMGET(IPGEO2,'NODE',NODE)
    IF(L3D) THEN
      ALLOCATE(ZNODE(2,NZS))
      CALL LCMGET(IPGEO2,'ZNODE',ZNODE)
    ENDIF
    IF(IMPX.GT.0) WRITE(6,200) ISTATE(:5)
  CALL LCMSIX(IPGEO2,' ',2)
  !----
  !  Recover voxelized information
  !----
  CALL LCMGET(IPVAL,'STATE-VECTOR',ISTATE)
  IF(ISTATE(1).NE.NGRP) CALL XABORT('OUTVAL: invalid number of groups.')
  IXLG=ISTATE(2)
  IYLG=ISTATE(3)
  IZLG=ISTATE(4)
  ALLOCATE(MAT_VOX(IXLG*IYLG*IZLG),IHOM_VOX(IXLG*IYLG*IZLG),VOL_VOX(IXLG*IYLG*IZLG), &
  & FLU_VOX(IXLG*IYLG*IZLG,NGRP))
  ALLOCATE(MXI(IXLG),MYI(IYLG),MZI(IZLG),MATXYZ(IXLG,IYLG,IZLG),FLUX(IXLG,IYLG,IZLG,NGRP))
  CALL LCMGET(IPVAL,'SXYZ',SXYZ)
  CALL LCMGET(IPVAL,'MXI',MXI)
  CALL LCMLEN(IPVAL,'MYI',ILONG,ITYLCM)
  IF(ILONG.GT.0) THEN
    CALL LCMGET(IPVAL,'MYI',MYI)
  ELSE
    MYI(1)=0.0
  ENDIF
  CALL LCMLEN(IPVAL,'MZI',ILONG,ITYLCM)
  IF(ILONG.GT.0) THEN
    CALL LCMGET(IPVAL,'MZI',MZI)
  ELSE
    MZI(1)=0.0
  ENDIF
  CALL LCMGET(IPVAL,'MATXYZ',MATXYZ)
  JPVAL=LCMGID(IPVAL,'FLUX')
  DO IG=1,NGRP
    CALL LCMGDL(JPVAL,IG,FLUX(1,1,1,IG))
  ENDDO
  IUNK=0
  DO K=1,IZLG
    DO J=1,IYLG
      DO I=1,IXLG
        IBM=MATXYZ(I,J,K)
        IF(IBM.EQ.0) CYCLE
        IM_KEEP=0
        IS=0 ; JS=0 ; KS=0
        DO IM=1,NZS
          IF(ITNODE(IM).EQ.1) THEN
            IF(IDIM.LT.4) CALL XABORT('OUTVAL: NODE OVERFLOW(1).')
            IS=I
            IF((MXI(I).GE.NODE(1,IM)).AND.(MXI(I).LE.NODE(2,IM))) GO TO 10
            CYCLE
            10 JS=J
            IF((MYI(J).GE.NODE(3,IM)).AND.(MYI(J).LE.NODE(4,IM))) GO TO 20
            CYCLE
          ELSE IF(ITNODE(IM).EQ.2) THEN
            CALL XABORT('OUTVAL: INVALID ITNODE VALUE.')
          ELSE IF(ITNODE(IM).EQ.3) THEN
            IF(IDIM.LT.6) CALL XABORT('OUTVAL: NODE OVERFLOW(2).')
            FV(1)=OUT_CONTAINS(NODE(1,IM), NODE(3,IM), NODE(5,IM), MXI(I), MYI(J))
            IF(.NOT.FV(1)) CYCLE
            IS=I ; JS=J
          ELSE IF(ITNODE(IM).EQ.4) THEN
            IF(IDIM.LT.8) CALL XABORT('OUTVAL: NODE OVERFLOW(3).')
            FV(1)=OUT_CONTAINS(NODE(1,IM), NODE(3,IM), NODE(5,IM), MXI(I), MYI(J))
            FV(2)=OUT_CONTAINS(NODE(1,IM), NODE(5,IM), NODE(7,IM), MXI(I), MYI(J))
            IF((.NOT.FV(1)).AND.(.NOT.FV(2))) CYCLE
            IS=I ; JS=J
          ELSE
            IF(IDIM.LT.2*ITNODE(IM)) CALL XABORT('OUTVAL: NODE OVERFLOW(4).')
            CENTER(:2)=COMPUTE_CENTROID(NODE,ITNODE(IM))
            DO IC=1,ITNODE(IM)-1
              FV(IC)=OUT_CONTAINS(NODE(2*IC-1,IM), NODE(2*IC+1,IM), CENTER, MXI(I), MYI(J))
            ENDDO
            FV(ITNODE(IM))=OUT_CONTAINS(NODE(2*ITNODE(IM)-1,IM), NODE(1,IM), CENTER, MXI(I), MYI(J))
            LFV=.TRUE.
            DO IC=1,ITNODE(IM)
              LFV=LFV.AND.(.NOT.FV(IC))
            ENDDO
            IF(LFV) CYCLE
            IS=I ; JS=J
          ENDIF
          20 IF(L3D) THEN
            KS=K
            IF((MZI(K).GE.ZNODE(1,IM)).AND.(MZI(K).LE.ZNODE(2,IM))) GO TO 30
            CYCLE
          ELSE
            KS=K
          ENDIF
          30 IM_KEEP=IM
          EXIT
        ENDDO ! IM
        IF((IS.EQ.0).OR.(JS.EQ.0.).OR.(KS.EQ.0)) CYCLE
        IUNK=IUNK+1
        MAT_VOX(IUNK)=IBM
        IF(IM_KEEP.GT.NZS) call XABORT('OUTVAL: IM overflow.')
        IHOM_VOX(IUNK)=IM_KEEP
        VOL_VOX(IUNK)=SXYZ(1)*SXYZ(2)*SXYZ(3)
        IF((I.EQ.1).OR.(I.EQ.IXLG)) VOL_VOX(IUNK)=VOL_VOX(IUNK)/2.0
        IF((J.EQ.1).OR.(J.EQ.IYLG)) VOL_VOX(IUNK)=VOL_VOX(IUNK)/2.0
        IF((IZLG.GT.1).AND.((K.EQ.1).OR.(K.EQ.IZLG))) VOL_VOX(IUNK)=VOL_VOX(IUNK)/2.0
        FLU_VOX(IUNK,:)=FLUX(IS,JS,KS,:)*REAL(ZNORM)
      ENDDO ! I
    ENDDO ! J
  ENDDO ! K
  DEALLOCATE(FLUX,MATXYZ,MZI,MYI,MXI)
  IF(L3D) DEALLOCATE(ZNODE)
  DEALLOCATE(ITNODE,NODE,FV)
  !----
  !  Remix homogenized indices
  !----
  IF(NMERGE.GT.0) THEN
    NZS_NEW=0
    DO K=1,IUNK
      IM=IHOM_VOX(K)
      IF(IM.GT.0) THEN
        IF(IM.GT.NZS) CALL XABORT('OUTVAL: IHOM_VOX OVERFLOW.')
        IHOM_VOX(K)=IREMIX(IM)
        NZS_NEW=MAX(NZS_NEW,IHOM_VOX(K))
      ENDIF
    ENDDO
    DEALLOCATE(IREMIX)
    IF(NZS_NEW.NE.NMERGE) CALL XABORT('OUTVAL: INVALID NMERGE.')
  ELSE
    NMERGE=NZS
  ENDIF
  !----
  !  Perform homogenization and condensation
  !----
  IF(IUNK.GT.0) THEN
    ALLOCATE(IDL_VOX(IUNK))
    DO I=1,IUNK
      IDL_VOX(I)=I
    ENDDO
    CALL OUTAUX(IPMAC1,IPMAC2,NBMIX,NL,NBFIS,NGRP,IUNK,IXLG*IYLG*IZLG,NALBP, &
    & NMERGE,NGCOND,MAT_VOX,VOL_VOX,IDL_VOX,FLU_VOX,IHOM_VOX,IGCOND,IMPX)
    DEALLOCATE(IDL_VOX)
  ENDIF
  DEALLOCATE(FLU_VOX,VOL_VOX,IHOM_VOX,MAT_VOX)
  200 FORMAT(/22H MACROGEOMETRY OPTIONS/1X,21(1H-)/ &
  & 7H IDIM  ,I8,34H   (FIRST DIMENSION OF ARRAY NODE)/ &
  & 7H NZS   ,I8,23H   (NUMBER OF MIXTURES)/ &
  & 7H ISYM  ,I8,39H   (=0/1/2/3: UNDEFINED/NONE/REFL/ROTA)/ &
  & 7H NMERGE,I8,33H   (=0/NUMBER OF MERGED MIXTURES)/ &
  & 7H IDIM  ,I8,16H   (=2/3: 2D/3D))
  RETURN
  !
  CONTAINS
    FUNCTION OUT_CONTAINS(AXY, BXY, CXY, X, Y) RESULT(FVALUE)
      REAL, INTENT(IN) :: AXY(2),BXY(2),CXY(2),X,Y
      LOGICAL FVALUE
      DOUBLE PRECISION DET
      !
      DET = (BXY(1) - AXY(1)) * (CXY(2) - AXY(2)) - (BXY(2) - AXY(2)) * (CXY(1) - AXY(1))
      FVALUE = DET * ((BXY(1) - AXY(1)) * (Y - AXY(2)) - (BXY(2) - AXY(2)) * (X - AXY(1))) >= 0.0D0 .AND. &
             & DET * ((CXY(1) - BXY(1)) * (Y - BXY(2)) - (CXY(2) - BXY(2)) * (X - BXY(1))) >= 0.0D0 .AND. &
             & DET * ((AXY(1) - CXY(1)) * (Y - CXY(2)) - (AXY(2) - CXY(2)) * (X - CXY(1))) >= 0.0D0
    END FUNCTION OUT_CONTAINS
    !
    FUNCTION COMPUTE_CENTROID(P, NUM_PTS) RESULT(CXY)
        REAL, INTENT(IN) :: P(2*NUM_PTS)
        INTEGER, INTENT(IN) :: NUM_PTS
        REAL :: CXY(2), SIGNED_AREA, TEMP_AREA, CXY_ACC(2)
        INTEGER :: I, J
        !
        SIGNED_AREA = 0.0
        CXY_ACC(:2) = 0.0
        DO I = 1, NUM_PTS
          J = MOD(I, NUM_PTS) + 1  ! next vertex index (wraps around)
          TEMP_AREA = (P((I-1)*2+1) * P(J*2)) - (P((J-1)*2+1) * P(I*2))
          SIGNED_AREA = SIGNED_AREA + TEMP_AREA
          CXY_ACC(1) = CXY_ACC(1) + (P((I-1)*2+1) + P((J-1)*2+1)) * TEMP_AREA
          CXY_ACC(2) = CXY_ACC(2) + (P(I*2) + P(J*2)) * TEMP_AREA
        ENDDO
        IF (ABS(SIGNED_AREA) > 1E-5) THEN
          CXY(:2) = CXY_ACC(:2) / (3.0 * SIGNED_AREA)
        ELSE
          ! fallback to simple vertex average if area is degenerate
          DO I = 1, NUM_PTS
            CXY_ACC(1) = CXY_ACC(1) + P((I-1)*2+1)
            CXY_ACC(2) = CXY_ACC(2) + P(I*2)
          ENDDO
          CXY(:2) = CXY_ACC(:2) / REAL(NUM_PTS)
        ENDIF
    END FUNCTION COMPUTE_CENTROID
END SUBROUTINE OUTVAL
