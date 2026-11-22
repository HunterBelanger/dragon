!-----------------------------------------------------------------------
!
! Purpose:
!   Compute the flux solution of the angular discontinuous Galerkin (GN)
!   method over the Cartesian (1D, 2D or 3D) spatial domain, for all the
!   angular patches. Albedo, reflective (mirror patch) and translation
!   boundary conditions.
!
! Copyright:
!  Copyright (C) 2026 Ecole Polytechnique de Montreal
!  This library is free software; you can redistribute it and/or
!  modify it under the terms of the GNU Lesser General Public
!  License as published by the Free Software Foundation; either
!  version 2.1 of the License, or (at your option) any later version
!
! Author(s): C. Bienvenue
!
!-----------------------------------------------------------------------
!
MODULE GNFCD_MOD

  USE GNSWC_MOD
  USE GNBTE_MOD, ONLY : GNINVP
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: GNFCD

CONTAINS

  SUBROUTINE GNFCD(NUN,NGEFF,IMPX,INCONV,NGIND,NDIM,LX,LY,LZ,IELEM,NM,NMX,NQ,NSCT,NPATCH,NMAT,MAT,VOL,TOTAL, &
  & NCODE,ZCODE,QEXT,DELX,DELY,DELZ,CST,WX,ISGN,MRM,MLLF,MLL,DMAT,RFL,LFIXUP,ISBS,MAXLQ,NBST,ISBSM,BS, &
  & LINVG,ICONF,INVP,MCELL,FUNKNO)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Sweep all the angular patches, octant by octant, for all the
    !   energy groups processed in parallel.
    !
    ! Parameters: input
    !   NUN     total number of unknowns per group.
    !   NGEFF   number of energy groups processed in parallel.
    !   IMPX    print flag.
    !   INCONV  energy group convergence flag (.FALSE. if converged).
    !   NGIND   energy group indices.
    !   NDIM    number of spatial dimensions.
    !   LX      number of elements along the X axis.
    !   LY      number of elements along the Y axis.
    !   LZ      number of elements along the Z axis.
    !   IELEM   (order+1) of the spatial approximation polynomial.
    !   NM      number of spatial moments in a cell.
    !   NMX     number of spatial moments on a cell face.
    !   NQ      number of local angular functions per patch.
    !   NSCT    number of spherical harmonics moments of the flux.
    !   NPATCH  number of angular patches.
    !   NMAT    number of mixtures.
    !   MAT     mixture index of each element.
    !   VOL     element volumes.
    !   TOTAL   total macroscopic cross sections.
    !   NCODE   boundary condition indices.
    !   ZCODE   albedos.
    !   QEXT    spherical harmonics moments of the source.
    !   DELX    element widths along the X axis.
    !   DELY    element widths along the Y axis.
    !   DELZ    element widths along the Z axis.
    !   CST     Legendre normalization constants.
    !   WX      spatial closure relation weighting factors.
    !   ISGN    signs of the direction cosines in each patch.
    !   MRM     mirror patch indices.
    !   MLLF    moment-to-patch matrices.
    !   MLL     patch-to-moment matrices.
    !   DMAT    streaming matrices.
    !   RFL     reflection matrices.
    !   LFIXUP  flag to enable the negative flux fixup.
    !   ISBS    flag set to 1 if boundary sources are present.
    !   MAXLQ   number of values describing a boundary source.
    !   NBST    number of boundary sources.
    !   ISBSM   boundary source index per face, patch and group.
    !   BS      patch-local components of the boundary sources.
    !   LINVG   flag set to use the inverses of the cell matrices of each
    !           group.
    !   ICONF   configuration index of each element.
    !   INVP    inverses of the cell matrices of each group (dummy
    !           arrays of size zero if LINVG is false).
    !   MCELL   number of elements per axis in a macro-cell of the KBA
    !           wavefront sweep (=0 to sweep each patch over the whole
    !           domain). With the KBA sweep, the macro-cells of a wavefront
    !           and the groups are swept in parallel, the patches of an
    !           octant being swept in sequence for each macro-cell: the
    !           result does not depend on the number of threads.
    !
    ! Parameters: input/output
    !   FUNKNO  spherical harmonics moments of the flux and boundary
    !           fluxes.
    !
    !-----------------------------------------------------------------------
    !$ USE OMP_LIB
    INTEGER, INTENT(IN) :: NUN,NGEFF,IMPX,NGIND(NGEFF),NDIM,LX,LY,LZ,IELEM,NM,NMX,NQ,NSCT,NPATCH,NMAT, &
    & MAT(LX*LY*LZ),NCODE(6),ISGN(3,NPATCH),MRM(NPATCH,NDIM),ISBS,MAXLQ,NBST,ISBSM(2*NDIM,NPATCH,NGEFF)
    LOGICAL, INTENT(IN) :: INCONV(NGEFF),LFIXUP,LINVG(NGEFF)
    INTEGER, INTENT(IN) :: ICONF(LX,LY,LZ),MCELL
    TYPE(GNINVP), INTENT(IN) :: INVP(NGEFF)
    REAL, INTENT(IN) :: VOL(LX*LY*LZ),TOTAL(0:NMAT,NGEFF),ZCODE(6),QEXT(NUN,NGEFF),DELX(LX),DELY(LY),DELZ(LZ), &
    & CST(IELEM),WX(IELEM+1),BS(MAXLQ,NBST)
    DOUBLE PRECISION, INTENT(IN) :: MLLF(NSCT,NQ,NPATCH),MLL(NSCT,NQ,NPATCH),DMAT(NQ,NQ,NDIM,NPATCH), &
    & RFL(NQ,NQ,NPATCH,NDIM)
    REAL, INTENT(INOUT) :: FUNKNO(NUN,NGEFF)
    ! LOCAL VARIABLES
    INTEGER, PARAMETER :: IUNOUT=6
    INTEGER :: LFLX,L1,L2,L3,IG,IOCT,ISX,ISY,ISZ,NK,IK,K,KP,D,NC,ITID,ISG(3),IOF,ISBSK(6),IBLK(2,3), &
    & NBX,NBY,NBZ,NWAVE,NBLK,IW,IB,JB,BX,BY,BZ,NWMAX
    INTEGER, ALLOCATABLE, DIMENSION(:) :: KLIST,IWST
    INTEGER, ALLOCATABLE, DIMENSION(:,:) :: IWBLK
    REAL :: ZIN(3)
    REAL, ALLOCATABLE, DIMENSION(:,:,:,:,:,:) :: FLUX,XNI,XNJ,XNK
    !----
    ! INDEX VARIABLES
    !----
    LFLX=NM*NSCT*LX*LY*LZ
    L1=NQ*NMX*LY*LZ*NPATCH
    L2=0
    L3=0
    IF(NDIM.GE.2) L2=NQ*NMX*LX*LZ*NPATCH
    IF(NDIM.EQ.3) L3=NQ*NMX*LX*LY*NPATCH
    ! THE UNKNOWN VECTOR MAY BE LONGER THAN LFLX+L1+L2+L3 (DOUBLE HETEROGENEITY)
    IF(LFLX+L1+L2+L3.GT.NUN) CALL XABORT('GNFCD: INCONSISTENT NUMBER OF UNKNOWNS.')
    !----
    ! EXTRACT BOUNDARY FLUXES
    !----
    ALLOCATE(FLUX(NM,NSCT,LX,LY,LZ,NGEFF),XNI(NQ,NMX,LY,LZ,NPATCH,NGEFF),XNJ(NQ,NMX,LX,LZ,NPATCH,NGEFF), &
    & XNK(NQ,NMX,LX,LY,NPATCH,NGEFF),KLIST(NPATCH))
    FLUX(:,:,:,:,:,:)=0.0
    XNJ(:,:,:,:,:,:)=0.0
    XNK(:,:,:,:,:,:)=0.0
    XNI(:,:,:,:,:,:)=RESHAPE(FUNKNO(LFLX+1:LFLX+L1,:NGEFF),(/ NQ,NMX,LY,LZ,NPATCH,NGEFF /))
    IF(NDIM.GE.2) XNJ(:,:,:,:,:,:)=RESHAPE(FUNKNO(LFLX+L1+1:LFLX+L1+L2,:NGEFF),(/ NQ,NMX,LX,LZ,NPATCH,NGEFF /))
    IF(NDIM.EQ.3) XNK(:,:,:,:,:,:)=RESHAPE(FUNKNO(LFLX+L1+L2+1:LFLX+L1+L2+L3,:NGEFF), &
    & (/ NQ,NMX,LX,LY,NPATCH,NGEFF /))
    !----
    ! KBA MACRO-CELLS: BLOCKS OF EACH WAVEFRONT IN THE SWEEP ORDER (BLOCK
    ! COORDINATES COUNTED FROM THE INCOMING FACES)
    !----
    NBX=1
    NBY=1
    NBZ=1
    IF(MCELL.GT.0) THEN
      NBX=(LX+MCELL-1)/MCELL
      IF(NDIM.GE.2) NBY=(LY+MCELL-1)/MCELL
      IF(NDIM.EQ.3) NBZ=(LZ+MCELL-1)/MCELL
    ENDIF
    NWAVE=NBX+NBY+NBZ-2
    NBLK=NBX*NBY*NBZ
    ALLOCATE(IWST(NWAVE+1),IWBLK(3,NBLK))
    IB=0
    DO IW=1,NWAVE
      IWST(IW)=IB+1
      DO BZ=1,NBZ
        DO BY=1,NBY
          BX=IW+2-BY-BZ
          IF((BX.LT.1).OR.(BX.GT.NBX)) CYCLE
          IB=IB+1
          IWBLK(:,IB)=(/ BX, BY, BZ /)
        ENDDO
      ENDDO
    ENDDO
    IWST(NWAVE+1)=IB+1
    IF(IB.NE.NBLK) CALL XABORT('GNFCD: INVALID KBA WAVEFRONTS.')
    NWMAX=0
    DO IW=1,NWAVE
      NWMAX=MAX(NWMAX,IWST(IW+1)-IWST(IW))
    ENDDO
    !----
    ! LOOP OVER OCTANTS (SAME ORDER AS IN THE SN SOLVER: SX VARIES FIRST)
    !----
    DO IOCT=1,8
      ISX=2*MOD(IOCT-1,2)-1
      ISY=2*MOD((IOCT-1)/2,2)-1
      ISZ=2*((IOCT-1)/4)-1
      IF((NDIM.LT.2).AND.(ISY.LT.0)) CYCLE
      IF((NDIM.LT.3).AND.(ISZ.LT.0)) CYCLE
      NK=0
      DO K=1,NPATCH
        IF((ISGN(1,K).EQ.ISX).AND.(ISGN(2,K).EQ.ISY).AND.(ISGN(3,K).EQ.ISZ)) THEN
          NK=NK+1
          KLIST(NK)=K
        ENDIF
      ENDDO
      IF(NK.EQ.0) CYCLE
      ISG(:)=(/ ISX,ISY,ISZ /)
      !----
      ! INCOMING BOUNDARY FLUXES FROM THE MIRROR PATCHES (NON-TRANSLATION
      ! BOUNDARY CONDITIONS)
      !----
      DO IG=1,NGEFF
        IF(.NOT.INCONV(IG)) CYCLE
        DO IK=1,NK
          K=KLIST(IK)
          DO D=1,NDIM
            IF(ISG(D).GT.0) THEN
              NC=NCODE(2*D-1)
            ELSE
              NC=NCODE(2*D)
            ENDIF
            IF(NC.EQ.4) CYCLE
            KP=MRM(K,D)
            SELECT CASE(D)
            CASE(1)
              CALL GNREFL(NQ,NMX*LY*LZ,RFL(:,:,K,D),XNI(:,:,:,:,KP,IG),XNI(:,:,:,:,K,IG))
            CASE(2)
              CALL GNREFL(NQ,NMX*LX*LZ,RFL(:,:,K,D),XNJ(:,:,:,:,KP,IG),XNJ(:,:,:,:,K,IG))
            CASE(3)
              CALL GNREFL(NQ,NMX*LX*LY,RFL(:,:,K,D),XNK(:,:,:,:,KP,IG),XNK(:,:,:,:,K,IG))
            END SELECT
          ENDDO
        ENDDO
      ENDDO
      ! ALBEDOS OF THE INCOMING FACES
      DO D=1,3
        IOF=2*D-1
        IF(ISG(D).LT.0) IOF=2*D
        ZIN(D)=ZCODE(IOF)
      ENDDO
      !----
      ! SWEEP THE PATCHES OF THE OCTANT
      !----
      IF(MCELL.EQ.0) THEN
        ! EACH PATCH IS SWEPT OVER THE WHOLE DOMAIN
        IBLK(:,1)=(/ 1, LX /)
        IBLK(:,2)=(/ 1, LY /)
        IBLK(:,3)=(/ 1, LZ /)
        !$OMP PARALLEL DO SCHEDULE(DYNAMIC) COLLAPSE(2) DEFAULT(SHARED) PRIVATE(IG,IK,K,ITID,ISBSK) &
        !$OMP REDUCTION(+:FLUX)
        DO IG=1,NGEFF
          DO IK=1,NK
            IF(.NOT.INCONV(IG)) CYCLE
            K=KLIST(IK)
            ITID=0
            !$ ITID=OMP_GET_THREAD_NUM()
            IF(IMPX.GT.5) WRITE(IUNOUT,500) ITID,NGIND(IG),K
            ISBSK(:)=0
            IF(ISBS.EQ.1) ISBSK(1:2*NDIM)=ISBSM(:,K,IG)
            CALL GNSWC(NDIM,LX,LY,LZ,IBLK,IELEM,NM,NMX,NQ,NSCT,NMAT,MAT,TOTAL(0:NMAT,IG),VOL,DELX,DELY,DELZ,CST,WX, &
            & ISGN(:,K),ZIN,DMAT(:,:,:,K),MLLF(:,:,K),MLL(:,:,K),QEXT(1:LFLX,IG),LFIXUP,ISBS,MAXLQ,NBST,ISBSK,BS, &
            & LINVG(IG),ICONF,INVP(IG)%A(:,:,:,K),FLUX(:,:,:,:,:,IG),XNI(:,:,:,:,K,IG),XNJ(:,:,:,:,K,IG), &
            & XNK(:,:,:,:,K,IG))
          ENDDO
        ENDDO
        !$OMP END PARALLEL DO
      ELSE
        ! KBA WAVEFRONT SWEEP OF THE MACRO-CELLS. TWO BLOCKS OF A WAVEFRONT
        ! SHARE NO ROW OF ELEMENTS ALONG ANY AXIS.
        DO IW=1,NWAVE
          !$OMP PARALLEL DO SCHEDULE(DYNAMIC) COLLAPSE(2) DEFAULT(SHARED) &
          !$OMP PRIVATE(IG,JB,IB,BX,BY,BZ,IBLK,IK,K,ITID,ISBSK)
          DO IG=1,NGEFF
            DO JB=1,NWMAX
              IF(.NOT.INCONV(IG)) CYCLE
              IB=IWST(IW)+JB-1
              IF(IB.GE.IWST(IW+1)) CYCLE
              BX=IWBLK(1,IB)
              BY=IWBLK(2,IB)
              BZ=IWBLK(3,IB)
              IF(ISX.LT.0) BX=NBX+1-BX
              IF(ISY.LT.0) BY=NBY+1-BY
              IF(ISZ.LT.0) BZ=NBZ+1-BZ
              IBLK(:,1)=(/ (BX-1)*MCELL+1, MIN(BX*MCELL,LX) /)
              IBLK(:,2)=(/ 1, LY /)
              IBLK(:,3)=(/ 1, LZ /)
              IF(NDIM.GE.2) IBLK(:,2)=(/ (BY-1)*MCELL+1, MIN(BY*MCELL,LY) /)
              IF(NDIM.EQ.3) IBLK(:,3)=(/ (BZ-1)*MCELL+1, MIN(BZ*MCELL,LZ) /)
              ITID=0
              !$ ITID=OMP_GET_THREAD_NUM()
              DO IK=1,NK
                K=KLIST(IK)
                IF(IMPX.GT.5) WRITE(IUNOUT,500) ITID,NGIND(IG),K
                ISBSK(:)=0
                IF(ISBS.EQ.1) ISBSK(1:2*NDIM)=ISBSM(:,K,IG)
                CALL GNSWC(NDIM,LX,LY,LZ,IBLK,IELEM,NM,NMX,NQ,NSCT,NMAT,MAT,TOTAL(0:NMAT,IG),VOL,DELX,DELY,DELZ,CST,WX, &
                & ISGN(:,K),ZIN,DMAT(:,:,:,K),MLLF(:,:,K),MLL(:,:,K),QEXT(1:LFLX,IG),LFIXUP,ISBS,MAXLQ,NBST,ISBSK,BS, &
                & LINVG(IG),ICONF,INVP(IG)%A(:,:,:,K),FLUX(:,:,:,:,:,IG),XNI(:,:,:,:,K,IG),XNJ(:,:,:,:,K,IG), &
                & XNK(:,:,:,:,K,IG))
              ENDDO
            ENDDO
          ENDDO
          !$OMP END PARALLEL DO
        ENDDO
      ENDIF
    ENDDO
    !----
    ! SAVE FLUXES
    !----
    DO IG=1,NGEFF
      IF(.NOT.INCONV(IG)) CYCLE
      FUNKNO(1:LFLX,IG)=RESHAPE(FLUX(:,:,:,:,:,IG),(/ LFLX /))
      FUNKNO(LFLX+1:LFLX+L1,IG)=RESHAPE(XNI(:,:,:,:,:,IG),(/ L1 /))
      IF(NDIM.GE.2) FUNKNO(LFLX+L1+1:LFLX+L1+L2,IG)=RESHAPE(XNJ(:,:,:,:,:,IG),(/ L2 /))
      IF(NDIM.EQ.3) FUNKNO(LFLX+L1+L2+1:LFLX+L1+L2+L3,IG)=RESHAPE(XNK(:,:,:,:,:,IG),(/ L3 /))
    ENDDO
    DEALLOCATE(IWBLK,IWST,KLIST,XNK,XNJ,XNI,FLUX)
    RETURN
500 FORMAT(" GNFCD: thread=",I8," --->(group=",I4," patch=",I6,")")
  END SUBROUTINE GNFCD

  SUBROUTINE GNREFL(NQ,NF,RFL,XSRC,XDST)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Reflect the boundary fluxes of a mirror patch.
    !
    ! Parameters: input
    !   NQ      number of local angular functions per patch.
    !   NF      number of face unknowns per local angular function.
    !   RFL     reflection matrix.
    !   XSRC    boundary fluxes of the mirror patch.
    !
    ! Parameters: output
    !   XDST    incoming boundary fluxes of the patch.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NQ,NF
    DOUBLE PRECISION, INTENT(IN) :: RFL(NQ,NQ)
    REAL, INTENT(IN) :: XSRC(NQ,NF)
    REAL, INTENT(OUT) :: XDST(NQ,NF)
    DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:) :: DXSRC
    !
    ALLOCATE(DXSRC(NQ,NF))
    DXSRC(:NQ,:NF)=XSRC(:NQ,:NF)
    XDST(:NQ,:NF)=REAL(MATMUL(RFL(:NQ,:NQ),DXSRC(:NQ,:NF)))
    DEALLOCATE(DXSRC)
  END SUBROUTINE GNREFL

END MODULE GNFCD_MOD
