!-----------------------------------------------------------------------
!
! Purpose:
!   Compute the flux solution of the angular discontinuous Galerkin (GN)
!   method over a 2D or 3D hexagonal spatial domain, for all the angular
!   patches. Each hexagon is split into three lozenges, themselves split
!   into sub-lozenges, and the cell equations are solved in the 
!   reference frame of each lozenge. Void radial boundary conditions; 
!   albedo, reflective (mirror patch) and translation boundary conditions 
!   on the Z faces.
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
MODULE GNFHD_MOD

  USE GNBTE_MOD
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: GNFHD

CONTAINS

  SUBROUTINE GNFHD(NUN,NGEFF,IMPX,INCONV,NGIND,NDIM,NHEX,LZ,ISPLH,IELEM,NM,NMX,NQ,NSCT,NPATCH,NMAT,MAT,VOL, &
  & TOTAL,NCODE,ZCODE,QEXT,DELZ,SIDE,CST,WX,ISGN,IHSEC,ISGH,MRMZ,MLLF,MLL,NXH,NYH,NZ,RFLZ,LOZSWP,H2CMAP, &
  & LFIXUP,LINVG,ICONF,INVP,ZRAD,MRMH,RFLH,FUNKNO)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Sweep all the angular patches, sector by sector (sextants of the XY
    !   plane in 2D, dodecants in 3D), with wavefronts over the hexagons.
    !
    ! Parameters: input
    !   NUN     total number of unknowns per group.
    !   NGEFF   number of energy groups processed in parallel.
    !   IMPX    print flag.
    !   INCONV  energy group convergence flag (.FALSE. if converged).
    !   NGIND   energy group indices.
    !   NDIM    number of spatial dimensions (2 or 3).
    !   NHEX    number of hexagons in a plane.
    !   LZ      number of planes (=1 in 2D).
    !   ISPLH   splitting index of the lozenges.
    !   IELEM   (order+1) of the spatial approximation polynomial.
    !   NM      number of spatial moments in a cell.
    !   NMX     number of spatial moments on a cell face.
    !   NQ      number of local angular functions per patch.
    !   NSCT    number of spherical harmonics moments of the flux.
    !   NPATCH  number of angular patches.
    !   NMAT    number of mixtures.
    !   MAT     mixture index of each sub-lozenge.
    !   VOL     volume of each sub-lozenge.
    !   TOTAL   total macroscopic cross sections.
    !   NCODE   boundary condition indices.
    !   ZCODE   albedos.
    !   QEXT    spherical harmonics moments of the source.
    !   DELZ    widths of the planes.
    !   SIDE    side of the sub-lozenges.
    !   CST     Legendre normalization constants.
    !   WX      spatial closure relation weighting factors.
    !   ISGN    signs of the direction cosines in each patch.
    !   IHSEC   sweeping sector of each patch.
    !   ISGH    signs of the effective direction cosines of each lozenge.
    !   MRMZ    mirror patch indices along the Z axis.
    !   MLLF    moment-to-patch matrices.
    !   MLL     patch-to-moment matrices.
    !   NXH     streaming matrices along the I axis of each lozenge.
    !   NYH     streaming matrices along the J axis of each lozenge.
    !   NZ      streaming matrices along the Z axis.
    !   RFLZ    reflection matrices along the Z axis.
    !   LOZSWP  lozenge sweeping order in each sextant.
    !   H2CMAP  mapping from the hexagon indices to axial coordinates.
    !   LFIXUP  flag to enable the negative flux fixup.
    !   LINVG   flag set to use the inverses of the cell matrices of each
    !           group.
    !   ICONF   configuration index of each element.
    !   INVP    inverses of the cell matrices of each group (dummy
    !           arrays of size zero if LINVG is false).
    !   ZRAD    albedo of the radial boundary (=0.0 for void; =1.0 for
    !           reflection).
    !   MRMH    mirror patches of the face families I, J and D of the
    !           radial boundary (not used if ZRAD=0.0).
    !   RFLH    reflection matrices of the radial boundary (not used if
    !           ZRAD=0.0).
    !
    ! Parameters: input/output
    !   FUNKNO  spherical harmonics moments of the flux, Z-boundary
    !           fluxes and, if ZRAD.NE.0.0, outgoing radial boundary
    !           fluxes of each line of faces (stored at the end).
    !
    !-----------------------------------------------------------------------
    !$ USE OMP_LIB
    INTEGER, INTENT(IN) :: NUN,NGEFF,IMPX,NGIND(NGEFF),NDIM,NHEX,LZ,ISPLH,IELEM,NM,NMX,NQ,NSCT,NPATCH,NMAT, &
    & MAT(ISPLH,ISPLH,3,NHEX,LZ),NCODE(6),ISGN(3,NPATCH),IHSEC(NPATCH),ISGH(2,3,NPATCH),MRMZ(NPATCH), &
    & LOZSWP(3,6),H2CMAP(3,NHEX)
    LOGICAL, INTENT(IN) :: INCONV(NGEFF),LFIXUP,LINVG(NGEFF)
    INTEGER, INTENT(IN) :: ICONF(ISPLH,ISPLH,3,NHEX,LZ)
    TYPE(GNINVP), INTENT(IN) :: INVP(NGEFF)
    REAL, INTENT(IN) :: VOL(ISPLH,ISPLH,3,NHEX,LZ),TOTAL(0:NMAT,NGEFF),ZCODE(6),QEXT(NUN,NGEFF),DELZ(LZ),SIDE, &
    & CST(IELEM),WX(IELEM+1)
    DOUBLE PRECISION, INTENT(IN) :: MLLF(NSCT,NQ,NPATCH),MLL(NSCT,NQ,NPATCH),NXH(NQ,NQ,3,NPATCH), &
    & NYH(NQ,NQ,3,NPATCH),NZ(NQ,NQ,NPATCH),RFLZ(NQ,NQ,NPATCH)
    REAL, INTENT(IN) :: ZRAD
    INTEGER, INTENT(IN) :: MRMH(NPATCH,3)
    DOUBLE PRECISION, INTENT(IN) :: RFLH(NQ,NQ,NPATCH,3)
    REAL, INTENT(INOUT) :: FUNKNO(NUN,NGEFF)
    ! LOCAL VARIABLES
    INTEGER, PARAMETER :: IUNOUT=6
    LOGICAL :: LRAD
    INTEGER :: LXNR,IOFR,IFAM,IOF,IFM
    DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:) :: XRAD
    INTEGER :: LFLX,LXNK,NRINGS,NCOL,NWAVE,NSEC,ISEC,IND,IHEX,I,J,I_MC,J_MC,IIM,JIM,IDI,ICEL,NCEL,IG,IK,K,KP, &
    & NK,NC,DCOORD,ITID,NSYS,NLOZ
    REAL :: ZIN,DET
    INTEGER, ALLOCATABLE, DIMENSION(:) :: KLIST,NVISIT
    INTEGER, ALLOCATABLE, DIMENSION(:,:) :: IHMAP,WST,HH,HI,HJ
    DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:) :: Q2,XOUT,QN,PHI,MLLFT
    DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:,:) :: XN,DM
    DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:,:,:,:,:,:,:) :: FLUX,DXNK
    DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:,:,:,:,:,:) :: TMPXNI,TMPXNJ,TMPXND
    REAL, ALLOCATABLE, DIMENSION(:,:,:,:,:,:,:,:) :: XNK
    !----
    ! AXIAL COORDINATE MAP OF THE HEXAGONS (SAME AS SNFH2D)
    !----
    NRINGS=INT((SQRT(REAL((4*NHEX-1)/3))+1.)/2.)
    NCOL=2*NRINGS-1
    NWAVE=2*NCOL-1
    ALLOCATE(IHMAP(NCOL,NCOL))
    IHMAP(:,:)=0
    DO IHEX=1,NHEX
      IHMAP(H2CMAP(1,IHEX),H2CMAP(2,IHEX))=IHEX
    ENDDO
    !----
    ! WAVEFRONTS OF HEXAGONS IN EACH SEXTANT (SAME ORDER AS IN SNFH2D)
    !----
    ALLOCATE(WST(NWAVE+1,6),HH(NHEX,6),HI(NHEX,6),HJ(NHEX,6),NVISIT(NHEX))
    DO IND=1,6
      NVISIT(:)=0
      NCEL=0
      DO IDI=1,NWAVE
        WST(IDI,IND)=NCEL+1
        DO J_MC=MAX(1,IDI-NCOL+1),MIN(NCOL,IDI)
          JIM=J_MC
          IF((IND.EQ.1).OR.(IND.EQ.2).OR.(IND.EQ.3)) JIM=NCOL+1-JIM
          IF((IND.EQ.1).OR.(IND.EQ.4)) THEN
            I_MC=IDI-J_MC+1
          ELSE
            I_MC=IDI-J_MC+(NRINGS+1-J_MC)
          ENDIF
          IIM=I_MC
          IF((IND.EQ.2).OR.(IND.EQ.3).OR.(IND.EQ.4)) IIM=NCOL+1-IIM
          I=IIM
          J=JIM
          IF((IND.EQ.3).OR.(IND.EQ.6)) THEN
            I=JIM
            J=IIM
          ENDIF
          IF((I.GT.NCOL).OR.(I.LT.1)) CYCLE
          IF((J.GT.NCOL).OR.(J.LT.1)) CYCLE
          IHEX=IHMAP(I,J)
          IF(IHEX.EQ.0) CYCLE
          NCEL=NCEL+1
          IF(NCEL.GT.NHEX) CALL XABORT('GNFHD: WAVEFRONT OVERFLOW.')
          HH(NCEL,IND)=IHEX
          HI(NCEL,IND)=I
          HJ(NCEL,IND)=J
          NVISIT(IHEX)=NVISIT(IHEX)+1
        ENDDO
      ENDDO
      WST(NWAVE+1,IND)=NCEL+1
      IF(ANY(NVISIT(:).NE.1)) CALL XABORT('GNFHD: INVALID WAVEFRONT ORDERING OF THE HEXAGONS.')
    ENDDO
    !----
    ! SCRATCH STORAGE ALLOCATION
    !----
    NLOZ=3*ISPLH**2
    LFLX=NM*NSCT*NLOZ*NHEX*LZ
    LXNK=NQ*NMX*NLOZ*NHEX
    NSYS=NM*NQ
    DET=SQRT(3.0)*(SIDE**2)/2.0
    IF(LFLX.GT.NUN) CALL XABORT('GNFHD: INCONSISTENT NUMBER OF UNKNOWNS.')
    IF((NDIM.EQ.3).AND.(LFLX+LXNK*NPATCH.GT.NUN)) CALL XABORT('GNFHD: INCONSISTENT NUMBER OF UNKNOWNS.')
    LRAD=(ZRAD.NE.0.0)
    LXNR=NQ*NMX*ISPLH*NCOL*LZ
    IOFR=NUN-3*LXNR*NPATCH
    IF(LRAD) THEN
      IF(IOFR.LT.LFLX) CALL XABORT('GNFHD: MISSING RADIAL BOUNDARY FLUXES.')
      IF((NDIM.EQ.3).AND.(IOFR.LT.LFLX+LXNK*NPATCH)) CALL XABORT('GNFHD: MISSING RADIAL BOUNDARY FLUXES.')
      ALLOCATE(XRAD(NQ,LXNR/NQ))
    ENDIF
    ALLOCATE(FLUX(NM,NSCT,ISPLH,ISPLH,3,NHEX,LZ,NGEFF),KLIST(NPATCH))
    FLUX(:,:,:,:,:,:,:,:)=0.0D0
    IF(NDIM.EQ.3) THEN
      ALLOCATE(XNK(NQ,NMX,ISPLH,ISPLH,3,NHEX,NPATCH,NGEFF))
      XNK(:,:,:,:,:,:,:,:)=RESHAPE(FUNKNO(LFLX+1:LFLX+LXNK*NPATCH,:NGEFF),(/ NQ,NMX,ISPLH,ISPLH,3,NHEX, &
      & NPATCH,NGEFF /))
    ELSE
      ALLOCATE(XNK(1,1,1,1,1,1,1,1)) ! to make gfortran happy
      XNK(:,:,:,:,:,:,:,:)=0.0
    ENDIF
    !----
    ! LOOP OVER THE SECTORS (SAME ORDER AS IN SNFH2D AND SNFH3D)
    !----
    NSEC=6
    IF(NDIM.EQ.3) NSEC=12
    DO ISEC=1,NSEC
      IND=MOD(ISEC-1,6)+1
      NK=0
      DO K=1,NPATCH
        IF(IHSEC(K).EQ.ISEC) THEN
          NK=NK+1
          KLIST(NK)=K
        ENDIF
      ENDDO
      IF(NK.EQ.0) CYCLE
      ! BOUNDARY FLUXES OF THE SECTOR (ZERO FOR A VOID RADIAL BOUNDARY)
      ALLOCATE(TMPXNI(NQ,NMX,ISPLH,NCOL,LZ,NK,NGEFF),TMPXNJ(NQ,NMX,ISPLH,NCOL,LZ,NK,NGEFF), &
      & TMPXND(NQ,NMX,ISPLH,NCOL,LZ,NK,NGEFF),DXNK(NQ,NMX,ISPLH,ISPLH,3,NHEX,NK,NGEFF))
      TMPXNI(:,:,:,:,:,:,:)=0.0D0
      TMPXNJ(:,:,:,:,:,:,:)=0.0D0
      TMPXND(:,:,:,:,:,:,:)=0.0D0
      DXNK(:,:,:,:,:,:,:,:)=0.0D0
      IF(LRAD) THEN
        !----
        ! INCOMING RADIAL BOUNDARY FLUXES: ALBEDO TIMES THE REFLECTED
        ! OUTGOING FLUXES OF THE MIRROR PATCH, STORED FOR THE SAME LINE OF
        ! FACES. THE STORED D VALUES ARE EXPRESSED IN THE FRAME OF THE NEXT
        ! LOZENGE: THEIR ODD MOMENTS ALONG THE FACE ARE FLIPPED BACK.
        !----
        DO IG=1,NGEFF
          IF(.NOT.INCONV(IG)) CYCLE
          DO IK=1,NK
            K=KLIST(IK)
            DO IFAM=1,3
              KP=MRMH(K,IFAM)
              IOF=IOFR+((KP-1)*3+IFAM-1)*LXNR
              XRAD(:,:)=DBLE(ZRAD)*MATMUL(RFLH(:,:,K,IFAM),RESHAPE(DBLE(FUNKNO(IOF+1:IOF+LXNR,IG)),(/ NQ, &
              & LXNR/NQ /)))
              IF(IFAM.EQ.1) THEN
                TMPXNI(:,:,:,:,:,IK,IG)=RESHAPE(XRAD,(/ NQ,NMX,ISPLH,NCOL,LZ /))
              ELSE IF(IFAM.EQ.2) THEN
                TMPXNJ(:,:,:,:,:,IK,IG)=RESHAPE(XRAD,(/ NQ,NMX,ISPLH,NCOL,LZ /))
              ELSE
                TMPXND(:,:,:,:,:,IK,IG)=RESHAPE(XRAD,(/ NQ,NMX,ISPLH,NCOL,LZ /))
                DO IFM=1,NMX
                  IF(MOD(MOD(IFM-1,IELEM)+1,2).NE.0) CYCLE
                  TMPXND(:,IFM,:,:,:,IK,IG)=-TMPXND(:,IFM,:,:,:,IK,IG)
                ENDDO
              ENDIF
            ENDDO
          ENDDO
        ENDDO
      ENDIF
      IF(NDIM.EQ.3) THEN
        !----
        ! INCOMING Z-BOUNDARY FLUXES FROM THE MIRROR PATCHES (NON-
        ! TRANSLATION BOUNDARY CONDITIONS) AND ALBEDOS
        !----
        DO IG=1,NGEFF
          IF(.NOT.INCONV(IG)) CYCLE
          DO IK=1,NK
            K=KLIST(IK)
            IF(ISGN(3,K).GT.0) THEN
              NC=NCODE(5)
              ZIN=ZCODE(5)
            ELSE
              NC=NCODE(6)
              ZIN=ZCODE(6)
            ENDIF
            IF(NC.NE.4) THEN
              KP=MRMZ(K)
              IF(KP.EQ.0) CALL XABORT('GNFHD: UNDEFINED MIRROR PATCH ALONG THE Z AXIS.')
              XNK(:,:,:,:,:,:,K,IG)=RESHAPE(REAL(MATMUL(RFLZ(:,:,K),RESHAPE(DBLE(XNK(:,:,:,:,:,:,KP,IG)), &
              & (/ NQ,LXNK/NQ /)))),(/ NQ,NMX,ISPLH,ISPLH,3,NHEX /))
            ENDIF
            DXNK(:,:,:,:,:,:,IK,IG)=DBLE(XNK(:,:,:,:,:,:,K,IG))*DBLE(ZIN)
          ENDDO
        ENDDO
      ENDIF
      !----
      ! WAVEFRONTS OVER THE HEXAGONS; PATCHES OF THE SECTOR SWEPT IN
      ! SEQUENCE FOR EACH (HEXAGON, GROUP) PAIR
      !----
      !$OMP PARALLEL DEFAULT(SHARED) PRIVATE(IDI,ICEL,IG,IK,K,IHEX,I,J,DCOORD,ITID,Q2,XOUT,QN,PHI,MLLFT,XN,DM)
      ALLOCATE(Q2(NSYS,NSYS+1),XOUT(NQ,NMX),QN(NQ,NM),PHI(NQ,NM),MLLFT(NQ,NSCT),XN(NQ,NMX,3),DM(NQ,NQ,3))
      DO IDI=1,NWAVE
        !$OMP DO SCHEDULE(STATIC,1) COLLAPSE(2)
        DO ICEL=WST(IDI,IND),WST(IDI+1,IND)-1
          DO IG=1,NGEFF
            IF(.NOT.INCONV(IG)) CYCLE
            IHEX=HH(ICEL,IND)
            I=HI(ICEL,IND)
            J=HJ(ICEL,IND)
            DCOORD=ABS(H2CMAP(3,IHEX))-NRINGS
            DO IK=1,NK
              K=KLIST(IK)
              ITID=0
              !$ ITID=OMP_GET_THREAD_NUM()
              IF(IMPX.GT.5) WRITE(IUNOUT,500) ITID,NGIND(IG),K,IHEX
              CALL GNSWH(NDIM,IND,ISGN(3,K),LOZSWP,ISPLH,LZ,NCOL,NHEX,IHEX,I,J,DCOORD,IELEM,NM,NMX,NQ,NSCT, &
              & NSYS,NMAT,MAT,TOTAL(0:NMAT,IG),VOL,DELZ,DET,CST,WX,ISGH(:,:,K),NXH(:,:,:,K),NYH(:,:,:,K), &
              & NZ(:,:,K),MLLF(:,:,K),MLL(:,:,K),QEXT(1:LFLX,IG),LFIXUP,LINVG(IG),ICONF,INVP(IG)%A(:,:,:,K), &
              & TMPXNI(:,:,:,:,:,IK,IG), &
              & TMPXNJ(:,:,:,:,:,IK,IG),TMPXND(:,:,:,:,:,IK,IG),DXNK(:,:,:,:,:,IHEX,IK,IG), &
              & FLUX(:,:,:,:,:,:,:,IG),Q2,XOUT,QN,PHI,MLLFT,XN,DM)
            ENDDO
          ENDDO
        ENDDO
        !$OMP END DO
      ENDDO
      DEALLOCATE(DM,XN,MLLFT,PHI,QN,XOUT,Q2)
      !$OMP END PARALLEL
      !----
      ! OUTGOING RADIAL BOUNDARY FLUXES
      !----
      IF(LRAD) THEN
        DO IG=1,NGEFF
          IF(.NOT.INCONV(IG)) CYCLE
          DO IK=1,NK
            K=KLIST(IK)
            IOF=IOFR+(K-1)*3*LXNR
            FUNKNO(IOF+1:IOF+LXNR,IG)=REAL(RESHAPE(TMPXNI(:,:,:,:,:,IK,IG),(/ LXNR /)))
            FUNKNO(IOF+LXNR+1:IOF+2*LXNR,IG)=REAL(RESHAPE(TMPXNJ(:,:,:,:,:,IK,IG),(/ LXNR /)))
            FUNKNO(IOF+2*LXNR+1:IOF+3*LXNR,IG)=REAL(RESHAPE(TMPXND(:,:,:,:,:,IK,IG),(/ LXNR /)))
          ENDDO
        ENDDO
      ENDIF
      !----
      ! OUTGOING Z-BOUNDARY FLUXES
      !----
      IF(NDIM.EQ.3) THEN
        DO IG=1,NGEFF
          IF(.NOT.INCONV(IG)) CYCLE
          DO IK=1,NK
            XNK(:,:,:,:,:,:,KLIST(IK),IG)=REAL(DXNK(:,:,:,:,:,:,IK,IG))
          ENDDO
        ENDDO
      ENDIF
      DEALLOCATE(DXNK,TMPXND,TMPXNJ,TMPXNI)
    ENDDO
    !----
    ! SAVE FLUXES
    !----
    DO IG=1,NGEFF
      IF(.NOT.INCONV(IG)) CYCLE
      FUNKNO(1:LFLX,IG)=REAL(RESHAPE(FLUX(:,:,:,:,:,:,:,IG),(/ LFLX /)))
      IF(NDIM.EQ.3) FUNKNO(LFLX+1:LFLX+LXNK*NPATCH,IG)=RESHAPE(XNK(:,:,:,:,:,:,:,IG),(/ LXNK*NPATCH /))
    ENDDO
    DEALLOCATE(XNK)
    IF(LRAD) DEALLOCATE(XRAD)
    DEALLOCATE(KLIST,FLUX,NVISIT,HJ,HI,HH,WST,IHMAP)
    RETURN
500 FORMAT(" GNFHD: thread=",I8," --->(group=",I4," patch=",I6," hexagon=",I6,")")
  END SUBROUTINE GNFHD

  SUBROUTINE GNSWH(NDIM,IND,ISZ,LOZSWP,ISPLH,LZ,NCOL,NHEX,IHEX,I,J,DCOORD,IELEM,NM,NMX,NQ,NSCT,NSYS,NMAT,MAT, &
  & SIGMA,VOL,DELZ,DET,CST,WX,ISGH,NXH,NYH,NZ,MLLF,MLL,QEXT,LFIXUP,LINV,ICONF,AINV,TMPXNI,TMPXNJ,TMPXND,TMPXNK, &
  & FLUX,Q2,XOUT, &
  & QN,PHI,MLLFT,XN,DM)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Sweep an angular patch over the planes and the lozenges of a
    !   hexagonal column.
    !
    ! Parameters: input
    !   NDIM    number of spatial dimensions (2 or 3).
    !   IND     sextant of the patch in the XY plane.
    !   ISZ     sign of the Z direction cosine in the patch.
    !   LOZSWP  lozenge sweeping order in each sextant.
    !   ISPLH   splitting index of the lozenges.
    !   LZ      number of planes.
    !   NCOL    number of columns of the axial coordinate map.
    !   NHEX    number of hexagons in a plane.
    !   IHEX    index of the hexagon.
    !   I       I-index of the hexagon in the axial coordinate map.
    !   J       J-index of the hexagon in the axial coordinate map.
    !   DCOORD  D-index of the hexagon in the axial coordinate map.
    !   IELEM   (order+1) of the spatial approximation polynomial.
    !   NM      number of spatial moments in a cell.
    !   NMX     number of spatial moments on a cell face.
    !   NQ      number of local angular functions in the patch.
    !   NSCT    number of spherical harmonics moments of the flux.
    !   NSYS    order of the cell linear systems.
    !   NMAT    number of mixtures.
    !   MAT     mixture index of each sub-lozenge.
    !   SIGMA   total macroscopic cross sections.
    !   VOL     volume of each sub-lozenge.
    !   DELZ    widths of the planes.
    !   DET     area of a sub-lozenge.
    !   CST     Legendre normalization constants.
    !   WX      spatial closure relation weighting factors.
    !   ISGH    signs of the effective direction cosines of each lozenge.
    !   NXH     streaming matrices along the I axis of each lozenge.
    !   NYH     streaming matrices along the J axis of each lozenge.
    !   NZ      streaming matrix along the Z axis.
    !   MLLF    moment-to-patch matrix of the patch.
    !   MLL     patch-to-moment matrix of the patch.
    !   QEXT    spherical harmonics moments of the source.
    !   LFIXUP  flag to enable the negative flux fixup.
    !   LINV    flag set to use the inverses of the cell matrices.
    !   ICONF   configuration index of each element (if LINV).
    !   AINV    inverses of the cell matrices of the patch for each
    !           configuration (if LINV).
    !
    ! Parameters: input/output
    !   TMPXNI  incoming/outgoing boundary fluxes along the I axis.
    !   TMPXNJ  incoming/outgoing boundary fluxes along the J axis.
    !   TMPXND  incoming/outgoing boundary fluxes along the D axis.
    !   TMPXNK  incoming/outgoing Z-boundary fluxes of the hexagon.
    !   FLUX    spherical harmonics moments of the flux.
    !
    ! Parameters: scratch
    !   Q2      cell linear system.
    !   XOUT    outgoing face fluxes.
    !   QN      patch-local angular moments of the source.
    !   PHI     patch-local angular moments of the cell flux.
    !   MLLFT   transpose of MLLF.
    !   XN      face fluxes of a cell.
    !   DM      streaming matrices of a lozenge.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NDIM,IND,ISZ,LOZSWP(3,6),ISPLH,LZ,NCOL,NHEX,IHEX,I,J,DCOORD,IELEM,NM,NMX,NQ,NSCT, &
    & NSYS,NMAT,MAT(ISPLH,ISPLH,3,NHEX,LZ),ISGH(2,3),ICONF(ISPLH,ISPLH,3,NHEX,LZ)
    LOGICAL, INTENT(IN) :: LFIXUP,LINV
    DOUBLE PRECISION, INTENT(IN) :: AINV(:,:,:)
    REAL, INTENT(IN) :: SIGMA(0:NMAT),VOL(ISPLH,ISPLH,3,NHEX,LZ),DELZ(LZ),DET,CST(IELEM),WX(IELEM+1), &
    & QEXT(NM,NSCT,ISPLH,ISPLH,3,NHEX,LZ)
    DOUBLE PRECISION, INTENT(IN) :: NXH(NQ,NQ,3),NYH(NQ,NQ,3),NZ(NQ,NQ),MLLF(NSCT,NQ),MLL(NSCT,NQ)
    DOUBLE PRECISION, INTENT(INOUT) :: TMPXNI(NQ,NMX,ISPLH,NCOL,LZ),TMPXNJ(NQ,NMX,ISPLH,NCOL,LZ), &
    & TMPXND(NQ,NMX,ISPLH,NCOL,LZ),TMPXNK(NQ,NMX,ISPLH,ISPLH,3),FLUX(NM,NSCT,ISPLH,ISPLH,3,NHEX,LZ)
    DOUBLE PRECISION, INTENT(OUT) :: Q2(NSYS,NSYS+1),XOUT(NQ,NMX),QN(NQ,NM),PHI(NQ,NM),MLLFT(NQ,NSCT), &
    & XN(NQ,NMX,3),DM(NQ,NQ,3)
    ! LOCAL VARIABLES
    INTEGER :: IMZ,K,ILOZLOOP,ILOZ,IL,JL,I2,J2,I_FETCH,IBM,II,P,IFM,ISG(3),IC
    DOUBLE PRECISION :: AREA(3)
    MLLFT(:,:)=TRANSPOSE(MLLF(:,:))
    DM(:,:,:)=0.0D0
    IF(NDIM.EQ.3) DM(:,:,3)=NZ(:,:)
    XN(:,:,:)=0.0D0
    DO IMZ=1,LZ
      K=IMZ
      IF(ISZ.LT.0) K=LZ+1-IMZ
      IF(NDIM.EQ.3) THEN
        AREA(:)=(/ DBLE(DELZ(K)), DBLE(DELZ(K)), DBLE(DET) /)
      ELSE
        AREA(:)=(/ 1.0D0, 1.0D0, 0.0D0 /)
      ENDIF
      DO ILOZLOOP=1,3
        ILOZ=LOZSWP(ILOZLOOP,IND)
        DM(:,:,1)=NXH(:,:,ILOZ)
        DM(:,:,2)=NYH(:,:,ILOZ)
        ISG(:)=(/ ISGH(1,ILOZ), ISGH(2,ILOZ), ISZ /)
        DO IL=1,ISPLH
          I2=IL
          ! SWEEP DIRECTION ALONG I DEPENDING ON THE SEXTANT
          IF((ILOZ.EQ.1).OR.(ILOZ.EQ.2)) THEN
            IF((IND.EQ.2).OR.(IND.EQ.3).OR.(IND.EQ.4)) I2=ISPLH+1-I2
          ELSE IF(ILOZ.EQ.3) THEN
            IF((IND.EQ.3).OR.(IND.EQ.4).OR.(IND.EQ.5)) I2=ISPLH+1-I2
          ENDIF
          DO JL=1,ISPLH
            J2=JL
            ! SWEEP DIRECTION ALONG J DEPENDING ON THE SEXTANT
            IF((ILOZ.EQ.2).OR.(ILOZ.EQ.3)) THEN
              IF((IND.EQ.4).OR.(IND.EQ.5).OR.(IND.EQ.6)) J2=ISPLH+1-J2
            ELSE IF(ILOZ.EQ.1) THEN
              IF((IND.EQ.3).OR.(IND.EQ.4).OR.(IND.EQ.5)) J2=ISPLH+1-J2
            ENDIF
            ! INCOMING FACE FLUXES. THE D-BOUNDARY FLUXES ARE READ IN REVERSE
            ! FOR LOZENGE A SINCE THE AFFINE MAPS OF LOZENGES C AND A REVERSE
            ! THE D AND I DIRECTIONS, RESPECTIVELY.
            I_FETCH=0
            IF(ILOZ.EQ.1) THEN
              I_FETCH=ISPLH+1-I2
              XN(:,:,1)=TMPXNI(:,:,J2,J,K)
              XN(:,:,2)=TMPXND(:,:,I_FETCH,DCOORD,K)
            ELSE IF(ILOZ.EQ.2) THEN
              XN(:,:,1)=TMPXNI(:,:,J2,J,K)
              XN(:,:,2)=TMPXNJ(:,:,I2,I,K)
            ELSE
              XN(:,:,1)=TMPXND(:,:,J2,DCOORD,K)
              XN(:,:,2)=TMPXNJ(:,:,I2,I,K)
            ENDIF
            XN(:,:,3)=TMPXNK(:,:,I2,J2,ILOZ)
            IBM=MAT(I2,J2,ILOZ,IHEX,K)
            IF(IBM.EQ.0) CYCLE
            ! PATCH-LOCAL MOMENTS OF THE SOURCE
            QN(:,:)=0.0D0
            DO P=1,NSCT
              DO II=1,NM
                QN(:,II)=QN(:,II)+DBLE(QEXT(II,P,I2,J2,ILOZ,IHEX,K))*MLLFT(:,P)
              ENDDO
            ENDDO
            ! CELL SOLUTION IN THE REFERENCE FRAME OF THE LOZENGE
            IC=1
            IF(LINV) IC=ICONF(I2,J2,ILOZ,IHEX,K)
            CALL GNBTE(NDIM,IELEM,NQ,NM,NMX,NSYS,DBLE(SIGMA(IBM)),DBLE(VOL(I2,J2,ILOZ,IHEX,K)),AREA,ISG,CST,WX, &
            & DM,QN,LFIXUP,LINV,AINV(:,:,IC),XN,PHI,Q2,XOUT)
            ! OUTGOING FACE FLUXES
            IF((ILOZ.EQ.1).OR.(ILOZ.EQ.2)) TMPXNI(:,:,J2,J,K)=XN(:,:,1)
            IF((ILOZ.EQ.2).OR.(ILOZ.EQ.3)) TMPXNJ(:,:,I2,I,K)=XN(:,:,2)
            IF(ILOZ.EQ.1) THEN
              TMPXND(:,:,I_FETCH,DCOORD,K)=XN(:,:,2)
            ELSE IF(ILOZ.EQ.3) THEN
              TMPXND(:,:,J2,DCOORD,K)=XN(:,:,1)
            ENDIF
            TMPXNK(:,:,I2,J2,ILOZ)=XN(:,:,3)
            ! FLIP THE ODD MOMENTS ALONG THE D-BOUNDARY WHEN ITS ORIENTATION
            ! REVERSES (SAME AS SNSWH2 AND SNSWH3)
            DO IFM=1,NMX
              IF(MOD(MOD(IFM-1,IELEM)+1,2).NE.0) CYCLE
              IF((ILOZ.EQ.3).AND.(IL.EQ.ISPLH)) TMPXND(:,IFM,J2,DCOORD,K)=-TMPXND(:,IFM,J2,DCOORD,K)
              IF((ILOZ.EQ.1).AND.(JL.EQ.ISPLH)) TMPXND(:,IFM,I_FETCH,DCOORD,K)=-TMPXND(:,IFM,I_FETCH,DCOORD,K)
            ENDDO
            ! SPHERICAL HARMONICS MOMENTS OF THE FLUX
            DO P=1,NSCT
              DO II=1,NM
                FLUX(II,P,I2,J2,ILOZ,IHEX,K)=FLUX(II,P,I2,J2,ILOZ,IHEX,K)+DOT_PRODUCT(MLL(P,:),PHI(:,II))
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  END SUBROUTINE GNSWH

END MODULE GNFHD_MOD
