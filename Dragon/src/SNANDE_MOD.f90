!-----------------------------------------------------------------------
!
! Purpose:
!   Anderson acceleration of the one-speed (inner) iterations of the
!   discrete ordinates (SN) and angular discontinuous Galerkin (GN)
!   solvers.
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
MODULE SNANDE_MOD

  IMPLICIT NONE
  PRIVATE
  PUBLIC :: SNANDE

CONTAINS

  SUBROUTINE SNANDE(NUN,MANDE,NHIST,IPOS,Z,G,FPREV,GPREV,DF,DG)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   One step of the Anderson acceleration (type II) of the fixed-point
    !   iteration z <- g(z). With the residual f=g(z)-z and the histories
    !   dF and dG of the last NHIST differences of f and g, the new
    !   iterate is g(z)-dG*gamma, where gamma minimizes |f-dF*gamma|. The
    !   least-squares problem is solved with the regularized normal
    !   equations (dF^T dF + lambda I) gamma = dF^T f, with lambda equal to
    !   1.0E-12 times the mean diagonal element of dF^T dF.
    !
    ! Parameters: input
    !   NUN     number of unknowns.
    !   MANDE   depth of the Anderson acceleration.
    !   Z       current iterate.
    !
    ! Parameters: input/output
    !   NHIST   number of differences in the histories (=-1 before the
    !           first step).
    !   IPOS    position of the next difference in the circular histories.
    !   G       image g(z) of the current iterate (input) and new iterate
    !           (output).
    !   FPREV   residual of the previous step.
    !   GPREV   image of the previous step.
    !   DF      history of the differences of the residuals.
    !   DG      history of the differences of the images.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NUN,MANDE
    INTEGER, INTENT(INOUT) :: NHIST,IPOS
    REAL, INTENT(IN) :: Z(NUN)
    REAL, INTENT(INOUT) :: G(NUN)
    DOUBLE PRECISION, INTENT(INOUT) :: FPREV(NUN),GPREV(NUN),DF(NUN,MANDE),DG(NUN,MANDE)
    ! LOCAL VARIABLES
    INTEGER :: I,J,L,IER
    DOUBLE PRECISION :: RLAMB
    DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:) :: F
    DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:) :: A
    INTEGER, ALLOCATABLE, DIMENSION(:) :: IH
    ALLOCATE(F(NUN))
    F(:)=DBLE(G(:))-DBLE(Z(:))
    IF(NHIST.GE.0) THEN
      DF(:,IPOS)=F(:)-FPREV(:)
      DG(:,IPOS)=DBLE(G(:))-GPREV(:)
      NHIST=MIN(NHIST+1,MANDE)
      IPOS=MOD(IPOS,MANDE)+1
    ELSE
      NHIST=0
    ENDIF
    FPREV(:)=F(:)
    GPREV(:)=DBLE(G(:))
    IF(NHIST.EQ.0) THEN
      DEALLOCATE(F)
      RETURN
    ENDIF
    !----
    ! REGULARIZED NORMAL EQUATIONS OF THE LEAST-SQUARES PROBLEM
    !----
    ALLOCATE(A(NHIST,NHIST+1),IH(NHIST))
    DO L=1,NHIST
      IH(L)=MOD(IPOS-1-L+2*MANDE,MANDE)+1
    ENDDO
    DO I=1,NHIST
      DO J=1,I
        A(I,J)=DOT_PRODUCT(DF(:,IH(I)),DF(:,IH(J)))
        A(J,I)=A(I,J)
      ENDDO
      A(I,NHIST+1)=DOT_PRODUCT(DF(:,IH(I)),F(:))
    ENDDO
    RLAMB=0.0D0
    DO I=1,NHIST
      RLAMB=RLAMB+A(I,I)
    ENDDO
    RLAMB=1.0D-12*RLAMB/DBLE(NHIST)
    IF(RLAMB.LE.0.0D0) THEN
      ! STAGNATION: NO ACCELERATION
      DEALLOCATE(IH,A,F)
      RETURN
    ENDIF
    DO I=1,NHIST
      A(I,I)=A(I,I)+RLAMB
    ENDDO
    CALL ALSBD(NHIST,1,A,IER,NHIST)
    IF(IER.EQ.0) THEN
      ! NEW ITERATE: G - DG*GAMMA
      F(:)=DBLE(G(:))
      DO I=1,NHIST
        F(:)=F(:)-A(I,NHIST+1)*DG(:,IH(I))
      ENDDO
      G(:)=REAL(F(:))
    ENDIF
    DEALLOCATE(IH,A,F)
  END SUBROUTINE SNANDE

END MODULE SNANDE_MOD
