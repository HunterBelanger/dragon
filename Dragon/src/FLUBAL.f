*DECK FLUBAL
      SUBROUTINE FLUBAL(IPMACR,IPTRK,NGRP,ILEAK,NBCDA,NMAT,NREG,ICREB,
     1 NUNKNO,NANIS,MATCOD,VOL,KEYFLX,XSTRC,XSDIA,XCSOU,IGDEB,B2,NMERG,
     2 IMERG,DIFHET,FUNKNO)
*
*-----------------------------------------------------------------------
*
*Purpose:
* Flux rebalancing for non converged groups with up-scattering.
*
*Copyright:
* Copyright (C) 2002 Ecole Polytechnique de Montreal
* This library is free software; you can redistribute it and/or
* modify it under the terms of the GNU Lesser General Public
* License as published by the Free Software Foundation; either
* version 2.1 of the License, or (at your option) any later version
*
*Author(s): G. Marleau
*
*Parameters: input
* IPMACR  pointer to the macrolib LCM object.
* IPTRK   pointer to the tracking LCM object.
* NGRP    number of energy groups.
* ILEAK   method used to include DB2 effect:
*         <5 uniform DB2 model;
*         =5 Todorova-type isotropic streaming model;
*         =6 Ecco-type isotropic streaming model;
*         >6 Tibere anisotropic streaming model.
* NBCDA   number of perimeters.
* NMAT    number of mixtures.
* NREG    number of regions.
* ICREB   number of outer surfaces where outgoing leakage occurs. If
*         ICREB=0, perfect particle balance is assumed.
* NUNKNO  number of unknowns per energy group including spherical
*         harmonic terms, interface currents and fundamental currents.
* NANIS   maximum cross section Legendre order.
* MATCOD  mixture indices.
* VOL     volumes.
* KEYFLX  index of flux components in unknown vector.
* XSTRC   transport-corrected macroscopic total cross sections.
* XSDIA   transport-corrected macroscopic within-group scattering cross
*         sections.
* XCSOU   source for system of unknown.
* IGDEB   first non-converged group.
* B2      directional buckling.
* NMERG   number of leakage zones.
* IMERG   leakage zone index in each material mixture zone.
* DIFHET  heterogeneous leakage coefficients.
*
*Parameters: input/output
* FUNKNO  neutron flux.
*
*-----------------------------------------------------------------------
*
      USE GANLIB
*----
*  SUBROUTINE ARGUMENTS
*----
      TYPE(C_PTR) IPMACR,IPTRK
      INTEGER    NGRP,ILEAK,NBCDA,NMAT,NREG,ICREB,NUNKNO,NANIS,
     >           MATCOD(NREG),KEYFLX(NREG),IGDEB,NMERG,IMERG(NMAT)
      REAL       VOL(NREG),FUNKNO(NUNKNO,NGRP),XSTRC(0:NMAT,NGRP),
     >           XSDIA(0:NMAT,0:NANIS,NGRP),B2(4),DIFHET(NMERG,NGRP)
      DOUBLE PRECISION XCSOU(NGRP)
*----
*  LOCAL VARIABLES
*----
      TYPE(C_PTR) JPMACR,KPMACR
*----
*  ALLOCATABLE ARRAYS
*----
      REAL, ALLOCATABLE, DIMENSION(:,:) :: REBAL
      !-- Pointers arrays used for SCAT information access (pinning)
      TYPE(C_PTR) IJJ_PTR,NJJ_PTR,IPOS_PTR,XSCAT_PTR
      INTEGER, POINTER, DIMENSION(:) :: IJJ,NJJ,IPOS
      REAL, POINTER, DIMENSION(:) :: XSCAT
      !-- Pointers arrays used for surface information access (pinning)
      TYPE(C_PTR) KEYCUR_PTR,MATALB_PTR,SURFAC_PTR,ALBEDO_PTR
      INTEGER, POINTER, DIMENSION(:) :: KEYCUR,MATALB
      REAL, POINTER, DIMENSION(:) :: SURFAC,ALBEDO
*----
*  SCRATCH STORAGE ALLOCATION
*----
      ALLOCATE(REBAL(NGRP,NGRP+1))
*----
*  INITIALIZE REBALANCE MATRIX
*----
      NGREB=NGRP-IGDEB+1
      REBAL(:NGREB,:NGREB+1)=0.0
*----
*  CREATE REBALANCE MATRIX
*----
      JPMACR=LCMGID(IPMACR,'GROUP')
      DO 100 IGR=IGDEB,NGRP
        IOFF=IGR-IGDEB+1
        KPMACR=LCMGIL(JPMACR,IGR)
*----
*  READ SCATT X-SECTIONS.
*----
        CALL LCMLEN(KPMACR,'NJJS00',ILCMLN,ITYLCM)
        IF(ILCMLN.NE.NMAT) THEN
          CALL LCMLIB(KPMACR)
          CALL XABORT('FLUBAL: READ ERROR ON LCM RECORD = NJJS00')
        ENDIF
        CALL LCMGPD(KPMACR,'NJJS00',NJJ_PTR)
        CALL LCMGPD(KPMACR,'IJJS00',IJJ_PTR)
        CALL LCMGPD(KPMACR,'IPOS00',IPOS_PTR)
        CALL LCMGPD(KPMACR,'SCAT00',XSCAT_PTR)
        CALL C_F_POINTER(NJJ_PTR,NJJ,(/ NMAT /))
        CALL C_F_POINTER(IJJ_PTR,IJJ,(/ NMAT /))
        CALL C_F_POINTER(IPOS_PTR,IPOS,(/ NMAT /))
        CALL C_F_POINTER(XSCAT_PTR,XSCAT,(/ NMAT*NGRP /))
*----
*  FIXE + FISSION NEUTRON SOURCES
*----
        REBAL(IOFF,NGREB+1)=REAL(XCSOU(IGR))
*----
* SUM OVER SURFACES
*----
        IF(ICREB.GT.0) THEN
          CALL LCMLEN(IPTRK,'V$MCCG',ILONG,ITYLCM)
          NNN=ILONG-ICREB
          CALL LCMGPD(IPTRK,'KEYCUR$MCCG',KEYCUR_PTR)
          CALL LCMGPD(IPTRK,'V$MCCG',SURFAC_PTR)
          CALL LCMGPD(IPTRK,'ALBEDO',ALBEDO_PTR)
          CALL LCMGPD(IPTRK,'NZON$MCCG',MATALB_PTR)
          CALL C_F_POINTER(KEYCUR_PTR,KEYCUR,(/ ICREB /))
          CALL C_F_POINTER(SURFAC_PTR,SURFAC,(/ ILONG /))
          CALL C_F_POINTER(ALBEDO_PTR,ALBEDO,(/ NBCDA /))
          CALL C_F_POINTER(MATALB_PTR,MATALB,(/ ILONG /))
          DO 35 ISUR=1,ICREB
            IS=-MATALB(NNN+ISUR)
            IF(IS.GT.NBCDA) CALL XABORT('FLUBAL: NBCDA OVERFLOW.')
            IND=KEYCUR(ISUR)
            REBAL(IOFF,IOFF)=REBAL(IOFF,IOFF)+(1.0-ALBEDO(IS))*
     >      FUNKNO(IND,IGR)*SURFAC(NNN+ISUR)
 35       CONTINUE
       ENDIF
*----
*  SUM OVER REGIONS
*----
        DO 60 IREG=1,NREG
          IBM=MATCOD(IREG)
          IF(IBM.EQ.0) GO TO 60
          IND=KEYFLX(IREG)
*----
*  INCLUDE SCATTERING SOURCES FROM CONVERGED FLUX IN REBALANCE SOURCE
*----
            NGSCAT=NJJ(IBM)
            IFSCAT=IJJ(IBM)-NGSCAT+1
            ISCATP=IPOS(IBM)-1+NGSCAT
            DO 40 JGR=IFSCAT,IGDEB-1
               REBAL(IOFF,NGREB+1)=REBAL(IOFF,NGREB+1)+
     >           FUNKNO(IND,JGR)*XSCAT(ISCATP)*VOL(IREG)
              ISCATP=ISCATP-1
 40         CONTINUE
*----
*  INCLUDE SCATTERING SOURCES FROM NON CONVERGED FLUX IN REBALANCE
*  MATRIX
*----
            IF(IFSCAT.LT.IGDEB) THEN
              NGSCAT=NGSCAT+IFSCAT-IGDEB
              IFSCAT=IGDEB
            ENDIF
            ISCATP=IPOS(IBM)-1+NGSCAT
            DO 50 JGR=IFSCAT,IJJ(IBM)
              IF(JGR.EQ.IGR) THEN
                REBAL(IOFF,IOFF)=REBAL(IOFF,IOFF)+FUNKNO(IND,IGR)
     >          *(XSTRC(IBM,IGR)-XSDIA(IBM,0,IGR))*VOL(IREG)
              ELSE
                REBAL(IOFF,JGR-IGDEB+1)=REBAL(IOFF,JGR-IGDEB+1)
     >          -FUNKNO(IND,JGR)*XSCAT(ISCATP)*VOL(IREG)
              ENDIF
              ISCATP=ISCATP-1
 50         CONTINUE
 60     CONTINUE
*----
*  FOR ALL REGIONS ADD CONTRIBUTION DUE TO DB2 TERM
*----
        IF(ILEAK.LT.6.AND.ILEAK.GT.0) THEN
          DO 70 IREG=1,NREG
            IND=KEYFLX(IREG)
            IF(IND.EQ.0) GO TO 70
            IBM=MATCOD(IREG)
            IF(IBM.EQ.0) GO TO 70
            INM=IMERG(IBM)
            IF(INM.EQ.0) GO TO 70
            REBAL(IOFF,IOFF)=REBAL(IOFF,IOFF)
     >         +FUNKNO(IND,IGR)*DIFHET(INM,IGR)*B2(4)*VOL(IREG)
 70       CONTINUE
        ELSE IF(ILEAK.EQ.6) THEN
          DO 80 IREG=1,NREG
            IND=KEYFLX(IREG)
            REBAL(IOFF,IOFF)=REBAL(IOFF,IOFF)
     >         +FUNKNO(NUNKNO/2+IND,IGR)*B2(4)*VOL(IREG)
 80       CONTINUE
        ELSE IF(ILEAK.GE.7) THEN
          DO 90 IREG=1,NREG
            IND=KEYFLX(IREG)
            REBAL(IOFF,IOFF)=REBAL(IOFF,IOFF)
     >         +(FUNKNO(NUNKNO/4+IND,IGR)*B2(1)
     >         +FUNKNO(NUNKNO/2+IND,IGR)*B2(2)
     >         +FUNKNO(3*NUNKNO/4+IND,IGR)*B2(3))*VOL(IREG)
 90       CONTINUE
        ENDIF
100   CONTINUE
*----
*  SOLVE REBALANCE EQUATIONS
*----
      CALL ALSB(NGREB,1,REBAL,IER,NGRP)
      IF(IER.NE.0) THEN
        WRITE(6,'(/36H FLUBAL SINGULAR REBALANCING MATRIX.)')
        GO TO 130
      ENDIF
*----
*  REBALANCE FLUXES
*----
      DO 120 IGR=IGDEB,NGRP
        IOFF=IGR-IGDEB+1
        DO 110 IND=1,NUNKNO
           FUNKNO(IND,IGR)=FUNKNO(IND,IGR)*REBAL(IOFF,NGREB+1)
110     CONTINUE
120   CONTINUE
*----
*  SCRATCH STORAGE DEALLOCATION
*----
130   DEALLOCATE(REBAL)
      RETURN
      END
