      subroutine check_IR_limits(ndim)
! purpose: check soft and collinear limits for the 
! dipole subtraction terms.
      use global_vars
      use global_mom_xpdf

      implicit none
      integer ndim ! number of integration variables
      integer i1, i2, i, number
      integer i_jet ! the final jet position
      double precision start

      write (*,13) 's_sing/s_12 ,','|M|^2 ,'
     &           ,'|Sub.term|^2 ,','|Sub.term|^2/|M|^2'
 13   format(8X,A13,A18,A18,A20)

      number = Ncall_IR_limits ! number of phase space points

! for the radiation finite dipole
      if (lNLO_FIN_RAD) then
!C OS-mom ordering: q1 q2 > V3 V4 g5 > g5 l6 l7 l8 l9
       i_jet = 2+nlegs_res+1 ! on-shell position
      else
! OS-mom induced-proc ordering: q1 q2 > g3 V4 V5 > l6 l7 l8 l9:
       i_jet = 3 ! on-shell position
      endif

      i2 = i_jet ! the final jet
      DO i1 = 1, 2
      print*,"coll limit (x_coll=s_ij/s12):",i1,i2
      start = 1D-2
      do i=1,number
      call DifferentialCS_check_coll(ndim,start,i1,i2)
      enddo
      print*,"***************************************"
      ENDDO

      IF (lNLO_FIN_RAD) THEN
      print*,"soft limit (x_soft=E_photon/sqrt(s12)):",i_jet
      start = 1D-2
      do i=1,number
      call DifferentialCS_check_soft(ndim,start,i_jet)
      enddo
      print*,"***************************************"
      ENDIF

      return
      end subroutine

************************************************************************      
	subroutine DifferentialCS_check_coll(ndim,start,i1,i2)
        use, intrinsic :: ieee_arithmetic
      use global_vars
      use global_mom_xpdf
      use global_xsection
	implicit none
	integer i1, i2, ndim
	integer i, j
	double precision start, result(2), x(ndim)
        double precision s12, s_coll, temp, dot, x_coll
        double precision fac
	double precision qext(proc_nlegs,4), Vext(4,proc_nlegs) ! off-shell momenta
	double precision Vext_os(4,proc_nlegs_os) ! on-shell momenta
        double precision amp(2)
	double precision FuncDPsing_fin_rad, FuncDPsing_decayW, FuncDPsing_decayZ
	double precision FuncDPsing_fin_ind
	external FuncDPsing_fin_rad, FuncDPsing_decayW, FuncDPsing_decayZ, FuncDPsing_fin_ind
        double precision rn ! funtion to cal random number
        external rn

        result(:) = 0
        fac = avgfac

! get the random numbers using funtion rn():
        do i = 1, ndim
         x(i) = rn(i)
        enddo

! generate off-shell momenta:
      if (lTriBoson) then
       !call ps_VVV_2to7(ndim, x(1), fac, 0)
       print*,"this case not available"
       stop
      else
       call ps_VV_2to5(ndim, x(1), fac, 0)
      endif
      if( fac .eq. 0 ) return

! do on-shell projection:
      call OSmap_VV_2to5(fac) ! works for VV and VVV
      if (fac .eq. 0) return

      do i = 1,proc_nlegs
       qext(i,:) = pext(i,:) ! off-shell momenta
       Vext(:,i) = pext(i,:) ! off-shell momenta
      enddo

!C OS-mom ordering: q1 q2 > V3 V4 g5 > g5 l6 l7 l8 l9
      do i = 1,proc_nlegs_os
       Vext_os(:,i) = oext(i,:) ! on-shell momenta
      enddo

c     Calculate the can-be collinear invariant
      s_coll = 2*dot(Vext_os(1,i1),Vext_os(1,i2))
      s12 = 2*dot(Vext_os(1,1),Vext_os(1,2))
      x_coll = s_coll/s12

***[if it is IR singular
C check collinear condition: only continue if this 
C phase-space point is more singular than the previous one
      IF(x_coll .lt. start) then

      start=x_coll ! update start

      call Do_VecSet_DPA()

       if (lscaleFR_dyn) then
        call scaleFR(.false.) ! choose false for non-subtraction terms
        if (lNLO_QCD) then
         call GetAlfas_dyn()
        endif
       endif

        fac_pdf = 1D0
	call MultiplyPdfs(fac_pdf)
	if (lscaleFR_fixed) then
	 lpdf_fixed = .true.
	endif
	if( fac_pdf .eq. 0 ) then
	 return
	endif

	call SquaredMES(result, qext, flags)
        amp(1) = result(1)*fac*fac_pdf

C check for NaN
        if (ieee_is_nan(amp(1)) .or. .not. ieee_is_finite(amp(1))) then
         return
        endif

C subtraction term (minus sign included in the sub. term)
      if (lNLO_FIN_RAD) then
       amp(2) = FuncDPsing_fin_rad(-fac)
      else
       amp(2) = FuncDPsing_fin_ind(-fac)
      endif
	
c	print*,"fac, amp(:) =",fac,amp(:)
c	stop

C check for NaN
        if (ieee_is_nan(amp(2)) .or. .not. ieee_is_finite(amp(2))) then
         return
        endif

c     Write out the results
      if (amp(1).ne.0D0) then
       Write (*,14) x_coll,' ,',amp(1),' ,',-amp(2),' ,',-amp(2)/amp(1)
      endif
      ENDIF
***]if it is IR singular

 14   format(1X,e18.6,A2,e16.6,A2,e16.6,A2,e16.6)

      end subroutine DifferentialCS_check_coll
************************************************************************      
	subroutine DifferentialCS_check_soft(ndim,start,i_phot)
        use, intrinsic :: ieee_arithmetic
      use global_vars
      use global_mom_xpdf
      use global_xsection
	implicit none
	integer i_phot, ndim
	integer i, j
	double precision start, result(2), x(ndim)
        double precision s12, s_soft, temp, dot, x_soft
        double precision fac
	double precision qext(proc_nlegs,4), Vext(4,proc_nlegs) ! off-shell momenta
	double precision Vext_os(4,proc_nlegs_os) ! on-shell momenta
        double precision amp(2)
	double precision FuncDPsing_fin_rad, FuncDPsing_decayW, FuncDPsing_decayZ
	external FuncDPsing_fin_rad, FuncDPsing_decayW, FuncDPsing_decayZ
        double precision rn ! funtion to cal random number
        external rn

        result(:) = 0
        fac = avgfac

! get the random numbers using funtion rn():
        do i = 1, ndim
         x(i) = rn(i)
        enddo

! generate off-shell momenta:
      if (lTriBoson) then
       !call ps_VVV_2to7(ndim, x(1), fac, 0)
       print*,"this case not available"
       stop
      else
       call ps_VV_2to5(ndim, x(1), fac, 0)
      endif
      if( fac .eq. 0 ) return

! do on-shell projection:
      call OSmap_VV_2to5(fac) ! works for VV and VVV
      if (fac .eq. 0) return

      do i = 1,proc_nlegs
       qext(i,:) = pext(i,:) ! off-shell momenta
       Vext(:,i) = pext(i,:) ! off-shell momenta
      enddo

!C OS-mom ordering: q1 q2 > V3 V4 g5 > g5 l6 l7 l8 l9
      do i = 1,proc_nlegs_os
       Vext_os(:,i) = oext(i,:) ! on-shell momenta
      enddo

c     Calculate the energy of the photon/gluon
      s_soft = Vext_os(1,i_phot)
      s12 = 2*dot(Vext_os(1,1),Vext_os(1,2))
      s12 = sqrt(s12)
      x_soft = s_soft/s12

***[if it is IR singular
C check collinear condition: only continue if this 
C phase-space point is more singular than the previous one
      IF(x_soft .lt. start) then

      start=x_soft ! update start

      call Do_VecSet_DPA()

       if (lscaleFR_dyn) then
        call scaleFR(.false.) ! choose false for non-subtraction terms
        if (lNLO_QCD) then
         call GetAlfas_dyn()
        endif
       endif

        fac_pdf = 1D0
	call MultiplyPdfs(fac_pdf)
	if (lscaleFR_fixed) then
	 lpdf_fixed = .true.
	endif
	if( fac_pdf .eq. 0 ) then
	 return
	endif

	call SquaredMES(result, qext, flags)
        amp(1) = result(1)*fac*fac_pdf

C check for NaN
        if (ieee_is_nan(amp(1)) .or. .not. ieee_is_finite(amp(1))) then
         return
        endif

C subtraction term (minus sign included in the sub. term)
	amp(2) = FuncDPsing_fin_rad(-fac)
	
c	print*,"fac, amp(:) =",fac,amp(:)
c	stop

C check for NaN
        if (ieee_is_nan(amp(2)) .or. .not. ieee_is_finite(amp(2))) then
         return
        endif

c     Write out the results
      if (amp(1).ne.0D0) then
       Write (*,14) x_soft,' ,',amp(1),' ,',-amp(2),' ,',-amp(2)/amp(1)
      endif
      ENDIF
***]if it is IR singular

 14   format(1X,e18.6,A2,e16.6,A2,e16.6,A2,e16.6)

      end subroutine DifferentialCS_check_soft
************************************************************************      
************************************************************************      
      FUNCTION RN(IDUMMY)
***********************************************************************
*                       RAMBO                                         *
*    RA(NDOM)  M(OMENTA)  B(EAUTIFULLY)  O(RGANIZED)                  *
*                                                                     *
*    A DEMOCRATIC MULTI-PARTICLE PHASE SPACE GENERATOR                *
*    AUTHORS:  S.D. ELLIS,  R. KLEISS,  W.J. STIRLING                 *
*    THIS IS VERSION 1.0 -  WRITTEN BY R. KLEISS                      *
*    -- ADJUSTED BY HANS KUIJF, WEIGHTS ARE LOGARITHMIC (20-08-90)    *
*                                                                     *
***********************************************************************
      REAL*8 RN,RAN
      SAVE INIT
      DATA INIT /1/
      IF (INIT.EQ.1) THEN
        INIT=0
        CALL RMARIN(1802,9373)
      END IF
*
  10  CALL RANMAR(RAN)
      IF (RAN.LT.1D-16) GOTO 10
      RN=RAN
*
      END
***********************************************************************
      SUBROUTINE RANMAR(RVEC)
***********************************************************************
*                       RAMBO                                         *
*    RA(NDOM)  M(OMENTA)  B(EAUTIFULLY)  O(RGANIZED)                  *
*                                                                     *
*    A DEMOCRATIC MULTI-PARTICLE PHASE SPACE GENERATOR                *
*    AUTHORS:  S.D. ELLIS,  R. KLEISS,  W.J. STIRLING                 *
*    THIS IS VERSION 1.0 -  WRITTEN BY R. KLEISS                      *
*    -- ADJUSTED BY HANS KUIJF, WEIGHTS ARE LOGARITHMIC (20-08-90)    *
*                                                                     *
***********************************************************************
*     -----------------
* Universal random number generator proposed by Marsaglia and Zaman
* in report FSU-SCRI-87-50
* In this version RVEC is a double precision variable.
      IMPLICIT REAL*8(A-H,O-Z)
      COMMON/ RASET1 / RANU(97),RANC,RANCD,RANCM
      COMMON/ RASET2 / IRANMR,JRANMR
      SAVE /RASET1/,/RASET2/
      UNI = RANU(IRANMR) - RANU(JRANMR)
      IF(UNI .LT. 0D0) UNI = UNI + 1D0
      RANU(IRANMR) = UNI
      IRANMR = IRANMR - 1
      JRANMR = JRANMR - 1
      IF(IRANMR .EQ. 0) IRANMR = 97
      IF(JRANMR .EQ. 0) JRANMR = 97
      RANC = RANC - RANCD
      IF(RANC .LT. 0D0) RANC = RANC + RANCM
      UNI = UNI - RANC
      IF(UNI .LT. 0D0) UNI = UNI + 1D0
      RVEC = UNI
      END
***********************************************************************
      SUBROUTINE RMARIN(IJ,KL)
***********************************************************************
*                       RAMBO                                         *
*    RA(NDOM)  M(OMENTA)  B(EAUTIFULLY)  O(RGANIZED)                  *
*                                                                     *
*    A DEMOCRATIC MULTI-PARTICLE PHASE SPACE GENERATOR                *
*    AUTHORS:  S.D. ELLIS,  R. KLEISS,  W.J. STIRLING                 *
*    THIS IS VERSION 1.0 -  WRITTEN BY R. KLEISS                      *
*    -- ADJUSTED BY HANS KUIJF, WEIGHTS ARE LOGARITHMIC (20-08-90)    *
*                                                                     *
***********************************************************************
*     -----------------
* Initializing routine for RANMAR, must be called before generating
* any pseudorandom numbers with RANMAR. The input values should be in
* the ranges 0<=ij<=31328 ; 0<=kl<=30081
      IMPLICIT REAL*8(A-H,O-Z)
      COMMON/ RASET1 / RANU(97),RANC,RANCD,RANCM
      COMMON/ RASET2 / IRANMR,JRANMR
      SAVE /RASET1/,/RASET2/
* This shows correspondence between the simplified input seeds IJ, KL
* and the original Marsaglia-Zaman seeds I,J,K,L.
* To get the standard values in the Marsaglia-Zaman paper (i=12,j=34
* k=56,l=78) put ij=1802, kl=9373
      I = MOD( IJ/177 , 177 ) + 2
      J = MOD( IJ     , 177 ) + 2
      K = MOD( KL/169 , 178 ) + 1
      L = MOD( KL     , 169 )
      DO 300 II = 1 , 97
        S =  0D0
        T = .5D0
        DO 200 JJ = 1 , 24
          M = MOD( MOD(I*J,179)*K , 179 )
          I = J
          J = K
          K = M
          L = MOD( 53*L+1 , 169 )
          IF(MOD(L*M,64) .GE. 32) S = S + T
          T = .5D0*T
  200   CONTINUE
        RANU(II) = S
  300 CONTINUE
      RANC  =   362436D0 / 16777216D0
      RANCD =  7654321D0 / 16777216D0
      RANCM = 16777213D0 / 16777216D0
      IRANMR = 97
      JRANMR = 33
      END
      
      
      



