C
C User subroutine vuhard
	  subroutine vuhard(
C Read only -
     *     nblock, 
     *     jElem, kIntPt, kLayer, kSecPt, 
     *     lAnneal, stepTime, totalTime, dt, cmname,
     *     nstatev, nfieldv, nprops, 
     *     props, tempOld, tempNew, fieldOld, fieldNew,
     *     stateOld,
     *     eqps, eqpsRate,
C Write only -
     *     yield, dyieldDtemp, dyieldDeqps,
     *     stateNew )
C
      include 'vaba_param.inc'
C
      dimension props(nprops), tempOld(nblock), tempNew(nblock),
     1   fieldOld(nblock,nfieldv), fieldNew(nblock,nfieldv),
     2   stateOld(nblock,nstatev), eqps(nblock), eqpsRate(nblock),
     3   yield(nblock), dyieldDtemp(nblock), dyieldDeqps(nblock,2),
     4   stateNew(nblock,nstatev), jElem(nblock)

      
	  CHARACTER*80 cmname
      
C     Define constants and local variables
      DOUBLE PRECISION A, B, n, C, edot0, m, Troom, Tmelt
      DOUBLE PRECISION e, edot, T, tstar
      DOUBLE PRECISION f1, f2, f3, P
      DOUBLE PRECISION d_sig_de, d_sig_dedot, d_sig_dT
      DOUBLE PRECISION zero, one, tiny, Tm0, Pref, Pi, d
	  
      integer km
      
      PARAMETER (zero = 0.0D0, one = 1.0D0, tiny = 1.0D-12)
C
C     Assign Johnson-Cook material parameters from props array
      A     = props(1)
      B     = props(2)
      n     = props(3)
      C     = props(4)
      edot0 = props(5)
      m     = props(6)
      Troom = props(7)
      Tmelt = props(8)
      Pref  = props(9)
      Pi = props(10) 
      d = props(11)
	  
      Tm0   = Tmelt
C     WRITE(*,*) "WAITING FOR USER INPUT"
C     READ(*,*)
C      print *, 'A',A,'B',B,'n',n,'C',C
C	  print *,'edot0',edot0,'m',m
C	  print *,'Troom', Troom,'Tmelt',Tmelt
C     Loop over each material point (integration point)
      DO km = 1, nblock
         e    = eqps(km)
         edot = eqpsRate(km)
         T    = tempNew(km)
	 P    = fieldNew(km,1)

c         print *, P

c --- Simon-Glatzel melt temperature
         if (P .GT. zero) then
                Tmelt = Tm0 * (1.0d0 + (P - Pref)/Pi)**(1.0d0/d)
         else
                Tmelt = Tm0
         end if 
c        dTm_dP = (Tm0 / (d * Pi)) * (1.0d0 + (P - Pref)/Pi)**(1.0d0/d - 1.0d0)

C        Ensure strain rate is positive (avoid log of zero or negative)
         IF (edot .LT. tiny) THEN
            edot = tiny
         
            
C-----  Compute theta = (T - Troom) / (Tmelt - Troom)
         tstar = (T - Troom) / (Tmelt - Troom)
         tstar = max(0.0D0, min(1.0D0, tstar))  ! Clamp between 0 and 1

C-----  Compute yield stress
         f1 = A + B * (e ** n)
         f3 = 1.0D0 - tstar ** m
         yield(km) = f1 * f3

C-----  Derivatives
C -     Derivative w.r.t. plastic strain
         if (e .LT. tiny .and. n .lt. 1.0D0) then
            dyieldDeqps(km,1) = tiny
         else
            dyieldDeqps(km,1) = B * n * e ** (n - 1.0D0) * f3
         end if

C -     Derivative w.r.t. plastic strain rate = 0 in rate-independent model
        dyieldDeqps(km,2) = tiny

C - Derivative w.r.t. temperature
         if ( (T <= Troom) .or. (T >= Tmelt) ) then
             dyieldDtemp(km) = 0.0D0
         else
             dfdT = -m * tstar ** (m - 1.0D0) / (Tmelt - Troom)
             dyieldDtemp(km) = f1 * dfdT
         end if
         
         ELSE
C
C        Compute each factor of the Johnson-Cook formula
         f1 = A + B * (e ** n)
         f2 = one + C * dLOG( edot / edot0 )
         tstar = (T - Troom) / (Tmelt - Troom)
         IF (tstar .GT. one) THEN      ! if temperature exceeds melting, cap tstar
            tstar = one
         ELSE IF (tstar .LT. zero) THEN  ! if below room temp, no softening
            tstar = zero
         END IF
         f3 = one - (tstar ** m)
C
C        Calculate yield stress
         yield(km) = f1 * f2 * f3
C
C        Calculate derivative of yield w.r.t. eq. plastic strain (ε_eq)
C        (holding strain rate and temperature constant)
         IF (e .EQ. zero) THEN
            ! At zero plastic strain, handle n exponent edge-case
            IF (n .EQ. one) THEN
               d_sig_de = B       ! linear hardening initial slope = B
            ELSE IF (n .GT. one) THEN
               d_sig_de = 0.0D0   ! for n > 1, ε^(n-1) at 0 gives 0
            ELSE
               ! for 0 < n < 1, the slope tends to infinity as ε->0 (not handled)
               d_sig_de = tiny
            END IF
         ELSE
            d_sig_de = B * n * ( e ** (n - one) )
         END IF
         d_sig_de = d_sig_de * f2 * f3
C
C        Calculate derivative of yield w.r.t. plastic strain rate (ε_dot)
C        (holding strain and temperature constant)
         d_sig_dedot = f1 * ( C / edot ) * f3
C
C        Calculate derivative of yield w.r.t. temperature (T)
C        (holding strain and strain rate constant)
         IF ( (T >= Tmelt) .OR. (tstar >= one) ) THEN
            ! At or above melting, yield is zero (fully softened)
            d_sig_dT = 0.0D0
         ELSE IF ( T <= Troom ) THEN
            ! At or below room temperature, no thermal softening effect
            d_sig_dT = 0.0D0
         ELSE
            d_sig_dT = f1 * f2 * ( - m * (tstar ** (m - one)) / (Tmelt - Troom) )
         END IF
C
C        Store the derivatives in the output arrays
         dyieldDeqps(km, 1) = d_sig_de
         dyieldDeqps(km, 2) = d_sig_dedot
         dyieldDtemp(km)    = d_sig_dT
         END IF
       END DO
          
C
      RETURN
      END
	  
      subroutine vusdfld(
c Read only -
     *   nblock, nstatev, nfieldv, nprops, ndir, nshr, 
     *   jElem, kIntPt, kLayer, kSecPt, 
     *   stepTime, totalTime, dt, cmname, 
     *   coordMp, direct, T, charLength, props, 
     *   stateOld, 
c Write only -
     *   stateNew, field )
c
      include 'vaba_param.inc'
c
      dimension jElem(nblock), coordMp(nblock,*), 
     *          direct(nblock,3,3), T(nblock,3,3), 
     *          charLength(nblock), props(nprops), 
     *          stateOld(nblock,nstatev), 
     *          stateNew(nblock,nstatev),
     *          field(nblock,nfieldv)
      character*80 cmname
c
c     Local arrays from vgetvrm are dimensioned to 
c     maximum block size (maxblk)
c
      parameter( nrData=6 )
      character*3 cData(maxblk*nrData)
      dimension rData(maxblk*nrData), jData(maxblk*nrData)
      integer k
c
      jStatus = 1
      call vgetvrm( 'S', rData, jData, cData, jStatus )
c
c      print *, 'jStatus', jStatus
      if( jStatus .ne. 0 ) then
         call xplb_abqerr(-2,'Utility routine VGETVRM '//
     *      'failed to get variable.',0,zero,' ')
         call xplb_exit
      end if
c
      call setField( nblock, nstatev, nfieldv, nrData, 
     *   rData, stateOld, stateNew, field)
c     
c      do k = 1, nblock
      
c      end do
      return
      end
      subroutine setField( nblock, nstatev, nfieldv, nrData, 
     *   stress, stateOld, stateNew, field )
c
      include 'vaba_param.inc'
c
      dimension stateOld(nblock,nstatev), 
     *   stateNew(nblock,nstatev),
     *   field(nblock,nfieldv), stress(nblock,nrData)
c    
      parameter (three = 3.0D0)
      do k = 1, nblock
c
c     Absolute value of current strain:
c         eps = abs( strain(k,1) )
c
c     Maximum value of strain up to this point in time:
c         epsmax = stateOld(k,1)
c
c     Use the pressure as a field variable
         field(k,1) = -(stress(k,1)+stress(k,2)+stress(k,3))/three
c         print *, field(k,1)
c     Store the pressure as a solution dependent state 
         stateNew(k,1) = field(k,1)
c
      end do
c
      return
      end
