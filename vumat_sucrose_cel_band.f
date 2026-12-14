C=======================================================================
C  VUMAT_SUCROSE_BAND
C
C  Thermo-viscoplastic model for sucrose of Malhotra et al. (2022),
C  J. Mech. Phys. Solids 159, 104624. Equation tags such as (C.5)
C  and (D.3) refer to the appendices of that paper.
C  (Appendix C: log EoS + complete Mie-Grueneisen thermal pressure,
C  Johnson-Cook viscoplasticity, Simon-Glatzel melt, Debye c_v),
C  for Abaqus/Explicit CEL with Eulerian elements (EC3D8R, EC3D8RT),
C  with
C   (1) BACKWARD-EULER (radial-return) integration of plastic flow;
C   (2) an EMBEDDED SUB-GRID SHEAR BAND of physical width WBAND.
C
C  With WBAND <= 0 the band model is off and the bulk model is used.
C
C-----------------------------------------------------------------------
C  (1) INTEGRATION
C  Global: explicit (Abaqus). Local: one scalar equation per point
C  for the plastic increment x (backward Euler):
C     sbar_tr - 3G*fw*x = sigma_JC(eps + x, x/dt, theta_hat)
C  with fw = 1 for homogeneous flow, fw = w/h inside a band (below).
C  The D.8 rate cap enters through edot_JC = 1/(1/r - 1/edlim),
C  r = x/dt. Radial return: M0_{n+1} = (sbar/sbar_tr) M0_tr.
C  The explicit update of Malhotra et al. (D.1/D.9) is stable only for
C  edot_p*dt < 2 C sigma_y/(3G), about 2.5e5 1/s here.
C
C  Above melt: x = min(edlim*dt, sbar_tr/(3G fw)) (deviator relaxes
C  to zero, no sign change), or Newtonian sbar = 3 mu edot_p with
C  mu = VMU (constant), or, if VMUINF > 0, a temperature- and
C  pressure-dependent melt viscosity (VFT with a pressure-dependent
C  divergence temperature, Andersson-Andersson form, times an
C  optional Barus factor):
C     mu(theta,P) = mu_inf exp( B/(theta - T0(P)) + alpha_v P ),
C     T0(P)       = T0 (1 + P/P_v)^(1/d_v),
C  capped at VMUMAX (also used when theta <= T0(P)). Theta is the
C  band temperature inside a band, the element mean otherwise.
C
C-----------------------------------------------------------------------
C  (2) EMBEDDED BAND (series model)
C  The element (size h = charLength) is homogeneous until onset:
C  the element is flowing plastically (edot_p >= EDMIN, eps_p >=
C  EPON) and its equivalent stress, with the JC rate factor divided
C  out, starts to fall (peak-stress criterion for adiabatic shear,
C  e.g. Bai & Dodd). EPON must exceed the plastic strain left by
C  the plane shock, or the shock itself is flagged as a band.
C  From then on, plastic flow is carried by a band of width w that
C  occupies a fraction fw = w/h of the element. The band and the rest
C  of the element carry the same stress (series), the rest unloads
C  elastically, so
C     Delta sigma = 2G (Delta eps - fw * Delta eps_p,band),
C  i.e. the same backward-Euler equation with 3G -> 3G fw and the
C  band state (eps_b, theta_b). The band strain rate is (h/w) times
C  the element average, as for a physical band.
C
C  Band temperature theta_b = theta + dTb (theta = element mean).
C  Plastic heat per unit band volume  Qb = beta sbar x_b / J.
C  Element mean receives fw*Qb (energy conserved). Heat flows from
C  the band to the rest of the element with time constant
C     tau = w^2 / (pi^2 alpha),  alpha = XKCOND/(rho c_v)
C  (XKCOND = 0: adiabatic band, upper bound). Implicit update:
C     dTb_new = (dTb + (1-fw) Qb/(rho c_v)) / (1 + dt/(tau (1-fw)))
C
C  ADVECTION: Abaqus volume-averages SDVs during Eulerian remap. The
C  band is stored as FB (band indicator, 0..1) and the products
C  FB*eps_b, FB*dTb, so that averaging conserves band heat. A cell is
C  treated as banded when FB >= 0.5; eps_b and dTb are recovered by
C  dividing by FB.
C
C  The orientation of the band is not tracked (scalar J2 model).
C
C  UNITS: any consistent set (the code has no unit-dependent
C  constants). The simulations of Neogi et al. used mm, GPa, us,
C  with mass in mg, density in g/cm^3, energy in J and temperature
C  in K.
C
C-----------------------------------------------------------------------
C  PROPERTIES (*USER MATERIAL, CONSTANTS=43, or 44 with TMAX)
C  (units in parentheses are SI, for reference only)
C   1 G        shear modulus
C   2 K0       K_theta0, isothermal bulk modulus at theta_0
C   3 K0p      K'_theta0
C   4 Gam0     Grueneisen Gamma_0
C   5 rho0     reference density (same as *DENSITY)
C   6 th0      EoS reference temperature theta_0
C   7-9  a1,a2,a3       thermal-pressure coefficients (D.3)
C  10-13 c0,c1,c2,c3    Debye-type c_v fit (D.10)
C  14 A  15 B  16 n  17 C  18 edot0  19 m      Johnson-Cook
C  20 thm0 21 Pref 22 Pi 23 d                  Simon-Glatzel
C  24 thref    JC reference temperature
C  25 edlim    limiting plastic strain rate (D.8), > 0
C  26 beta     Taylor-Quinney fraction (0 < beta <= 1)
C  27 ITHERM   1 = adiabatic, temperature integrated here (SDV 4)
C              0 = temperature from Abaqus (coupled temp-disp step);
C                  heat passed through enerInelas; use
C                  *INELASTIC HEAT FRACTION = 1.0
C  28 thinit   initial temperature (ITHERM = 1)
C  29 VMU      liquid shear viscosity above melt (Pa.s); <= 0: edlim
C              branch. With the band model use VMU > 0: the band
C              rate (h/w) edot_el can exceed edlim, and the edlim
C              branch then lets stress build up without bound.
C  30 PCUT     tensile pressure cutoff magnitude (Pa); 0 = none
C  31 IJMODE   0 = ln J integrated as SDV; 1 = J from density
C  32 WBAND    physical band width w (m); <= 0: band model off
C  33 XKCOND   conductivity for band-to-element heat flow (W/(m K));
C              0 = adiabatic band
C  34 EPON     minimum element plastic strain for band onset
C  35 EDMIN    minimum element plastic strain rate for onset (1/s)
C  36 VMUINF   VFT high-temperature viscosity mu_inf (Pa.s);
C              > 0 activates mu(theta,P) below and overrides VMU
C  37 BVFT     VFT activation B (K, natural log)
C  38 TV0      VFT divergence temperature T0 at P = 0 (K)
C  39 PV       pressure scale for T0(P) (Pa); 0 = no T0 shift
C  40 DV       exponent for T0(P) (Andersson-Andersson form)
C  41 ALPV     Barus pressure coefficient (1/Pa); 0 = none
C  42 VMUMAX   upper cap on viscosity (Pa.s)
C  43 IMELT    0 = original melt treatment: JC strength falls to zero
C                  at theta_m, Newtonian liquid 3 mu edot_p above it
C                  (strength is discontinuous at melt).
C              1 = continuous melt (needs a viscosity, VMUINF > 0 or
C                  VMU > 0). With s_ath = (A + B eps^n)(1 + C ln ..)
C                  the unsoftened JC strength and w = theta_hat^m
C                  (w = 1 above melt), the flow stress is
C                    sbar = (1 - w) s_ath + w min(3 mu edot_p, s_ath)
C                  with mu = mu(max(theta, theta_m), P): the solid
C                  softens toward the viscous stress of the melt at
C                  the melting point instead of toward zero, and the
C                  melt stress is limited by s_ath. Reduces to JC
C                  when the melt at theta_m is inviscid.
C  44 TMAX     optional numerical cap on element and band temperature
C              (K); 0 or absent = no cap. Guards against thermal
C              runaway (thermal pressure ~ theta^3 feeds back into the
C              stable time step) in extreme post-collapse cells.
C
C  STATE VARIABLES (*DEPVAR, 18), all scalar
C   1 EQPS   element-average accumulated plastic strain
C   2 EPDOT  element-average plastic strain rate
C   3 LNJ    ln J at t_{n+1}
C   4 TEMP   element mean temperature (ITHERM = 1)
C   5 THM    melting temperature
C   6 THHAT  homologous temperature (band value when banded)
C   7 SBAR   Mandel equivalent stress
C   8 PRES   pressure
C   9 QE     cumulative thermoelastic heat per unit current volume
C  10 QP     cumulative plastic heat per unit current volume (element)
C  11 CV     specific heat c_v
C  12 NITER  Newton iterations used in the last increment
C  13 FB     band indicator (1 = banded; fractional after advection)
C  14 FBEPB  FB * band plastic strain
C  15 FBDTB  FB * band temperature excess (theta_b - theta)
C  16 THB    band temperature (output; = element temperature if no
C            band)
C  17 EPDOTB band plastic strain rate (output)
C  18 EPSH   plastic strain used for JC hardening (element). Equal to
C            EQPS until the material melts; reset to zero above melt
C            (theta >= theta_m), as in Malhotra's code, so that
C            re-solidified material carries no strain hardening.
C            The band hardening strain (SDV 14) is reset in the same
C            way when the band is above melt. EQPS itself is never
C            reset.
C
C  Component order (3D): 11,22,33,12,23,31. Shear strains are tensor
C  components (VUMAT convention).
C=======================================================================
      subroutine vumat(
C Read only -
     1  nblock, ndir, nshr, nstatev, nfieldv, nprops, lanneal,
     2  stepTime, totalTime, dt, cmname, coordMp, charLength,
     3  props, density, strainInc, relSpinInc,
     4  tempOld, stretchOld, defgradOld, fieldOld,
     5  stressOld, stateOld, enerInternOld, enerInelasOld,
     6  tempNew, stretchNew, defgradNew, fieldNew,
C Write only -
     7  stressNew, stateNew, enerInternNew, enerInelasNew )
C
      include 'vaba_param.inc'
C
      dimension props(nprops), density(nblock), coordMp(nblock,*),
     1  charLength(nblock), strainInc(nblock,ndir+nshr),
     2  relSpinInc(nblock,nshr), tempOld(nblock),
     3  stretchOld(nblock,ndir+nshr),
     4  defgradOld(nblock,ndir+nshr+nshr),
     5  fieldOld(nblock,nfieldv), stressOld(nblock,ndir+nshr),
     6  stateOld(nblock,nstatev), enerInternOld(nblock),
     7  enerInelasOld(nblock), tempNew(nblock),
     8  stretchNew(nblock,ndir+nshr),
     9  defgradNew(nblock,ndir+nshr+nshr),
     1  fieldNew(nblock,nfieldv),
     2  stressNew(nblock,ndir+nshr), stateNew(nblock,nstatev),
     3  enerInternNew(nblock), enerInelasNew(nblock)
C
      character*80 cmname
C
      dimension amo(6), amtr(6), am(6)
C
      parameter (zero=0.d0, one=1.d0, two=2.d0, three=3.d0,
     1  half=0.5d0, third=1.d0/3.d0, onep5=1.5d0, tiny=1.d-30,
     2  pi=3.14159265358979d0)
C
      if (ndir.ne.3 .or. nshr.ne.3) then
        write(*,*) 'VUMAT_SUCROSE_BAND: 3D elements only (Eulerian)'
        call xplb_exit
      end if
      if (nstatev .lt. 18) then
        write(*,*) 'VUMAT_SUCROSE_BAND: *DEPVAR must be >= 18'
        call xplb_exit
      end if
C
C---- material properties
      G      = props(1)
      xK0    = props(2)
      xK0p   = props(3)
      gam0   = props(4)
      rho0   = props(5)
      th0    = props(6)
      a1     = props(7)
      a2     = props(8)
      a3     = props(9)
      c0     = props(10)
      c1     = props(11)
      c2     = props(12)
      c3     = props(13)
      Ajc    = props(14)
      Bjc    = props(15)
      xnjc   = props(16)
      Cjc    = props(17)
      edot0  = props(18)
      xmjc   = props(19)
      thm0   = props(20)
      Pref   = props(21)
      Psg    = props(22)
      dsg    = props(23)
      thref  = props(24)
      edlim  = props(25)
      beta   = props(26)
      itherm = nint(props(27))
      thinit = props(28)
      vmu    = props(29)
      pcut   = props(30)
      ijmode = nint(props(31))
      wband  = props(32)
      xkc    = props(33)
      epon   = props(34)
      edmin  = props(35)
      vminf  = props(36)
      bvft   = props(37)
      tv00   = props(38)
      pv     = props(39)
      dv     = props(40)
      alpv   = props(41)
      vmumax = props(42)
      imelt  = 0
      if (nprops .ge. 43) imelt = nint(props(43))
      tmax   = zero
      if (nprops .ge. 44) tmax = props(44)
C
C     Gamma_0 / v0 = Gamma_0 * rho0
      gamr = gam0*rho0
C
C=======================================================================
C  Packaging call at the start of the analysis: linear elastic
C  response only, so Abaqus can estimate wave speeds.
C=======================================================================
      if (totalTime .eq. zero .and. stepTime .eq. zero) then
        do km = 1, nblock
          trde = strainInc(km,1)+strainInc(km,2)+strainInc(km,3)
          do i = 1, 3
            stressNew(km,i) = stressOld(km,i)
     1        + two*G*(strainInc(km,i) - third*trde) + xK0*trde
          end do
          do i = 4, 6
            stressNew(km,i) = stressOld(km,i) + two*G*strainInc(km,i)
          end do
          do k = 1, nstatev
            stateNew(km,k) = stateOld(km,k)
          end do
        end do
        return
      end if
C
C=======================================================================
C  Main loop
C=======================================================================
      do km = 1, nblock
C
        eqpso = stateOld(km,1)
        ephso = stateOld(km,18)
        trde  = strainInc(km,1)+strainInc(km,2)+strainInc(km,3)
C
C------ volume ratio at t_n and t_{n+1} ------------------------------
        if (ijmode .eq. 1 .and. density(km) .gt. tiny) then
C         density is the mid-increment value
          xlnJm = log(rho0/density(km))
          xlnJo = xlnJm - half*trde
          xlnJ  = xlnJm + half*trde
        else
          xlnJo = stateOld(km,3)
          xlnJ  = xlnJo + trde
        end if
        xJo = exp(xlnJo)
        xJ  = exp(xlnJ)
C
C------ Mandel deviatoric stress at t_n: M0_n = J_n dev(T_n) ---------
        po = -third*(stressOld(km,1)+stressOld(km,2)+stressOld(km,3))
        do i = 1, 3
          amo(i) = xJo*(stressOld(km,i) + po)
        end do
        do i = 4, 6
          amo(i) = xJo*stressOld(km,i)
        end do
C
C------ elastic trial: M0_tr = M0_n + 2G dev(dEps) -------------------
        do i = 1, 3
          amtr(i) = amo(i) + two*G*(strainInc(km,i) - third*trde)
        end do
        do i = 4, 6
          amtr(i) = amo(i) + two*G*strainInc(km,i)
        end do
        sbtr = sqrt(onep5*(amtr(1)**2 + amtr(2)**2 + amtr(3)**2
     1        + two*(amtr(4)**2 + amtr(5)**2 + amtr(6)**2)))
C
C------ element mean temperature used in this increment --------------
        if (itherm .eq. 1) then
          th = stateOld(km,4)
          if (th .le. zero) th = thinit
        else
          th = tempNew(km)
        end if
C
C------ band state ----------------------------------------------------
        fw = zero
        if (wband .gt. zero .and. charLength(km) .gt. tiny)
     1    fw = wband/charLength(km)
        fb = stateOld(km,13)
        lact = 0
        if (fw .gt. zero .and. fw .lt. one .and. fb .ge. half)
     1    lact = 1
        if (lact .eq. 1) then
          epsb = stateOld(km,14)/fb
          dtb  = stateOld(km,15)/fb
          if (dtb .lt. zero) dtb = zero
        else
          epsb = ephso
          dtb  = zero
        end if
        if (tmax .gt. zero) then
          if (th .gt. tmax) th = tmax
          if (th + dtb .gt. tmax) dtb = tmax - th
        end if
        thb = th + dtb
C
C------ complete Mie-Grueneisen EoS (D.3) ----------------------------
C       phi(v) = exp(-Gam0 (v/v0 - 1)),  v/v0 = J
        phi  = exp(-gam0*(xJ - one))
        tht  = th/phi
C       lower limit theta~_0 = theta_0/phi(v): thermal pressure
C       vanishes on the theta_0 isotherm, as required by (C.5).
        tht0 = th0/phi
        pres = -(xK0/xJ)*xlnJ*(one - half*(xK0p - two)*xlnJ)
     1       + gamr*phi*( a1*(tht - tht0)
     2                  + a2*(tht**2 - tht0**2)
     3                  + a3*(tht**3 - tht0**3) )
        if (pcut .gt. zero .and. pres .lt. -pcut) pres = -pcut
C
C------ Simon-Glatzel melt temperature (D.6) -------------------------
        base = one + (pres - Pref)/Psg
        if (base .lt. 1.d-12) base = 1.d-12
        thm  = thm0*base**(one/dsg)
        if (thm - thref .gt. tiny) then
          thhat  = (th  - thref)/(thm - thref)
          thhatb = (thb - thref)/(thm - thref)
        else
          thhat  = one
          thhatb = one
        end if
        if (thhat  .lt. zero) thhat  = zero
        if (thhatb .lt. zero) thhatb = zero
C
C------ melt viscosity mu(theta, P) ------------------------------------
        vmue = vmu
        if (vminf .gt. zero) then
          if (lact .eq. 1) then
            tuse = thb
          else
            tuse = th
          end if
C         continuous melt: below theta_m the reference liquid is the
C         melt at the melting point, mu(theta_m(P), P)
          if (imelt .eq. 1 .and. tuse .lt. thm) tuse = thm
          th0v = tv00
          if (pv .gt. zero .and. dv .gt. zero) then
            bv = one + pres/pv
            if (bv .lt. 1.d-12) bv = 1.d-12
            th0v = tv00*bv**(one/dv)
          end if
          vmue = vmumax
          if (tuse - th0v .gt. tiny) then
            argv = bvft/(tuse - th0v) + alpv*pres
            if (argv .lt. log(vmumax/vminf)) vmue = vminf*exp(argv)
          end if
        end if
C
C------ backward-Euler plastic increment ------------------------------
        if (lact .eq. 1) then
C         band carries the flow: band state, compliance fraction fw
          call sucbe(sbtr, epsb, thhatb, dt, G, fw, Ajc, Bjc, xnjc,
     1               Cjc, edot0, xmjc, edlim, vmue, imelt, depb,
     2               nit)
          dep = fw*depb
          sb  = sbtr - three*G*fw*depb
        else
          call sucbe(sbtr, ephso, thhat, dt, G, one, Ajc, Bjc, xnjc,
     1               Cjc, edot0, xmjc, edlim, vmue, imelt, dep,
     2               nit)
          depb = dep
          sb   = sbtr - three*G*dep
        end if
        if (sb .lt. zero) sb = zero
C
C------ radial return and Cauchy stress (D.4) ------------------------
        if (sbtr .gt. tiny) then
          fac = sb/sbtr
        else
          fac = one
        end if
        do i = 1, 6
          am(i) = fac*amtr(i)
        end do
        do i = 1, 3
          stressNew(km,i) = am(i)/xJ - pres
        end do
        do i = 4, 6
          stressNew(km,i) = am(i)/xJ
        end do
C
        eqps = eqpso + dep
C       hardening strain: no strain hardening carried through melt
        ephs = ephso + dep
        if (thhat .ge. one) ephs = zero
        if (dt .gt. zero) then
          edp  = dep/dt
          edpb = depb/dt
        else
          edp  = zero
          edpb = zero
        end if
C
C------ heat per unit current volume (D.10-D.11) ---------------------
        cvd = c0 + c1*tht + c2*tht**2 + c3*tht**3
        if (abs(cvd) .gt. tiny) then
          cv = tht**3/cvd
        else
          cv = zero
        end if
        rc  = density(km)*cv
        dqe = -th*cv*gamr*(xlnJ - xlnJo)
C       plastic heat per unit band volume (= element if no band)
        qb  = (beta/xJ)*sb*depb
        if (lact .eq. 1) then
          dqp = fw*qb
        else
          dqp = qb
        end if
        dq  = dqe + dqp
C
        if (itherm .eq. 1) then
C         adiabatic: rho c_v dtheta = dq
          if (rc .gt. tiny) then
            thnew = th + dq/rc
          else
            thnew = th
          end if
          enerInelasNew(km) = enerInelasOld(km) + dqp/density(km)
        else
          thnew = th
C         Abaqus heat source = (inelastic heat fraction) * rho *
C         d(enerInelas)/dt
          enerInelasNew(km) = enerInelasOld(km) + dq/density(km)
        end if
C
C------ band temperature excess (implicit band-to-element conduction)
        if (lact .eq. 1) then
          ratio = zero
          if (xkc .gt. zero .and. rc .gt. tiny) then
            alph  = xkc/rc
            tau   = wband**2/(pi**2*alph)
            ratio = dt/(tau*(one - fw))
          end if
          if (rc .gt. tiny) then
            dtb = (dtb + (one - fw)*qb/rc)/(one + ratio)
          end if
          epsb = epsb + depb
          if (thhatb .ge. one) epsb = zero
          fbn  = one
        else
C         keep any fractional indicator left by advection
          fbn  = fb
          epsb = ephs
          dtb  = zero
C
C-------- localization onset for the next increment ------------------
C         Peak-stress criterion along the homogeneous path: the
C         element is still flowing plastically (edp >= EDMIN,
C         eqps >= EPON) but its equivalent stress has started to
C         fall (thermal softening has overtaken hardening and rate
C         hardening). The comparison is made on the stress with
C         the JC rate factor divided out, so that a stress drop
C         caused only by a falling strain rate (e.g. behind a shock
C         front) does not count as softening.
C         With m < 1 the JC thermal softening is steepest at
C         theta_hat -> 0, so the stress peaks almost at yield; EPON
C         is therefore the effective threshold and must exceed the
C         plastic strain left by the plane shock (0.05 at u_p = 0.4,
C         0.09 at 0.6 mm/us for these constants).
          edpo  = stateOld(km,2)
          rfn   = one + Cjc*log(max(edp,  edot0)/edot0)
          rfo   = one + Cjc*log(max(edpo, edot0)/edot0)
          sbold = stateOld(km,7)
          if (fw .gt. zero .and. fw .lt. one .and. eqps .ge. epon
     1        .and. edp .ge. edmin .and. edp .gt. zero
     2        .and. thhat .lt. one .and. sb*rfo .lt. sbold*rfn) then
            fbn  = one
            epsb = ephs
            dtb  = zero
          end if
        end if
C
        if (itherm .eq. 1) then
          thbn = thnew + dtb
        else
          thbn = th + dtb
        end if
C
C------ optional temperature cap (TMAX) -------------------------------
        if (tmax .gt. zero) then
          if (thnew .gt. tmax) thnew = tmax
          if (thnew + dtb .gt. tmax) dtb = max(zero, tmax - thnew)
          if (thbn .gt. tmax) thbn = tmax
        end if
C
C------ internal energy per unit mass ---------------------------------
        dw = zero
        do i = 1, 3
          dw = dw + half*(stressOld(km,i)+stressNew(km,i))
     1              *strainInc(km,i)
        end do
        do i = 4, 6
          dw = dw + (stressOld(km,i)+stressNew(km,i))*strainInc(km,i)
        end do
        enerInternNew(km) = enerInternOld(km) + dw/density(km)
C
C------ store state ---------------------------------------------------
        stateNew(km,1)  = eqps
        stateNew(km,2)  = edp
        stateNew(km,3)  = xlnJ
        stateNew(km,4)  = thnew
        stateNew(km,5)  = thm
        if (lact .eq. 1) then
          stateNew(km,6) = thhatb
        else
          stateNew(km,6) = thhat
        end if
        stateNew(km,7)  = sb
        stateNew(km,8)  = pres
        stateNew(km,9)  = stateOld(km,9)  + dqe
        stateNew(km,10) = stateOld(km,10) + dqp
        stateNew(km,11) = cv
        stateNew(km,12) = dble(nit)
        stateNew(km,13) = fbn
        if (fbn .ge. half) then
          stateNew(km,14) = fbn*epsb
          stateNew(km,15) = fbn*dtb
        else
          stateNew(km,14) = stateOld(km,14)
          stateNew(km,15) = stateOld(km,15)
        end if
        stateNew(km,16) = thbn
        stateNew(km,17) = edpb
        stateNew(km,18) = ephs
C
      end do
C
      return
      end
C
C=======================================================================
C  SUCBE: backward-Euler plastic strain increment dep >= 0
C
C  Solves  f(dep) = sbtr - 3G*fw*dep - sigma_JC(dep) = 0  on
C  (0, xmax), xmax = min(sbtr/(3G fw), edlim*dt), with
C     sigma_JC = (A + B (eqpso+dep)^n) (1 + C ln(edJC/edot0))
C                * (1 - thhat^m),
C     edJC     = 1/(1/r - 1/edlim),  r = dep/dt    (inverse of D.8).
C  fw = 1: homogeneous element; fw = w/h: embedded band.
C  f -> +inf as dep -> 0 and f < 0 at xmax, so a root is bracketed.
C  Newton with bracketing; bisection (geometric once xlo > 0) when
C  the Newton step leaves the bracket.
C  IMELT = 1 (and vmu > 0): the same solve at all temperatures with
C     sigma = soft*sigma_ath + wl*min(3 vmu r, sigma_ath),
C  soft = 1 - thhat^m (0 above melt), wl = 1 - soft.
C=======================================================================
      subroutine sucbe(sbtr, eqpso, thhat, dt, G, fw, Ajc, Bjc, xnjc,
     1                 Cjc, edot0, xmjc, edlim, vmu, imelt, dep, nit)
C
      include 'vaba_param.inc'
C
      parameter (zero=0.d0, one=1.d0, three=3.d0, half=0.5d0,
     1  tiny=1.d-30, argmax=500.d0, tolr=1.d-10, tolx=1.d-14)
      parameter (maxit=100)
C
      nit = 0
      dep = zero
      G3  = three*G*fw
      if (sbtr .le. tiny .or. dt .le. zero .or. G3 .le. tiny) return
C
      wl = zero
      if (imelt .eq. 1 .and. vmu .gt. zero) then
C---- continuous melt: one solve for solid and liquid ------------------
        if (thhat .ge. one) then
          soft = zero
        else
          soft = one - thhat**xmjc
        end if
        wl = one - soft
      else
C---- above melt -------------------------------------------------------
        if (thhat .ge. one) then
          if (vmu .gt. zero) then
            dep = sbtr/(G3 + three*vmu/dt)
          else
            dep = min(edlim*dt, sbtr/G3)
          end if
          return
        end if
C
        soft = one - thhat**xmjc
        if (soft .le. tiny) then
          dep = min(edlim*dt, sbtr/G3)
          return
        end if
      end if
C
      xmax = sbtr/G3
      if (edlim*dt .lt. xmax) xmax = edlim*dt
C
C---- explicit estimate at the trial stress ----------------------------
      eps0 = max(eqpso, zero)
      sy   = (Ajc + Bjc*eps0**xnjc)*soft
      if (sy .gt. zero) then
        arg = (sbtr/sy - one)/Cjc
      else
        arg = argmax
      end if
      if (arg .gt. argmax) arg = argmax
      ej   = edot0*exp(arg)
      x    = dt/(one/ej + one/edlim)
C
C     negligible flow over the increment: explicit = implicit
      if (G3*x .le. tolr*sbtr) then
        dep = x
        return
      end if
C
      xlo = zero
      xhi = xmax
      if (x .ge. xhi) x = half*xhi
C
      do it = 1, maxit
        nit = it
        call sucres(x, dt, eps0, soft, wl, vmu, sbtr, G3, Ajc, Bjc,
     1              xnjc, Cjc, edot0, edlim, f, df)
        if (f .gt. zero) then
          xlo = x
        else
          xhi = x
        end if
        if (abs(f) .le. tolr*sbtr) goto 100
        if (xhi - xlo .le. tolx*xhi) goto 100
        if (df .lt. zero) then
          xnew = x - f/df
        else
          xnew = -one
        end if
        if (xnew .le. xlo .or. xnew .ge. xhi) then
          if (xlo .gt. zero) then
            xnew = sqrt(xlo*xhi)
          else
            xnew = half*xhi
          end if
        end if
        x = xnew
      end do
      write(*,*) 'VUMAT_SUCROSE_BAND: SUCBE not converged, f/sbtr =',
     1           f/sbtr
  100 continue
      dep = x
C
      return
      end
C
C=======================================================================
C  SUCRES: residual f and df/ddep for SUCBE (0 < x < xmax)
C  G3 here is 3*G*fw.
C     f = sbtr - G3 x - soft*sa - wl*min(3 vmu r, sa),
C  sa = unsoftened JC strength. wl = 0 gives the original model.
C=======================================================================
      subroutine sucres(x, dt, eps0, soft, wl, vmu, sbtr, G3, Ajc, Bjc,
     1                  xnjc, Cjc, edot0, edlim, f, df)
C
      include 'vaba_param.inc'
C
      parameter (one=1.d0, three=3.d0, zero=0.d0, epsmin=1.d-12,
     1  dmin=1.d-300)
C
      r     = x/dt
      denom = one/r - one/edlim
      if (denom .lt. dmin) denom = dmin
      ej    = one/denom
C
      eps = eps0 + x
      if (eps .lt. epsmin) eps = epsmin
      y   = Ajc + Bjc*eps**xnjc
      dy  = xnjc*Bjc*eps**(xnjc - one)
C
      rf  = one + Cjc*log(ej/edot0)
C     d ln(edJC)/dx = edJC/(r^2 dt) = edJC/(r x)
      dlej = ej/(r*x)
      sa  = y*rf
      dsa = dy*rf + y*Cjc*dlej
      f   = sbtr - G3*x - soft*sa
      df  = -G3 - soft*dsa
      if (wl .gt. zero) then
        sv = three*vmu*r
        if (sv .lt. sa) then
          f  = f  - wl*sv
          df = df - wl*three*vmu/dt
        else
          f  = f  - wl*sa
          df = df - wl*dsa
        end if
      end if
C
      return
      end
