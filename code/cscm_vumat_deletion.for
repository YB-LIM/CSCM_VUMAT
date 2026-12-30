C=======================================================================
C  Developer: Youngbin LIM, developed with Claude
C  Contact  : lyb0684@naver.com
C
C  This is not an official Dassault Systemes code. It is provided as is,
C  without warranty of any kind. Your use of the code is at your sole
C  risk. Do not contact 3DS support for this code.
C  MIT License, see the file LICENSE.
C=======================================================================
C  VUMAT  CSCM with element deletion and strain records
C  Routine cscm0 below is cscm_vumat.for without any change except its
C  name. This routine calls it and then sets the deletion flag
C  (*DEPVAR, DELETE=23): an element is deleted when the applied damage is
C  at least props(38) AND the max principal strain is at least props(39).
C  39 constants, 47 state variables.
C
C ----------------------------------------------------------------------
C Records of the strain history and element deletion, SDV33-47
C 33 largest strain increment (norm)    34 largest strain rate (1/s)
C 35 strain rate at start of damage     36 increment at start of damage
C 37 active increments  38-41 of these above 6e-5, 1e-3, 3e-3, 1e-2
C 42 largest / 43 smallest principal strain  44 crack closures/openings
C 45 rate averaged over 0.1 ms   46 its maximum   47 time of SDV33
C props(39): max principal strain needed for deletion with d>=props(38)
C ----------------------------------------------------------------------
      subroutine vumat(
     1 nblock, ndir, nshr, nstatev, nfieldv, nprops, jInfoArray,
     2 stepTime, totalTime, dtArray, cmname, coordMp, charLength,
     3 props, density, strainInc, relSpinInc,
     4 tempOld, stretchOld, defgradOld, fieldOld,
     5 stressOld, stateOld, enerInternOld, enerInelasOld,
     6 tempNew, stretchNew, defgradNew, fieldNew,
     7 stressNew, stateNew, enerInternNew, enerInelasNew )
      include 'vaba_param.inc'
      dimension props(nprops), density(nblock), coordMp(nblock,*),
     1 charLength(nblock), dtArray(2*(nblock)+1),
     2 strainInc(nblock,ndir+nshr), relSpinInc(nblock,nshr),
     3 tempOld(nblock), stretchOld(nblock,ndir+nshr),
     4 defgradOld(nblock,ndir+nshr+nshr), fieldOld(nblock,nfieldv),
     5 stressOld(nblock,ndir+nshr), stateOld(nblock,nstatev),
     6 enerInternOld(nblock), enerInelasOld(nblock), tempNew(nblock),
     7 stretchNew(nblock,ndir+nshr), defgradNew(nblock,ndir+nshr+nshr),
     8 fieldNew(nblock,nfieldv), stressNew(nblock,ndir+nshr),
     9 stateNew(nblock,nstatev), enerInternNew(nblock),
     1 enerInelasNew(nblock), jInfoArray(*)
      character*80 cmname
      parameter (zero=0.d0, one=1.d0, two=2.d0, half=.5d0,
     1 third=1.d0/3.d0, tav=1.d-4, tiny=1.d-30,
     2 p23=2.0943951023931955d0)
      call cscm0(
     1 nblock, ndir, nshr, nstatev, nfieldv, nprops, jInfoArray,
     2 stepTime, totalTime, dtArray, cmname, coordMp, charLength,
     3 props, density, strainInc, relSpinInc,
     4 tempOld, stretchOld, defgradOld, fieldOld,
     5 stressOld, stateOld, enerInternOld, enerInelasOld,
     6 tempNew, stretchNew, defgradNew, fieldNew,
     7 stressNew, stateNew, enerInternNew, enerInelasNew )
      if (stepTime.eq.zero .and. totalTime.eq.zero) return
      dt=dtArray(1); dconv=props(38); ecr=props(39); fa=one-exp(-dt/tav)
!$OMP SIMD
      do k=1,nblock
        dn=sqrt(strainInc(k,1)**2+strainInc(k,2)**2+strainInc(k,3)**2
     1    +two*(strainInc(k,4)**2+strainInc(k,5)**2+strainInc(k,6)**2))
        r=dn/dt
        dold=max(stateOld(k,17),stateOld(k,21))
        dnew=max(stateNew(k,17),stateNew(k,21))
        st=merge(one,zero,dold.le.zero .and. dnew.gt.zero)
        ac=merge(one,zero,dnew.gt.zero .or. stateNew(k,28).ne.zero)
        up=merge(one,zero,dn.gt.stateOld(k,33))
        stateNew(k,33)=max(stateOld(k,33),dn)
        stateNew(k,34)=max(stateOld(k,34),r)
        stateNew(k,35)=stateOld(k,35)+st*r
        stateNew(k,36)=stateOld(k,36)+st*dn
        stateNew(k,37)=stateOld(k,37)+ac
        stateNew(k,38)=stateOld(k,38)+merge(ac,zero,dn.gt.6.d-5)
        stateNew(k,39)=stateOld(k,39)+merge(ac,zero,dn.gt.1.d-3)
        stateNew(k,40)=stateOld(k,40)+merge(ac,zero,dn.gt.3.d-3)
        stateNew(k,41)=stateOld(k,41)+merge(ac,zero,dn.gt.1.d-2)
C principal total strains
        em=(stateNew(k,7)+stateNew(k,8)+stateNew(k,9))*third
        a=stateNew(k,7)-em; b=stateNew(k,8)-em; c=stateNew(k,9)-em
        d=stateNew(k,10); e=stateNew(k,11); f=stateNew(k,12)
        xj2=half*(a*a+b*b+c*c)+d*d+e*e+f*f
        xj3=a*(b*c-e*e)-d*(d*c-e*f)+f*(d*e-b*f)
        q=sqrt(xj2*third)+tiny
        ca=half*xj3/(q*q*q+tiny)
        th=acos(max(-one,min(one,ca)))*third
        e1=em+two*q*cos(th); e3=em+two*q*cos(th+p23)
        stateNew(k,42)=max(stateOld(k,42),e1)
        stateNew(k,43)=min(stateOld(k,43),e3)
C pressure sign change with brittle damage above 0.1
        po=stateOld(k,1)+stateOld(k,2)+stateOld(k,3)
        pn=stateNew(k,1)+stateNew(k,2)+stateNew(k,3)
        stateNew(k,44)=stateOld(k,44)+merge(one,zero,
     1    po*pn.lt.zero .and. stateNew(k,17).gt.0.1d0)
        ra=stateOld(k,45)+fa*(r-stateOld(k,45))
        stateNew(k,45)=ra; stateNew(k,46)=max(stateOld(k,46),ra)
        stateNew(k,47)=stateOld(k,47)+up*(totalTime-stateOld(k,47))
C deletion flag
        stateNew(k,23)=merge(zero,one,
     1    stateNew(k,22).ge.dconv .and. e1.ge.ecr)
      end do
      return
      end
C=======================================================================
C  cscm0  CSCM : continuous surface cap model for concrete
C  Equations : Murray (2007), report FHWA-HRT-05-062, Federal Highway
C              Administration (figure numbers in brackets below)
C  Solid elements (ndir=3, nshr=3) and converted SPH particles.
C  Units ton-mm-s-MPa. Work arrays are COMPRESSION POSITIVE.
C
C  Vectorization: every loop over the block is a flat SIMD loop, written
C  out component by component, without IF/DO/CALL. Iteration loops and
C  the few block tests sit outside the block loops.
C
C  Not included: kinematic pre-peak hardening (NH, CH). The default
C  concrete input has NH=1, CH=0, for which it is inactive.
C
C  PROPS  1 G      2 K      3 alpha  4 theta  5 lambda 6 beta
C         7 alpha1 8 theta1 9 lambda1 10 beta1
C        11 alpha2 12 theta2 13 lambda2 14 beta2
C        15 R     16 X0    17 W     18 D1    19 D2
C        20 B     21 Gfc   22 D     23 Gft   24 Gfs
C        25 pwrc  26 pwrt  27 pmod
C        28 eta0c 29 Nc    30 eta0t 31 Nt    32 overc 33 overt
C        34 Srate 35 repow 36 irate (0/1)    37 recov
C        38 damage at which the element converts (state 23 becomes 0)
C  STATE  1-6  undamaged viscoplastic stress (compression positive)
C         7-12 total strain (tension positive, tensor shear)
C        13 kappa (cap position)   14 rs brittle   15 r0 brittle
C        16 tau brittle            17 d brittle    18 rs ductile
C        19 r0 ductile             20 tau ductile  21 d ductile
C        22 damage applied         23 flag: 1 active, 0 convert
C        24 plastic volume strain (compaction positive)
C        25 phi  26 psi  27 kappa minus state 13 of the returned point,
C        28 yielding: 1 = start the next return from this point,
C           -1 = tension apex, 0 = elastic
C        29 plastic volume rate / shear rate, 30, 31 brittle and ductile
C           energy measure without overstress, 32 J1 of the returned point
C  *DEPVAR must be at least 32.
C=======================================================================
      subroutine cscm0(
     1 nblock, ndir, nshr, nstatev, nfieldv, nprops, jInfoArray,
     2 stepTime, totalTime, dtArray, cmname, coordMp, charLength,
     3 props, density, strainInc, relSpinInc,
     4 tempOld, stretchOld, defgradOld, fieldOld,
     5 stressOld, stateOld, enerInternOld, enerInelasOld,
     6 tempNew, stretchNew, defgradNew, fieldNew,
     7 stressNew, stateNew, enerInternNew, enerInelasNew )
      include 'vaba_param.inc'
      parameter (i_info_effModDefn = 5)
      dimension props(nprops), density(nblock), coordMp(nblock,*),
     1 charLength(nblock), dtArray(2*(nblock)+1),
     2 strainInc(nblock,ndir+nshr), relSpinInc(nblock,nshr),
     3 tempOld(nblock), stretchOld(nblock,ndir+nshr),
     4 defgradOld(nblock,ndir+nshr+nshr), fieldOld(nblock,nfieldv),
     5 stressOld(nblock,ndir+nshr), stateOld(nblock,nstatev),
     6 enerInternOld(nblock), enerInelasOld(nblock), tempNew(nblock),
     7 stretchNew(nblock,ndir+nshr), defgradNew(nblock,ndir+nshr+nshr),
     8 fieldNew(nblock,nfieldv), stressNew(nblock,ndir+nshr),
     9 stateNew(nblock,nstatev), enerInternNew(nblock),
     1 enerInelasNew(nblock), jInfoArray(*)
      character*80 cmname
      parameter (zero=0.d0, one=1.d0, two=2.d0, three=3.d0, half=.5d0,
     1 third=one/three, sq3=1.7320508075688772d0, tiny=1.d-12,
     2 dcap=0.999d0, ddmax=1.0d0, maxit=3, tolf=1.d-9,
     3 pi6=0.5235987755982988d0, phx=1.5707953d0,
     4 dilr=0.01d0, desub=2.d-5, desuc=6.d-5,
     5 nbin=9)
C     active points, sorted by the number of subincrements, packed
      dimension t1(nblock),t2(nblock),t3(nblock),t4(nblock),t5(nblock),
     1 t6(nblock),ck(nblock),ib(nblock),idx(nblock,0:nbin),
     2 nc(0:nbin),cs(6),wd(nblock),wl(nblock),de(nblock,6),
     3 g0(nblock,6),w0(nblock,32),x0i(nblock),x0p(nblock),
     4 g1(nblock,6),w1(nblock,32),x1i(nblock),x1p(nblock)
C
C --- constants of the block ------------------------------------------
      G=props(1); bulk=props(2); al=props(3); th=props(4); xl=props(5)
      be=props(6); al1=props(7); th1=props(8); xl1=props(9)
      be1=props(10); al2=props(11); th2=props(12); xl2=props(13)
      be2=props(14); Rc=props(15); X0=props(16); W=props(17)
      D1=props(18); D2=props(19); B=props(20); Gfc=props(21)
      D=props(22); Gft=props(23); Gfs=props(24); pwrc=props(25)
      pwrt=props(26); pmod=props(27); eta0c=props(28); xnc=props(29)
      eta0t=props(30); xnt=props(31); overc=props(32); overt=props(33)
      srate=props(34); repow=props(35); rateon=props(36)
      recov=props(37); dconv=props(38)
      G2=two*G; bk3=three*bulk; xlam=bulk-G2*third
      E=9.d0*bulk*G/(three*bulk+G); sqE=sqrt(E); xnu=E/G2-one
      dt=dtArray(1)
C     cap position before hardening: X0 = kappa0 + R Ff(kappa0) [26];
C     triaxial tension strength: Ff(xj1t) = 0 [19]
      ck0=half*X0
      xj1t=-al/(th+xl*be)*half
      do i=1,30
        ex=xl*exp(-be*ck0)
        ck0=ck0-(ck0+Rc*(al-ex+th*ck0)-X0)/(one+Rc*(be*ex+th))
        ex=xl*exp(-be*xj1t)
        xj1t=xj1t-(al-ex+th*xj1t)/(be*ex+th)
      end do
      dFa=be*xl*exp(-be*xj1t)+th
C     softening integrals [48, 51]: brittle ln(1+D), ductile dilogarithm
      c_br=(one+D)*log(one+D)/D
      xi1=(one+B)*log(one+B)/B
      sg=one; dl=zero; q=min(B,one/B); qn=one
      do i=1,60
        qn=qn*q; dl=dl+sg*qn/dble(i*i); sg=-sg
      end do
      if (B.gt.one) dl=1.6449340668482264d0+half*log(B)**2-dl
      xi2=(one+B)*dl/B
C
C --- time increment: undamaged moduli, an upper bound at any state ---
      if (jInfoArray(i_info_effModDefn).eq.1) then
!$OMP SIMD
        do k=1,nblock
          dtArray(1+k)=G
          dtArray(nblock+1+k)=bulk
        end do
      end if
C
C --- elastic trial stress; which points need the full calculation ------
C     Points that have never yielded and whose trial stress is inside a
C     lower bound of the surface (smallest strength ratio, R >= rmn)
C     stay elastic: ib = 0. All other points: ib = 1, 2, 3, ... for
C     1, 2, 4, ... subincrements, from the strain increment (tensor
C     norm) of the point alone, so that the result of a point does not
C     depend on the other points of the block. Before damage starts:
C     steps of desub, up to 256; afterwards steps of desuc, up to 64.
      rmn=0.99d0*min(half,al1-xl1,al2-xl2); de2=one/desub**2
      de3=one/desuc**2
!$OMP SIMD
      do k=1,nblock
        ev=strainInc(k,1)+strainInc(k,2)+strainInc(k,3)
        t1(k)=stateOld(k,1)-xlam*ev-G2*strainInc(k,1)
        t2(k)=stateOld(k,2)-xlam*ev-G2*strainInc(k,2)
        t3(k)=stateOld(k,3)-xlam*ev-G2*strainInc(k,3)
        t4(k)=stateOld(k,4)-G2*strainInc(k,4)
        t5(k)=stateOld(k,5)-G2*strainInc(k,5)
        t6(k)=stateOld(k,6)-G2*strainInc(k,6)
        ck(k)=max(stateOld(k,13),ck0)
        xj1=t1(k)+t2(k)+t3(k); pm=xj1*third
        d11=t1(k)-pm; d22=t2(k)-pm; d33=t3(k)-pm
        xj2=half*(d11*d11+d22*d22+d33*d33)+t4(k)*t4(k)+t5(k)*t5(k)
     1     +t6(k)*t6(k)
        ex=xl*exp(min(-be*xj1,50.d0)); Ff=rmn*max(al-ex+th*xj1,zero)
C       coarser once the damage of this pressure sign has started
        xd0=merge(stateOld(k,17),stateOld(k,21),xj1.lt.zero)
        dn=merge(de3,de2,xd0.gt.zero)
     1    *(strainInc(k,1)**2+strainInc(k,2)**2+strainInc(k,3)**2
     2    +two*(strainInc(k,4)**2+strainInc(k,5)**2+strainInc(k,6)**2))
        x=one+merge(one,zero,dn.gt.one)
     1   +merge(one,zero,dn.gt.4.d0)
     1   +merge(one,zero,dn.gt.16.d0)
     1   +merge(one,zero,dn.gt.64.d0)
     1   +merge(one,zero,dn.gt.256.d0)
     1   +merge(one,zero,dn.gt.1024.d0)
     1   +merge(one,zero,dn.gt.4096.d0)
     1   +merge(one,zero,dn.gt.16384.d0)
        x=min(x,dble(nbin)-two*merge(one,zero,xd0.gt.zero))
        ib(k)=int(merge(zero,x,xj2.lt.Ff*Ff .and. xj1.lt.ck(k)
     1    .and. stateOld(k,14)+stateOld(k,18)+abs(stateOld(k,28))
     2    +abs(stateOld(k,24)).le.zero)+half)
      end do
C     data check call: elastic response with the fictitious strains
      if (stepTime.eq.zero .and. totalTime.eq.zero) then
        do j=1,nstatev
!$OMP SIMD
          do k=1,nblock
            stateNew(k,j)=stateOld(k,j)
          end do
        end do
!$OMP SIMD
        do k=1,nblock
          stressNew(k,1)=-t1(k); stressNew(k,2)=-t2(k)
          stressNew(k,3)=-t3(k); stressNew(k,4)=-t4(k)
          stressNew(k,5)=-t5(k); stressNew(k,6)=-t6(k)
          stateNew(k,23)=one
        end do
        return
      end if
C     lists of the points of each group
      do j=0,nbin
        nc(j)=0
      end do
      do k=1,nblock
        j=ib(k); nc(j)=nc(j)+1; idx(nc(j),j)=k
      end do
C
C --- elastic points: written for the whole block, active points are ---
C     overwritten below
      if (nc(0).gt.0) then
!$OMP SIMD
        do k=1,nblock
          stressNew(k,1)=-t1(k); stressNew(k,2)=-t2(k)
          stressNew(k,3)=-t3(k); stressNew(k,4)=-t4(k)
          stressNew(k,5)=-t5(k); stressNew(k,6)=-t6(k)
          stateNew(k,1)=t1(k); stateNew(k,2)=t2(k); stateNew(k,3)=t3(k)
          stateNew(k,4)=t4(k); stateNew(k,5)=t5(k); stateNew(k,6)=t6(k)
          stateNew(k,7) =stateOld(k,7) +strainInc(k,1)
          stateNew(k,8) =stateOld(k,8) +strainInc(k,2)
          stateNew(k,9) =stateOld(k,9) +strainInc(k,3)
          stateNew(k,10)=stateOld(k,10)+strainInc(k,4)
          stateNew(k,11)=stateOld(k,11)+strainInc(k,5)
          stateNew(k,12)=stateOld(k,12)+strainInc(k,6)
          stateNew(k,13)=ck(k); stateNew(k,14)=zero; stateNew(k,15)=zero
          stateNew(k,16)=zero; stateNew(k,17)=zero; stateNew(k,18)=zero
          stateNew(k,19)=zero; stateNew(k,20)=zero; stateNew(k,21)=zero
          stateNew(k,22)=zero; stateNew(k,23)=one; stateNew(k,24)=zero
          stateNew(k,25)=zero; stateNew(k,26)=zero; stateNew(k,27)=zero
          stateNew(k,28)=zero; stateNew(k,29)=zero; stateNew(k,30)=zero
          stateNew(k,31)=zero; stateNew(k,32)=zero
          dw=half*((stressOld(k,1)+stressNew(k,1))*strainInc(k,1)
     1            +(stressOld(k,2)+stressNew(k,2))*strainInc(k,2)
     2            +(stressOld(k,3)+stressNew(k,3))*strainInc(k,3))
     3       +(stressOld(k,4)+stressNew(k,4))*strainInc(k,4)
     4       +(stressOld(k,5)+stressNew(k,5))*strainInc(k,5)
     5       +(stressOld(k,6)+stressNew(k,6))*strainInc(k,6)
          enerInternNew(k)=enerInternOld(k)+dw/density(k)
          vm=(t1(k)+t2(k)+t3(k))*third
          we=half*(three*vm*vm/bulk*third+((t1(k)-vm)**2
     1      +(t2(k)-vm)**2+(t3(k)-vm)**2+two*(t4(k)*t4(k)
     2      +t5(k)*t5(k)+t6(k)*t6(k)))/G2)
          enerInelasNew(k)=enerInternNew(k)-we/density(k)
        end do
      end if
C
C --- active points -----------------------------------------------------
      cs(1)=ck0; cs(2)=xj1t; cs(3)=dFa; cs(4)=c_br; cs(5)=xi1; cs(6)=xi2
      if (nc(1).eq.nblock) then
        call cscmk(nblock,nblock,props,cs,dt,density,charLength,
     1    strainInc,stressOld,stateOld,enerInternOld,
     2    stressNew,stateNew,enerInternNew,enerInelasNew)
        return
      end if
      do ig=1,nbin
        n=nc(ig)
        if (n.gt.0) then
        nsub=2**(ig-1); fs=one/dble(nsub)
!$OMP SIMD PRIVATE(k)
        do i=1,n
          k=idx(i,ig)
          wd(i)=density(k); wl(i)=charLength(k); x1i(i)=enerInternOld(k)
        end do
        do j=1,6
!$OMP SIMD
          do i=1,n
            de(i,j)=fs*strainInc(idx(i,ig),j)
            g1(i,j)=stressOld(idx(i,ig),j)
          end do
        end do
        do j=1,32
!$OMP SIMD
          do i=1,n
            w1(i,j)=stateOld(idx(i,ig),j)
          end do
        end do
C       the whole update (return, rate effects, damage, energy) is
C       repeated for each subincrement; old and new arrays alternate
        do isub=1,nsub
          if (mod(isub,2).eq.1) then
            call cscmk(n,nblock,props,cs,fs*dt,wd,wl,de,
     1        g1,w1,x1i,g0,w0,x0i,x0p)
          else
            call cscmk(n,nblock,props,cs,fs*dt,wd,wl,de,
     1        g0,w0,x0i,g1,w1,x1i,x1p)
          end if
        end do
        if (nsub.eq.1) then
          call cscmu(n,nblock,idx(1,ig),g0,w0,x0i,x0p,stressNew,stateNew,
     1      enerInternNew,enerInelasNew)
        else
          call cscmu(n,nblock,idx(1,ig),g1,w1,x1i,x1p,stressNew,stateNew,
     1      enerInternNew,enerInelasNew)
        end if
        end if
      end do
      return
      end
C=======================================================================
C  scatter the packed results
C=======================================================================
      subroutine cscmu(n,m,ip,g,w,xi,xp,stressNew,stateNew,
     1 enerInternNew,enerInelasNew)
      include 'vaba_param.inc'
      dimension ip(n),g(m,6),w(m,32),xi(m),xp(m),stressNew(m,6),
     1 stateNew(m,32),enerInternNew(m),enerInelasNew(m)
      do j=1,6
!DIR$ IVDEP
!$OMP SIMD
        do i=1,n
          stressNew(ip(i),j)=g(i,j)
        end do
      end do
      do j=1,32
!DIR$ IVDEP
!$OMP SIMD
        do i=1,n
          stateNew(ip(i),j)=w(i,j)
        end do
      end do
!$OMP SIMD
      do i=1,n
        enerInternNew(ip(i))=xi(i); enerInelasNew(ip(i))=xp(i)
      end do
      return
      end
C=======================================================================
C  one increment of n points: return to the yield surface, rate effects,
C  damage, stress and energy. m: first dimension of the arrays
C=======================================================================
      subroutine cscmk(nblock,m,props,cs,dt,density,charLength,
     1 strainInc,stressOld,stateOld,enerInternOld,
     2 stressNew,stateNew,enerInternNew,enerInelasNew)
      include 'vaba_param.inc'
      dimension props(38),cs(6),density(m),charLength(m),
     1 strainInc(m,6),stressOld(m,6),stateOld(m,32),enerInternOld(m),
     2 stressNew(m,6),stateNew(m,32),enerInternNew(m),enerInelasNew(m)
      parameter (zero=0.d0, one=1.d0, two=2.d0, three=3.d0, half=.5d0,
     1 third=one/three, sq3=1.7320508075688772d0, tiny=1.d-12,
     2 dcap=0.999d0, ddmax=1.0d0, maxit=3, tolf=1.d-9,
     3 pi6=0.5235987755982988d0, phx=1.5707953d0,
     4 dilr=0.01d0, big=-1.d30)
C     trial (t) and returned (s) stress, cap position, yielding marks
      dimension t1(nblock),t2(nblock),t3(nblock),t4(nblock),t5(nblock),
     1 t6(nblock),s1(nblock),s2(nblock),s3(nblock),s4(nblock),
     2 s5(nblock),s6(nblock),ck(nblock),evp(nblock),dil(nblock),
     3 yld(nblock),p1(nblock),p2(nblock),p3(nblock),p4(nblock),
     4 p5(nblock),p6(nblock),ckb(nblock),gps(nblock),
     6 phi(nblock),psi(nblock),dkv(nblock),wm(nblock),
     7 qb(nblock),xjb(nblock),psb(nblock),ypb(nblock),apx(nblock),
     8 ry(nblock),eby(nblock),edy(nblock),xjy(nblock),ty(nblock),
     9 ip(nblock)
C
C --- constants ------------------------------------------
      G=props(1); bulk=props(2); al=props(3); th=props(4); xl=props(5)
      be=props(6); al1=props(7); th1=props(8); xl1=props(9)
      be1=props(10); al2=props(11); th2=props(12); xl2=props(13)
      be2=props(14); Rc=props(15); X0=props(16); W=props(17)
      D1=props(18); D2=props(19); B=props(20); Gfc=props(21)
      D=props(22); Gft=props(23); Gfs=props(24); pwrc=props(25)
      pwrt=props(26); pmod=props(27); eta0c=props(28); xnc=props(29)
      eta0t=props(30); xnt=props(31); overc=props(32); overt=props(33)
      srate=props(34); repow=props(35); rateon=props(36)
      recov=props(37); dconv=props(38)
      G2=two*G; bk3=three*bulk; xlam=bulk-G2*third
      E=9.d0*bulk*G/(three*bulk+G); sqE=sqrt(E); xnu=E/G2-one
      ck0=cs(1); xj1t=cs(2); dFa=cs(3); c_br=cs(4); xi1=cs(5); xi2=cs(6)
C
C --- elastic trial stress and total strain ----------------------------
!$OMP SIMD
      do k=1,nblock
        ev=strainInc(k,1)+strainInc(k,2)+strainInc(k,3)
        t1(k)=stateOld(k,1)-xlam*ev-G2*strainInc(k,1)
        t2(k)=stateOld(k,2)-xlam*ev-G2*strainInc(k,2)
        t3(k)=stateOld(k,3)-xlam*ev-G2*strainInc(k,3)
        t4(k)=stateOld(k,4)-G2*strainInc(k,4)
        t5(k)=stateOld(k,5)-G2*strainInc(k,5)
        t6(k)=stateOld(k,6)-G2*strainInc(k,6)
        stateNew(k,7) =stateOld(k,7) +strainInc(k,1)
        stateNew(k,8) =stateOld(k,8) +strainInc(k,2)
        stateNew(k,9) =stateOld(k,9) +strainInc(k,3)
        stateNew(k,10)=stateOld(k,10)+strainInc(k,4)
        stateNew(k,11)=stateOld(k,11)+strainInc(k,5)
        stateNew(k,12)=stateOld(k,12)+strainInc(k,6)
        ck(k)=max(stateOld(k,13),ck0)
        evp(k)=stateOld(k,24); dil(k)=zero; yld(k)=zero
        gps(k)=zero
        phi(k)=stateOld(k,25); psi(k)=stateOld(k,26)
        dkv(k)=stateOld(k,27); wm(k)=max(stateOld(k,28),zero)
        ry(k)=zero; eby(k)=zero; edy(k)=zero; xjy(k)=zero; ty(k)=zero
      end do
C
C --- return to the yield surface, associated flow ---------------------
C     f = J2 - R**2 Ff**2 Fc [18]. The returned stress has the principal
C     axes of the trial (base) stress, so that the closest point is
C     sought with invariants only: a point of the surface is
C       J1 = kappa + L sin(phi), sqrt(J2) = R Ff cos(phi)   (phi > 0)
C       J1 = kappa + L phi,      sqrt(J2) = R Ff            (phi < 0)
C     with L = X - kappa and the Lode angle psi (0: compression
C     meridian, 60 deg: tension meridian). Newton iteration for phi, psi
C     and kappa with the second derivatives of the surface. The point is
C     on the surface after any number of passes. The edge at psi = 0 is
C     the bound psi >= 0. The iteration starts from the returned point
C     of the last increment, at the first yielding from the trial.
      s9=one/sqrt(9.d0*bulk); sG=one/sqrt(G)
      ypl=zero
!$OMP SIMD REDUCTION(max:ypl)
      do k=1,nblock
        p1(k)=t1(k); p2(k)=t2(k); p3(k)=t3(k)
        p4(k)=t4(k); p5(k)=t5(k); p6(k)=t6(k)
        ckb(k)=ck(k); xj1=p1(k)+p2(k)+p3(k); pm=xj1*third
        d11=p1(k)-pm; d22=p2(k)-pm; d33=p3(k)-pm
        a12=p4(k); a23=p5(k); a31=p6(k)
        xj2=half*(d11*d11+d22*d22+d33*d33)+a12*a12+a23*a23
     1          +a31*a31+1.d-20
        xj3=d11*(d22*d33-a23*a23)-a12*(a12*d33-a23*a31)
     1          +a31*(a12*a23-d22*a31)
        qb(k)=sqrt(xj2); xjb(k)=xj1
        psb(k)=third*acos(max(-one,min(one,1.5d0*sq3*xj3
     1         /(xj2*qb(k)))))
C       yield check of the base stress
        cb=cos(pi6-psb(k)); sb=sin(pi6-psb(k))
          ex=xl*exp(min(-be*xj1,50.d0)); Ff=max(al-ex+th*xj1,zero)
          xjp=max(xj1,zero)
          q1=min(al1-xl1*exp(-be1*xjp)+th1*xjp,one)
          q2=min(al2-xl2*exp(-be2*xjp)+th2*xjp,one)
          aa1=sq3*q2+two*q1*(q2-one); aa0=two*q1*q1*(q2-one)
          a=(-aa1+sqrt(aa1*aa1-4.d0*q2*aa0))/(two*q2)
          bb=(two*q1+a)**2-three; u=cb-a*sb; b2=u*u+bb*sb*sb; b1=a*u
          b0=-(three+bb-a*a)*0.25d0
          R=(sqrt(max(b1*b1-4.d0*b2*b0,tiny))-b1)/(two*b2)
        exk=xl*exp(-be*ckb(k)); dx=Rc*(al-exk+th*ckb(k))
        Fc=max(one-(max(xj1-ckb(k),zero)/dx)**2,zero)
        ypb(k)=merge(one,zero,qb(k).gt.R*Ff*sqrt(Fc)*(one+1.d-10)
     1     +1.d-10 .or. xj1.ge.ckb(k)+dx .or. xj1.le.xj1t)
C       base in the normal cone of the tension apex: q cos(psb) is the
C       support function of the section
        apx(k)=ypb(k)*merge(one,zero,9.d0*bulk*qb(k)*cos(psb(k))*dFa
     1       +G*(xj1-xj1t).le.zero)
C       start of the iteration
        xx=max(min(xj1,ckb(k)+0.95d0*dx),xj1t+0.01d0)-ckb(k)
        phc=merge(asin(min(max(xx/dx,zero),one)),xx/dx,xx.gt.zero)
        phi(k)=phc+wm(k)*(phi(k)-phc)
        psi(k)=psb(k)+wm(k)*(psi(k)-psb(k))
        ck(k)=ckb(k)+wm(k)*dkv(k)
        ypl=max(ypl,ypb(k)*(one-apx(k)))
      end do
      if (ypl.gt.half) then
      do it=1,maxit
        fmax=zero
!$OMP SIMD REDUCTION(max:fmax)
        do k=1,nblock
C         cap [25-27] and its hardening
          exk=xl*exp(-be*ck(k)); Fk=al-exk+th*ck(k); dFk=be*exk+th
          dx=Rc*Fk; dL=Rc*dFk; xx=ck(k)+dx-X0; hx=D1+two*D2*xx
          hk=(one+dL)*W*hx*exp(-xx*(D1+D2*xx))
          dhk=hk*(-Rc*be*be*exk/(one+dL)+(one+dL)*(two*D2/hx-hx))
          hk=max(hk,1.d-9)
C         point: J1 and C = sqrt(Fc) with derivatives (p phi, k kappa)
          tc=merge(one,zero,phi(k).gt.zero)
          sp=sin(phi(k)); cp=cos(phi(k))
          xs=tc*sp+(one-tc)*phi(k); cc=tc*cp+one-tc
          xj1=ck(k)+dx*xs; xjf=dx*cc; xjff=-tc*dx*sp
          xjk=one+dL*xs; xjfk=dL*cc; cf=-tc*sp; cff=-tc*cp
C         shear surface [19], strength ratios [32]
          ex=xl*exp(min(-be*xj1,50.d0)); Ff=max(al-ex+th*xj1,1.d-9)
          dFf=be*ex+th; ddF=-be*be*ex
          xjp=max(xj1,zero); tp=merge(one,zero,xj1.gt.zero)
          e1=xl1*exp(-be1*xjp); e2=xl2*exp(-be2*xjp)
          q1=al1-e1+th1*xjp; q2=al2-e2+th2*xjp
          c1=tp*merge(one,zero,q1.lt.one)
          c2=tp*merge(one,zero,q2.lt.one)
          dq1=c1*(be1*e1+th1); dq2=c2*(be2*e2+th2)
          eq1=-c1*be1*be1*e1; eq2=-c2*be2*be2*e2
          q1=min(q1,one); q2=min(q2,one)
C         Rubin function [31]: first and second derivatives with
C         respect to J1 (j) and beta = 30 deg - psi (b)
          aa1=sq3*q2+two*q1*(q2-one); aa0=two*q1*q1*(q2-one)
          a=(-aa1+sqrt(aa1*aa1-4.d0*q2*aa0))/(two*q2)
          da1=sq3*dq2+two*(dq1*(q2-one)+q1*dq2)
          da0=4.d0*q1*dq1*(q2-one)+two*q1*q1*dq2
          ea1=sq3*eq2+two*(eq1*(q2-one)+two*dq1*dq2+q1*eq2)
          ea0=4.d0*(dq1*dq1+q1*eq1)*(q2-one)+8.d0*q1*dq1*dq2
     1       +two*q1*q1*eq2
          dn=one/(two*q2*a+aa1)
          da=-(dq2*a*a+da1*a+da0)*dn
          ea=-(eq2*a*a+ea1*a+ea0+two*(two*dq2*a+da1)*da
     1       +two*q2*da*da)*dn
          er=two*q1+a; de=two*dq1+da; bb=er*er-three; db=two*er*de
          eb=two*(de*de+er*(two*eq1+ea))
          bh=pi6-psi(k); cb=cos(bh); sb=sin(bh)
          u=cb-a*sb; ub=-sb-a*cb; uj=-da*sb; ujj=-ea*sb; ujb=-da*cb
          b2=u*u+bb*sb*sb; b1=a*u; b0=-(three+bb-a*a)*0.25d0
          b2b=two*(u*ub+bb*sb*cb)
          b2bb=two*(ub*ub-u*u+bb*(cb*cb-sb*sb))
          b2j=two*u*uj+db*sb*sb
          b2jj=two*(uj*uj+u*ujj)+eb*sb*sb
          b2jb=two*(uj*ub+u*ujb+db*sb*cb)
          b1b=a*ub; b1bb=-a*u; b1j=da*u+a*uj
          b1jj=ea*u+two*da*uj+a*ujj; b1jb=da*ub+a*ujb
          b0j=-(db-two*a*da)*0.25d0
          b0jj=-(eb-two*(da*da+a*ea))*0.25d0
          sr=sqrt(max(b1*b1-4.d0*b2*b0,tiny)); R=(sr-b1)/(two*b2)
          ri=one/sr
          Rb=-(b2b*R*R+b1b*R)*ri; Rj=-(b2j*R*R+b1j*R+b0j)*ri
          cwb=two*b2b*R+b1b; cwj=two*b2j*R+b1j
          Rbb=-(b2bb*R*R+b1bb*R+two*(cwb*Rb+b2*Rb*Rb))*ri
          Rjj=-(b2jj*R*R+b1jj*R+b0jj+two*(cwj*Rj+b2*Rj*Rj))*ri
          Rjb=-(b2jb*R*R+b1jb*R+cwj*Rb+cwb*Rj+two*b2*Rj*Rb)*ri
C         radius g = R Ff C and derivatives (l: psi)
          h0=R*Ff; hj=Rj*Ff+R*dFf; hjj=Rjj*Ff+two*Rj*dFf+R*ddF
          hl=-Rb*Ff; hlj=-(Rjb*Ff+Rb*dFf)
          gg=h0*cc; gi=one/max(gg,1.d-9)
          gf=hj*xjf*cc+h0*cf; gk=hj*xjk*cc
          gff=(hjj*xjf*xjf+hj*xjff)*cc+two*hj*xjf*cf+h0*cff
          gfk=(hjj*xjf*xjk+hj*xjfk)*cc+hj*xjk*cf
          gfl=hlj*xjf*cc+hl*cf; glk=hlj*xjk*cc
          w1=-Rb/R; w2=Rbb/R
C         vector from the point to the base, scaled so that its square
C         is twice the elastic energy: J1, radial and hoop parts
          dps=psb(k)-psi(k); cd=cos(dps)
          rj1=(xjb(k)-xj1)*s9; rr=(qb(k)*cd-gg)*sG
          rh=qb(k)*sin(dps)*sG
          vj=xjf*s9; vr=gf*sG; uk=xjk*s9; ur=gk*sG
C         outer normal and distance along it
          en=one/sqrt(vr*vr+vj*vj*(one+w1*w1)+1.d-30)
          xn1=-vr*en; xn2=vj*en; xn3=-vj*w1*en
          dst=max(xn1*rj1+xn2*rr+xn3*rh,zero)
C         cap position: dkappa = c0k + c1k dphi
          tk=merge(one,zero,xjb(k).gt.xj1)
          dn=one/(bk3*(hk+(ck(k)-ckb(k))*dhk)+tk*xjk)
          c0k=-(bk3*hk*(ck(k)-ckb(k))-tk*(xjb(k)-xj1))*dn
          c1k=-tk*xjf*dn
C         Newton system for dphi and dm = g dpsi: metric + distance
C         times curvature, positive for a convex surface
          hff=max(-dst*(xn1*xjff*s9+xn2*gff*sG),zero)
          hfk=-dst*(xn1*xjfk*s9+xn2*gfk*sG)
          hfl=-dst*(xn2*gfl+xn3*gf)*sG*gi
          hlk=-dst*(xn2*glk+xn3*gk)*sG*gi
          hll=-dst*(xn2*(w2-one)+two*xn3*w1)*sG*gi
          afk=vj*uk+vr*ur+hfk; alk=w1*sG*ur+hlk
          a11=vj*vj+vr*vr+hff+c1k*afk
          a1l=vr*w1*sG+hfl; al0=a1l+c1k*alk
          all=(one+w1*w1)*sG*sG+max(hll,zero)
          b1r=vj*rj1+vr*rr-c0k*afk; blr=(w1*rr+rh)*sG-c0k*alk
          dt0=max(a11*all-a1l*al0,0.3d0*(vj*vj*(one+w1*w1)+vr*vr)
     1       *sG*sG*a11/(vj*vj+vr*vr+hff)+1.d-30)
          df=(b1r*all-a1l*blr)/dt0; dl0=(a11*blr-al0*b1r)/dt0*gi
C         bounds of psi: there the return is along the meridian
          pn=psi(k)+max(-0.35d0,min(0.35d0,dl0))
          tb=merge(one,zero,pn.lt.zero .or. pn.gt.two*pi6)
          pn=max(zero,min(two*pi6,pn))
          en=one/sqrt(vr*vr+vj*vj+1.d-30); xn1=-vr*en; xn2=vj*en
          ds2=max(xn1*rj1+xn2*rr,zero)
          afk=vj*uk+vr*ur-ds2*(xn1*xjfk*s9+xn2*gfk*sG)
          a1b=vj*vj+vr*vr+c1k*afk
     1       +max(-ds2*(xn1*xjff*s9+xn2*gff*sG),zero)
          dfb=(vj*rj1+vr*rr-c0k*afk-vr*w1*sG*gg*(pn-psi(k)))
     1       /max(a1b,1.d-30)
          df=tb*dfb+(one-tb)*df
          df=max(-0.6d0,min(0.6d0,df))
C         the slope of the surface jumps at J1 = 0: one pass goes at
C         most 0.3 MPa beyond it
          pf=max((xj1t+1.d-6-ck(k))/dx,min(phx,phi(k)+df))
          x1=min(pf,(0.3d0-ck(k))/dx); x2=max(pf,(-0.3d0-ck(k))/dx)
          pf=merge(x1,pf,xj1.lt.zero); pf=merge(x2,pf,xj1.gt.zero)
          act=ypb(k)*(one-apx(k))
          xm=act*(abs(pf-phi(k))+abs(pn-psi(k)))
          fmax=max(fmax,xm)
          ck(k)=ck(k)+act*(max(ckb(k),ck(k)+c0k+c1k*(pf-phi(k)))-ck(k))
          phi(k)=phi(k)+act*(pf-phi(k)); psi(k)=psi(k)+act*(pn-psi(k))
        end do
        if (fmax.lt.tolf) exit
      end do
      end if
C     returned stress: the point (g, psi) in the plane of the deviator
C     of the base stress and an axis of it: the most compressive one
C     for psb < 30 deg, else the most tensile one (distinct axes)
      yf=zero
!$OMP SIMD REDUCTION(max:yf)
      do k=1,nblock
        act=ypb(k)*(one-apx(k))
        exk=xl*exp(-be*ck(k)); dx=Rc*(al-exk+th*ck(k))
        tc=merge(one,zero,phi(k).gt.zero)
        xj1=ck(k)+dx*(tc*sin(phi(k))+(one-tc)*phi(k))
        cc=tc*cos(phi(k))+one-tc
        cb=cos(pi6-psi(k)); sb=sin(pi6-psi(k))
          ex=xl*exp(min(-be*xj1,50.d0)); Ff=max(al-ex+th*xj1,zero)
          xjp=max(xj1,zero)
          q1=min(al1-xl1*exp(-be1*xjp)+th1*xjp,one)
          q2=min(al2-xl2*exp(-be2*xjp)+th2*xjp,one)
          aa1=sq3*q2+two*q1*(q2-one); aa0=two*q1*q1*(q2-one)
          a=(-aa1+sqrt(aa1*aa1-4.d0*q2*aa0))/(two*q2)
          bb=(two*q1+a)**2-three; u=cb-a*sb; b2=u*u+bb*sb*sb; b1=a*u
          b0=-(three+bb-a*a)*0.25d0
          R=(sqrt(max(b1*b1-4.d0*b2*b0,tiny))-b1)/(two*b2)
        gg=act*R*Ff*cc; xj1=act*xj1+(one-act)*xj1t
        pm=xjb(k)*third; d11=p1(k)-pm; d22=p2(k)-pm; d33=p3(k)-pm
        a12=p4(k); a23=p5(k); a31=p6(k); xj2=qb(k)*qb(k)
        tb=merge(one,zero,psb(k).lt.pi6)
        axa=(one-tb)*two*pi6
        sgx=tb-(one-tb); se=sgx*two/sq3*qb(k)*cos(psb(k)-axa)
        sp=se*se-xj2; c3=sgx*sq3/(three*se*se-xj2)
        x1=c3*(d11*d11+a12*a12+a31*a31+se*d11+sp)-sgx*sq3*third
        x2=c3*(a12*a12+d22*d22+a23*a23+se*d22+sp)-sgx*sq3*third
        x3=c3*(a31*a31+a23*a23+d33*d33+se*d33+sp)-sgx*sq3*third
        x4=c3*(a12*(d11+d22)+a23*a31+se*a12)
        x5=c3*(a23*(d22+d33)+a12*a31+se*a23)
        x6=c3*(a31*(d11+d33)+a12*a23+se*a31)
        st0=sin(psb(k)-axa); st1=sin(psi(k)-axa)
        w1=gg/qb(k)*st1/(st0+sign(1.d-30,st0))
        w1=max(-one,min(one,w1))
        w2=gg*cos(psi(k)-axa)-w1*qb(k)*cos(psb(k)-axa)
        yp=ypb(k); ye=one-yp; pl=yp*xj1*third+ye*pm
        s1(k)=pl+ye*d11+yp*(w1*d11+w2*x1)
        s2(k)=pl+ye*d22+yp*(w1*d22+w2*x2)
        s3(k)=pl+ye*d33+yp*(w1*d33+w2*x3)
        s4(k)=ye*a12+yp*(w1*a12+w2*x4)
        s5(k)=ye*a23+yp*(w1*a23+w2*x5)
        s6(k)=ye*a31+yp*(w1*a31+w2*x6)
        ck(k)=ckb(k)+act*(ck(k)-ckb(k))
        dvp=yp*(xjb(k)-xj1)/bk3; evp(k)=evp(k)+dvp
C       volume and shear parts of the plastic strain increment
        dil(k)=yp*dvp+ye*dil(k)
        gps(k)=yp*sqrt(third*max(gg*gg+xj2-two*gg*qb(k)
     1        *cos(psi(k)-psb(k)),zero))/G+ye*gps(k)
        yld(k)=max(yld(k),yp); wm(k)=act-yp*(one-act); dkv(k)=zero
        yf=max(yf,yp*(one-abs(stateOld(k,28))))
      end do
C     yielding begins inside the increment at some point of the block
      if (yf.gt.half) then
        n=0
        do k=1,nblock
          if (yld(k)-abs(stateOld(k,28)).gt.half) then
            n=n+1; ip(n)=k
          end if
        end do
        call cscmc(n,nblock,m,ip,props,cs,strainInc,stateOld,
     1    stateNew,t1,t2,t3,t4,t5,t6,ry,eby,edy,xjy,ty)
      end if
C
C --- rate effects, damage, stress --------------------------------------
!$OMP SIMD
      do k=1,nblock
        xj1=max(s1(k)+s2(k)+s3(k),merge(xj1t,big,yld(k).gt.half))
        pshift=(xj1-(s1(k)+s2(k)+s3(k)))*third
        s1(k)=s1(k)+pshift; s2(k)=s2(k)+pshift; s3(k)=s3(k)+pshift
        pm=xj1*third; d11=s1(k)-pm; d22=s2(k)-pm; d33=s3(k)-pm
        xj2=half*(d11*d11+d22*d22+d33*d33)
     1      +s4(k)*s4(k)+s5(k)*s5(k)+s6(k)*s6(k)+tiny
        tn=merge(one,zero,xj1.lt.zero)
        rat=abs(xj1)/sqrt(three*xj2)
        trc=min(rat,one)**pwrc; trt=min(rat,one)**pwrt
C       effective strain rate and fluidity [62-66]
        ev=(strainInc(k,1)+strainInc(k,2)+strainInc(k,3))*third
        edot=sqrt(two*third*((strainInc(k,1)-ev)**2
     1       +(strainInc(k,2)-ev)**2+(strainInc(k,3)-ev)**2
     2       +two*(strainInc(k,4)**2+strainInc(k,5)**2
     3       +strainInc(k,6)**2)))/dt+1.d-10
        eln=log(edot)
        ett=eta0t*exp(-xnt*eln); etc=eta0c*exp(-xnc*eln); ets=srate*ett
        eta=merge(ets+trt*(ett-ets),ets+trc*(etc-ets),xj1.lt.zero)
        ovr=merge(overt,overc,xj1.lt.zero)
        eta=rateon*min(eta,ovr/(E*edot))
        gam=dt/(eta+dt)
C       with rate effects only the part gam of the return is realised,
C       so the cap moves by the same part (independent of the step size)
        ckold=max(stateOld(k,13),ck0)
        stateNew(k,25)=phi(k); stateNew(k,26)=psi(k)
        stateNew(k,27)=(one-gam)*(ck(k)-ckold); stateNew(k,28)=wm(k)
        ck(k)=ckold+gam*(ck(k)-ckold)
        evp(k)=stateOld(k,24)+gam*(evp(k)-stateOld(k,24))
        v1=t1(k)+gam*(s1(k)-t1(k)); v2=t2(k)+gam*(s2(k)-t2(k))
        v3=t3(k)+gam*(s3(k)-t3(k)); v4=t4(k)+gam*(s4(k)-t4(k))
        v5=t5(k)+gam*(s5(k)-t5(k)); v6=t6(k)+gam*(s6(k)-t6(k))
C       energy measures of total strain [37, 38]
        e1=stateNew(k,7); e2=stateNew(k,8); e3=stateNew(k,9)
        g12=stateNew(k,10); g23=stateNew(k,11); g31=stateNew(k,12)
        em=(e1+e2+e3)*third; h1=e1-em; h2=e2-em; h3=e3-em
        ej2=half*(h1*h1+h2*h2+h3*h3)+g12*g12+g23*g23+g31*g31+1.d-30
        ej3=h1*(h2*h3-g23*g23)-g12*(g12*h3-g23*g31)
     1      +g31*(g12*g23-h2*g31)
        sej=sqrt(ej2)
        ang=acos(max(-one,min(one,1.5d0*sq3*ej3/(ej2*sej))))*third
        emax=max(em+two/sq3*sej*cos(ang),zero)
        taub=sqE*emax
        taud=sqrt(max(-(s1(k)*e1+s2(k)*e2+s3(k)*e3
     1       +two*(s4(k)*g12+s5(k)*g23+s6(k)*g31)),zero))
C       the same measures without the overstress: its elastic strain,
C       C^-1 (v - s), is taken out
        pd=(v1+v2+v3-s1(k)-s2(k)-s3(k))*third
        pv=pd/bk3
        y1=e1+(v1-s1(k)-pd)/G2+pv; y2=e2+(v2-s2(k)-pd)/G2+pv
        y3=e3+(v3-s3(k)-pd)/G2+pv
        y12=g12+(v4-s4(k))/G2; y23=g23+(v5-s5(k))/G2
        y31=g31+(v6-s6(k))/G2
        em=(y1+y2+y3)*third; h1=y1-em; h2=y2-em; h3=y3-em
        ej2=half*(h1*h1+h2*h2+h3*h3)+y12*y12+y23*y23+y31*y31+1.d-30
        ej3=h1*(h2*h3-y23*y23)-y12*(y12*h3-y23*y31)
     1      +y31*(y12*y23-h2*y31)
        sej=sqrt(ej2)
        ang=acos(max(-one,min(one,1.5d0*sq3*ej3/(ej2*sej))))*third
        esb=sqE*max(em+two/sq3*sej*cos(ang),1.d-9)
        esd=sqrt(max(-(s1(k)*y1+s2(k)*y2+s3(k)*y3
     1       +two*(s4(k)*y12+s5(k)*y23+s6(k)*y31)),1.d-12))
C       thresholds: set when plastic compaction has ended (volume rate
C       below 1 % of the shear rate, or dilation), then fixed. The time
C       of this event is located inside the increment: linear between
C       the first yielding (or the old state, when already yielding)
C       and the end. co, cn: condition at both ends
        yn=merge(one,zero,yld(k).gt.half); yo=abs(stateOld(k,28))
        fy=yn*(one-yo)
        ro=yo*stateOld(k,29)+fy*ry(k); ebo=yo*stateOld(k,30)+fy*eby(k)
        edo=yo*stateOld(k,31)+fy*edy(k)
        xjo=yo*stateOld(k,32)+fy*xjy(k)
        rn=max(-one,min(one,dil(k)/max(gps(k),1.d-14)))
        do0=merge(one,zero,ro.lt.dilr); dn0=merge(one,zero,rn.lt.dilr)
        tno=merge(one,zero,xjo.lt.zero)
        xd=(one-do0)*max(zero,min(one,(ro-dilr)/max(ro-rn,tiny)))
        xj=merge(max(zero,min(one,abs(xjo)/max(abs(xj1-xjo),tiny))),
     1     zero,abs(tn-tno).gt.half)
        co=do0*tno; cn=dn0*tn
        xb=(one-co)*max(xd,xj); cbr=yn*max(co,cn)
        co=do0*(one-tno); cn=dn0*(one-tn)
        xc=(one-co)*max(xd,xj); cdu=yn*max(co,cn)
        snb=merge(zero,cbr,stateOld(k,14).gt.zero)
        snd=merge(zero,cdu,stateOld(k,18).gt.zero)
        rsb=merge(stateOld(k,14),snb*max(ebo+xb*(esb-ebo),1.d-9),
     1            stateOld(k,14).gt.zero)
        rsd=merge(stateOld(k,18),snd*max(edo+xc*(esd-edo),1.d-9),
     1            stateOld(k,18).gt.zero)
C       with rate effects the start of damage is shifted [39] until the
C       energy measure reaches it; also located inside the increment
        shf=sqE*edot*eta
        etay=merge(ets+ty(k)*(ett-ets),ets+ty(k)*(etc-ets),
     1       xjo.lt.zero)
        shy=sqE*edot*rateon*min(etay,ovr/(E*edot))
        sho=fy*shy+(one-fy)*max(stateOld(k,15)-stateOld(k,14),zero)
        go=fy*eby(k)+(one-fy)*stateOld(k,16)-rsb-sho
        gn=taub-rsb-shf
        x=merge(one-snb*(one-xb),max(zero,min(one,-go/max(gn-go,tiny))),
     1    go.ge.zero)
        x=merge(max(x,snb*xb),one,gn.gt.zero)
        r0b=merge(stateOld(k,15),rsb+sho+x*(shf-sho),
     1            stateOld(k,17).gt.zero)
        sho=fy*shy+(one-fy)*max(stateOld(k,19)-stateOld(k,18),zero)
        go=fy*edy(k)+(one-fy)*stateOld(k,20)-rsd-sho
        gn=taud-rsd-shf
        x=merge(one-snd*(one-xc),max(zero,min(one,-go/max(gn-go,tiny))),
     1    go.ge.zero)
        x=merge(max(x,snd*xc),one,gn.gt.zero)
        r0d=merge(stateOld(k,19),rsd+sho+x*(shf-sho),
     1            stateOld(k,21).gt.zero)
        stateNew(k,29)=yn*rn; stateNew(k,30)=yn*esb
        stateNew(k,31)=yn*esd; stateNew(k,32)=yn*xj1
        actb=merge(one,zero,rsb.gt.zero)
        actd=merge(one,zero,rsd.gt.zero)
C       fracture energy of the stress state and rate [54-56]
        fb=r0b/max(rsb,tiny); fd=r0d/max(rsd,tiny)
        gfb=(Gfs+trt*(Gft-Gfs))*exp(repow*log(max(fb,one)))
        gfd=(Gfs+trc*(Gfc-Gfs))*exp(repow*log(max(fd,one)))
C       brittle damage [41, 50]
        xlc=charLength(k)
        C=r0b*xlc*c_br/gfb
        eb=exp(-min(C*max(taub-r0b,zero),200.d0))
        dbn=dcap/D*((one+D)/(one+D*eb)-one)*actb*tn
        dbn=max(stateOld(k,17),min(dbn,stateOld(k,17)+ddmax))
C       ductile damage [42, 43, 46, 53]
        rr=min(one/max(rat,tiny),one)
        dmx=min(dcap,dcap*rr*sqrt(rr)*exp(1.5d0*log(max(fd,one))))
        bq=two*xlc*r0d*xi1/gfd; cq=two*xlc*xi2/gfd
        A=half*(bq+sqrt(bq*bq+4.d0*cq))*exp(pmod*log(dmx+0.001d0))
        eb=exp(-min(A*max(taud-r0d,zero),200.d0))
        ddn=dmx/B*((one+B)/(one+B*eb)-one)*actd*(one-tn)
        ddn=max(stateOld(k,21),min(ddn,stateOld(k,21)+ddmax))
C       crack closure [57]: brittle damage scaled by recov in compression
        dap=max(ddn,dbn*merge(one,recov,v1+v2+v3.lt.zero))
        rd=one-dap
C
        stressNew(k,1)=-rd*v1; stressNew(k,2)=-rd*v2
        stressNew(k,3)=-rd*v3; stressNew(k,4)=-rd*v4
        stressNew(k,5)=-rd*v5; stressNew(k,6)=-rd*v6
        stateNew(k,1)=v1; stateNew(k,2)=v2; stateNew(k,3)=v3
        stateNew(k,4)=v4; stateNew(k,5)=v5; stateNew(k,6)=v6
        stateNew(k,13)=ck(k); stateNew(k,14)=rsb; stateNew(k,15)=r0b
        stateNew(k,16)=taub;  stateNew(k,17)=dbn; stateNew(k,18)=rsd
        stateNew(k,19)=r0d;   stateNew(k,20)=taud; stateNew(k,21)=ddn
        stateNew(k,22)=dap
        stateNew(k,23)=merge(zero,one,max(dbn,ddn).ge.dconv)
        stateNew(k,24)=evp(k)
C       internal energy and its dissipated part, per unit mass
        dw=half*((stressOld(k,1)+stressNew(k,1))*strainInc(k,1)
     1          +(stressOld(k,2)+stressNew(k,2))*strainInc(k,2)
     2          +(stressOld(k,3)+stressNew(k,3))*strainInc(k,3))
     3     +(stressOld(k,4)+stressNew(k,4))*strainInc(k,4)
     4     +(stressOld(k,5)+stressNew(k,5))*strainInc(k,5)
     5     +(stressOld(k,6)+stressNew(k,6))*strainInc(k,6)
        enerInternNew(k)=enerInternOld(k)+dw/density(k)
        vm=(v1+v2+v3)*third
        we=half*rd*(three*vm*vm/bulk*third+((v1-vm)**2+(v2-vm)**2
     1     +(v3-vm)**2+two*(v4*v4+v5*v5+v6*v6))/G2)
        enerInelasNew(k)=enerInternNew(k)-we/density(k)
      end do
      return
      end
C=======================================================================
C  first yielding inside the increment: the elastic path from the old to
C  the trial stress meets the surface at the fraction x. Bracketed secant
C  steps (Illinois) for g = J2 - R**2 Ff abs(Ff) Fc. At this point: ratio
C  of the volume and shear parts of the flow direction (ry), energy
C  measures (eby, edy), J1 (xjy) and stress-state ratio (ty).
C=======================================================================
      subroutine cscmc(n,nblock,m,ip,props,cs,strainInc,stateOld,
     1 stateNew,t1,t2,t3,t4,t5,t6,ry,eby,edy,xjy,ty)
      include 'vaba_param.inc'
      dimension props(38),cs(6),strainInc(m,6),stateOld(m,32),
     1 stateNew(m,32),t1(nblock),t2(nblock),t3(nblock),t4(nblock),
     2 t5(nblock),t6(nblock),ry(nblock),eby(nblock),edy(nblock),
     3 xjy(nblock),ty(nblock),ip(n)
      parameter (zero=0.d0, one=1.d0, two=2.d0, three=3.d0, half=.5d0,
     1 third=one/three, sq3=1.7320508075688772d0, tiny=1.d-12,
     2 pi6=0.5235987755982988d0, ncr=6, dj=1.d-3)
      dimension qa(n),qe(n),ga(n),ge(n),sd(n),gp(n),so(n,6),ds(n,6),
     1 ee(n,6),dg(n,6),ckk(n),ro(n),eo(n),fo(n),xo(n),yo(n)
      G=props(1); bulk=props(2); al=props(3); th=props(4); xl=props(5)
      be=props(6); al1=props(7); th1=props(8); xl1=props(9)
      be1=props(10); al2=props(11); th2=props(12); xl2=props(13)
      be2=props(14); Rc=props(15); pwrc=props(25); pwrt=props(26)
      sqE=sqrt(9.d0*bulk*G/(three*bulk+G)); ck0=cs(1)
!$OMP SIMD PRIVATE(k)
      do i=1,n
        k=ip(i); ds(i,1)=t1(k); ds(i,2)=t2(k); ds(i,3)=t3(k)
        ds(i,4)=t4(k); ds(i,5)=t5(k); ds(i,6)=t6(k)
        ckk(i)=max(stateOld(k,13),ck0)
      end do
      do j=1,6
!$OMP SIMD
        do i=1,n
          so(i,j)=stateOld(ip(i),j); ds(i,j)=ds(i,j)-so(i,j)
          dg(i,j)=strainInc(ip(i),j); ee(i,j)=stateNew(ip(i),j+6)
        end do
      end do
!$OMP SIMD
      do k=1,n
        qa(k)=zero; qe(k)=one; ga(k)=-one; ge(k)=one; sd(k)=zero
        gp(k)=zero
      end do
C     passes 0, 1: ends; 2..ncr: secant; ncr+1, ncr+2: slope with J1
      do it=0,ncr+2
        f0=zero; if (it.eq.1) f0=one
        fe=zero; if (it.le.1) fe=one
        fs=zero; if (it.gt.ncr) fs=dj*(2*(it-ncr)-3)
!$OMP SIMD
        do k=1,n
          x=fe*f0+(one-fe)*(qa(k)*ge(k)-qe(k)*ga(k))/(ge(k)-ga(k))
          o1=so(k,1)+x*ds(k,1)
          o2=so(k,2)+x*ds(k,2)
          o3=so(k,3)+x*ds(k,3)
          o4=so(k,4)+x*ds(k,4)
          o5=so(k,5)+x*ds(k,5)
          o6=so(k,6)+x*ds(k,6)
          xj1=o1+o2+o3; pm=xj1*third; xj1=xj1+fs
          d11=o1-pm; d22=o2-pm; d33=o3-pm
          xj2=half*(d11*d11+d22*d22+d33*d33)+o4*o4+o5*o5+o6*o6+1.d-20
          xj3=d11*(d22*d33-o5*o5)-o4*(o4*d33-o5*o6)
     1          +o6*(o4*o5-d22*o6)
          ang=pi6-third*acos(max(-one,min(one,1.5d0*sq3*xj3
     1         /(xj2*sqrt(xj2)))))
          cb=cos(ang); sb=sin(ang)
          Ff=al-xl*exp(min(-be*xj1,50.d0))+th*xj1
          xjp=max(xj1,zero)
          q1=min(al1-xl1*exp(-be1*xjp)+th1*xjp,one)
          q2=min(al2-xl2*exp(-be2*xjp)+th2*xjp,one)
          aa1=sq3*q2+two*q1*(q2-one); aa0=two*q1*q1*(q2-one)
          a=(-aa1+sqrt(aa1*aa1-4.d0*q2*aa0))/(two*q2)
          bb=(two*q1+a)**2-three; u=cb-a*sb; b2=u*u+bb*sb*sb; b1=a*u
          b0=-(three+bb-a*a)*0.25d0
          R=(sqrt(max(b1*b1-4.d0*b2*b0,tiny))-b1)/(two*b2)
          dx=Rc*(al-xl*exp(-be*ckk(k))+th*ckk(k))
          gg=xj2-R*R*Ff*abs(Ff)*(one-(max(xj1-ckk(k),zero)/dx)**2)
          if (it.le.ncr) then
          tc=fe*f0+(one-fe)*merge(one,zero,gg.gt.zero)
          x1=one-half*(one-fe)*merge(one,zero,sd(k)*(two*tc-one)
     1       .gt.half)
          x2=min(gg,-1.d-12); ga(k)=merge(x1*ga(k),x2,tc.gt.half)
          x2=max(gg,1.d-12); ge(k)=merge(x2,x1*ge(k),tc.gt.half)
          qa(k)=merge(qa(k),x,tc.gt.half)
          qe(k)=merge(x,qe(k),tc.gt.half)
          sd(k)=(one-fe)*(two*tc-one)
          else
C         sum of -g(J1-dj) and g(J1+dj)
          gp(k)=gp(k)+sign(one,fs)*gg
          ro(k)=max(-one,min(one,three*sq3*gp(k)/(4.d0*dj*sqrt(xj2))))
          y=x-one
          e1=ee(k,1)+y*dg(k,1)
          e2=ee(k,2)+y*dg(k,2)
          e3=ee(k,3)+y*dg(k,3)
          g12=ee(k,4)+y*dg(k,4)
          g23=ee(k,5)+y*dg(k,5)
          g31=ee(k,6)+y*dg(k,6)
          em=(e1+e2+e3)*third; h1=e1-em; h2=e2-em; h3=e3-em
          ej2=half*(h1*h1+h2*h2+h3*h3)+g12*g12+g23*g23+g31*g31+1.d-30
          ej3=h1*(h2*h3-g23*g23)-g12*(g12*h3-g23*g31)
     1       +g31*(g12*g23-h2*g31)
          sej=sqrt(ej2)
          ang=acos(max(-one,min(one,1.5d0*sq3*ej3/(ej2*sej))))*third
          eo(k)=sqE*max(em+two/sq3*sej*cos(ang),1.d-9)
          fo(k)=sqrt(max(-(o1*e1+o2*e2+o3*e3
     1      +two*(o4*g12+o5*g23+o6*g31)),1.d-12))
          xo(k)=xj1-fs
          rat=min(abs(xo(k))/sqrt(three*xj2),one)
          yo(k)=merge(rat**pwrt,rat**pwrc,xo(k).lt.zero)
          end if
        end do
      end do
!DIR$ IVDEP
!$OMP SIMD PRIVATE(k)
      do i=1,n
        k=ip(i); ry(k)=ro(i); eby(k)=eo(i); edy(k)=fo(i)
        xjy(k)=xo(i); ty(k)=yo(i)
      end do
      return
      end
