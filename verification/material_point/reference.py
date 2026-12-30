"""Reference solution: independent numerical integration of the CSCM rate equations (no code shared with the VUMAT).
dl = <n:C:de>/(n:C:n - f_k h), ds = C:(de - dl n), RK4 in very small steps, gradient n by complex-step differentiation, first yield located by bisection.
python reference.py PARAMS CASES : for each case reads <name>.csv of the driver for the strain path, integrates it and writes <name>_ref.csv"""
import os,sys,math,cmath,numpy as np
NS=float(os.environ.get('NS',4000))
P=[float(v) for v in open(sys.argv[1]).read().split()]
G,K,al,th,la,be,a1,t1,l1,b1,a2,t2,l2,b2,Rc,X0,W,D1,D2,B,Gfc,D,Gft,Gfs,pwrc,pwrt,pmod,e0c,Nc,e0t,Nt,ovc,ovt,Sr,rep,irate,recov,dcv=P; E=9*K*G/(3*K+G)
Ff=lambda J:al-la*cmath.exp(-be*J)+th*J
k0=X0/2
for _ in range(200): k0=k0-(k0+Rc*Ff(k0).real-X0)/(1+Rc*(la*be*math.exp(-be*k0)+th))
def yf(s,k):
    """yield function (compression positive) for 6 components, real or complex"""
    J1=s[0]+s[1]+s[2]; p=J1/3; x,y,z=s[0]-p,s[1]-p,s[2]-p; a,b,c=s[3],s[4],s[5]
    J2=(x*x+y*y+z*z)/2+a*a+b*b+c*c; J3=x*y*z+2*a*b*c-x*b*b-y*c*c-z*a*a
    F=Ff(J1); H=F*F if F.real>0 else -F*F; jp=J1 if J1.real>0 else 0.
    Q1=a1-l1*cmath.exp(-b1*jp)+t1*jp; Q2=a2-l2*cmath.exp(-b2*jp)+t2*jp; Q1=Q1 if Q1.real<1 else 1.; Q2=Q2 if Q2.real<1 else 1.
    if abs(J2)<1e-18: R=1.
    else:
        sh=1.5*math.sqrt(3)*J3/J2**1.5
        if sh.real>1-1e-12: R=1.                       # triaxial compression corner
        elif sh.real<-1+1e-12: R=Q2                    # triaxial extension
        else:
            bh=cmath.asin(sh)/3; A2=Q2; A1=math.sqrt(3)*Q2+2*Q1*(Q2-1); A0=2*Q1*Q1*(Q2-1); A=(-A1+cmath.sqrt(A1*A1-4*A2*A0))/(2*A2); BB=(2*Q1+A)**2-3
            u=cmath.cos(bh)-A*cmath.sin(bh); q2=u*u+BB*cmath.sin(bh)**2; q1=A*u; q0=-(3+BB-A*A)/4; R=(-q1+cmath.sqrt(q1*q1-4*q2*q0))/(2*q2)
    X=k+Rc*Ff(k); Fc=1-((J1-k)/(X-k))**2 if J1.real>k.real else 1.
    return J2-R*R*H*Fc
def grad(s,k,axi):
    h=1e-30
    if axi:   # axisymmetric state: derivative along the axial and the common lateral stress, so that the corner is treated exactly
        ga=yf([s[0]+1j*h,s[1]+0j,s[2]+0j,0,0,0],k).imag/h; gl=yf([s[0]+0j,s[1]+1j*h,s[2]+1j*h,0,0,0],k).imag/h; n=np.array([ga,gl/2,gl/2,0,0,0])
    else:
        n=np.array([yf([v+(1j*h if i==j else 0j) for j,v in enumerate(s)],k).imag/h for i in range(6)]); n[3:]/=2   # tensor components
    return n,yf([v+0j for v in s],k+1j*h).imag/h
def ndev(n): d=n-n[:3].sum()/3*np.array([1,1,1,0,0,0]); return math.sqrt(2/3*dd(d,d))
def Cm(e): t=e[0]+e[1]+e[2]; return 2*G*e+(K-2*G/3)*t*np.array([1,1,1,0,0,0.])
W2=np.array([1,1,1,2,2,2.]); dd=lambda a,b:float((a*b*W2).sum())
def h_(n,k):
    X=k+Rc*Ff(k).real; x=X-X0; ep=W*(D1+2*D2*x)*math.exp(-D1*x-D2*x*x); return max(n[:3].sum(),0)/(ep*(1+Rc*(la*be*math.exp(-be*k)+th)))
def rate(s,k,de,axi,pl):
    if not pl: return Cm(de),0.,0.
    n,fk=grad(s,k,axi); Cn=Cm(n); nn=dd(n,Cn)
    if nn<1e-6*G: return 0*de,0.,float(de[:3].sum())-1e-30       # tension apex: all further strain is plastic
    h=h_(n,k); l=dd(Cn,de)/(nn-fk*h)
    if l<=0: return Cm(de),0.,0.
    return Cm(de)-l*Cn,l*h,l*n[:3].sum()
def invar(s):
    J1=s[:3].sum(); d=s-J1/3*np.array([1,1,1,0,0,0]); return J1,dd(d,d)/2
IB=(1+D)*math.log(1+D)/D
yy=np.linspace(0,60,600001); g=yy*np.exp(-yy)/(1+B*np.exp(-yy)); dl=float(((g[1:]+g[:-1])/2*np.diff(yy)).sum()); I1=(1+B)*math.log(1+B)/B; I2=(1+B)*dl
def run(name,L,nsub,N):
    T=np.genfromtxt(name+'.csv',delimiter=',',skip_header=1); e=-np.r_[np.zeros((1,6)),T[:,:6]]; axi=np.abs(e[:,3:]).max()==0 and np.allclose(e[:,1],e[:,2])
    s=np.zeros(6); k=k0; pl=False; rb=rd=0.; db=dd_=0.; evp=0.; O=[]; elast=None
    tau=lambda s_,E_:(math.sqrt(E)*max(-np.linalg.eigvalsh([[E_[0],E_[3],E_[5]],[E_[3],E_[1],E_[4]],[E_[5],E_[4],E_[2]]])[0],0),math.sqrt(max(dd(s_,E_),0)))
    for i in range(1,len(e)):
        dE=(e[i]-e[i-1])/nsub; 
        for j in range(nsub):
            E0=e[i-1]+dE*j; de=dE.copy(); done=0.
            while done<1-1e-12:
                r=1-done; f0=yf([complex(v) for v in s],k).real; ons=f0>-1e-7*(1+invar(s)[1])
                st=s+Cm(de*r)
                if not ons and yf([complex(v) for v in st],k).real>0:
                    lo,hi=0.,r
                    for _ in range(50):
                        md=(lo+hi)/2
                        if yf([complex(v) for v in s+Cm(de*md)],k).real>0: hi=md
                        else: lo=md
                    s=s+Cm(de*lo); done+=lo; s=s*1.0; f0=0.
                    if hi-lo<1e-15 and done>=1-1e-12: break
                    ons=True; r=1-done
                if ons:
                    a_=rate(s,k,de*r,axi,True); b_=rate(s+a_[0]/2,k+a_[1]/2,de*r,axi,True); c_=rate(s+b_[0]/2,k+b_[1]/2,de*r,axi,True); d_=rate(s+c_[0],k+c_[1],de*r,axi,True)
                    ds,dk,dv=[(a_[q]+2*b_[q]+2*c_[q]+d_[q])/6 for q in range(3)]
                    n0=grad(s,k,axi)[0]; act=a_[2]!=0
                    if act and n0[:3].sum()<0.01*ndev(n0)+1e-30:   # compaction has ended: threshold = current energy measure
                        tb,td=tau(s,E0+de*done); J1=s[:3].sum()
                        if J1<0 and rb==0: rb=tb
                        if J1>=0 and rd==0: rd=td
                    s=s+ds; k+=dk; evp+=dv
                    n,fk=grad(s,k,axi); f0=yf([complex(v) for v in s],k).real
                    if act and dd(n,Cm(n))>1e-6*G:   # remove the drift, with its plastic flow and hardening
                        h=h_(n,k); q=f0/(dd(n,Cm(n))-fk*h); s=s-q*Cm(n); k+=q*h; evp+=q*n[:3].sum()
                else: s=st
                done=1.
        tb,td=tau(s,e[i]); J1,J2=invar(s); r=abs(J1)/math.sqrt(3*J2+1e-30)
        if J1<0 and rb>0:
            Gf=Gfs+min(r,1)**pwrt*(Gft-Gfs); C=rb*L*IB/Gf; db=max(db,.999/D*((1+D)/(1+D*math.exp(-min(C*max(tb-rb,0),700)))-1))
        if J1>=0 and rd>0:
            Gf=Gfs+min(r,1)**pwrc*(Gfc-Gfs); q=2*L*rd*I1/Gf; A=(q+math.sqrt(q*q+8*L*I2/Gf))/2; dm=.999*min(1/max(r,1e-12),1)**1.5; dd_=max(dd_,dm/B*((1+B)/(1+B*math.exp(-min(A*max(td-rd,0),700)))-1))
        d=max(dd_,db if J1<0 else recov*db); O.append(np.r_[-e[i],-(1-d)*s,d,k,evp])
    O=np.array(O); np.savetxt(name+'_ref.csv',O,delimiter=',',fmt='%.8e'); q=T[:,6:12]; pk=np.abs(O[:,6:12]).max(); er=np.abs(q-O[:,6:12]).max(1)
    print('%-12s points %5d  peak |s| ref %8.4f  vumat %8.4f MPa | max diff %.4f MPa = %.3f %% of peak, mean %.3f %% | max d ref %.4f vumat %.4f | evp ref %.3e vumat %.3e'%(name,len(O),pk,np.abs(q).max(),er.max(),100*er.max()/pk,100*er.mean()/pk,O[:,12].max(),T[:,12].max(),O[-1,14],T[-1,14])); sys.stdout.flush()
for l in open(sys.argv[2]):
    v=l.split()
    if len(sys.argv)>3 and v[0] not in sys.argv[3].split(','): continue
    if v: run(v[0],float(v[4]),max(1,int(math.ceil(NS/float(v[2])))),int(v[2]))
