"""Formal checks of the CSCM VUMAT at material points. The yield surface below is written independently of the VUMAT (principal stresses, trigonometric form).
python formal.py TEST  -> prints the numbers, writes formal/<TEST>.npz"""
import sys,os,subprocess,json,math,numpy as np
T=sys.argv[1]; rng=np.random.default_rng(7); W=np.array([1,1,1,2,2,2.]); I=np.array([1,1,1,0,0,0.]); R={}
def props(f): return [float(v) for v in open(f).read().split()]
def nodam(src,dst):   # fracture energies so large that damage stays zero
    p=props(src); p[20]=p[22]=p[23]=1e12; open(dst,'w').write('\n'.join('%.12g'%v for v in p)); return dst
PF='props30.txt'; P=props(PF); G,K,al,th,la,be,a1,t1,l1,b1,a2,t2,l2,b2,Rc,X0,Wc,D1,D2=P[:19]; E=9*K*G/(3*K+G)
def run(rows,pf=PF,tag=''):
    f='formal/%s%s'%(T,tag); np.asarray(rows,float).tofile(f+'.in'); subprocess.check_call(['./sq',pf,f+'.in',f+'.out']); o=np.fromfile(f+'.out').reshape(-1,32); os.remove(f+'.in'); os.remove(f+'.out'); return o
Ff=lambda J:al-la*np.exp(-be*J)+th*J
def QQ(J):
    j=np.where(J.real>0,J,0*J); q1=a1-l1*np.exp(-b1*j)+t1*j; q2=a2-l2*np.exp(-b2*j)+t2*j; return np.where(q1.real<1,q1,1+0*q1),np.where(q2.real<1,q2,1+0*q2)
def rubin(sh,J):   # sh = sin(3 beta), +1 on the compression meridian
    q1,q2=QQ(J); bh=np.arcsin(sh)/3; A2=q2; A1=math.sqrt(3)*q2+2*q1*(q2-1); A0=2*q1**2*(q2-1); A=(-A1+np.sqrt(A1**2-4*A2*A0))/(2*A2); B=(2*q1+A)**2-3
    u=np.cos(bh)-A*np.sin(bh); c2=u*u+B*np.sin(bh)**2; c1=A*u; c0=-(3+B-A*A)/4; return (-c1+np.sqrt(c1*c1-4*c2*c0))/(2*c2)
def inv_eig(s):    # invariants from the principal stresses
    M=np.empty((len(s),3,3)); M[:,0,0],M[:,1,1],M[:,2,2]=s[:,0],s[:,1],s[:,2]; M[:,0,1]=M[:,1,0]=s[:,3]; M[:,1,2]=M[:,2,1]=s[:,4]; M[:,0,2]=M[:,2,0]=s[:,5]
    w=np.linalg.eigvalsh(M); J1=w.sum(1); d=w-J1[:,None]/3; return J1,((w[:,0]-w[:,1])**2+(w[:,1]-w[:,2])**2+(w[:,2]-w[:,0])**2)/6,d.prod(1),w
def cap(J,k): L=Rc*Ff(k); return np.where(J.real>k.real,1-((J-k)/L)**2,1+0*J)
def surf(J1,J2,J3,k):   # strength ratio: sqrt(J2) / (R Ff sqrt(Fc))
    sh=np.clip(1.5*math.sqrt(3)*J3/np.maximum(J2,1e-30)**1.5,-1,1); return rubin(sh,J1),Ff(J1),cap(J1,k),sh
def yf(s,k):  # f for complex-step differentiation, s (N,6)
    J1=s[:,0]+s[:,1]+s[:,2]; p=J1/3; x,y,z=s[:,0]-p,s[:,1]-p,s[:,2]-p; a,b,c=s[:,3],s[:,4],s[:,5]; J2=(x*x+y*y+z*z)/2+a*a+b*b+c*c; J3=x*y*z+2*a*b*c-x*b*b-y*c*c-z*a*a
    r=rubin(1.5*math.sqrt(3)*J3/J2**1.5,J1); F=Ff(J1); return J2-r*r*F*F*cap(J1,k)
def grad(s,k):
    g=np.empty_like(s)
    for i in range(6): q=s.astype(complex); q[:,i]+=1e-30j; g[:,i]=yf(q,k).imag/1e-30/(1 if i<3 else 2)
    return g
def dirs(n,vol):    # random unit deviatoric direction plus a volumetric part
    d=rng.normal(size=(n,6)); d[:,3:]/=math.sqrt(2); d-=d[:,:3].sum(1)[:,None]/3*I; d/=np.sqrt((d*d*W).sum(1))[:,None]; return d+vol[:,None]*I/math.sqrt(3)
Cinv=lambda s:(s-s[:,:3].sum(1)[:,None]/3*I)/(2*G)+s[:,:3].sum(1)[:,None]/(9*K)*I
def seq(d,mag,n,dt=1e-3,h=32.):   # one row per increment, n equal increments
    N=len(d); r=np.zeros((N,n,10)); r[:,0,0]=1; r[:,:,1]=1; r[:,:,2]=dt; r[:,:,3]=h; r[:,:,4:]=(d*mag[:,None]/n)[:,None,:]; return r.reshape(-1,10)
if T=='invar':    # 1 consistency: returned stresses satisfy f(J1,J2,J3,kappa)=0
    N=40000; n=8; rows=seq(dirs(N,rng.uniform(-1.8,.8,N)),10**rng.uniform(-4,-2.2,N),n); o=run(rows); s=o[:,6:12]; k=o[:,18]
    J1,J2,J3,w=inv_eig(s); r,F,Fc,sh=surf(J1,J2,J3,k); rd=o[:,6:12]*0
    pl=np.abs(np.r_[o[1:,29]-o[:-1,29],0])>0; pl=(o[:,29]!=0)   # points that have yielded
    ratio=np.sqrt(J2)/np.maximum(r*F*np.sqrt(np.maximum(Fc,1e-12)),1e-9); f=(J2-r*r*F*np.abs(F)*Fc)/(1+np.abs(F))**2; s0=np.concatenate([np.zeros((N,1,6)),s.reshape(N,n,6)[:,:-1]],1).reshape(-1,6); de=-rows[:,4:]; tr=s0+2*G*de+(K-2*G/3)*de[:,:3].sum(1)[:,None]*I; ep=Cinv(tr-s); xt=J1.min(); on=(np.sqrt((ep*ep*W).sum(1))>1e-9)&(J1>xt+1e-3)
    ap=J1<J1.min()+.05
    print('points %d yielded %d; normalised f = f/(1+Ff)^2 : max over all states %.2e ; yielded |f| median %.1e 99.9%% %.1e max %.1e'%(len(s),on.sum(),f.max(),np.median(np.abs(f[on])),np.percentile(np.abs(f[on]),99.9),np.abs(f[on]).max()))
    print('J1 range %.1f .. %.1f, regions: tension %d, shear %d, cap %d; |f|>1e-3: %d, |f|>1e-5: %d'%(J1.min(),J1.max(),(on&(J1<0)).sum(),(on&(J1>=0)&(J1<k)).sum(),(on&(J1>=k)).sum(),(np.abs(f[on])>1e-3).sum(),(np.abs(f[on])>1e-5).sum()))
    for i in np.where(on&(np.abs(f)>1e-4))[0][:14]: print('  f %.1e J1 %.3f prev %.3f sJ2 %.3f prev %.3f sh %.4f Fc %.3f de %.1e'%(f[i],J1[i],J1[i-1] if i%n else 0,J2[i]**.5,J2[i-1]**.5 if i%n else 0,sh[i],Fc[i],np.sqrt((de[i]**2*W).sum())))
    # invariants from the tensor components (as in the VUMAT) against the principal-stress values
    p=J1/3; D=s-p[:,None]*I; J2c=(D*D*W).sum(1)/2; J3c=D[:,0]*D[:,1]*D[:,2]+2*D[:,3]*D[:,4]*D[:,5]-D[:,0]*D[:,4]**2-D[:,1]*D[:,5]**2-D[:,2]*D[:,3]**2
    q=J2>1; print("J2 component vs principal max rel %.1e ; J3/J2^1.5 max diff %.1e"%(np.abs(J2c[q]/J2[q]-1).max(),np.abs((J3c-J3)[q]/J2[q]**1.5).max()))
    i=np.where(on)[0]; np.savez('formal/invar.npz',J1=J1[i],J2=J2[i],J3=J3[i],k=k[i],f=f[i],R=r[i],F=F[i],Fc=Fc[i],sh=sh[i],w=w[i])
if T=='rot':      # 2 isotropy / objectivity: Q (path) Q^T gives Q (stress) Q^T
    N=4000; n=60; d=dirs(N,rng.uniform(-1.2,.8,N)); d2=dirs(N,rng.uniform(-1.2,.8,N)); m=10**rng.uniform(-3.5,-2.2,N); a=seq(d,m,n).reshape(N,n,10); a[:,n//2:,4:]=(d2*m[:,None]/n)[:,None,:]
    A=rng.normal(size=(N,3,3)); Q=np.linalg.qr(A)[0]; Q*=np.sign(np.linalg.det(Q))[:,None,None]
    def ten(v): M=np.empty(v.shape[:-1]+(3,3)); M[...,0,0],M[...,1,1],M[...,2,2]=v[...,0],v[...,1],v[...,2]; M[...,0,1]=M[...,1,0]=v[...,3]; M[...,1,2]=M[...,2,1]=v[...,4]; M[...,0,2]=M[...,2,0]=v[...,5]; return M
    vec=lambda M:np.stack([M[...,0,0],M[...,1,1],M[...,2,2],M[...,0,1],M[...,1,2],M[...,0,2]],-1); b=a.copy(); b[...,4:]=vec(np.einsum('nij,nsjk,nlk->nsil',Q,ten(a[...,4:]),Q))
    # subincrement number depends on the largest component, so the rotated path is compared at sizes with one subincrement as well
    for tag,pf in (('',PF),('r','props30r.txt')):
        x=run(a.reshape(-1,10),pf).reshape(N,n,32); y=run(b.reshape(-1,10),pf,'b').reshape(N,n,32); sx=vec(np.einsum('nij,nsjk,nlk->nsil',Q,ten(x[...,:6]),Q)); e=np.abs(sx-y[...,:6]).max(-1); pk=np.abs(x[...,:6]).max(-1).max(-1); q=(e.max(1)/pk); one=np.sqrt((a[...,4:]**2*W).sum(-1)).max(1)<2e-5
        print(tag or 'static','paths %d: one subincrement %d: median %.1e 99%% %.1e max %.1e | others median %.1e 99%% %.1e max %.1e ; damage diff max %.1e %.1e'%(N,one.sum(),np.median(q[one]),np.percentile(q[one],99),q[one].max(),np.median(q[~one]),np.percentile(q[~one],99),q[~one].max(),np.abs(x[one][...,27]-y[one][...,27]).max(),np.abs(x[~one][...,27]-y[~one][...,27]).max())); np.savez('formal/rot%s.npz'%tag,q=q,one=one)
    c=a.copy(); c[...,4:]=a[...,[5,6,4,8,9,7]]; z=run(c.reshape(-1,10)).reshape(N,n,32); x=run(a.reshape(-1,10)).reshape(N,n,32); print('axis permutation max rel',(np.abs(x[...,[1,2,0,4,5,3]]-z[...,:6]).max((1,2))/np.abs(x[...,:6]).max((1,2))).max())
if T=='normal':   # 3 associated flow: plastic strain increment parallel to an independent gradient of f at the returned stress
    N=30000; d=dirs(N,rng.uniform(-1.5,.7,N)); m=10**rng.uniform(-3.7,-2.5,N); r=np.zeros((N,2,10)); r[:,0,0]=1; r[:,0,1]=200; r[:,1,1]=1; r[:,:,2]=1e-3; r[:,:,3]=32; r[:,0,4:]=d*m[:,None]/200; d2=dirs(N,rng.uniform(-1.5,.7,N)); r[:,1,4:]=d2/np.sqrt((d2*d2*W).sum(1))[:,None]*1.9e-5
    o=run(r.reshape(-1,10),nodam(PF,'formal/nd_n.txt')).reshape(N,2,32); s0=o[:,0,6:12]; s=o[:,1,6:12]; k=o[:,1,18]; de=-r[:,1,4:]; tr=s0+2*G*de+(K-2*G/3)*de[:,:3].sum(1)[:,None]*I; ep=Cinv(tr-s); ne=np.sqrt((ep*ep*W).sum(1)); J1,J2,J3,_=inv_eig(s); sh=np.clip(1.5*math.sqrt(3)*J3/np.maximum(J2,1e-30)**1.5,-1,1)
    xt=-1.; 
    for _ in range(60): xt-=Ff(xt)/(la*be*math.exp(-be*xt)+th)
    q=(ne>1e-7)&(J1>xt+.05)&(np.abs(sh)<.9999)&(J2>1e-4); g=grad(s[q],k[q]); c=(g*ep[q]*W).sum(1)/np.sqrt((g*g*W).sum(1))/ne[q]; a=np.degrees(np.arccos(np.clip(c,-1,1)))
    vr=(ep[q][:,:3].sum(1)/ne[q]); vg=g[:,:3].sum(1)/np.sqrt((g*g*W).sum(1))
    print('yielding points %d (apex %d, corner %d excluded): angle median %.1e deg 99%% %.1e max %.1e ; plastic work negative: %d'%(q.sum(),((ne>1e-7)&(J1<=xt+.05)).sum(),((ne>1e-7)&(np.abs(sh)>=.9999)).sum(),np.median(a),np.percentile(a,99),a.max(),((s[q]*ep[q]*W).sum(1)<0).sum()))
    iq=np.where(q)[0]; J2q=J2[q]; J0,J20,_,_=inv_eig(s0)
    for i in np.where(a>.1)[0][:14]: j=iq[i]; print('  angle %.1f J1 %.3f prev %.3f sJ2 %.3f prev %.3f sh %.4f k %.2f ne %.1e'%(a[i],J1[j],J0[j],J2[j]**.5,J20[j]**.5,sh[j],k[j],ne[j]))
    print('  angle > 0.1 deg: %d, > 1 deg: %d'%((a>.1).sum(),(a>1).sum())); dk=o[:,1,18]-o[:,0,18]; h=lambda k:Wc*(D1+2*D2*np.maximum(k+Rc*Ff(k)-X0,0))*np.exp(-np.maximum(k+Rc*Ff(k)-X0,0)*D1-D2*np.maximum(k+Rc*Ff(k)-X0,0)**2)*(1+Rc*(la*be*np.exp(-be*k)+th)); ev=ep[:,:3].sum(1); z=dk>1e-6
    dX=lambda k:Wc*(1-np.exp(-D1*np.maximum(k+Rc*Ff(k)-X0,0)-D2*np.maximum(k+Rc*Ff(k)-X0,0)**2)); e1=dX(o[:,1,18])-dX(o[:,0,18]); print('cap law: %d points, plastic volume strain against W(1-exp(..)) max rel diff %.1e median %.1e'%(z.sum(),np.abs(e1[z]/ev[z]-1).max(),np.median(np.abs(e1[z]/ev[z]-1)))); np.savez('formal/normal.npz',a=a,vr=vr,vg=vg,J1=J1[q])
if T.startswith('iso'):   # 4 iso-error maps: one increment from a point on the shear surface against 2000 increments
    nd=nodam(PF,'formal/nd_%s.txt'%T); m=31; X=np.linspace(0,6,m); J0=15.; out={}; nm=T[3:]; sh={'C':1.,'S':0.,'E':-1.}[nm]; rho=float(rubin(np.array([sh]),np.array([J0]))[0]*Ff(J0)); th3=math.asin(sh)/3
    # principal deviator with sin(3 beta)=sh ; compression positive ; s1 axis at beta=30 deg
    lod=math.pi/6-th3; s=2/math.sqrt(3)*rho*np.array([math.cos(lod),math.cos(lod-2*math.pi/3),math.cos(lod+2*math.pi/3)]); n1=s/np.linalg.norm(s); n2=np.cross(np.ones(3)/math.sqrt(3),n1); ey=np.linalg.norm(s)/(2*G)
    s0=J0/3+s; e0=np.zeros(6); e0[:3]=-Cinv(np.r_[s0,0,0,0][None])[0,:3]*(1-1e-9); L=[]
    A,B=np.meshgrid(X,X); D=-(A.ravel()[:,None]*n1+B.ravel()[:,None]*n2)*ey; M=len(D)
    def go(N): r=np.zeros((M,2,10)); r[:,0,0]=1; r[:,:,1]=1; r[:,1,1]=N; r[:,:,2]=1; r[:,:,3]=32; r[:,0,4:]=e0; r[:,1,4:7]=D/N; return run(r.reshape(-1,10),nd).reshape(M,2,32)[:,1,6:12]
    q=go(2000); 
    for N in (1,5): e=100*np.sqrt((((go(N)-q)**2)*W).sum(1)/((q**2)*W).sum(1)).reshape(m,m); out['e%d'%N]=e; print(nm,'steps',N,'yield strain norm %.3e: error max %.3f %% mean %.3f %%'%(ey,e.max(),e.mean()))
    np.savez('formal/%s.npz'%T,X=X,ey=ey,**out)
if T=='conv':     # 5 convergence with the increment size, non-proportional two-leg paths
    N=300; d=dirs(N,rng.uniform(-1.2,.5,N)); d2=dirs(N,rng.uniform(-1.2,.5,N)); nd=nodam(PF,'formal/nd_c.txt'); ns=[2,4,8,16,32,64,128,256,512,1024]; res=[]
    def go(n,pf): r=np.zeros((N,2,10)); r[:,0,0]=1; r[:,:,1]=n; r[:,:,2]=1./n; r[:,:,3]=32; r[:,0,4:]=d*.002/n; r[:,1,4:]=d2*.002/n; return run(r.reshape(-1,10),pf).reshape(N,2,32)[:,1]
    for pf,c,l in ((nd,slice(6,12),'plasticity'),(PF,slice(0,6),'with damage')):
        q=go(16384,pf)[:,c]; pk=np.sqrt((q*q*W).sum(1)); L=[]
        for n in ns: e=np.sqrt(((go(n,pf)[:,c]-q)**2*W).sum(1)); x=100*np.sqrt((e**2).mean()/(pk**2).mean()); L.append(x); print(l,'increment %.2e  rms error %.4f %%'%(.002/n,x))
        res.append(L)
    np.savez('formal/conv.npz',de=.002/np.array(ns),res=np.array(res))
if T=='diss':     # 6 dissipation, damage evolution, random paths with reversals
    N=3000; seg=6; n=100; r=np.zeros((N,seg,n,10)); r[:,0,0,0]=1; r[...,1]=1; r[...,2]=1e-3; r[...,3]=32; pos=np.zeros((N,6))
    for i in range(seg):
        tgt=dirs(N,rng.uniform(-1.2,.8,N))*(10**rng.uniform(-4,-2.3,N))[:,None]; tgt=tgt if i<seg-1 else 0*tgt; r[:,i,:,4:]=((tgt-pos)/n)[:,None,:]; pos=tgt
    for tag,pf,rec in (('recov 0',PF,0),('recov 1',PF,1)):
        p=props(pf); p[36]=rec; open('formal/p_d.txt','w').write('\n'.join('%.12g'%v for v in p)); o=run(r.reshape(-1,10),'formal/p_d.txt').reshape(N,-1,32); s=np.concatenate([np.zeros((N,1,6)),o[...,6:12]],1); de=-r.reshape(N,-1,10)[...,4:]; ds=s[:,1:]-s[:,:-1]
        ep=de-Cinv(ds.reshape(-1,6)).reshape(ds.shape); pw=(s[:,1:]*ep*W).sum(-1); db,dd=o[...,22],o[...,26]; di=o[...,31]; ddi=np.diff(np.concatenate([np.zeros((N,1)),di],1),axis=1); sc=o[...,30].max(1); sgn=np.sign(s[:,1:,:3].sum(-1)); sw=np.concatenate([np.zeros((N,1),bool),sgn[:,1:]!=sgn[:,:-1]],1); big=ddi/np.maximum(sc,1e-9)[:,None]
        print(tag,'increments %d: plastic work rate min %.2e N/mm2 (max %.2e); damage decreases: brittle %d ductile %d; max d %.4f; min dissipation increment / peak energy: no pressure sign change %.1e, at sign change %.1e (n=%d below -1e-6: %d of which sign change %d); final accumulated dissipation min/peak %.2e'%(pw.size,pw.min(),pw.max(),(np.diff(db,axis=1)<-1e-14).sum(),(np.diff(dd,axis=1)<-1e-14).sum(),max(db.max(),dd.max()),big[~sw].min(),big[sw].min(),sw.sum(),(big<-1e-6).sum(),((big<-1e-6)&sw).sum(),(di[:,-1]/sc).min()))
if T=='elastic':  # 7 elastic moduli and damaged unloading
    N=5000; o=run(seq(dirs(N,rng.uniform(-1.5,1.5,N)),np.full(N,2e-5),1)); d=o[:,29]; 
    rng=np.random.default_rng(7); 
    D=dirs(N,rng.uniform(-1.5,1.5,N)); rr=seq(D,np.full(N,2e-5),1); o=run(rr); e=rr[:,4:]; J1,J2,J3,_=inv_eig(o[:,:6]); el=o[:,29]==0; ev=e[:,:3].sum(1); ed=e-ev[:,None]/3*I; print('elastic points',el.sum(),'max rel J1 = 3K ev %.1e ; sqrt(J2) = 2G sqrt(J2e) %.1e'%(np.abs(J1[el]-3*K*ev[el]).max()/np.abs(J1[el]).max(),np.abs(np.sqrt(J2[el])/(2*G*np.sqrt((ed*ed*W).sum(1)[el]/2))-1).max()))
