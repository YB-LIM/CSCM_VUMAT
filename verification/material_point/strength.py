"""Strength points, rate curves and fracture energy. python strength.py prep : writes the case files ; python strength.py eval : evaluates the results of ./pt"""
import os,sys,math; sys.path.insert(0,'../../code'); M=sys.argv[1]; sys.argv=['x','none']; exec(open('formal.py').read()); from cscm_params import params
FC=[20.,28.,30.,38.,48.,58.]
# name: (target strain sign, c2,q2,c3,q3 (tension positive, q in units of fc), preload p / fc)
PA={'UC':(-1,0,0,0,0,0),'BC':(-1,1,0,0,0,0),'TC':(-1,0,-.58333333,0,-.58333333,.58333333),'TE':(-1,1,0,0,-.33333333,.33333333),'TS':(-1,0,-.33333333,-1,-.66666667,.33333333),'SH':(-1,0,0,-1,0,0),'UT':(1,0,0,0,0,0),'BT':(1,1,0,0,0,0),'TT':(1,1,0,1,0,0)}
if M=='prep':
    for fc in FC:
        for ir in (0,1):
            p=[v for _,v in params(fc,irate=ir)]; open('formal/p%d_%d.txt'%(fc,ir),'w').write('\n'.join('%.12g'%v for v in p)); p[20]=p[22]=p[23]=1e12; open('formal/n%d_%d.txt'%(fc,ir),'w').write('\n'.join('%.12g'%v for v in p))
        open('formal/c_str%d.txt'%fc,'w').write(''.join('s%d_%s 3000 1 32 %g %g %g %g %g %g\n'%(fc,k,(-.0004 if k=='SH' else s*.03 if s<0 else .0008),c2,q2*fc,c3,q3*fc,pp*fc) for k,(s,c2,q2,c3,q3,pp) in PA.items()))
    rt=np.logspace(-5,3,17); open('formal/c_rate.txt','w').write(''.join('rt%d 1500 %.6g 32 0.006 0 0 0 0 0\nrc%d 1500 %.6g 32 -0.008 0 0 0 0 0\n'%(i,r,i,r) for i,r in enumerate(rt)))
    open('formal/c_gf.txt','w').write(''.join('gt%d 20000 1 %d %.8g 0 0 0 0 0\ngc%d 20000 1 %d %.8g 0 0 0 0 0\n'%(h,h,2.5/h,h,h,-6./h) for h in (16,32,64,128)))
else:
    L=lambda n:np.genfromtxt('formal/%s.csv'%n,delimiter=',',skip_header=1); out={}
    def setp(fc):
        global G,K,al,th,la,be,a1,t1,l1,b1,a2,t2,l2,b2,Rc,X0,Wc,D1,D2,E
        P=[v for _,v in params(fc)]; G,K,al,th,la,be,a1,t1,l1,b1,a2,t2,l2,b2,Rc,X0,Wc,D1,D2=P[:19]; E=9*K*G/(3*K+G); k=X0/2
        for _ in range(60): k-=(k+Rc*Ff(k)-X0)/(1+Rc*(la*be*math.exp(-be*k)+th))
        return k
    def FF(s,k,dJ=0.):   # f of principal stresses (compression positive), J1 shifted by dJ at fixed J2, J3
        J1=sum(s); d=[x-J1/3 for x in s]; J2=((s[0]-s[1])**2+(s[1]-s[2])**2+(s[2]-s[0])**2)/6; J3=d[0]*d[1]*d[2]; A=lambda x:np.array([float(x)]); r,F,Fc,_=surf(A(J1+dJ),A(J2),A(J3),A(k)); return J2-float(r[0]**2*F[0]*abs(F[0])*Fc[0]) if J2>1e-12 else -float(F[0]*abs(F[0]))
    print('fc    path  analytical  VUMAT   diff %%   (undamaged strength, axial stress minus confinement, MPa)')
    for fc in FC:
        k0=setp(fc)
        for n,(sg,c2,q2,c3,q3,pp) in PA.items():
            st=lambda y:[y,c2*y-q2*fc,c3*y-q3*fc]     # compression positive, y = axial stress
            y0=pp*fc
            def root(k):
                y=y0; h=.02*fc*(-sg)*(.05 if sg>0 else 1); 
                while FF(st(y+h),k)<0: y+=h
                a,b=y,y+h
                for _ in range(60): m=(a+b)/2; a,b=(m,b) if FF(st(m),k)<0 else (a,m)
                return a
            fj=lambda k:(lambda y:(FF(st(y),k,1e-5)-FF(st(y),k,-1e-5))/2e-5)(root(k)); k=k0
            if fj(k0)>0:
                a,b=k0,k0+400.
                for _ in range(50): m=(a+b)/2; a,b=(m,b) if fj(m)>0 else (a,m)
                k=a
            v=L('s%d_%s'%(fc,n)); v=v[:np.where(v[:,22]<1e-6)[0][-1]+1]; km=v[-1,9]; lim=root(k); y=root(max(km,k0)); rs=v[:,22].max(); u=-v[:,3]; y_v=u.max() if sg<0 else u.min(); y_e=u[-1]; out['%d_%s'%(fc,n)]=(abs(y-y0),abs(y_e-y0),abs(lim-y0),km/k0,rs)
            print('%d %5s  %9.4f %9.4f  %.3f  limit state %.3f  kappa/kappa0 limit %.2f VUMAT %.2f  residual %.1e'%(fc,n,abs(y-y0),abs(y_e-y0),100*(abs(y_e-y0)/abs(y-y0)-1),abs(lim-y0),k/k0,km/k0,rs))
    rt=np.logspace(-5,3,17); s0={'rt':out['30_UT'][1],'rc':out['30_UC'][1]}; R_=[]
    for i,r in enumerate(rt): a,b=np.abs(L('rt%d'%i)[-1,3]),np.abs(L('rc%d'%i)[-1,3]); R_.append((r,a/s0['rt'],b/s0['rc'])); print('rate %.1e DIF tension %.3f compression %.3f'%R_[-1])
    np.savez('formal/dif.npz',R=np.array(R_)); P=props('formal/p30_0.txt')
    for q,Gf,sg in (('gt',P[22],1),('gc',P[20],-1)):
        for h in (16,32,64,128): v=L('%s%d'%(q,h)); x=sg*v[:,0]*h; s=sg*v[:,3]; i=s.argmax(); A=float(((s[i+1:]+s[i:-1])/2*np.diff(x[i:])).sum())-s[-1]*(x[-1]-x[i]); out['%s%d'%(q,h)]=np.array([A,Gf]); print('%s h=%d: area after the peak %.5f N/mm, input %.5f, ratio %.4f, end stress %.2e MPa, max residual %.1e, max d %.4f'%(q,h,A,Gf,A/Gf,s[-1],v[:,22].max() if v.shape[1]>22 else 0,v[:,12].max())); np.savez('formal/%s%d.npz'%(q,h),x=x[::20],s=s[::20])
    np.savez('formal/strength.npz',**{k:np.array(v) for k,v in out.items()})
