"""Rate effects: independent integration of ds/dt = C:de/dt - (s-sP)/eta (m substeps per output increment, implicit in eta as in Figure 59),
sP = closest point of the yield surface in the elastic energy norm, found by a line search along the meridian. Compares the undamaged stress with s/(1-d) of the VUMAT.
python ref_rate.py PARAMS CASES name m"""
import sys; A=sys.argv; exec(open('reference.py').read().split('IB=')[0])
v=[l.split() for l in open(A[2]) if l.split()[0]==A[3]][0]; m=int(A[4]); n=int(v[2]); rt=float(v[3]); T=np.genfromtxt(v[0]+'.csv',delimiter=',',skip_header=1)
xt=-1.
for _ in range(60): xt=xt-Ff(xt).real/(la*be*math.exp(-be*xt)+th)
e=-np.r_[np.zeros((1,6)),T[:,:6]]; s=np.zeros(6); k=k0; O=[]
for i in range(1,len(e)):
    dE=(e[i]-e[i-1])/m; dt=abs(dE[0])/rt; ed=dE/dt; q=ed-ed[:3].mean()*np.array([1,1,1,0,0,0]); er=math.sqrt(2/3*dd(q,q))
    for j in range(m):
        st=s+Cm(dE); p=st.copy(); kk=k; f=yf([complex(x) for x in p],kk).real
        if f>0:
            # closest point in the energy norm: axisymmetric state, so the surface is the line sqrt(J2) = rho Ff(J1) (cap fixed: no compaction on these paths)
            Jt=st[:3].sum(); qt=(st[0]-st[1])/math.sqrt(3); sg=1 if qt>0 else -1; j0=xt
            def sf(J): return (1. if sg>0 else (a2-l2*math.exp(-b2*max(J,0))+t2*max(J,0)))*max(Ff(J).real,0)*math.sqrt(max(1-(max(J-k0,0)/(Rc*Ff(k0).real))**2,0))
            en=lambda J:(J-Jt)**2/(18*K)+(sf(J)-abs(qt))**2/(2*G)
            lo,hi=j0,k0+Rc*Ff(k0).real; gr=(math.sqrt(5)-1)/2; c1=hi-gr*(hi-lo); c2=lo+gr*(hi-lo); e1_=en(c1); e2_=en(c2)
            for _ in range(60):
                if e1_<e2_: hi=c2; c2=c1; e2_=e1_; c1=hi-gr*(hi-lo); e1_=en(c1)
                else: lo=c1; c1=c2; e1_=e2_; c2=lo+gr*(hi-lo); e2_=en(c2)
            J=(lo+hi)/2; q_=sg*sf(J)*math.sqrt(3); p=np.array([J/3+2*q_/3,J/3-q_/3,J/3-q_/3,0,0,0])
        J1=p[:3].sum(); d=p-J1/3*np.array([1,1,1,0,0,0]); r=min(1,abs(J1)/math.sqrt(3*dd(d,d)/2+1e-30)); et=e0t/er**Nt; ec=e0c/er**Nc; es=Sr*et
        eta=es+r**pwrt*(et-es) if J1<0 else es+r**pwrc*(ec-es); eta=min(eta,(ovt if J1<0 else ovc)/(E*er)); g=dt/(eta+dt); s=st+g*(p-st); k=k+g*(kk-k)
    O.append(-s[0])
O=np.array(O); V=T[:,6]/(1-T[:,12]); print('%-10s rate %8g /s  max |s11| undamaged: ref %.4f vumat %.4f | max diff %.3f %% of peak | peak damaged stress vumat %.4f'%(v[0],rt,np.abs(O).max(),np.abs(V).max(),100*np.abs(V-O).max()/np.abs(O).max(),np.abs(T[:,6]).max()))
np.savetxt(v[0]+'_ref.csv',np.c_[T[:,0],O],delimiter=',')
