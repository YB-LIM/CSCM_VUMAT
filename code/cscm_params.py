"""Default CSCM concrete parameters (FHWA-HRT-05-062, Tables 5, 8-10 and the rate section) for a cylinder strength fc (MPa) and aggregate size (mm). Units: MPa, mm, s, tonne.

python cscm_params.py FC [AGGREGATE_SIZE] [IRATE] [EPS_DELETE]  -> prints the Abaqus material block
FC cylinder strength (MPa), IRATE 1 = rate effects on, EPS_DELETE = constant 39 of cscm_vumat_deletion.for"""
import math
def params(fc, dagg=19., irate=0, dconv=0.99, recov=0.):
    q=lambda a,b,c:a*fc*fc+b*fc+c; psi=fc*145.0377
    E=18275.*(fc/10.)**(1./3.); nu=.15; Gft=.01*(-5.20833e-4*dagg**2+.075*dagg+1.9334)*(fc/10.)**.7
    ov=q(1.309663e-2,-.3927659,21.45)
    P=[('G',E/2/(1+nu)),('K',E/3/(1-2*nu)),('alpha',q(-.003,.3169747,7.7047)),('theta',q(1.3216e-5,2.3548e-3,.2140058)),('lambda',10.5),('beta',1.929e-2),
     ('alpha1',.74735),('theta1',q(-3.8859e-7,-3.9317e-6,1.5820e-3)),('lambda1',.17),('beta1',q(-1.9972e-5,2.2655e-4,8.1748e-2)),
     ('alpha2',.66),('theta2',q(-4.8697e-7,-1.8883e-6,1.8822e-3)),('lambda2',.16),('beta2',q(-1.9972e-5,2.2655e-4,8.1748e-2)),
     ('R',5.),('X0',q(8.769178e-3,-7.3302306e-2,84.85)),('W',.05),('D1',2.5e-4),('D2',3.49e-7),
     ('B',100.),('Gfc',100*Gft),('D',.1),('Gft',Gft),('Gfs',Gft),('pwrc',5.),('pwrt',1.),('pmod',0.),
     ('eta0c',1.2772337e-11*psi**2-1.0613722e-7*psi+3.203497e-4),('Nc',.78),('eta0t',8.0614774e-13*psi**2-9.77736719e-10*psi+5.0752351e-5),('Nt',.48),
     ('overc',ov),('overt',ov),('Srate',1.),('repow',1.),('irate',float(irate)),('recov',recov),('dconv',dconv)]
    return P
def block(name,fc,dagg=19.,irate=1,eps=None,rho=2.4e-9):
    v=[p for _,p in params(fc,dagg,irate)]+([] if eps is None else [eps])
    L=['*MATERIAL, NAME='+name,'*DENSITY','%g,'%rho,'*USER MATERIAL, CONSTANTS=%d, EFFMOD'%len(v)]
    L+=[', '.join('%.9g'%x for x in v[i:i+8]) for i in range(0,len(v),8)]
    return '\n'.join(L+(['*DEPVAR','32,'] if eps is None else ['*DEPVAR, DELETE=23','47,']))
if __name__=='__main__':
    import sys
    a=[float(x) for x in sys.argv[1:]]; fc=a[0] if a else 30.
    print(block('CONCRETE',fc,a[1] if len(a)>1 else 19.,a[2] if len(a)>2 else 1,a[3] if len(a)>3 else None))
