"""Passenger car against a reinforced concrete wall at 80 km/h: CSCM (VUMAT) and CDP versions. Units mm-tonne-s.
The car is the Abaqus/Explicit performance benchmark E1. It is part of the Abaqus installation and is not included here. Get it with
    abaqus fetch job=e1
and put e1.inp next to this script. Then run (python with numpy)
    python make_model.py
which writes the folders E1W_CSCM and E1W_CDP. Run them with
    abaqus job=E1W_CSCM user=cscm_vumat_deletion.for double=both cpus=N
    abaqus job=E1W_CDP double=both cpus=N
Wall: clear 2000 x 1200 x 200 mm, clamped along the bottom and both sides in a fixed 100 mm strip."""
import numpy as np,os,shutil,sys
H=os.path.dirname(os.path.abspath(__file__)).replace('\\','/')+'/'; CODE=H+'../code/'; sys.path.insert(0,CODE)
from cscm_params import params
V=80/3.6*1000; TEND=.1; T=200.; h=10.; W=2000.; HT=1200.; X0=4600.; Z0=6.; FC=30.; SV=150.; SH=200.; C=35.; DB=10.; YC=26.
def wr(p,t): open(p,'w',newline='\n').write(t)
def setl(a): a=[str(i) for i in a]; return '\n'.join(','.join(a[i:i+12]) for i in range(0,len(a),12))+'\n'
# ---- car: the benchmark file without its road, rigid wall, loads and step
L=open(H+'e1.inp').read().split('\n'); f=lambda s,a=0:next(i for i in range(a,len(L)) if L[i].startswith(s))
a=f('*NODE, NSET=Car'); r=f('*NODE, NSET=Road'); w=f('*RIGID BODY, ELSET=Wall'); b=f('*BOUNDARY')
car='** Car of the Abaqus/Explicit benchmark E1 (e1.inp, abaqus fetch job=e1); road and rigid wall removed\n'+'\n'.join(L[a:r]+L[w+1:b])+'\n'
# ---- wall mesh
xs=X0+np.arange(0,T+1,h); st=20.
ys=np.concatenate([np.arange(-W/2-100,-W/2,st),np.arange(-W/2,W/2+1,h),np.arange(W/2+st,W/2+101,st)]); zs=Z0+np.concatenate([np.arange(-100,0,st),np.arange(0,HT+1,h)])
nx,ny,nz=map(len,(xs,ys,zs)); nid=lambda i,j,k:2000001+i+nx*(j+ny*k)
I,J,K=[q.ravel(order='F') for q in np.meshgrid(range(nx),range(ny),range(nz),indexing='ij')]; ids=nid(I,J,K); XYZ=np.c_[xs[I],ys[J],zs[K]]; SHY=np.array([0,YC,0])
i,j,k=[q.ravel(order='F') for q in np.meshgrid(range(nx-1),range(ny-1),range(nz-1),indexing='ij')]
con=np.c_[nid(i,j,k),nid(i+1,j,k),nid(i+1,j+1,k),nid(i,j+1,k),nid(i,j,k+1),nid(i+1,j,k+1),nid(i+1,j+1,k+1),nid(i,j+1,k+1)]
yc=(ys[j]+ys[j+1])/2; zc=(zs[k]+zs[k+1])/2; clear=(abs(yc)<W/2)&(zc>Z0); eid=2000001+np.arange(len(con))
fixn=(abs(XYZ[:,1])>=W/2-1e-6)|(XYZ[:,2]<=Z0+1e-6); ring=fixn&(abs(XYZ[:,1])<=W/2+1e-6)&(XYZ[:,2]>=Z0-1e-6)
s=['*NODE, NSET=WALLN\n']+['%d,%.3f,%.3f,%.3f\n'%(n,*p) for n,p in zip(ids,XYZ+SHY)]
for nm,m in (('WALL',clear),('STRIP',~clear)): s+=['*ELEMENT, TYPE=C3D8R, ELSET=%s\n'%nm]+['%d,%s\n'%(e,','.join(map(str,c))) for e,c in zip(eid[m],con[m])]
s+=['*ELSET, ELSET=HOST\nWALL, STRIP\n','*NSET, NSET=FIXN\n'+setl(ids[fixn]),'*NSET, NSET=RING\n'+setl(ids[ring])]; wall=''.join(s)
# ---- bars: vertical on both faces, horizontal inside them, crown over the top
N=[];E={'BARV':[],'BARH':[],'BARC':[]}
def line(st_,pts):
    n0=len(N); N.extend(pts); E[st_]+=[(3000001+n0+q,3000002+n0+q) for q in range(len(pts)-1)]
seg=lambda a,b,s=20.:np.linspace(a,b,int(round(abs(b-a)/s))+1)
yv=np.arange(-W/2+25,W/2,SV); zh=Z0+np.arange(100,HT,SH); zt=Z0+HT-C; xf=(X0+C,X0+T-C)
for y in yv:
    for x in xf: line('BARV',[(x,y,z) for z in seg(Z0-80,zt)])
    line('BARC',[(x,y,zt) for x in seg(xf[0],xf[1],20.)])
for z in list(zh)+[zt-DB]:
    for x in (xf[0]+DB,xf[1]-DB): line('BARH',[(x,y,z) for y in seg(-W/2-80,W/2+80)])
s=['*NODE, NSET=BARN\n']+['%d,%.3f,%.3f,%.3f\n'%(3000001+q,p[0],p[1]+YC,p[2]) for q,p in enumerate(N)]; e0=3000001
for nm,c in E.items(): s+=['*ELEMENT, TYPE=T3D2, ELSET=%s\n'%nm]+['%d,%d,%d\n'%(e0+q,*p) for q,p in enumerate(c)]; e0+=len(c)
s+=['*ELSET, ELSET=RBARS\nBARV, BARH, BARC\n','*SOLID SECTION, ELSET=RBARS, MATERIAL=REBAR\n%.3f,\n'%(np.pi*DB**2/4),'*EMBEDDED ELEMENT, HOST ELSET=HOST, ABSOLUTE EXTERIOR TOLERANCE=0.001\nRBARS,\n','*SURFACE, TYPE=ELEMENT, NAME=RSURF\nRBARS,\n']; bars=''.join(s); nbar=e0-3000001
# ---- ground: rigid plates in front of and behind the wall
gn=[];ge=[]
for x0,x1,y in ((0,X0-5,1000.),(X0+T+5,X0+T+3005,1500.)):
    gx=np.linspace(x0,x1,int(round((x1-x0)/100))+1); gy=np.linspace(-y,y,int(y/50)+1); o=len(gn); m=len(gy); gn+=[(p,q,Z0) for p in gx for q in gy]; ge+=[(o+u*m+v,o+(u+1)*m+v,o+(u+1)*m+v+1,o+u*m+v+1) for u in range(len(gx)-1) for v in range(m-1)]
gr='*NODE, NSET=GROUNDN\n'+''.join('%d,%.3f,%.3f,%.3f\n'%(4000001+q,p[0],p[1]+YC,p[2]) for q,p in enumerate(gn))+'4900001,0.,0.,%g\n*ELEMENT, TYPE=R3D4, ELSET=GROUND\n'%Z0+''.join('%d,%d,%d,%d,%d\n'%(4000001+q,*[4000001+z for z in c]) for q,c in enumerate(ge))+'*RIGID BODY, ELSET=GROUND, REF NODE=4900001\n'
# ---- materials
D2='*DENSITY\n2.4E-9,\n'; Ec=18275.*(FC/10)**(1/3.); nu=.15
P=[v for _,v in params(FC,19.,irate=1)]+[.05]
cs='*MATERIAL, NAME=CONCRETE\n'+D2+'*USER MATERIAL, CONSTANTS=39, EFFMOD\n'+'\n'.join(', '.join('%.9g'%v for v in P[q:q+8]) for q in range(0,39,8))+'\n*DEPVAR, DELETE=23\n47,\n'
cd=open(H+'cdp_material.inc').read()
ot='*MATERIAL, NAME=ELCONC\n'+D2+'*ELASTIC\n%.6g, %g\n'%(Ec,nu)+'*MATERIAL, NAME=REBAR\n*DENSITY\n7.85E-9,\n*ELASTIC\n200000., 0.3\n*PLASTIC\n400., 0.\n420., 0.015\n500., 0.05\n560., 0.10\n580., 0.20\n*DAMAGE INITIATION, CRITERION=DUCTILE\n0.12, 0.333, 0.\n*DAMAGE EVOLUTION, TYPE=DISPLACEMENT\n0.5,\n*SOLID SECTION, ELSET=WALL, MATERIAL=CONCRETE, CONTROLS=WDEL\n,\n*SOLID SECTION, ELSET=STRIP, MATERIAL=ELCONC\n,\n*SECTION CONTROLS, NAME=WDEL, ELEMENT DELETION=YES\n1., 1., 1., 1., 1.\n'
ot+='*SURFACE, TYPE=ELEMENT, NAME=WINT\nWALL, INTERIOR\n*SURFACE, TYPE=ELEMENT, NAME=WSURF\nHOST,\n*SURFACE INTERACTION, NAME=MUWALL\n*FRICTION\n0.3,\n*BOUNDARY\nFIXN, 1, 3\n4900001, 1, 6\n*INITIAL CONDITIONS, TYPE=VELOCITY\nCar, 1, %.1f\n'%V
def main(n,ttl,mat,evar,sub):
    D=H+n+'/'; os.makedirs(D,exist_ok=True)
    for nm,t in (('car',car),('wall',wall),('bars',bars),('ground',gr),('materials',mat+ot)): wr(D+nm+'.inc',t)
    if sub: shutil.copy2(CODE+'cscm_vumat_deletion.for',D)
    wr(D+n+'.inp','*HEADING\nE1 car against a reinforced concrete wall | %s | %.0f km/h | mm-tonne-s\n*PREPRINT, ECHO=NO, MODEL=NO, HISTORY=NO, CONTACT=NO\n'%(ttl,V*3.6e-3)+''.join('*INCLUDE, INPUT=%s.inc\n'%q for q in('car','wall','bars','ground','materials'))+'''*STEP, NAME=IMPACT, NLGEOM=YES
*DYNAMIC, EXPLICIT, ELEMENT BY ELEMENT
, %g
*VARIABLE MASS SCALING, TYPE=BELOW MIN, DT=1.0E-6, ELSET=Car, FREQUENCY=5
*VARIABLE MASS SCALING, TYPE=BELOW MIN, DT=1.0E-6, ELSET=WALL, FREQUENCY=5
*CONTACT
*CONTACT INCLUSIONS, ALL EXTERIOR
*CONTACT INCLUSIONS
, WINT
*CONTACT EXCLUSIONS
, RSURF
*CONTACT PROPERTY ASSIGNMENT
, WSURF, MUWALL
, WINT, MUWALL
*SURFACE PROPERTY ASSIGNMENT, PROPERTY=FEATURE EDGE CRITERIA
 , NO FEATURE EDGES
*DLOAD
Car, GRAV, 9810., 0., 0., -1.
HOST, GRAV, 9810., 0., 0., -1.
*OUTPUT, FIELD, NUMBER INTERVAL=100
*NODE OUTPUT
U, V
*ELEMENT OUTPUT, ELSET=Car
PEEQ, S
*ELEMENT OUTPUT, ELSET=RBARS
S, PEEQ, STATUS
*ELEMENT OUTPUT, ELSET=WALL
S, LE, STATUS, %s
*OUTPUT, FIELD, NUMBER INTERVAL=400
*NODE OUTPUT, NSET=RING
RF
*OUTPUT, HISTORY, TIME INTERVAL=0.0002
*ENERGY OUTPUT, VARIABLE=PRESELECT
*INCREMENTATION OUTPUT
DT, DMASS
*NODE OUTPUT, NSET=ACCELEROMETER-RIGHT-REAR-SEAT
UT, VT, AT
*END STEP
'''%(TEND,evar))
main('E1W_CSCM','CSCM VUMAT',cs,'SDV17, SDV21, SDV22, SDV45',True); main('E1W_CDP','CDP',cd,'DAMAGET, DAMAGEC, SDEG, PEEQ, PEEQT',False)
print('wall elements',clear.sum(),'+ strip',(~clear).sum(),'bars',nbar,'ground',len(ge))
