"""Element histories of cscm_elem.odb -> ab_<case>.csv.  abaqus python read_elem.py cscm_elem.odb"""
from odbAccess import openOdb
import numpy as np,sys
o=openOdb(sys.argv[1],readOnly=True); st=o.steps.values()[0]; N=['UT','UC','USTR','SHEAR','CYC','UTR','UCR','UTN','UCN']; K=('11','22','33','12','23','13')
for r in st.historyRegions.keys():
    H=st.historyRegions[r].historyOutputs
    if 'S11' not in H.keys(): continue
    e=int(r.split('.')[-1].split()[0]) if 'Int' not in r else int(r.split(' Int')[0].split('.')[-1]); g=lambda k:np.array(H[k].data)[:,1]
    t=np.array(H['S11'].data)[:,0]; s=[g('S'+k) for k in K]; l=[g('LE'+k)*(1 if k[0]==k[1] else .5) for k in K]; n=N[e-1]
    if n!='SHEAR': p=(2,0,1,5,3,4); s=[s[i] for i in p]; l=[l[i] for i in p]     # loading axis 3 becomes axis 1; order 11 22 33 12 23 31
    if n!='SHEAR': m=(l[1]+l[2])/2; l[1]=m; l[2]=m; l[3]=l[4]=l[5]=0*m
    A=np.array(l+s+[g('SDV22'),g('SDV13'),g('SDV24'),g('SDV23'),t]).T[1:]
    np.savetxt('ab_%s.csv'%n,A,delimiter=',',header='x',comments='')
f=st.frames[-1]; print('fields',list(f.fieldOutputs.keys()))
for i in (0,10,20,30,40):
    f=st.frames[i]
    if 'EDT' in f.fieldOutputs.keys():
        v=dict((x.elementLabel,x.dataDouble if str(x.precision)=='DOUBLE_PRECISION' else x.data) for x in f.fieldOutputs['EDT'].values); print('EDT t=%.4f '%f.frameValue+' '.join('%s %.3e'%(N[k-1],v[k]) for k in sorted(v)))
h=[r for r in st.historyRegions.values() if 'ETOTAL' in r.historyOutputs.keys()][0].historyOutputs
for k in ('ALLIE','ALLAE','ALLVD','ALLKE','ALLWK','ETOTAL'): print(k,'%.4g'%h[k].data[-1][1])
