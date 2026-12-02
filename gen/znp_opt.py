import json, numpy as np
import os
HERE=os.path.dirname(os.path.abspath(__file__))
from ase import Atoms
from ase.optimize import BFGS
from tblite.ase import TBLite
d=json.load(open(os.path.join(HERE,'data.json')))
F=[f for f in d['fragments'] if f['key']=='porphine'][0]
core=[(a[0],a[1:]) for a in F['atoms'] if not (a[0]=='H' and abs(a[3])>1.0)]   # drop axial H
at=Atoms([s for s,_ in core],positions=[p for _,p in core])
at.calc=TBLite(method="GFN2-xTB",verbosity=0)
BFGS(at,logfile=None).run(fmax=0.01,steps=300)
P=at.get_positions(); S=at.get_chemical_symbols()
zn=S.index('Zn'); P=P-P[zn]
Ns=[i for i,e in enumerate(S) if e=='N']
print('Zn-N',[round(float(np.linalg.norm(P[i])),4) for i in Ns])
# re-impose D4h exactly
u,s,vt=np.linalg.svd(P); z=vt[2]; x=P[Ns[0]]-z*np.dot(P[Ns[0]],z); x/=np.linalg.norm(x); y=np.cross(z,x)
P=np.stack([P@x,P@y,P@z],1)
ops=[]
for k in range(4):
    t=k*np.pi/2; R=np.array([[np.cos(t),-np.sin(t),0],[np.sin(t),np.cos(t),0],[0,0,1]])
    for Fm in (np.eye(3),np.diag([1,-1,-1])):
        for H in (np.eye(3),np.diag([1,1,-1])): ops.append(R@Fm@H)
Q=np.zeros_like(P)
for g in ops:
    Y=P@g.T
    for i in range(len(P)):
        dd=[np.linalg.norm(Y[i]-P[j]) if S[j]==S[i] else 9 for j in range(len(P))]
        j=int(np.argmin(dd)); assert dd[j]<0.1; Q[j]+=Y[i]
Q/=len(ops)
# write back in the same atom order as the template (core atoms first, axial H last)
new=[[S[i]]+[round(float(v),4) for v in Q[i]] for i in range(len(S))]
ax=[a for a in F['atoms'] if a[0]=='H' and abs(a[3])>1.0]
F['atoms']=new+ax
json.dump(d,open(os.path.join(HERE,'data.json'),'w'),separators=(',',':'),ensure_ascii=False)
def L(i,j): return round(float(np.linalg.norm(Q[i]-Q[j])),3)
nb={}
for a,b,o in F['bonds']: nb.setdefault(a,[]).append(b); nb.setdefault(b,[]).append(a)
n0=Ns[0]; ca=[j for j in nb[n0] if S[j]=='C'][0]
cb=[j for j in nb[ca] if S[j]=='C' and not any(S[k]=='N' for k in nb[j] if k!=ca)]
cm=[j for j in nb[ca] if S[j]=='C' and j not in cb]
print('Zn-N',L(zn,n0),'N-Ca',L(n0,ca),'Ca-Cb',[L(ca,j) for j in cb],'Ca-Cm',[L(ca,j) for j in cm])
