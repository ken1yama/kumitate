import json, numpy as np
import os
HERE=os.path.dirname(os.path.abspath(__file__))
from ase import Atoms
from ase.optimize import BFGS
from ase.constraints import FixCartesian
from tblite.ase import TBLite
d=json.load(open(os.path.join(HERE,'data.json')))
F=[f for f in d['fragments'] if f['key']=='porphine'][0]
core=[(a[0],a[1:]) for a in F['atoms'] if not (a[0]=='H' and abs(a[3])>1.0)]
S=[s for s,_ in core]; P=np.array([p for _,p in core])
nb={i:[] for i in range(len(S))}
for a,b,o in F['bonds']:
    if a<len(S) and b<len(S): nb[a].append(b); nb[b].append(a)
beta=[i for i,e in enumerate(S) if e=='C' and any(S[j]=='H' for j in nb[i]) and sum(1 for j in nb[i] if S[j]=='C' and any(S[k]=='N' for k in nb[j]))==1]
for i in beta:
    x,y=P[i][0],P[i][1]
    P[i][2]= 0.55 if abs(x)>abs(y) else -0.55
at=Atoms(S,positions=P); at.set_constraint(FixCartesian(beta,mask=(False,False,True)))
at.calc=TBLite(method="GFN2-xTB",verbosity=0); BFGS(at,logfile=None).run(fmax=0.02,steps=400)
Q=at.get_positions()
json.dump({'atoms':[[S[i]]+list(map(float,Q[i])) for i in range(len(S))],'bonds':[b for b in F['bonds'] if b[0]<len(S) and b[1]<len(S)],'beta':beta},open(os.path.join(HERE,'..','test','saddle.json'),'w'))
print('beta z',[round(float(Q[i][2]),3) for i in beta])
