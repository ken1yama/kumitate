# Element data and fragment templates -> data.json.
# Order: gen.py, then znp_opt.py (Zn porphyrin with GFN2-xTB), then rings_extra.py (cyclooctatetraene, Zn phthalocyanine).
import json
import os
HERE=os.path.dirname(os.path.abspath(__file__))
from ase.data import chemical_symbols, covalent_radii, atomic_masses
from ase.data.colors import jmol_colors
from rdkit import Chem
from rdkit.Chem import AllChem
import numpy as np

els=[]
for z in range(0,104):
    c=jmol_colors[z] if z<len(jmol_colors) else (0.8,0.4,0.6)
    els.append([chemical_symbols[z], round(float(atomic_masses[z]),4), round(float(covalent_radii[z]),3),
                '#%02x%02x%02x'%tuple(int(round(x*255)) for x in c)])
els[0]=['X',0.0,0.5,'#ff69b4']

frags=[  # key, label, group, smiles, anchor heavy idx (for leaving H) or None if mapped, kekulize
 ('benzene','ベンゼン','環','c1ccccc1',0,False),
 ('naphthalene','ナフタレン','環','c1ccc2ccccc2c1',0,False),
 ('pyridine','ピリジン','環','n1ccccc1',3,False),
 ('pyrrole','ピロール','環','[nH]1cccc1',1,False),
 ('furan','フラン','環','o1cccc1',1,False),
 ('thiophene','チオフェン','環','s1cccc1',1,False),
 ('cyclopropane','シクロプロパン','環','C1CC1',0,False),
 ('cyclopentane','シクロペンタン','環','C1CCCC1',0,False),
 ('cyclohexane','シクロヘキサン(いす形)','環','C1CCCCC1',0,False),
 ('porphine','Znポルフィリン(6配位)','環','C1=CC2=NC1=CC3=CC=C(N3)C=C4C=CC(=N4)C=C5C=CC(=C2)N5',5,True),
 ('mesityl','メシチル','置換基','[H:1]c1c(C)cc(C)cc1C',None,False),
 ('c6f5','ペンタフルオロフェニル','置換基','[H:1]c1c(F)c(F)c(F)c(F)c1F',None,False),
 ('me','メチル','置換基','[H:1]C',None,False),
 ('cf3','CF3','置換基','[H:1]C(F)(F)F',None,False),
 ('tbu','t-ブチル','置換基','[H:1]C(C)(C)C',None,False),
 ('tms','TMS','置換基','[H:1][Si](C)(C)C',None,False),
 ('vinyl','ビニル','置換基','[H:1]C=C',None,False),
 ('ethynyl','エチニル','置換基','[H:1]C#C',None,False),
 ('oh','ヒドロキシ','置換基','[H:1]O',None,False),
 ('ome','メトキシ','置換基','[H:1]OC',None,False),
 ('nh2','アミノ','置換基','[H:1]N',None,False),
 ('nme2','ジメチルアミノ','置換基','[H:1]N(C)C',None,False),
 ('no2','ニトロ','置換基','[H:1][N+](=O)[O-]',None,False),
 ('cn','シアノ','置換基','[H:1]C#N',None,False),
 ('cho','ホルミル','置換基','[H:1]C=O',None,False),
 ('acetyl','アセチル','置換基','[H:1]C(C)=O',None,False),
 ('cooh','カルボキシ','置換基','[H:1]C(=O)O',None,False),
 ('coome','メトキシカルボニル','置換基','[H:1]C(=O)OC',None,False),
 ('sh','チオール','置換基','[H:1]S',None,False),
 ('lpy','ピリジン (N配位)','配位子','[H:1][n+]1ccccc1',None,False),
 ('lmim','1-メチルイミダゾール (N配位)','配位子','[H:1][n+]1ccn(C)c1',None,False),
 ('lh2o','水 (O配位)','配位子','[H:1][OH2+]',None,False),
 ('lnh3','アンモニア (N配位)','配位子','[H:1][NH3+]',None,False),
 ('lthf','THF (O配位)','配位子','[H:1][O+]1CCCC1',None,False),
]

def make_znp(m,pos):
    """free-base porphine (MMFF) -> D4h Zn porphyrin with two axial H placeholders"""
    syms=[a.GetSymbol() for a in m.GetAtoms()]
    nh=[a.GetIdx() for a in m.GetAtoms() if a.GetSymbol()=='H' and a.GetNeighbors()[0].GetSymbol()=='N']
    keep=[i for i in range(len(syms)) if i not in nh]
    P=pos[keep]; S=[syms[i] for i in keep]
    idx={old:new for new,old in enumerate(keep)}
    Ns=[i for i,e in enumerate(S) if e=='N']
    c=P[Ns].mean(0); P=P-c
    # plane normal -> z, first N -> x
    u,sv,vt=np.linalg.svd(P); z=vt[2]
    x=P[Ns[0]]-z*np.dot(P[Ns[0]],z); x/=np.linalg.norm(x); y=np.cross(z,x)
    P=np.stack([P@x,P@y,P@z],1)
    # D4h group: C4 about z, C2 about x, sigma_h
    ops=[]
    for k in range(4):
        t=k*np.pi/2; R=np.array([[np.cos(t),-np.sin(t),0],[np.sin(t),np.cos(t),0],[0,0,1]])
        for F in (np.eye(3),np.diag([1,-1,-1])):
            for H in (np.eye(3),np.diag([1,1,-1])):
                ops.append(R@F@H)
    Q=np.zeros_like(P)
    for g in ops:
        Y=P@g.T
        for i in range(len(P)):
            d=[np.linalg.norm(Y[i]-P[j]) if S[j]==S[i] else 9 for j in range(len(P))]
            j=int(np.argmin(d)); assert d[j]<0.35,(d[j],S[i])
            Q[j]+=Y[i]
    Q/=len(ops)
    atoms=[[e]+[round(float(v),4) for v in Q[i]] for i,e in enumerate(S)]
    bonds=[]
    for b in m.GetBonds():
        a1,a2=b.GetBeginAtomIdx(),b.GetEndAtomIdx()
        if a1 in idx and a2 in idx: bonds.append([idx[a1],idx[a2],b.GetBondTypeAsDouble()])
    zn=len(atoms); atoms.append(['Zn',0.0,0.0,0.0])
    for n in Ns: bonds.append([n,zn,1.0])
    for sgn in (1,-1):
        atoms.append(['H',0.0,0.0,round(1.53*sgn,4)]); bonds.append([zn,len(atoms)-1,1.0])
    # attachment site: a meso H (H on a C bonded to two C that are each bonded to N)
    nb={i:[] for i in range(len(atoms))}
    for a1,a2,o in bonds: nb[a1].append(a2); nb[a2].append(a1)
    leave=None
    for i,a in enumerate(atoms):
        if a[0]!='H' or len(nb[i])!=1: continue
        c_=nb[i][0]
        if atoms[c_][0]!='C': continue
        cs=[j for j in nb[c_] if atoms[j][0]=='C']
        if len(cs)==2 and all(any(atoms[k][0]=='N' for k in nb[j]) for j in cs): leave=i; break
    zr=np.linalg.norm(Q[Ns[0]]); print('ZnP Zn-N',round(float(zr),4))
    return atoms,bonds,leave,nb[leave][0]

out=[]
for key,label,grp,smi,anc,kek in frags:
    p=Chem.SmilesParserParams(); p.removeHs=False
    m=Chem.MolFromSmiles(smi,p)
    m=Chem.AddHs(m)
    if kek: Chem.Kekulize(m,clearAromaticFlags=True)
    cids=AllChem.EmbedMultipleConfs(m,numConfs=10,randomSeed=7)
    res=AllChem.MMFFOptimizeMoleculeConfs(m,maxIters=5000)
    best=min(range(len(res)),key=lambda i:res[i][1])
    conf=m.GetConformer(cids[best])
    leave=None
    if anc is None:
        for a in m.GetAtoms():
            if a.GetAtomMapNum()==1: leave=a.GetIdx(); a.SetAtomMapNum(0)
    else:
        for nb in m.GetAtomWithIdx(anc).GetNeighbors():
            if nb.GetAtomicNum()==1: leave=nb.GetIdx(); break
    anchor=[nb.GetIdx() for nb in m.GetAtomWithIdx(leave).GetNeighbors()][0]
    pos=np.array(conf.GetPositions()); pos-=pos.mean(0)
    atoms=[[a.GetSymbol()]+[round(float(x),4) for x in pos[a.GetIdx()]] for a in m.GetAtoms()]
    bonds=[]
    for b in m.GetBonds():
        o=b.GetBondTypeAsDouble()
        bonds.append([b.GetBeginAtomIdx(),b.GetEndAtomIdx(),o])
    if key=='porphine':
        atoms,bonds,leave,anchor=make_znp(m,pos)
    out.append(dict(key=key,label=label,group=grp,atoms=atoms,bonds=bonds,leave=leave,anchor=anchor))
    if key=='porphine':
        # planarity check
        u,s,vt=np.linalg.svd(pos); print('porphine plane rms',s[2]/np.sqrt(len(pos)))
json.dump(dict(elements=els,fragments=out),open(os.path.join(HERE,'data.json'),'w'),separators=(',',':'),ensure_ascii=False)
print(len(out),'fragments')
