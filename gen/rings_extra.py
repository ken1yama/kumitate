# Adds two ring templates to gen/data.json (run after gen.py and znp_opt.py):
#   cot  : cyclooctatetraene, tub-shaped D2d (GFN2-xTB)
#   zn_pc: Zn phthalocyanine, D4h (GFN2-xTB) with two axial H placeholders like the Zn porphyrin
# Needs Python with RDKit, ASE, tblite and NumPy; the geometries are then made exactly symmetric
# with Kumitate's own symmetrize() in src/core.js (needs Node).
import json, os, subprocess
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from ase import Atoms
from ase.optimize import BFGS
from tblite.ase import TBLite

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, 'data.json')


def embed(smi, seed=11, n=10):
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    Chem.Kekulize(m, clearAromaticFlags=True)
    cids = AllChem.EmbedMultipleConfs(m, numConfs=n, randomSeed=seed)
    res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=5000)
    best = min(range(len(res)), key=lambda i: res[i][1])
    return m, np.array(m.GetConformer(cids[best]).GetPositions())


def xtb(S, P, fmax=0.003):
    at = Atoms(S, positions=P)
    at.calc = TBLite(method='GFN2-xTB', verbosity=0)
    BFGS(at, logfile=None).run(fmax=fmax, steps=1000)
    return at.get_positions()


def neighbours(n, bonds):
    nb = {i: [] for i in range(n)}
    for a, b, o in bonds:
        nb[a].append(b); nb[b].append(a)
    return nb


def make_cot():
    m, P = embed('C1=CC=CC=CC=C1')
    S = [a.GetSymbol() for a in m.GetAtoms()]
    P = xtb(S, P)
    P -= P.mean(0)
    bonds = [[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble()] for b in m.GetBonds()]
    leave = next(nb.GetIdx() for nb in m.GetAtomWithIdx(0).GetNeighbors() if nb.GetAtomicNum() == 1)
    atoms = [[e] + [round(float(v), 4) for v in P[i]] for i, e in enumerate(S)]
    return dict(key='cot', label='シクロオクタテトラエン', group='環', atoms=atoms, bonds=bonds, leave=leave, anchor=0)


def make_znpc():
    # free-base phthalocyanine -> remove the two N-H, add Zn bonded to the four isoindole N
    m, P = embed('C1=CC=C2C(=C1)C3=NC4=C5C=CC=CC5=C(N4)N=C6C7=CC=CC=C7C(=N6)N=C8C9=CC=CC=C9C(=N8)N=C2N3', seed=7, n=20)
    S0 = [a.GetSymbol() for a in m.GetAtoms()]
    nh = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == 'H' and a.GetNeighbors()[0].GetSymbol() == 'N']
    keep = [i for i in range(len(S0)) if i not in nh]
    idx = {old: new for new, old in enumerate(keep)}
    S = [S0[i] for i in keep]; P = P[keep]
    bonds = [[idx[b.GetBeginAtomIdx()], idx[b.GetEndAtomIdx()], b.GetBondTypeAsDouble()]
             for b in m.GetBonds() if b.GetBeginAtomIdx() in idx and b.GetEndAtomIdx() in idx]
    c = P[[i for i, e in enumerate(S) if e == 'N']].mean(0)
    Ns = sorted([i for i, e in enumerate(S) if e == 'N'], key=lambda i: np.linalg.norm(P[i] - c))[:4]
    zn = len(S); S.append('Zn'); P = np.vstack([P, c])
    bonds += [[n, zn, 1.0] for n in Ns]
    P = xtb(S, P)
    P -= P[zn]
    # orientation: plane -> xy, first isoindole N on +x (same convention as the Zn porphyrin)
    u, sv, vt = np.linalg.svd(P); z = vt[2]
    x = P[Ns[0]] - z * np.dot(P[Ns[0]], z); x /= np.linalg.norm(x); y = np.cross(z, x)
    P = np.stack([P @ x, P @ y, P @ z], 1)
    atoms = [[e] + [round(float(v), 4) for v in P[i]] for i, e in enumerate(S)]
    for sgn in (1, -1):
        atoms.append(['H', 0.0, 0.0, round(1.53 * sgn, 4)]); bonds.append([zn, len(atoms) - 1, 1.0])
    # attachment site: a peripheral (beta) H of a benzo ring, i.e. an H on a C whose two C neighbours both carry H
    nb = neighbours(len(atoms), bonds)
    hasH = lambda i: any(atoms[j][0] == 'H' for j in nb[i])
    leave = next(i for i, a in enumerate(atoms) if a[0] == 'H' and len(nb[i]) == 1 and atoms[nb[i][0]][0] == 'C'
                 and all(hasH(j) for j in nb[nb[i][0]] if atoms[j][0] == 'C'))
    print('ZnPc Zn-N', [round(float(np.linalg.norm(P[n])), 3) for n in Ns])
    return dict(key='zn_pc', label='Znフタロシアニン(6配位)', group='環', atoms=atoms, bonds=bonds, leave=leave, anchor=nb[leave][0])


d = json.load(open(DATA, encoding='utf8'))
F = [f for f in d['fragments'] if f['key'] not in ('cot', 'zn_pc')]
keys = [f['key'] for f in F]
F.insert(keys.index('cyclohexane') + 1, make_cot())
F.insert(keys.index('porphine') + 2, make_znpc())
d['fragments'] = F
json.dump(d, open(DATA, 'w', encoding='utf8'), separators=(',', ':'), ensure_ascii=False)

# exact symmetry (D2d, D4h) with Kumitate's own routine; the axial H of zn_pc lie on the C4 axis already
js = r"""
const fs=require('fs'),path=require('path'),C=require(path.join(%r,'..','src','core.js'));
const P=path.join(%r,'data.json'),d=JSON.parse(fs.readFileSync(P,'utf8'));
for(const k of ['cot','zn_pc']){
  const f=d.fragments.find(x=>x.key===k);
  const m={atoms:f.atoms.map(a=>({el:a[0],p:a.slice(1)})),bonds:f.bonds.map(b=>({a:b[0],b:b[1],o:b[2]}))};
  const r=C.symmetrize(m,0.1),q=C.analyze(m,1e-3);
  console.log(k,r.pg,'max shift',(r.maxShift||0).toFixed(4),'->',q.pg);
  const o=k==='zn_pc'?m.atoms.find(a=>a.el==='Zn').p.slice():[0,0,0];   // Zn exactly at the origin
  f.atoms=m.atoms.map((a,i)=>[f.atoms[i][0],...a.p.map((v,j)=>Math.round((v-o[j])*1e4)/1e4+0)]);
}
fs.writeFileSync(P,JSON.stringify(d));
""" % (HERE, HERE)
subprocess.run(['node', '-e', js], check=True)
print(len(F), 'fragments')
