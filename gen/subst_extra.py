# Substituent list update (run after gen.py; idempotent): removes the one-atom substituents (methyl, OH, NH2, SH —
# the element tool makes them: click an H with C/O/N/S) and adds alkyl and other common groups.
# Geometry: lowest of 10 MMFF conformers, as in gen.py. Needs Python with RDKit and NumPy.
import json, os
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, 'data.json')
REMOVE = {'me', 'oh', 'nh2', 'sh'}
NEW = [
    ('et', 'エチル', '[H:1]CC'),
    ('npr', 'n-プロピル', '[H:1]CCC'),
    ('ipr', 'イソプロピル', '[H:1]C(C)C'),
    ('nbu', 'n-ブチル', '[H:1]CCCC'),
    ('bn', 'ベンジル', '[H:1]Cc1ccccc1'),
    ('tips', 'TIPS', '[H:1][Si](C(C)C)(C(C)C)C(C)C'),
    ('oet', 'エトキシ', '[H:1]OCC'),
    ('oac', 'アセトキシ', '[H:1]OC(C)=O'),
    ('net2', 'ジエチルアミノ', '[H:1]N(CC)CC'),
]
# order of the substituent buttons
ORDER = ['mesityl', 'c6f5', 'et', 'npr', 'ipr', 'nbu', 'tbu', 'bn', 'cf3', 'tms', 'tips', 'vinyl', 'ethynyl',
         'ome', 'oet', 'oac', 'nme2', 'net2', 'no2', 'cn', 'cho', 'acetyl', 'cooh', 'coome']


def make(key, label, smi):
    p = Chem.SmilesParserParams(); p.removeHs = False
    m = Chem.AddHs(Chem.MolFromSmiles(smi, p))
    cids = AllChem.EmbedMultipleConfs(m, numConfs=10, randomSeed=7)
    res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=5000)
    best = min(range(len(res)), key=lambda i: res[i][1])
    leave = next(a.GetIdx() for a in m.GetAtoms() if a.GetAtomMapNum() == 1)
    anchor = m.GetAtomWithIdx(leave).GetNeighbors()[0].GetIdx()
    pos = np.array(m.GetConformer(cids[best]).GetPositions()); pos -= pos.mean(0)
    # among the H on the anchor, leave the one anti to the chain (n-propyl, n-butyl, ethoxy grow straight out)
    A = m.GetAtomWithIdx(anchor)
    hs = [n.GetIdx() for n in A.GetNeighbors() if n.GetAtomicNum() == 1]
    nx = [n for n in A.GetNeighbors() if n.GetAtomicNum() > 1]
    if len(hs) > 1 and nx:
        far = [n.GetIdx() for n in nx[0].GetNeighbors() if n.GetAtomicNum() > 1 and n.GetIdx() != anchor]
        if far:
            def dih(a, b, c, e):
                b0, b1, b2 = pos[a] - pos[b], pos[c] - pos[b], pos[e] - pos[c]
                b1 /= np.linalg.norm(b1); v = b0 - b0.dot(b1) * b1; w = b2 - b2.dot(b1) * b1
                return abs(np.degrees(np.arctan2(np.cross(b1, v).dot(w), v.dot(w))))
            leave = max(hs, key=lambda h: dih(h, anchor, nx[0].GetIdx(), far[0]))
    atoms = [[a.GetSymbol()] + [round(float(x), 4) for x in pos[a.GetIdx()]] for a in m.GetAtoms()]
    bonds = [[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble()] for b in m.GetBonds()]
    return dict(key=key, label=label, group='置換基', atoms=atoms, bonds=bonds, leave=leave, anchor=anchor)


d = json.load(open(DATA, encoding='utf8'))
F = [f for f in d['fragments'] if f['key'] not in REMOVE and f['key'] not in {k for k, _, _ in NEW}]
F += [make(*x) for x in NEW]
subs = {f['key']: f for f in F if f['group'] == '置換基'}
assert set(subs) == set(ORDER), set(subs) ^ set(ORDER)
first = next(i for i, f in enumerate(F) if f['group'] == '置換基')
rest = [f for f in F if f['group'] != '置換基']
d['fragments'] = rest[:first] + [subs[k] for k in ORDER] + rest[first:]
json.dump(d, open(DATA, 'w', encoding='utf8'), separators=(',', ':'), ensure_ascii=False)
print([f['key'] for f in d['fragments']])
