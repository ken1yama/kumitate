const C = require('../src/core.js');
const fr = k => { const F = C.fragByKey(k); return { atoms: F.atoms.map(a => ({ el: a.el, p: a.p.slice() })), bonds: F.bonds.map(b => ({ ...b })) }; };
const elf = (s, g) => { const F = C.elementFragment(s, g); return { atoms: F.atoms, bonds: F.bonds }; };
const pg = (m, tol = 0.1) => { const t = Date.now(); const r = C.analyze(m, tol); return `${r.pg} (order ${r.order}/${r.expected}, ${Date.now() - t}ms)`; };
let fails = 0;
const ok = (cond, msg) => { console.log((cond ? 'OK  ' : 'FAIL') + ' ' + msg); if (!cond) fails++; };
const expect = (m, want, label, tol) => { const r = C.analyze(m, tol); ok(r.pg === want && r.consistent, `${label}: ${pg(m, tol)} want ${want}`); };

expect(fr('benzene'), 'D6h', 'benzene');
expect(fr('porphine'), 'D4h', 'Zn porphyrin template');
expect(fr('cyclohexane'), 'D3d', 'cyclohexane chair');
expect(fr('cot'), 'D2d', 'cyclooctatetraene tub');
expect(fr('zn_pc'), 'D4h', 'Zn phthalocyanine template');
expect(fr('naphthalene'), 'D2h', 'naphthalene');
expect(fr('pyridine'), 'C2v', 'pyridine');
expect(fr('thiophene'), 'C2v', 'thiophene');
expect(elf('C', 'tet'), 'Td', 'CH4');
expect(elf('N', 'pyr'), 'C3v', 'NH3');
expect(elf('O', 'bent3'), 'C2v', 'H2O');
expect(elf('S', 'oct'), 'Oh', 'SH6');
expect(elf('B', 'trig'), 'D3h', 'BH3');
expect(elf('Pt', 'sqp'), 'D4h', 'PtH4');
expect(elf('P', 'tbp'), 'D3h', 'PH5');
expect(elf('C', 'lin'), 'D∞h', 'CH2 linear');
expect(fr('cyclopropane'), 'D3h', 'cyclopropane');
// ethane by attaching CH3 onto CH4
const eth = elf('C', 'tet'); C.attachFragment(eth, 1, C.elementFragment('C', 'tet'));
ok(eth.atoms.length === 8, 'ethane atoms ' + C.formula(eth));
expect(eth, 'D3d', 'ethane (attach, staggered)');
// substituted benzene
const tol = fr('benzene'); const hi = tol.atoms.findIndex(a => a.el === 'H'); C.attachFragment(tol, hi, C.elementFragment('C', 'tet'));
ok(C.formula(tol) === 'C7H8', 'toluene formula ' + C.formula(tol));
console.log('  toluene', pg(tol));
// dihedral editing on ethane-like butane
const but = elf('C', 'tet');
C.attachFragment(but, 1, C.elementFragment('C', 'tet'));
let h = but.atoms.findIndex((a, i) => a.el === 'H' && C.nbrs(but, i)[0] === 4);
C.attachFragment(but, h, C.elementFragment('C', 'tet'));
h = but.atoms.findIndex((a, i) => a.el === 'H' && C.nbrs(but, i)[0] === 0);
C.attachFragment(but, h, C.elementFragment('C', 'tet'));
const cs = but.atoms.map((a, i) => a.el === 'C' ? i : -1).filter(i => i >= 0);
console.log('  butane', C.formula(but), 'C idx', cs);
// find chain order
const chain = []; { const ends = cs.filter(i => C.nbrs(but, i).filter(j => but.atoms[j].el === 'C').length === 1); let p = -1, c = ends[0]; while (c !== undefined) { chain.push(c); const nx = C.nbrs(but, c).find(j => but.atoms[j].el === 'C' && j !== p); p = c; c = nx; } }
const [a, b, c, d] = chain;
for (const t of [60, -60, 180, 0, 123.4]) { C.setDihedral(but, a, b, c, d, t); ok(Math.abs(((C.dihedral(but, a, b, c, d) - t + 540) % 360) - 180) < 1e-6, `dihedral set ${t} -> ${C.dihedral(but, a, b, c, d).toFixed(4)}`); }
C.setDihedral(but, a, b, c, d, 180); expect(but, 'C2h', 'anti butane');
C.setDistance(but, b, c, 1.7); ok(Math.abs(C.dist(but, b, c) - 1.7) < 1e-9, 'distance set ' + C.dist(but, b, c));
C.setAngle(but, a, b, c, 120); ok(Math.abs(C.angle(but, a, b, c) - 120) < 1e-9, 'angle set ' + C.angle(but, a, b, c));
C.setDistance(but, b, c, 1.6, 'group', 'group'); ok(Math.abs(C.dist(but, b, c) - 1.6) < 1e-9, 'distance both ' + C.dist(but, b, c));
C.setDihedral(but, a, b, c, d, 90, 'group', 'group'); ok(Math.abs(C.dihedral(but, a, b, c, d) - 90) < 1e-6, 'dihedral both ' + C.dihedral(but, a, b, c, d));
// ring case
const bz = fr('benzene'); const rc = bz.atoms.map((x, i) => x.el === 'C' ? i : -1).filter(i => i >= 0);
const r = C.setDistance(bz, rc[0], C.nbrs(bz, rc[0]).find(j => bz.atoms[j].el === 'C'), 1.5);
ok(r.ring, 'ring detected on benzene bond');
// noisy benzene symmetrize
const nb = fr('benzene'); let s = 1; const rnd = () => { s = (s * 16807) % 2147483647; return s / 2147483647 - 0.5; };
nb.atoms.forEach(x => { x.p = x.p.map(v => v + rnd() * 0.04); });
console.log('  noisy benzene tight:', pg(nb, 0.01), ' loose:', pg(nb, 0.1));
const sr = C.symmetrize(nb, 0.1); console.log('  symmetrize', sr);
expect(nb, 'D6h', 'benzene after symmetrize (tight 1e-4)', 1e-4);
const np = fr('porphine'); np.atoms.forEach(x => { x.p = x.p.map(v => v + rnd() * 0.05); });
console.log('  noisy porphine:', pg(np, 0.01), C.symmetrize(np, 0.1)); expect(np, 'D4h', 'ZnP symmetrized tight', 1e-4);
const nm = elf('C', 'tet'); nm.atoms.forEach(x => { x.p = x.p.map(v => v + rnd() * 0.05); }); C.symmetrize(nm, 0.1); expect(nm, 'Td', 'CH4 symmetrized', 1e-5);
const nl = elf('C', 'lin'); nl.atoms.forEach(x => { x.p = x.p.map(v => v + rnd() * 0.03); }); C.symmetrize(nl, 0.1); expect(nl, 'D∞h', 'linear symmetrized', 1e-6);
// H addition
const bare = fr('benzene'); C.removeHydrogens(bare); C.addHydrogens(bare); ok(C.formula(bare) === 'C6H6', 'add H benzene ' + C.formula(bare)); expect(bare, 'D6h', 'benzene re-H');
const ch = fr('cyclohexane'); C.removeHydrogens(ch); C.addHydrogens(ch); ok(C.formula(ch) === 'C6H12', 'add H cyclohexane ' + C.formula(ch)); console.log('  cyclohexane reH', pg(ch));
const et = eth; C.removeHydrogens(et); C.addHydrogens(et); ok(C.formula(et) === 'C2H6', 'ethane re-H'); expect(et, 'D3d', 'ethane reH staggered');
// gjf round trip
ok(!C.hasConn(C.defaultMeta().route) && /^#p /.test(C.defaultMeta().route), 'default route: #p, no geom=connectivity');
{ const g0 = C.writeGjf(fr('pyridine'), C.defaultMeta()); ok(!/geom=conn/i.test(g0) && C.parseGjf(g0).mol.bonds.length === 11, 'gjf without connectivity: bonds perceived on reading'); }
ok(C.setConn('#p opt geom=(nocrowd,connectivity)', false) === '#p opt geom=nocrowd' && C.setConn('#p opt', true) === '#p opt geom=connectivity', 'setConn adds/removes only the connectivity option');
const g = C.writeGjf(fr('pyridine'), { ...C.defaultMeta(), route: C.setConn(C.defaultMeta().route, true) });
const back = C.parseGjf(g); ok(back.mol.atoms.length === 11 && back.mol.bonds.length === 11, 'gjf roundtrip atoms/bonds ' + back.mol.atoms.length + '/' + back.mol.bonds.length);
ok(back.mol.bonds.some(b => b.o === 1.5), 'aromatic order kept');
console.log(g.split('\n').slice(0, 9).join('\n'));
// z-matrix
const zm = `%chk=w.chk\n# hf/sto-3g\n\nwater\n\n0 1\nO\nH 1 R\nH 1 R 2 A\n\nR 0.96\nA 104.5\n\n`;
const z = C.parseGjf(zm); ok(z.mol.atoms.length === 3 && Math.abs(C.angle(z.mol, 1, 0, 2) - 104.5) < 1e-6 && Math.abs(C.dist(z.mol, 0, 2) - 0.96) < 1e-9, 'zmat water');
const zm2 = `# hf\n\nethane\n\n0 1\nC\nC 1 1.54\nH 1 1.09 2 110.0\nH 1 1.09 2 110.0 3 120.0\nH 1 1.09 2 110.0 3 -120.0\nH 2 1.09 1 110.0 3 60.0\nH 2 1.09 1 110.0 3 180.0\nH 2 1.09 1 110.0 3 -60.0\n\n`;
const z2 = C.parseGjf(zm2); ok(Math.abs(C.dihedral(z2.mol, 2, 0, 1, 5) - 60) < 1e-6, 'zmat dihedral ' + C.dihedral(z2.mol, 2, 0, 1, 5)); expect(z2.mol, 'D3d', 'zmat ethane');
// gaussview-style cartesian with labels
const gv = `%chk=a.chk\n# opt b3lyp/6-31g(d) geom=connectivity\n\nTitle Card Required\n\n0 1\n C(Fragment=1)    0.0 0.0 0.0\n O-OH--0.5 0 1.2 0.0 0.0\n\n 1 2 2.0\n 2\n\n`;
const gvp = C.parseGjf(gv); ok(gvp.mol.atoms[1].el === 'O' && gvp.mol.bonds[0].o === 2, 'gaussview labels + connectivity');
// xyz/mol/log
ok(C.parseXYZ(C.writeXYZ(fr('furan'))).mol.atoms.length === 9, 'xyz roundtrip');
ok(C.parseMol(C.writeMol(fr('furan'))).mol.bonds.length === 9, 'mol roundtrip');
const log = ` %chk=x\n ----------\n # opt b3lyp/6-31g(d)\n ----------\n Charge =  1 Multiplicity = 2\n                          Input orientation:\n ---------------------------------------------------------------------\n Center     Atomic      Atomic             Coordinates (Angstroms)\n Number     Number       Type             X           Y           Z\n ---------------------------------------------------------------------\n      1          8           0        0.000000    0.000000    0.119\n      2          1           0        0.000000    0.757    -0.477\n      3          1           0        0.000000   -0.757    -0.477\n ---------------------------------------------------------------------\n`;
const lg = C.parseLog(log); ok(lg.mol.atoms.length === 3 && lg.meta.charge === 1 && lg.meta.mult === 2 && /b3lyp/.test(lg.meta.route), 'log parse ' + JSON.stringify(lg.meta));
// setElement: H reset to the geometry, capped by valence
{
  const tol = () => { const m = fr('benzene'); C.attachFragment(m, m.atoms.findIndex(a => a.el === 'H'), C.elementFragment('C', 'tet')); return [m, m.atoms.findIndex((a, i) => a.el === 'C' && C.nbrs(m, i).filter(j => m.atoms[j].el === 'H').length === 3)]; };
  let [m, i] = tol(); let mp = C.setElement(m, i, 'Cl', 'g1'); const k = mp[i];
  ok(C.formula(m) === 'C6H5Cl' && Math.abs(C.dist(m, k, C.nbrs(m, k)[0]) - 1.76) < 0.05, `setElement CH3 → Cl: ${C.formula(m)}, C–Cl ${C.dist(m, k, C.nbrs(m, k)[0]).toFixed(2)}`);
  [m, i] = tol(); C.setElement(m, i, 'N', 'pyr'); ok(C.formula(m) === 'C6H7N', 'setElement CH3 → NH2');
  m = fr('benzene'); C.setElement(m, 0, 'N', 'pyr'); ok(C.formula(m) === 'C5H5N', 'setElement ring CH → pyridine N');
  m = fr('benzene'); C.setElement(m, 0, 'Zn', 'atom'); ok(C.formula(m) === 'C5H5Zn', 'setElement to a bare metal atom');
}
// bond orders from the structure
{
  const strip = k => { const m = fr(k); m.bonds.forEach(b => { b.o = 1; }); return m; };
  const same = k => { const m = strip(k), r = C.assignBondOrders(m), F = C.fragByKey(k); return m.bonds.every((b, i) => b.o === F.bonds[i].o) && !r.unsatisfied.length; };
  for (const k of ['benzene', 'naphthalene', 'pyridine', 'pyrrole', 'thiophene', 'cot', 'vinyl', 'ethynyl', 'cn', 'cooh', 'acetyl', 'mesityl', 'cyclohexane'])
    ok(same(k), `bond orders of ${k} recovered from geometry`);
  const p = strip('porphine'), r = C.assignBondOrders(p);
  ok(!r.unsatisfied.length && p.bonds.filter(b => b.o === 2).length + p.bonds.filter(b => b.o === 1.5).length / 2 >= 10, 'Zn porphyrin: dianion Kekulé structure, no carbon left over');
  const n = strip('naphthalene'); C.removeHydrogens(n); C.assignBondOrders(n);
  ok(n.bonds.filter(b => b.o === 1.5).length === 11, 'naphthalene without H atoms (CIF-like) still aromatic');
  const xyz = C.parseXYZ('3\nCO2\nC 0 0 0\nO 0 0 1.16\nO 0 0 -1.16\n').mol;
  ok(xyz.bonds.every(b => b.o === 2), 'CO2 from .xyz gets two double bonds');
}
// geometry mode ignores wrong H; setHydrogens forces hybridisation / count
{
  const m = fr('naphthalene'); m.bonds.forEach(b => { b.o = 1; });
  const hs = m.atoms.map((a, i) => i).filter(i => m.atoms[i].el === 'H'); C.deleteAtoms(m, hs.slice(0, 3));
  const c = m.atoms.findIndex(a => a.el === 'C'); m.atoms.push({ el: 'H', p: C.vec.add(m.atoms[c].p, [0, 0, 1.09]) }); m.bonds.push({ a: c, b: m.atoms.length - 1, o: 1 });
  const g = C.clone(m); C.assignBondOrders(g); ok(g.bonds.filter(b => b.o === 1.5).length === 11, 'bond orders from lengths/angles ignore wrong H');
  const h = C.clone(m); C.assignBondOrders(h, { mode: 'h' }); ok(h.bonds.filter(b => b.o === 1.5).length < 11, 'H-count mode is misled by them (as expected)');
  const t = fr('benzene'); C.attachFragment(t, t.atoms.findIndex(a => a.el === 'H'), C.elementFragment('C', 'tet'));
  const me = t.atoms.findIndex((a, i) => a.el === 'C' && C.nbrs(t, i).filter(j => t.atoms[j].el === 'H').length === 3);
  let x = C.clone(t), r = C.setHydrogens(x, [me], 'sp2'); ok(C.formula(x) === 'C7H7' && r.added.length === 2, 'setHydrogens sp2 on a methyl → CH2');
  x = C.clone(t); C.setHydrogens(x, [me], 'sp3', 1); ok(C.formula(x) === 'C7H6', 'setHydrogens sp3, 1 H');
  x = C.clone(t); C.setHydrogens(x, [me]); ok(C.formula(x) === 'C7H8', 'setHydrogens auto keeps CH3');
}
// substituent list: no one-atom groups; alkyl chains grow straight out
{
  ok(!['me', 'oh', 'nh2', 'sh'].some(k => C.FRAGS.some(f => f.key === k)), 'one-atom substituents removed (element tool makes them)');
  const want = { et: 'C8H10', npr: 'C9H12', ipr: 'C9H12', nbu: 'C10H14', bn: 'C13H12', tips: 'C15H26Si', oet: 'C8H10O', oac: 'C8H8O2', net2: 'C10H15N' };
  for (const k in want) { const m = fr('benzene'); C.attachFragment(m, m.atoms.findIndex(a => a.el === 'H'), C.fragByKey(k)); ok(C.formula(m) === want[k], `phenyl + ${k}: ${C.formula(m)}`); }
  const F = C.fragByKey('nbu'), n1 = C.nbrs(F, F.anchor).find(i => F.atoms[i].el === 'C'), n2 = C.nbrs(F, n1).find(i => F.atoms[i].el === 'C' && i !== F.anchor);
  ok(Math.abs(Math.abs(C.dihedral(F, F.leave, F.anchor, n1, n2)) - 180) < 5, 'n-butyl leaves the H anti to the chain');
}
// ring fusion on a shared edge
{
  const fuse = (base, k, pickEdge) => {
    const m = fr(base), F = C.fragByKey(k), E = C.fusableEdges(F), e = pickEdge ? E.find(x => pickEdge(F, x)) : E[0];
    const be = C.fusableEdges(m)[0]; const r = C.fuseFragment(m, be[0], be[1], F, e[0], e[1]);
    return { m, r, f: C.formula(m), pg: C.analyze(m, 0.1).pg };
  };
  const CC = (F, [a, b]) => F.atoms[a].el === 'C' && F.atoms[b].el === 'C';
  const nearS = (F, [a, b]) => CC(F, [a, b]) && [a, b].some(x => C.nbrs(F, x).some(k => F.atoms[k].el === 'S'));
  const farS = (F, [a, b]) => CC(F, [a, b]) && ![a, b].some(x => C.nbrs(F, x).some(k => F.atoms[k].el === 'S'));
  let x = fuse('benzene', 'benzene'); ok(x.f === 'C10H8' && x.pg === 'D2h', `fuse: naphthalene ${x.f} ${x.pg}`);
  x = fuse('naphthalene', 'benzene'); ok(x.f === 'C14H10' && x.pg === 'D2h', `fuse: naphthalene + benzene ${x.f} ${x.pg}`);
  x = fuse('benzene', 'thiophene', nearS); ok(x.f === 'C8H6S' && x.pg === 'Cs', `fuse: benzo[b]thiophene ${x.f} ${x.pg}`);
  x = fuse('benzene', 'thiophene', farS); ok(x.f === 'C8H6S' && x.pg === 'C2v', `fuse: benzo[c]thiophene ${x.f} ${x.pg}`);
  x = fuse('benzene', 'pyrrole', (F, [a, b]) => [a, b].some(i => F.atoms[i].el === 'N'));
  { const N = x.m.atoms.findIndex(a => a.el === 'N'); ok(x.f === 'C8H7N' && C.nbrs(x.m, N).length === 3 && C.nbrs(x.m, N).every(k => x.m.atoms[k].el === 'C'), `fuse: indolizine (N at the fusion) ${x.f}`); }
  x = fuse('benzene', 'cyclohexane'); ok(x.f === 'C10H12' && x.m.bonds.filter(b => b.o === 1.5).length === 6, `fuse: tetralin ${x.f}, aromatic ring kept`);
  x = fuse('cyclohexane', 'cyclohexane'); { const [i, j] = x.r.shared, hi = C.nbrs(x.m, i).find(k => x.m.atoms[k].el === 'H'), hj = C.nbrs(x.m, j).find(k => x.m.atoms[k].el === 'H');
    ok(x.f === 'C10H18' && Math.abs(C.dihedral(x.m, hi, i, j, hj)) > 150 && x.r.order.length === 2, `fuse: trans-decalin ${x.f}, ${x.r.order.length} orientations`); }
  x = fuse('porphine', 'benzene'); ok(x.f === 'C24H16N4Zn' && x.pg === 'C2v', `fuse: benzoporphyrin ${x.f} ${x.pg}`);
  { const m = fr('benzene'); let err = ''; try { const h = m.atoms.findIndex(a => a.el === 'H'); C.fuseFragment(m, h, C.nbrs(m, h)[0], C.fragByKey('benzene'), 0, 1); } catch (e) { err = e.message; } ok(/needs H/.test(err), 'fuse: C–H is not a fusable edge'); }
}
console.log(fails ? `\n${fails} FAILED` : '\nALL PASSED');
