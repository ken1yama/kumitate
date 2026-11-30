const C=require('../src/core.js');const V=C.vec;let f=0;const ok=(c,m)=>{console.log((c?'OK  ':'FAIL')+' '+m);if(!c)f++;};
const mk=k=>{const F=C.fragByKey(k);return {atoms:F.atoms.map(a=>({el:a.el,p:a.p.slice()})),bonds:F.bonds.map(b=>({...b}))};};
// benzene
let m=mk('benzene');let R=C.rings(m);ok(R.length===1&&R[0].length===6,'benzene: one 6-ring');
const ring=R[0];
// ring path order: consecutive atoms bonded
ok(ring.every((a,k)=>C.findBond(m,a,ring[(k+1)%ring.length])>=0),'ring atoms listed in path order');
let s=C.nicsScanPoints(m,ring,{from:0,to:5,step:0.1});ok(s.length===51,'NICS-Z scan 0..5/0.1 = 51 points ('+s.length+')');
const fr=C.nicsFrame(m,ring);
ok(Math.abs(V.dot(V.sub(s[50],fr.c),fr.n)-5)<1e-9&&V.len(V.sub(s[0],fr.c))<1e-9,'scan starts at centroid, ends 5 A along normal');
s=C.nicsScanPoints(m,ring,{from:0,to:3,step:0.5,both:true});ok(s.length===13,'both sides: 13 points, no duplicate 0 ('+s.length+')');
// frame on XY plane uses Cartesian axes
C.planeToXY(m,ring);const f2=C.nicsFrame(m,ring);ok(Math.abs(f2.n[2])===1&&f2.u[0]===1&&f2.v[1]===1,'molecule on XY: frame = X,Y,Z');
const g=C.nicsGridPoints(m,ring,{plane:'par',h:1,step:0.5,margin:2});
ok(g.pts.length===g.n1*g.n2,'grid count = n1*n2 ('+g.n1+'x'+g.n2+')');
ok(g.pts.every(p=>Math.abs(p[2]-1)<1e-9),'parallel grid at z = 1');
ok(g.pts.some(p=>Math.hypot(p[0],p[1])<1e-9),'centroid is a grid node');
ok(Math.abs(g.pts[1][0]-g.pts[0][0]-0.5)<1e-9&&g.pts[1][1]===g.pts[0][1],'x changes fastest, step 0.5');
const xs=m.atoms.map(a=>a.p[0]);ok(Math.min(...g.pts.map(p=>p[0]))<=Math.min(...xs)-2+1e-9,'grid covers molecule + margin');
const gv=C.nicsGridPoints(m,ring,{plane:'pu',h:0,step:0.5,margin:1,half:3});
ok(gv.pts.every(p=>Math.abs(p[1])<1e-9)&&Math.max(...gv.pts.map(p=>p[2]))===3&&gv.n2===13,'perpendicular XZ plane through centroid, z = -3..3');
// line scan between two points at h=1.7
const L=C.nicsLinePoints(m,[-2,0,0],[2,0,0],ring,{h:1.7,step:0.1,ext:0.5});
ok(L.length===51&&L.every(p=>Math.abs(Math.abs(p[2])-1.7)<1e-9)&&Math.abs(L[0][0]+2.5)<1e-9,'NICS-XY line: 51 points at |z|=1.7, from -2.5');
// porphyrin template: four pyrroles found, metal excluded
m=mk('porphine');R=C.rings(m);const sz=R.map(r=>r.length);
ok(sz.filter(x=>x===5).length===4,'Zn porphyrin: four 5-membered rings ('+sz.join(',')+')');
ok(R.every(r=>r.every(i=>m.atoms[i].el!=='Zn')),'no ring passes through the metal');
// naphthalene from two benzene: attach? build via fragments if present
const nk=C.FRAGS.find(x=>/naph/.test(x.key));if(nk){m=mk(nk.key);R=C.rings(m);ok(R.length===2&&R.every(r=>r.length===6),'naphthalene: two 6-rings (no 10-ring)');}
// clean ignores many ghosts quickly
m=mk('benzene');for(let i=0;i<1500;i++)C.addAtomAt(m,'Bq',[i*0.01,5,5]);m.atoms[0].p[0]+=0.3;
const t0=Date.now();C.clean(m);const dt=Date.now()-t0;ok(dt<4000,'Clean with 1500 Bq: '+dt+' ms');
ok(m.atoms.slice(12).every((a,i)=>a.p[0]===i*0.01&&a.p[1]===5),'Bq untouched by Clean');

// ---- symmetry-reduced 2D grid ----
{
  const sym=k=>{const m=mk(k);C.symmetrize(m,0.1);C.standardOrient(m);return m;};
  m=sym('porphine');let H=m.atoms.map((a,i)=>a.el!=='H'?i:-1).filter(i=>i>=0);C.alignPlaneXY(m,H);
  let g=C.nicsGridSym(m,H,{plane:'par',h:1,step:0.5,margin:2},0.1);
  ok(g.pg==='D4h'&&g.nOps===8&&g.n1*g.n2===961&&g.reps.length===136,'ZnP D4h: 961 -> 136 points with 8 operations ('+g.pg+' '+g.nOps+' '+g.reps.length+')');
  const com=C.analyze(m,0.1).com;
  let good=true;g.pts.forEach((p,k)=>{const [r,R]=g.map[k];const q=V.add(com,V.mv(R,V.sub(g.pts[r],com)));if(V.len(V.sub(q,p))>1e-6)good=false;});
  ok(good,'every full-grid point = R (kept point)');
  ok(g.reps.every(k=>{const p=g.pts[k];return p[0]>=-1e-9&&p[1]>=-1e-9&&p[0]>=p[1]-1e-9;}),'kept points: x >= y >= 0 (one eighth)');
  ok(g.maxDev<1e-6,'symmetrized molecule is exact (dev '+g.maxDev.toExponential(1)+')');
  ok(g.reps.every(k=>Math.abs(g.pts[k][2]-1)<1e-9),'kept points on z = 1');
  const gv=C.nicsGridSym(m,H,{plane:'pu',h:0,step:0.5,margin:2,half:4},0.1);
  ok(gv.reps.length===Math.ceil(gv.n1/2)*Math.ceil(gv.n2/2),'perpendicular XZ plane: one quadrant ('+gv.reps.length+' of '+gv.n1*gv.n2+')');
  // benzene: C6 does not map a square grid onto itself -> D2h part only
  m=sym('benzene');H=m.atoms.map((a,i)=>a.el!=='H'?i:-1).filter(i=>i>=0);C.alignPlaneXY(m,H);
  g=C.nicsGridSym(m,H,{plane:'par',h:1,step:0.5,margin:2},0.1);
  ok(g.pg==='D6h'&&g.reps.length===Math.ceil(g.n1/2)*Math.ceil(g.n2/2),'benzene D6h on a square grid: quadrant ('+g.nOps+' ops, '+g.reps.length+')');
  // not exactly symmetric: detected
  m.atoms[0].p[0]+=0.02;g=C.nicsGridSym(m,H,{plane:'par',h:1,step:0.5,margin:2},0.1);
  ok(g.maxDev>0.01&&(g.inexact||g.nOps>1),'distorted molecule reported (dev '+g.maxDev.toFixed(3)+', inexact '+g.inexact+')');
  // planar molecule in the YZ plane (Gaussian orientation for D2h): alignPlaneXY only permutes axes
  m=sym('naphthalene');H=m.atoms.map((a,i)=>a.el!=='H'?i:-1).filter(i=>i>=0);
  const before=C.nicsFrame(m,H);C.alignPlaneXY(m,H);const after=C.nicsFrame(m,H);
  ok(after.n[2]===1&&m.atoms.every(a=>Math.abs(a.p[2])<1e-9),'naphthalene: plane moved to XY by an axis permutation (was normal '+before.n.join(',')+')');
  g=C.nicsGridSym(m,H,{plane:'par',h:0,step:0.5,margin:2},0.1);
  ok(g.pg==='D2h'&&g.reps.length===Math.ceil(g.n1/2)*Math.ceil(g.n2/2),'naphthalene D2h in XY: quadrant ('+g.reps.length+')');
}

console.log(f?f+' FAILED':'ALL PASSED');
