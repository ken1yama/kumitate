const C=require('../src/core.js');const V=C.vec;let f=0;const ok=(c,m)=>{console.log((c?'OK  ':'FAIL')+' '+m);if(!c)f++;};
const F=C.fragByKey('benzene');const m={atoms:F.atoms.map(a=>({el:a.el,p:a.p.slice()})),bonds:F.bonds.map(b=>({...b}))};
const ring=m.atoms.map((a,i)=>a.el==='C'?i:-1).filter(i=>i>=0);
const c=C.centroid(m,ring),nv=C.ringNormal(m,ring);
const b0=C.addAtomAt(m,'Bq',c),b1=C.addAtomAt(m,'Bq',V.add(c,nv)),b2=C.addAtomAt(m,'Bq',V.sub(c,nv));
ok(ring.every(i=>Math.abs(C.dist(m,i,b0)-C.dist(m,ring[0],b0))<0.01),'Bq0 equidistant from ring C ('+C.dist(m,ring[0],b0).toFixed(4)+')');
ok(Math.abs(C.dist(m,b0,b1)-1)<1e-9&&Math.abs(C.dist(m,b0,b2)-1)<1e-9,'NICS(1) points at ±1 Å');
ok(Math.abs(V.dot(V.norm(V.sub(m.atoms[b1].p,m.atoms[b0].p)),V.norm(V.cross(V.sub(m.atoms[ring[0]].p,c),V.sub(m.atoms[ring[2]].p,c)))))>0.9999,'NICS(1) along ring normal');
ok(C.formula(m)==='C6H6','formula ignores ghosts: '+C.formula(m));
ok(C.analyze(m,0.05).pg==='D6h','point group from real atoms: '+C.analyze(m,0.05).pg);
const g=C.writeGjf(m,{...C.defaultMeta(),route:'# nmr b3lyp/6-311+g(d,p) geom=connectivity'});
console.log(g.split('\n').filter(l=>/Bq/.test(l)).join('\n'));
const back=C.parseGjf(g).mol;ok(back.atoms.filter(a=>a.el==='Bq').length===3&&back.bonds.length===12,'gjf roundtrip keeps 3 Bq, 12 bonds');
const pb=C.perceiveBonds(C.clone(back));ok(pb.bonds.length===12,'bond perception skips Bq');
// clean & symmetrize leave ghosts alone
const before=m.atoms.slice(-3).map(a=>a.p.slice());m.atoms[0].p[2]+=0.3;C.clean(m);ok(m.atoms.slice(-3).every((a,k)=>V.len(V.sub(a.p,before[k]))<1e-12),'Clean does not move ghosts');
m.atoms.forEach((a,i)=>{if(!C.GHOST(a.el))a.p=a.p.map(v=>v+Math.sin(v*17+i)*0.02);});const r=C.symmetrize(m,0.1);ok(r.pg==='D6h'&&C.analyze(m,1e-4).pg==='D6h','symmetrize with ghosts present: '+r.pg);
const log=` Charge =  0 Multiplicity = 1\n                         Standard orientation:\n -----\n Center Atomic Atomic Coordinates\n Number Number Type X Y Z\n -----\n      1          6           0        0.0 0.0 0.0\n      2          0           0        0.0 0.0 1.0\n -----\n`;
ok(C.parseLog(log).mol.atoms[1].el==='Bq','log atomic number 0 -> Bq');
// ZnP: Zn at the centroid of the 4 N
const Z=C.fragByKey('porphine');const zp={atoms:Z.atoms.map(a=>({el:a.el,p:a.p.slice()})),bonds:Z.bonds.map(b=>({...b}))};
const zn=zp.atoms.findIndex(a=>a.el==='Zn');const ns=zp.atoms.map((a,i)=>a.el==='N'?i:-1).filter(i=>i>=0);
ok(V.len(V.sub(C.centroid(zp,ns),zp.atoms[zn].p))<1e-6,'centroid of 4 N = Zn position');
console.log(f?f+' FAILED':'ALL PASSED');
