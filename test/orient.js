const C=require('../src/core.js');const V=C.vec;let f=0;const ok=(c,m)=>{console.log((c?'OK  ':'FAIL')+' '+m);if(!c)f++;};
const fr=k=>{const F=C.fragByKey(k);return {atoms:F.atoms.map(a=>({el:a.el,p:a.p.slice()})),bonds:F.bonds.map(b=>({...b}))};};
const elf=(s,g)=>{const F=C.elementFragment(s,g);return {atoms:F.atoms.map(a=>({el:a.el,p:a.p.slice()})),bonds:F.bonds};};
// random rigid rotation + translation, to show the result does not depend on the starting frame
function scramble(m,seed){const R=V.mm(V.rotMat(V.norm([1,seed,2]),seed*1.3),V.rotMat([0,0,1],seed));m.atoms.forEach(a=>{a.p=V.add(V.mv(R,a.p),[3.1,-2,seed]);});return m;}
const show=m=>m.atoms.map(a=>a.el.padEnd(2)+a.p.map(v=>v.toFixed(3).padStart(8)).join('')).join('\n');
const run=(name,m,check)=>{const outs=[];for(const s of [0.3,1.7,2.9]){const x=scramble(C.clone(m),s);C.symmetrize(x,0.1);const r=C.standardOrient(x,0.1);outs.push(x);}
  const same=outs.every(o=>o.atoms.every((a,i)=>V.len(V.sub(a.p,outs[0].atoms[i].p))<1e-4));
  console.log(`--- ${name} (${C.analyze(outs[0],0.1).pg})`);console.log(show(outs[0]));ok(same,name+': same result from 3 different starting frames');if(check)ok(check(outs[0]),name+': matches Gaussian convention');};
run('H2O',elf('O','bent3'),m=>m.atoms[0].p[2]>0&&Math.abs(m.atoms[0].p[0])<1e-6&&m.atoms.every(a=>Math.abs(a.p[0])<1e-6)); // planar C2v in YZ, O at +z
run('NH3',elf('N','pyr'),m=>m.atoms[0].p[2]>0&&m.atoms.slice(1).some(a=>Math.abs(a.p[0])<1e-6&&a.p[1]>0)); // N +z, one H in YZ with +y
run('CH4',elf('C','tet'),null);
run('benzene',fr('benzene'),m=>{const c=m.atoms.findIndex(a=>a.el==='C');return Math.abs(m.atoms[c].p[0])<1e-4&&m.atoms[c].p[1]>1.3&&m.atoms.every(a=>Math.abs(a.p[2])<1e-6);}); // first C on +Y
run('ethylene',fr('vinyl'),m=>m.atoms.filter(a=>a.el==='C').every(a=>Math.abs(a.p[0])<1e-6&&Math.abs(a.p[1])<1e-6)&&m.atoms.every(a=>Math.abs(a.p[0])<1e-6)); // plane YZ, C=C on Z
run('ZnP',fr('porphine'),m=>{const n=m.atoms.findIndex(a=>a.el==='N');return Math.abs(m.atoms[n].p[0])<1e-4&&m.atoms[n].p[1]>2;});
run('thiophene',fr('thiophene'),m=>m.atoms.every(a=>Math.abs(a.p[0])<1e-4)&&m.atoms[m.atoms.findIndex(a=>a.el==='S')].p[2]>0);
console.log(f?f+' FAILED':'ALL PASSED');
