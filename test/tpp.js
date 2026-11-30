const C=require('../src/core.js');
const F=C.fragByKey('porphine');const m={atoms:F.atoms.map(a=>({el:a.el,p:a.p.slice()})),bonds:F.bonds.map(b=>({...b}))};
const isMesoH=i=>{if(m.atoms[i].el!=='H')return false;const c=C.nbrs(m,i)[0];if(m.atoms[c].el!=='C')return false;const cn=C.nbrs(m,c).filter(j=>m.atoms[j].el==='C');return cn.length===2&&cn.every(j=>C.nbrs(m,j).some(k=>m.atoms[k].el==='N'));};
for(let k=0;k<4;k++){const h=m.atoms.findIndex((a,i)=>isMesoH(i));C.attachFragment(m,h,C.fragByKey('benzene'));}
console.log(C.formula(m),m.atoms.length);
let t=Date.now();let r=C.analyze(m,0.1);console.log('TPP as built',r.pg,r.consistent,Date.now()-t,'ms');
// make phenyls perpendicular: for each phenyl ipso-meso bond set dihedral
const meso=m.atoms.map((a,i)=>i).filter(i=>m.atoms[i].el==='C'&&C.nbrs(m,i).filter(j=>m.atoms[j].el==='C').length===3&&C.nbrs(m,i).every(j=>m.atoms[j].el==='C')&&C.nbrs(m,i).filter(j=>C.nbrs(m,j).some(k=>m.atoms[k].el==='N')).length===2);
console.log('meso',meso.length);
for(const c of meso){const alpha=C.nbrs(m,c).find(j=>C.nbrs(m,j).some(k=>m.atoms[k].el==='N'));const ipso=C.nbrs(m,c).find(j=>!C.nbrs(m,j).some(k=>m.atoms[k].el==='N'));const o=C.nbrs(m,ipso).find(j=>j!==c);C.setDihedral(m,alpha,c,ipso,o,90);}
t=Date.now();r=C.analyze(m,0.1);console.log('TPP perpendicular',r.pg,r.consistent,Date.now()-t,'ms');
// ZnTPP
const nh=m.atoms.map((a,i)=>i).filter(i=>m.atoms[i].el==='H'&&m.atoms[C.nbrs(m,i)[0]].el==='N');C.deleteAtoms(m,nh);
const ns=m.atoms.map((a,i)=>i).filter(i=>m.atoms[i].el==='N');const cen=ns.reduce((s,i)=>C.vec.add(s,m.atoms[i].p),[0,0,0]).map(v=>v/4);
m.atoms.push({el:'Zn',p:cen});ns.forEach(i=>m.bonds.push({a:i,b:m.atoms.length-1,o:1}));
t=Date.now();r=C.analyze(m,0.1);console.log('ZnTPP',r.pg,Date.now()-t,'ms');
const s=C.symmetrize(m,0.2);console.log('sym 0.2',s);r=C.analyze(m,0.001);console.log('after',r.pg);
for(const tl of [0.25,0.3,0.4]){const q=C.analyze(m,tl);console.log(tl,q.pg,q.consistent);}
const s2=C.symmetrize(m,0.3);console.log(s2, C.analyze(m,0.001).pg);
{const q=C.analyze(m,0.01);const z=q.rot.find(r=>Math.abs(C.vec.dot(r.u,q.mirrors[0]))>0.99||true);
const X=m.atoms.map(a=>C.vec.sub(a.p,q.com));
for(const r of q.rot){const R=C.vec.rotMat(r.u,Math.PI/2);let mx=0;X.forEach((x,i)=>{const y=C.vec.mv(R,x);let bd=9;X.forEach((w,j)=>{if(m.atoms[j].el===m.atoms[i].el)bd=Math.min(bd,C.vec.len(C.vec.sub(y,w)))});mx=Math.max(mx,bd)});console.log('C4 dev about',r.u.map(v=>v.toFixed(2)),mx.toFixed(3));}}
