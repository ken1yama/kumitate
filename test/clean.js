const C=require('../src/core.js');const V=C.vec;
const fr=k=>{const F=C.fragByKey(k);return {atoms:F.atoms.map(a=>({el:a.el,p:a.p.slice()})),bonds:F.bonds.map(b=>({...b}))};};
const T=(lbl,f)=>{const t=Date.now();const r=f();console.log(lbl.padEnd(34),r,`(${Date.now()-t} ms)`);};
let fails=0;const ok=(c,m)=>{console.log((c?'OK  ':'FAIL')+' '+m);if(!c)fails++;};
// 1 templates barely move
for(const k of ['benzene','naphthalene','pyridine','pyrrole','furan','thiophene','cyclopropane','cyclopentane','cyclohexane','cot','porphine','zn_pc','mesityl','c6f5','lpy','lmim','tbu','no2','coome']){
  const m=fr(k);const pg0=C.analyze(m,0.05).pg;const t=Date.now();const r=C.clean(m);
  ok(r.maxShift<0.08,`${k.padEnd(12)} maxShift ${r.maxShift.toFixed(3)} Å  it ${r.it}  ${Date.now()-t}ms  pg ${pg0}->${C.analyze(m,0.05).pg}`);
}
// 2 distorted butane
{const m={atoms:[],bonds:[]};C.placeFragment(m,C.elementFragment('C','tet'),[0,0,0],null);C.attachFragment(m,1,C.elementFragment('C','tet'));
 let h=m.atoms.findIndex((a,i)=>a.el==='H'&&C.nbrs(m,i)[0]===4);C.attachFragment(m,h,C.elementFragment('C','tet'));
 const cs=m.atoms.map((a,i)=>a.el==='C'?i:-1).filter(i=>i>=0);
 const b=cs.find(i=>C.nbrs(m,i).filter(j=>m.atoms[j].el==='C').length===2);const [a,c]=C.nbrs(m,b).filter(j=>m.atoms[j].el==='C');
 C.setDistance(m,a,b,2.1);C.setAngle(m,a,b,c,160);
 m.atoms.forEach(x=>{x.p=x.p.map(v=>v+(Math.sin(v*37)*0.08));});
 const r=C.clean(m);
 const bl=m.bonds.map(q=>C.dist(m,q.a,q.b));const ch=m.bonds.filter(q=>m.atoms[q.a].el==='C'&&m.atoms[q.b].el==='C').map(q=>C.dist(m,q.a,q.b).toFixed(3));
 ok(ch.every(x=>Math.abs(x-1.52)<0.06)&&Math.abs(C.angle(m,a,b,c)-109.5)<7,`distorted propane fixed: C-C ${ch}  CCC ${C.angle(m,a,b,c).toFixed(1)}  it ${r.it}`);}
// 3 ZnTPP from template + 4 phenyls at meso
const znp=()=>fr('porphine');
const core=m=>m.atoms.map((a,i)=>i).filter(i=>{const e=m.atoms[i].el;if(e==='Zn'||e==='N')return true;if(e!=='C')return false;const nb=C.nbrs(m,i);return nb.some(j=>m.atoms[j].el==='N')||nb.filter(j=>m.atoms[j].el==='C'&&C.nbrs(m,j).some(k=>m.atoms[k].el==='N')).length>=1&&nb.length===3&&nb.filter(j=>m.atoms[j].el==='C').length>=2&&isCoreC(m,i);});
function isCoreC(m,i){/* beta or meso carbons: within 4.5 A of Zn */const zn=m.atoms.findIndex(a=>a.el==='Zn');return C.dist(m,i,zn)<4.6;}
function planeRMS(m,ids){const c=ids.reduce((s,i)=>V.add(s,m.atoms[i].p),[0,0,0]).map(x=>x/ids.length);const S=[[0,0,0],[0,0,0],[0,0,0]];ids.forEach(i=>{const d=V.sub(m.atoms[i].p,c);for(let a=0;a<3;a++)for(let b=0;b<3;b++)S[a][b]+=d[a]*d[b];});const {vals}=C.jacobi(S);return Math.sqrt(Math.max(0,vals[0])/ids.length);}
{const m=znp();const F=C.fragByKey('porphine');
 const isMesoH=i=>{if(m.atoms[i].el!=='H')return false;const nb=C.nbrs(m,i);if(nb.length!==1||m.atoms[nb[0]].el!=='C')return false;const c=nb[0];const cn=C.nbrs(m,c).filter(j=>m.atoms[j].el==='C');return cn.length===2&&cn.every(j=>C.nbrs(m,j).some(k=>m.atoms[k].el==='N'));};
 for(let k=0;k<4;k++){const h=m.atoms.findIndex((a,i)=>isMesoH(i));C.attachFragment(m,h,C.fragByKey('benzene'));}
 const cid=m.atoms.map((a,i)=>i).filter(i=>m.atoms[i].el!=='H'&&C.dist(m,i,m.atoms.findIndex(a=>a.el==='Zn'))<4.6);
 const zn=m.atoms.findIndex(a=>a.el==='Zn');
 const dihs=()=>{const out=[];m.atoms.forEach((a,i)=>{if(a.el!=='C')return;const nb=C.nbrs(m,i);const cn=nb.filter(j=>m.atoms[j].el==='C');if(cn.length!==3)return;const al=cn.filter(j=>C.nbrs(m,j).some(k=>m.atoms[k].el==='N'));if(al.length!==2)return;const ip=cn.find(j=>!al.includes(j));const o=C.nbrs(m,ip).find(j=>j!==i);out.push(Math.abs(C.dihedral(m,al[0],i,ip,o)).toFixed(0));});return out;};
 console.log('ZnTPP',C.formula(m),'core atoms',cid.length,'pg',C.analyze(m,0.1).pg,'core plane RMS',planeRMS(m,cid).toFixed(4),'aryl dihedrals',dihs());
 const t=Date.now();const r=C.clean(m);
 const zns=C.nbrs(m,zn).filter(j=>m.atoms[j].el==='N').map(j=>C.dist(m,zn,j).toFixed(3));
 console.log('  after clean: it',r.it,'maxShift',r.maxShift.toFixed(3),'core RMS',planeRMS(m,cid).toFixed(4),'aryl dihedrals',dihs(),'Zn-N',zns,'pg',C.analyze(m,0.1).pg,`${Date.now()-t}ms`);
 ok(planeRMS(m,cid)<0.05,'ZnTPP core stays planar after Clean');
}
// 4 physically saddled ZnP (xTB, beta-C held at +/-0.55 A) keeps its saddle
{const d=require('./saddle.json');const m={atoms:d.atoms.map(a=>({el:a[0],p:a.slice(1)})),bonds:d.bonds.map(b=>({a:b[0],b:b[1],o:b[2]}))};
 const zb=()=>Math.sqrt(d.beta.reduce((s,i)=>s+m.atoms[i].p[2]**2,0)/d.beta.length);
 const before=zb();const r=C.clean(m);
 console.log('saddled ZnP: beta |z| rms before',before.toFixed(3),'after',zb().toFixed(3),'maxShift',r.maxShift.toFixed(3),'it',r.it);
 ok(zb()>0.9*before&&r.maxShift<0.1,'saddle preserved');
 const r2=C.clean(m);ok(r2.maxShift<0.01,'second Clean changes nothing ('+r2.maxShift.toFixed(4)+')');
}
// 5 bad sp2 pyramidalisation fixed
{const m=fr('benzene');const h=m.atoms.findIndex(a=>a.el==='H');m.atoms[h].p[2]+=0.6;const r=C.clean(m);const pr=planeRMS(m,m.atoms.map((a,i)=>i));ok(pr<0.01,`bent C-H in benzene flattened: plane RMS ${pr.toFixed(4)} pg(0.05) ${C.analyze(m,0.05).pg} it ${r.it}`);}
// 6 clean only selected atoms
{const m=fr('benzene');const h=m.atoms.findIndex(a=>a.el==='H');m.atoms[h].p=V.add(m.atoms[h].p,[0.5,0.3,0.4]);const before=m.atoms.map(a=>a.p.slice());C.clean(m,[h]);const moved=m.atoms.map((a,i)=>V.len(V.sub(a.p,before[i]))>1e-9?i:-1).filter(i=>i>=0);ok(moved.length===1&&moved[0]===h,'only the selected atom moved');}
// 7 axial pyridine on Zn template
{const m=znp();const ax=m.atoms.findIndex((a,i)=>a.el==='H'&&m.atoms[C.nbrs(m,i)[0]].el==='Zn');C.attachFragment(m,ax,C.fragByKey('lpy'));const zn=m.atoms.findIndex(a=>a.el==='Zn');const npy=C.nbrs(m,zn).find(j=>m.atoms[j].el==='N'&&C.nbrs(m,j).length===3&&Math.abs(m.atoms[j].p[2])>1);
 console.log('ZnP(py)(H)',C.formula(m),'Zn-Npy',C.dist(m,zn,npy).toFixed(3),'pg',C.analyze(m,0.1).pg);const r=C.clean(m);console.log('  after clean maxShift',r.maxShift.toFixed(3),'Zn-Npy',C.dist(m,zn,npy).toFixed(3));}
// 8 H addition on Zn template does not add N-H
{const m=znp();const added=C.addHydrogens(m);ok(added.length===0,'H付加 adds nothing to ZnP template ('+added.length+')');}
console.log(fails?fails+' FAILED':'ALL PASSED');
