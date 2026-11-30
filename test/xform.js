const C=require('../src/core.js');const V=C.vec;let f=0;const ok=(c,m)=>{console.log((c?'OK  ':'FAIL')+' '+m);if(!c)f++;};
const pt=()=>({atoms:[{el:'C',p:[0,1,0]},{el:'H',p:[1,0,0]},{el:'O',p:[0,0,1]}],bonds:[]});
let m=pt();C.transform(m,C.XFORM['rx+']);ok(V.len(V.sub(m.atoms[0].p,[0,0,1]))<1e-12&&V.len(V.sub(m.atoms[2].p,[0,-1,0]))<1e-12,'X +90: y->z, z->-y (right-handed)');
m=pt();C.transform(m,C.XFORM['rz+']);ok(V.len(V.sub(m.atoms[1].p,[0,1,0]))<1e-12,'Z +90: x->y');
m=pt();C.transform(m,C.XFORM['ry+']);ok(V.len(V.sub(m.atoms[2].p,[1,0,0]))<1e-12,'Y +90: z->x');
m=pt();for(let k=0;k<4;k++)C.transform(m,C.XFORM['ry-']);ok(m.atoms.every((a,i)=>V.len(V.sub(a.p,pt().atoms[i].p))<1e-12),'four Y -90 = identity');
// chirality: dihedral sign flips under inversion/mirror, kept under rotation
const b={atoms:[{el:'C',p:[0,0,0]},{el:'C',p:[1.5,0,0]},{el:'C',p:[2,1.4,0]},{el:'C',p:[3.4,1.6,0.9]}],bonds:[]};
const d0=C.dihedral(b,0,1,2,3);
for(const k of ['inv','mxy','myz','mxz','rx+','rz-']){const x=C.clone(b);C.transform(x,C.XFORM[k]);const d=C.dihedral(x,0,1,2,3);ok(Math.abs(d-(['inv','mxy','myz','mxz'].includes(k)?-d0:d0))<1e-9,`${k}: dihedral ${d0.toFixed(2)} -> ${d.toFixed(2)}`);}
const a=C.clone(b);C.alignToZ(a,1,3);ok(V.len(a.atoms[1].p)<1e-12&&Math.abs(a.atoms[3].p[0])<1e-9&&Math.abs(a.atoms[3].p[1])<1e-9&&a.atoms[3].p[2]>0&&Math.abs(C.dihedral(a,0,1,2,3)-d0)<1e-9,'alignToZ: atom 1 at origin, atom 2 on +Z, shape kept');
console.log(f?f+' FAILED':'ALL PASSED');
