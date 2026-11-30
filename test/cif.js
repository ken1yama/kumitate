const C=require('../src/core.js');const CIF=require('../src/cif.js');const fs=require('fs');const V=C.vec;
let f=0;const ok=(c,m)=>{console.log((c?'OK  ':'FAIL')+' '+m);if(!c)f++;};
const rd=n=>CIF.read(fs.readFileSync(__dirname+'/cif/'+n,'utf8'))[0];
// A
const A=rd('A_ZnP_OMe_disorder.cif');
console.log('A asym',A.atoms.length,'ops',A.ops.length,'disorder',JSON.stringify(CIF.disorder(A)));
const methylDir=m=>{const zn=m.atoms.findIndex(a=>a.el==='Zn');return m.atoms.map((a,i)=>i).filter(i=>m.atoms[i].el==='C'&&C.nbrs(m,i).some(j=>m.atoms[j].el==='O')&&C.nbrs(m,i).filter(j=>m.atoms[j].el==='H').length===3);};
for(const ch of ['major','minor','all',1,2]){const r=CIF.build(A,{choice:ch,largestOnly:true});const m=r.mol;
  console.log(`  choice ${String(ch).padEnd(5)} -> ${C.formula(m)}  comps ${r.components.join(' + ')}  pg ${C.analyze(m,0.1).pg}  OMe-methyls ${methylDir(m).length}`);}
const maj=CIF.build(A,{choice:'major',largestOnly:true}).mol, mnr=CIF.build(A,{choice:'minor',largestOnly:true}).mol;
ok(C.formula(maj)==='C22H16N4O2Zn','major: complete ZnP with two (inversion-related) OMe');
ok(C.analyze(maj,0.05).inversion,'major: centrosymmetric (has inversion, pg '+C.analyze(maj,0.05).pg+')');
const mc=m=>methylDir(m).map(i=>m.atoms[i].p);ok(V.len(V.sub(mc(maj)[0],mc(mnr)[0]))>1&&V.len(V.sub(mc(maj)[1],mc(mnr)[1]))>1||V.len(V.sub(mc(maj)[0],mc(mnr)[1]))>1,'major and minor differ in methyl orientation');
const all=CIF.build(A,{choice:'all',largestOnly:false});ok(all.mol.atoms.filter(a=>a.el==='C').length===24&&all.components.some(c=>c==='H2O'),'all: both methyl orientations + water kept ('+all.components.join(' + ')+')');
const zn=maj.atoms.findIndex(a=>a.el==='Zn');ok(C.nbrs(maj,zn).filter(j=>maj.atoms[j].el==='N').length===4&&C.nbrs(maj,zn).every(j=>Math.abs(C.dist(maj,zn,j)-2.025)<0.01),'Zn has 4 N at 2.025 Å (geometry preserved)');
// B negative PART
const B=rd('B_toluene_Pm1.cif');const rb=CIF.build(B,{choice:'major',largestOnly:true});
ok(C.formula(rb.mol)==='C7H8'&&rb.mol.atoms.length===15,'B: toluene on inversion centre (PART -1) -> one toluene, no stray atoms: '+C.formula(rb.mol)+' / '+rb.mol.atoms.length+' atoms, comps '+rb.components.join('+'));
// C P21/c half naphthalene
const Cc=rd('C_naphthalene_P21c.cif');const rc=CIF.build(Cc,{choice:'major',largestOnly:false});
ok(C.formula(rc.mol)==='C10H8'&&rc.components.length===1,'C: P2(1)/c half molecule completed to naphthalene: '+rc.components.join('+'));
ok(C.analyze(rc.mol,0.05).pg==='D2h','C: naphthalene geometry intact (D2h)');
// parser robustness
const sop=CIF.parseOp("-x+1/2, y+1/2, -z+1/2");ok(JSON.stringify(sop)===JSON.stringify([{row:[-1,0,0],t:0.5},{row:[0,1,0],t:0.5},{row:[0,0,-1],t:0.5}]),'symop parse with fractions');
ok(JSON.stringify(CIF.parseOp("1/2+X,-Y,Z-0.5"))===JSON.stringify([{row:[1,0,0],t:0.5},{row:[0,-1,0],t:0},{row:[0,0,1],t:-0.5}]),'symop parse: leading constant, uppercase, decimals');
const q=CIF.parse("data_x\n_publ_section_comment\n;\nmulti line ' text\n;\n_cell_length_a 5.0(1)\n_x 'it''s ok'\nloop_\n_a\n_b\n1 'two words'\n3 4\n");ok(q[0].tags['_cell_length_a']==='5.0(1)'&&q[0].loops[0].rows[0][1]==='two words','tokenizer: text fields, quotes, loops');
console.log(f?f+' FAILED':'ALL PASSED');
