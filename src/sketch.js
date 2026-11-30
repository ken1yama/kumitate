/* Structure formula / SMILES -> 3D (OpenChemLib conformer generator + MMFF94s+, in a Web Worker) */
{
const $ = id => document.getElementById(id);
const C = Core;
let workerURL = null, editor = null, busy = false, cancelRun = null;
// worker body: loaded after the OpenChemLib bundle inside the same blob
const WORKER = String.raw`
let ready=false;
function toOut(m,E,how){const atoms=[],bonds=[];for(let i=0;i<m.getAllAtoms();i++)atoms.push([m.getAtomLabel(i),m.getAtomX(i),m.getAtomY(i),m.getAtomZ(i),m.getAtomCharge(i)]);
 for(let b=0;b<m.getAllBonds();b++)bonds.push([m.getBondAtom(0,b),m.getBondAtom(1,b),m.getBondOrder(b)]);return {atoms,bonds,E,how};}
function parse(text){const m=OCL.Molecule.fromText(/V[23]000/.test(text)?text:text.trim());if(!m||!m.getAllAtoms())throw new Error('構造を解釈できません（SMILES または MOL を入力してください）');return m;}
let seed=12345;const rnd=()=>{seed=(seed*16807)%2147483647;return seed/2147483647-0.5;};
function from2D(src){const m=src.getCompactCopy();m.inventCoordinates();m.addImplicitHydrogens();
 let s=0,n=0;for(let b=0;b<m.getAllBonds();b++){const a=m.getBondAtom(0,b),c=m.getBondAtom(1,b);if(m.getAtomicNo(a)>1&&m.getAtomicNo(c)>1){s+=Math.hypot(m.getAtomX(a)-m.getAtomX(c),m.getAtomY(a)-m.getAtomY(c));n++;}}
 const k=n?1.40/(s/n):1;for(let i=0;i<m.getAllAtoms();i++){m.setAtomX(i,m.getAtomX(i)*k);m.setAtomY(i,m.getAtomY(i)*k);m.setAtomZ(i,rnd()*0.3);}return m;}
function mmff(m){const ff=new OCL.ForceFieldMMFF94(m,OCL.ForceFieldMMFF94.MMFF94SPLUS,{});ff.minimise({maxIts:6000});return ff.getTotalEnergy();}
// metals: MMFF has no types for them. Optimise the ligand with the metal-bound atoms made anionic, then put the metal back
function splitMetals(src0){
  const m=src0.getCompactCopy();m.ensureHelperArrays(15);
  const metals=[];for(let i=0;i<m.getAllAtoms();i++)if(m.isMetalAtom(i))metals.push(i);
  if(!metals.length)return null;
  const nb=new Map(metals.map(i=>[i,[]]));
  for(let b=0;b<m.getAllBonds();b++){const a=m.getBondAtom(0,b),c=m.getBondAtom(1,b);if(nb.has(a)&&!nb.has(c))nb.get(a).push(c);if(nb.has(c)&&!nb.has(a))nb.get(c).push(a);}
  // donors keep their charge: after the metal is removed they pick up implicit H (removed again afterwards)
  const origH=new Map();nb.forEach(list=>list.forEach(d=>origH.set(d,src0.getImplicitHydrogens(d))));
  const info=metals.map(i=>({label:m.getAtomLabel(i),nbrs:nb.get(i)}));
  const map=Array.from(m.deleteAtoms(metals)).slice(0,src0.getAllAtoms());
  info.forEach(t=>{t.nbrs=t.nbrs.map(j=>map[j]).filter(j=>j>=0);});
  const keepH=new Map();origH.forEach((h,d)=>{if(map[d]>=0)keepH.set(map[d],h);});
  return {lig:m,info,keepH};
}
// drop the H that the donor atoms picked up while the metal was absent
function dropDonorH(out,keepH){
  if(!keepH||!keepH.size)return out;
  const del=new Set();
  keepH.forEach((h,d)=>{const hs=out.bonds.filter(b=>(b[0]===d&&out.atoms[b[1]][0]==='H')||(b[1]===d&&out.atoms[b[0]][0]==='H')).map(b=>b[0]===d?b[1]:b[0]);hs.slice(h).forEach(x=>del.add(x));});
  if(!del.size)return out;
  const map=[];let k=0;out.atoms.forEach((a,i)=>{map[i]=del.has(i)?-1:k++;});
  return {...out,atoms:out.atoms.filter((a,i)=>!del.has(i)),bonds:out.bonds.filter(b=>map[b[0]]>=0&&map[b[1]]>=0).map(b=>[map[b[0]],map[b[1]],b[2]])};
}
function putMetals(out,info){
  if(!info)return out;
  const P=out.atoms.map(a=>[a[1],a[2],a[3]]);
  const cen=P.reduce((s,p)=>s.map((v,k)=>v+p[k]),[0,0,0]).map(v=>v/Math.max(P.length,1));
  info.forEach(t=>{
    let pos;
    if(t.nbrs.length>=2){pos=[0,1,2].map(k=>t.nbrs.reduce((s,j)=>s+P[j][k],0)/t.nbrs.length);}
    else if(t.nbrs.length===1){const d=P[t.nbrs[0]];const others=out.bonds.filter(b=>b[0]===t.nbrs[0]||b[1]===t.nbrs[0]).map(b=>b[0]===t.nbrs[0]?b[1]:b[0]);
      let v=others.length?[0,1,2].map(k=>d[k]-others.reduce((s,j)=>s+P[j][k],0)/others.length):[1,0,0];const l=Math.hypot(...v)||1;pos=[0,1,2].map(k=>d[k]+v[k]/l*2.0);}
    else pos=[cen[0]+4,cen[1],cen[2]];
    const idx=out.atoms.length;out.atoms.push([t.label,pos[0],pos[1],pos[2],0]);t.nbrs.forEach(j=>out.bonds.push([idx,j,1]));
  });
  out.atoms.forEach(a=>{a[4]=0;});
  return out;
}
self.onmessage=e=>{const {text,res,nconf}=e.data;
 try{
  if(!ready){OCL.Resources.register(res);ready=true;}
  const src0=parse(text);const sm=splitMetals(src0);const src=sm?sm.lig:src0;
  const cands=[];let mmffOK=true,err='';
  // candidate 1: start from the 2D drawing (good for flat conjugated systems such as porphyrins)
  try{const m=from2D(src);cands.push([mmff(m),m,'2D']);}catch(x){mmffOK=false;err=String(x.message||x);}
  postMessage({progress:1,total:nconf+1});
  // candidates 2..: conformer generator (good for flexible / 3D molecules)
  const mol=src.getCompactCopy();mol.addImplicitHydrogens();
  const cg=new OCL.ConformerGenerator(42,false);
  cg.initializeConformers(mol,{strategy:OCL.ConformerGenerator.STRATEGY_LIKELY_RANDOM,maxTorsionSets:200});
  let k=0;for(const c of cg.molecules()){
    if(mmffOK){try{cands.push([mmff(c),c,'conformer']);}catch(x){mmffOK=false;err=String(x.message||x);cands.push([Infinity,c,'conformer']);}}
    else cands.push([Infinity,c,'conformer']);
    postMessage({progress:k+2,total:nconf+1});if(++k>=nconf)break;}
  if(!cands.length)throw new Error('立体構造を生成できませんでした');
  cands.sort((a,b)=>a[0]-b[0]);
  const [E,best,how]=cands[0];
  let charge=0;for(let i=0;i<src0.getAllAtoms();i++)charge+=src0.getAtomCharge(i);
  const out=putMetals(dropDonorH(toOut(best,isFinite(E)?E:null,how),sm&&sm.keepH),sm&&sm.info);
  postMessage({done:out,mmffOK,err,n:cands.length,metals:sm?sm.info.map(t=>t.label):[],charge});
 }catch(x){postMessage({error:String(x.message||x)});}
};`;
function loadOCL() {
  if (window.OCL) return;
  const src = $('oclsrc').textContent;
  (0, eval)(src);                                  // defines window.OCL
}
function getWorker() {
  if (!workerURL) workerURL = URL.createObjectURL(new Blob([$('oclsrc').textContent, '\n', WORKER], { type: 'text/javascript' }));
  return new Worker(workerURL);
}
function openSketch(prefill) {
  $('skDlg').classList.add('open');
  $('skStatus').textContent = '';
  try {
    loadOCL();
    if (!editor) {
      editor = new OCL.CanvasEditor($('skEditor'), { initialMode: 'molecule' });
      editor.setOnChangeListener(ev => { if (ev && ev.type && ev.type !== 'molecule') return; try { const m = editor.getMolecule(); $('skText').value = m.getAllAtoms() ? m.toSmiles() : ''; } catch (e) {} });
    }
    if (prefill) { $('skText').value = prefill; toEditor(); }
  } catch (err) { $('skStatus').textContent = TR`構造式エディタを読み込めませんでした: ${TR(String(err.message))}`; }
}
function toEditor() {
  try { const m = OCL.Molecule.fromText($('skText').value.trim()); if (m && m.getAllAtoms()) { editor.setMolecule(m); $('skStatus').textContent = ''; } else $('skStatus').textContent = TR('構造を解釈できません'); }
  catch (err) { $('skStatus').textContent = TR`構造を解釈できません: ${TR(String(err.message))}`; }
}
function generate() {
  if (busy) return;
  let text = $('skText').value; if (!/V[23]000/.test(text)) text = text.trim();
  try { const m = editor && editor.getMolecule(); if (m && m.getAllAtoms()) text = m.toMolfile(); } catch (e) {}
  if (!text) { $('skStatus').textContent = TR('構造を描くか、SMILES を入力してください'); return; }
  const nconf = +$('skConf').value;
  busy = true; $('skGo').disabled = true; $('skStatus').textContent = TR('3D 構造を生成しています…');
  const resText = $('oclres').textContent;
  const msgData = { text, res: resText, nconf };
  let finished = false;
  const handle = d => {
    if (finished) return;
    if (d.progress) { $('skStatus').textContent = TR`3D 構造を生成しています…（候補 ${d.progress}/${d.total}）`; return; }
    finished = true; if (w) w.terminate(); busy = false; $('skGo').disabled = false; $('skStop').hidden = true; cancelRun = null;
    if (d.error) { $('skStatus').textContent = TR`生成できませんでした: ${TR(String(d.error))}`; return; }
    const r = d.done;
    const mol = { atoms: r.atoms.map(a => ({ el: C.el(a[0]).sym === 'X' && a[0] !== 'X' ? a[0] : C.el(a[0]).sym, p: [a[1], a[2], a[3]] })), bonds: r.bonds.map(b => ({ a: b[0], b: b[1], o: b[2] })) };
    const charge = d.charge || 0;
    window.MBinsert(mol, $('skMode').value === 'add', charge);
    $('skDlg').classList.remove('open');
    const metalNote = d.metals.length ? TR`。${d.metals.join(TR('・'))} は MMFF で扱えないため、配位原子に仮の H を付けて配位子を最適化し、H を外してから結合相手の重心に置きました（目安の構造です）` : '';
    window.MBmsg((d.mmffOK && r.E !== null
      ? TR`3D 構造を作りました（候補 ${d.n} 個から MMFF94s+ のエネルギー最小を採用、${r.how === '2D' ? TR('構造式から') : TR('配座生成から')}）。DFT や xTB での最適化の出発構造にしてください`
      : TR`3D 構造を作りました（MMFF94s+ が使えないため配座生成のみ: ${d.err}）`) + metalNote, !(d.mmffOK && r.E !== null));
  };
  // Prefer a Web Worker (keeps the page responsive); where the page's security policy forbids it, run here instead
  let w = null;
  const fallback = () => { if (finished) return; if (w) { w.terminate(); w = null; } $('skStop').hidden = true; $('skStatus').textContent = TR('3D 構造を生成しています…（この環境では画面側で計算するため、しばらく操作できません）'); setTimeout(() => runHere(msgData, handle), 60); };
  try {
    w = getWorker();
    $('skStop').hidden = false;
    cancelRun = () => { if (finished) return; finished = true; if (w) w.terminate(); busy = false; $('skGo').disabled = false; $('skStop').hidden = true; cancelRun = null; $('skStatus').textContent = TR('中止しました'); };
    let heard = false;
    w.onmessage = e => { heard = true; handle(e.data); };
    w.onerror = ev => { ev.preventDefault && ev.preventDefault(); fallback(); };
    w.postMessage(msgData);
    setTimeout(() => { if (!heard) fallback(); }, 5000);   // worker started but silent: give up on it
  } catch (err) { fallback(); }
}
// same code as the worker, run on the main thread
let hereHandler = null;
function runHere(data, handle) {
  try {
    if (!hereHandler) { const self_ = {}; new Function('OCL', 'postMessage', 'self', WORKER + '\nreturn self.onmessage;')(window.OCL, m => handle(m), self_); hereHandler = self_.onmessage; }
    hereHandler({ data });
  } catch (err) { handle({ error: String(err && err.message || err) }); }
}
$('bSketch').onclick = () => openSketch('');
$('skLoad').onclick = toEditor;
$('skText').addEventListener('keydown', e => { if (e.key === 'Enter' && !e.shiftKey) { e.preventDefault(); toEditor(); } });
$('skClear').onclick = () => { try { editor.clearAll(); } catch (e) {} $('skText').value = ''; };
$('skGo').onclick = generate;
$('skStop').onclick = () => { if (cancelRun) cancelRun(); };
$('skClose').onclick = () => { if (cancelRun) cancelRun(); $('skDlg').classList.remove('open'); };
window.MBopenSketch = openSketch;
}
