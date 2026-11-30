const puppeteer=require('puppeteer-core');
const sleep=ms=>new Promise(r=>setTimeout(r,ms));
(async()=>{
const b=await puppeteer.launch({executablePath:'/usr/bin/google-chrome',headless:'new',args:['--no-sandbox','--use-gl=swiftshader','--enable-webgl','--ignore-gpu-blocklist']});
const p=await b.newPage();await p.evaluateOnNewDocument(()=>{try{localStorage.setItem("kumitate.lang","ja")}catch(e){}});{const _c=p.click.bind(p);p.click=async(sel,...a)=>{await p.evaluate(s_=>{const e=document.querySelector(s_);const t=e&&e.closest('.tabp');if(t&&t.hidden)document.querySelector('#tabs [data-t="'+t.dataset.t+'"]').click();},sel);return _c(sel,...a);};}await p.setViewport({width:1400,height:860});
const errs=[];p.on('pageerror',e=>errs.push(e.message));p.on('console',m=>{if(m.type()==='error')errs.push(m.text())});
await p.goto('file:///home/claude/mb/dist/index.html');await sleep(600);
const ev=(f,...a)=>p.evaluate(f,...a);
const clickAtom=async i=>{const [x,y]=await ev(i=>MB.screen(i),i);await p.mouse.click(x,y);await sleep(120);};
const info=()=>ev(()=>({f:MB.C.formula(MB.S.mol),pg:document.getElementById('pg').textContent,msg:document.getElementById('msg').textContent,sel:MB.S.sel.slice()}));
// chain carbons
const chain=await ev(()=>{const m=MB.S.mol,C=MB.C;const cs=m.atoms.map((a,i)=>a.el==='C'?i:-1).filter(i=>i>=0);const ends=cs.filter(i=>C.nbrs(m,i).filter(j=>m.atoms[j].el==='C').length===1);const ch=[];let pr=-1,c=ends[0];while(c!==undefined){ch.push(c);const nx=C.nbrs(m,c).find(j=>m.atoms[j].el==='C'&&j!==pr);pr=c;c=nx;}return ch;});
console.log('chain',chain);
await p.click('.tool[data-m=dihed]');await sleep(100);
for(const i of chain) await clickAtom(i);
console.log('sel after clicks',(await info()).sel);
await p.$eval('#valN',e=>{e.value='60';e.dispatchEvent(new Event('change'))});await sleep(400);
console.log('dihedral now',await ev(c=>MB.C.dihedral(MB.S.mol,...c),chain), (await info()).pg);
await p.screenshot({path:'/tmp/u1.png'});
// slider drag simulated
await p.$eval('#valR',e=>{e.dispatchEvent(new PointerEvent('pointerdown'));e.value='-75';e.dispatchEvent(new Event('input'))});await sleep(200);
console.log('after slider',await ev(c=>MB.C.dihedral(MB.S.mol,...c),chain));
// undo
await p.click('#bUndo');await sleep(200);console.log('after undo',await ev(c=>MB.C.dihedral(MB.S.mol,...c),chain));
// element mode attach on an H
await p.click('.tool[data-m=elem]');await sleep(100);
const hIdx=await ev(()=>MB.S.mol.atoms.findIndex(a=>a.el==='H'));
await clickAtom(hIdx);console.log('after attach CH3',(await info()).f);
// fragment: place benzene in empty corner
await p.click('.tool[data-m=frag]');await sleep(100);
await p.mouse.click(300,200);await sleep(200);console.log('after benzene place',(await info()).f);
// attach phenyl group (benzene) to an H of pentane: use mesityl
await p.click('.frags button[data-f=mesityl]');
const h2=await ev(()=>{const m=MB.S.mol;let best=-1,bz=9;m.atoms.forEach((a,i)=>{if(a.el==='H'&&i<17){const z=MB.depth(i);if(z<bz){bz=z;best=i;}}});return best;});
await clickAtom(h2);console.log('after mesityl',(await info()).f);
await p.click('#bFit');await sleep(300);
await p.screenshot({path:'/tmp/u2.png'});
// bond order
await p.click('.tool[data-m=bond]');await sleep(100);
{const bb=await ev(()=>{const m=MB.S.mol;const b=m.bonds.find(b=>m.atoms[b.a].el==='C'&&m.atoms[b.b].el==='C'&&b.o===1);return [b.a,b.b];});
await ev(c=>{MB.S.sel=c.slice();MB.build();MB.renderCtx();},bb);await p.click('#ordSeg button[data-o="2"]');await sleep(200);
console.log('bond order set ->',await ev(()=>MB.S.mol.bonds[MB.C.findBond(MB.S.mol,MB.S.sel[0],MB.S.sel[1])].o));
await p.screenshot({path:'/tmp/u4.png'});
await p.click('#bAddH');await sleep(200);console.log('addH after double',(await info()).f,(await info()).msg);
await p.click('#bDelH');await p.click('#bAddH');await sleep(200);console.log('delH+addH',(await info()).f,(await info()).msg);}
await clickAtom(chain[1]);await clickAtom(chain[2]);console.log('bond sel',(await info()).sel,'want',chain[1],chain[2]);if((await info()).sel.length!==2){await ev(c=>{MB.S.sel=[c[1],c[2]];MB.build();MB.renderCtx();},chain);}
await p.click('#ordSeg button[data-o="2"]');await sleep(200);
console.log('bond order',await ev(c=>MB.S.mol.bonds[MB.C.findBond(MB.S.mol,c[1],c[2])].o,chain));
await p.click('#bAddH');await sleep(200);console.log('after AddH',(await info()).f,(await info()).msg);
// new + benzene + noise + symmetrize
await p.click('#bNew');await p.click('.tool[data-m=frag]');await p.click('.frags button[data-f=benzene]');await p.mouse.click(700,400);await sleep(300);
await ev(()=>{MB.S.mol.atoms.forEach(a=>a.p=a.p.map(v=>v+(Math.random()-0.5)*0.03));MB.build();});await sleep(400);
console.log('noisy',(await info()).pg);
await p.click('#bSym');await sleep(400);
console.log('symmetrized',(await info()).pg,(await info()).msg);
await p.select('#tol','0.01');await sleep(300);console.log('tight',(await info()).pg);
// save dialog
await p.click('#bSave');await sleep(200);
const txt=await p.$eval('#outText',e=>e.value);console.log(txt.split('\n').slice(0,10).join('\n'));
await p.screenshot({path:'/tmp/u3.png'});
await p.click('#bClose');
// load porphine gjf text
await ev(t=>{},'');
console.log('errors',JSON.stringify(errs));
await b.close();})();
