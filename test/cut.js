const puppeteer=require('puppeteer-core');const sleep=ms=>new Promise(r=>setTimeout(r,ms));
async function setup(p){const ev=(f,...a)=>p.evaluate(f,...a);
 await p.goto('file:///home/claude/mb/dist/index.html');await sleep(500);
 // toluene built programmatically so the view is deterministic
 await ev(()=>{const C=MB.C,m=C.empty();C.placeFragment(m,C.fragByKey('benzene'),[0,0,0],null);const h=m.atoms.findIndex(a=>a.el==='H');C.attachFragment(m,h,C.fragByKey('me'));MB.S.mol=m;MB.S.sel=[];MB.build();});
 await p.click('#bFit');await p.click('.tool[data-m=view]');await sleep(200);}
const pts=p=>p.evaluate(()=>{const m=MB.S.mol,C=MB.C;const me=m.atoms.findIndex((a,i)=>a.el==='C'&&C.nbrs(m,i).filter(j=>m.atoms[j].el==='H').length===3);const r=C.nbrs(m,me).find(j=>m.atoms[j].el==='C');const A=MB.screen(r),B=MB.screen(me);
 return {nearMe:[A[0]+(B[0]-A[0])*0.7,A[1]+(B[1]-A[1])*0.7],nearRing:[A[0]+(B[0]-A[0])*0.3,A[1]+(B[1]-A[1])*0.3],me,r};});
(async()=>{const b=await puppeteer.launch({executablePath:'/usr/bin/google-chrome',headless:'new',args:['--no-sandbox','--use-gl=swiftshader']});
const errs=[];
const p=await b.newPage();await p.evaluateOnNewDocument(()=>{try{localStorage.setItem("kumitate.lang","ja")}catch(e){}});await p.setViewport({width:1400,height:900});p.on('pageerror',e=>errs.push(e.message));
const ev=(f,...a)=>p.evaluate(f,...a);
await setup(p);let q=await pts(p);
await p.mouse.click(...q.nearMe,{clickCount:1});await sleep(60);await p.mouse.click(...q.nearMe,{clickCount:2});await sleep(200);
console.log('dbl bond (methyl side):',await ev(()=>MB.C.formula({atoms:MB.S.sel.map(i=>MB.S.mol.atoms[i])})),await ev(()=>document.getElementById('msg').textContent));
await p.mouse.click(700,120);await sleep(100);
await p.mouse.click(...q.nearRing,{clickCount:1});await sleep(60);await p.mouse.click(...q.nearRing,{clickCount:2});await sleep(200);
console.log('dbl bond (ring side):',await ev(()=>MB.C.formula({atoms:MB.S.sel.map(i=>MB.S.mol.atoms[i])})));
// atom 7px off + dblclick -> whole
await p.mouse.click(700,120);await sleep(100);
const [ax,ay]=await ev(()=>MB.screen(0));await p.mouse.click(ax+7,ay+7,{clickCount:1});await sleep(60);await p.mouse.click(ax+7,ay+7,{clickCount:2});await sleep(200);
console.log('dbl atom (7px off):',await ev(()=>MB.S.sel.length),'of',await ev(()=>MB.S.mol.atoms.length));
// move methyl: select methyl, press 移動して付ける, click an H that is para-ish (farthest H from methyl C)
await p.mouse.click(700,120);await sleep(100);
await p.mouse.click(...q.nearMe,{clickCount:1});await sleep(60);await p.mouse.click(...q.nearMe,{clickCount:2});await sleep(200);
await p.click('[data-act=attachMove]');await sleep(200);
console.log('after detach:',await ev(()=>MB.C.formula(MB.S.mol)),'mode',await ev(()=>MB.S.mode),'|',await ev(()=>document.getElementById('msg').textContent));
const far=await ev(()=>{const m=MB.S.mol;let best=-1,bd=-1;const c=[0,0,0];m.atoms.forEach((a,i)=>{if(a.el==='H'){const d=Math.hypot(...a.p.map((v,k)=>v-m.atoms[0].p[k]));if(d>bd){bd=d;best=i;}}});return MB.screen(best);});
await p.mouse.click(...far);await sleep(250);
console.log('after attach:',await ev(()=>MB.C.formula(MB.S.mol)),await ev(()=>document.getElementById('pg').textContent));
await p.screenshot({path:'/tmp/cut1.png'});
// copy-and-attach twice
await p.click('.tool[data-m=view]');await sleep(100);
q=await pts(p);await p.mouse.click(...q.nearMe,{clickCount:1});await sleep(60);await p.mouse.click(...q.nearMe,{clickCount:2});await sleep(200);
await p.click('[data-act=attachCopy]');await sleep(200);
for(let k=0;k<2;k++){const hh=await ev(()=>{const m=MB.S.mol;let best=-1,bz=9;m.atoms.forEach((a,i)=>{if(a.el==='H'&&MB.C.nbrs(m,i).length===1&&m.atoms[MB.C.nbrs(m,i)[0]].el==='C'&&MB.C.nbrs(m,MB.C.nbrs(m,i)[0]).length===3){const z=MB.depth(i);if(z<bz){bz=z;best=i;}}});return MB.screen(best);});await p.mouse.click(...hh);await sleep(250);}
console.log('after 2x copy-attach:',await ev(()=>MB.C.formula(MB.S.mol)));
// mobile double-tap on bond
const t=await b.newPage();await t.evaluateOnNewDocument(()=>{try{localStorage.setItem("kumitate.lang","ja")}catch(e){}});await t.setViewport({width:400,height:820,hasTouch:true,isMobile:true});t.on('pageerror',e=>errs.push(e.message));
await setup(t);q=await pts(t);await t.touchscreen.tap(...q.nearMe);await sleep(90);await t.touchscreen.tap(...q.nearMe);await sleep(250);
console.log('touch double-tap bond:',await t.evaluate(()=>MB.C.formula({atoms:MB.S.sel.map(i=>MB.S.mol.atoms[i])})));
// single clicks on two different atoms quickly should both be selected (not treated as double)
await p.bringToFront();await p.click('.tool[data-m=view]');await p.mouse.click(700,120);
const [x0,y0]=await ev(()=>MB.screen(0)),[x1,y1]=await ev(()=>MB.screen(3));await p.mouse.click(x0,y0);await p.mouse.click(x1,y1);await sleep(150);
console.log('two quick single clicks:',await ev(()=>MB.S.sel));
console.log('errors',errs);await b.close();})();
