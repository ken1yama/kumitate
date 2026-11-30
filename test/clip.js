const puppeteer=require('puppeteer-core');const sleep=ms=>new Promise(r=>setTimeout(r,ms));
(async()=>{const b=await puppeteer.launch({executablePath:'/usr/bin/google-chrome',headless:'new',args:['--no-sandbox','--use-gl=swiftshader','--enable-webgl','--ignore-gpu-blocklist']});
const p=await b.newPage();await p.evaluateOnNewDocument(()=>{try{localStorage.setItem("kumitate.lang","ja")}catch(e){}});await p.setViewport({width:1400,height:900});const errs=[];p.on('pageerror',e=>errs.push(e.message));p.on('console',m=>{if(m.type()==='error')errs.push(m.text())});
await p.goto('file:///home/claude/mb/dist/index.html');await sleep(500);const ev=(f,...a)=>p.evaluate(f,...a);
const st=()=>ev(()=>({n:MB.S.mol.atoms.length,f:MB.C.formula(MB.S.mol),sel:MB.S.sel.length,msg:document.getElementById('msg').textContent}));
// build toluene: new, benzene, attach methyl
await p.click('#bNew');await p.click('.tool[data-m=frag]');await p.mouse.click(560,450);await sleep(200);
await p.click('.frags button[data-f=me]');
const front=async()=>ev(()=>{let best=-1,bz=9;MB.S.mol.atoms.forEach((a,i)=>{if(a.el==='H'){const z=MB.depth(i);if(z<bz){bz=z;best=i;}}});return best;});
let h=await front();let [x,y]=await ev(i=>MB.screen(i),h);await p.mouse.click(x,y);await sleep(200);
console.log('toluene',await st());
// select mode, dblclick ring carbon -> whole component
await p.click('.tool[data-m=view]');await sleep(100);
[x,y]=await ev(()=>MB.screen(0));await p.mouse.click(x,y,{clickCount:1});await p.mouse.click(x,y,{clickCount:2});await sleep(200);
console.log('after dblclick',await st());
// deselect methyl group: select just ring atoms via box? use evaluate: select ring C+H only
await ev(()=>{const m=MB.S.mol,C=MB.C;const me=m.atoms.findIndex((a,i)=>a.el==='C'&&C.nbrs(m,i).filter(j=>m.atoms[j].el==='H').length===3);MB.S.sel=m.atoms.map((a,i)=>i).filter(i=>i!==me&&!(m.atoms[i].el==='H'&&C.nbrs(m,i)[0]===me));MB.build();MB.renderCtx();});
await p.click('[data-act=copy]');await sleep(150);console.log('copy',await st());
await p.click('[data-act=paste]');await sleep(250);console.log('paste',await st());
// move selection by dragging a selected atom
const before=await ev(()=>MB.S.mol.atoms[MB.S.sel[0]].p.slice());
[x,y]=await ev(()=>{let best=MB.S.sel[0],bz=9;for(const i of MB.S.sel){const z=MB.depth(i);if(z<bz){bz=z;best=i;}}return MB.screen(best);});
await p.mouse.move(x,y);await p.mouse.down();for(let k=1;k<=10;k++){await p.mouse.move(x+k*6,y+k*3);}await p.mouse.up();await sleep(200);
const after=await ev(()=>MB.S.mol.atoms[MB.S.sel[0]].p.slice());console.log('moved by',after.map((v,i)=>(v-before[i]).toFixed(2)));
// shift-drag rotate: distances within fragment preserved
const d0=await ev(()=>MB.C.dist(MB.S.mol,MB.S.sel[0],MB.S.sel[3]));
await p.keyboard.down('Shift');await p.mouse.move(x+60,y+30);await p.mouse.down();for(let k=1;k<=10;k++){await p.mouse.move(x+60,y+30+k*8);}await p.mouse.up();await p.keyboard.up('Shift');await sleep(200);
console.log('rotate keeps distance',d0.toFixed(4),(await ev(()=>MB.C.dist(MB.S.mol,MB.S.sel[0],MB.S.sel[3]))).toFixed(4));
await p.screenshot({path:'/tmp/c1.png'});
// undo the rotation
await p.click('#bUndo');await sleep(100);
// clip in fragment panel; attach clip (phenyl via cap H) to an H of the original toluene
await p.click('.tool[data-m=frag]');await sleep(150);
console.log('clip button:',await p.$eval('.frags button[data-f=clip]',e=>e.textContent));
await p.click('.frags button[data-f=clip]');await sleep(150);
console.log('site info',await p.$eval('#siteInfo',e=>e.textContent));
h=await front();[x,y]=await ev(i=>MB.screen(i),h);await p.mouse.click(x,y);await sleep(250);console.log('attach clip',await st());
// synthetic paste of external xyz text (water) -> inserted as fragment
await ev(()=>{const dt=new DataTransfer();dt.setData('text/plain','3\nwater\nO 0 0 0\nH 0.76 0.59 0\nH -0.76 0.59 0\n');document.body.dispatchEvent(new ClipboardEvent('paste',{clipboardData:dt,bubbles:true}));});await sleep(250);
console.log('paste xyz text',await st());
// synthetic copy event -> text has marker
const txt=await ev(()=>{const dt=new DataTransfer();document.body.dispatchEvent(new ClipboardEvent('copy',{clipboardData:dt,bubbles:true,cancelable:true}));return dt.getData('text/plain');});
console.log('copy text head:',txt.split('\n').slice(0,2).join(' | ').slice(0,90));
await ev(t=>{const dt=new DataTransfer();dt.setData('text/plain',t);document.body.dispatchEvent(new ClipboardEvent('paste',{clipboardData:dt,bubbles:true}));},txt);await sleep(250);
console.log('paste marker text',await st());
await p.click('#bFit');await sleep(300);await p.screenshot({path:'/tmp/c2.png'});
console.log('errors',errs);await b.close();})();
