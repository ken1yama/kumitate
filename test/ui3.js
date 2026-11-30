const puppeteer=require('puppeteer-core');const sleep=ms=>new Promise(r=>setTimeout(r,ms));
(async()=>{const b=await puppeteer.launch({executablePath:'/usr/bin/google-chrome',headless:'new',args:['--no-sandbox','--use-gl=swiftshader']});
const p=await b.newPage();await p.evaluateOnNewDocument(()=>{try{localStorage.setItem("kumitate.lang","ja")}catch(e){}});await p.setViewport({width:1400,height:900});const errs=[];p.on('pageerror',e=>errs.push(e.message));p.on('console',m=>{if(m.type()==='error')errs.push(m.text())});
await p.goto('file:///home/claude/mb/dist/index.html');await sleep(500);const ev=(f,...a)=>p.evaluate(f,...a);
const st=()=>ev(()=>({f:MB.C.formula(MB.S.mol),pg:document.getElementById('pg').textContent,msg:document.getElementById('msg').textContent}));
// place ZnP template
await p.click('#bNew');await p.click('.tool[data-m=frag]');await p.click('.frags button[data-f=porphine]');await sleep(150);
await p.screenshot({path:'/tmp/z0.png',clip:{x:1060,y:48,width:340,height:520}});
await p.mouse.click(560,450);await sleep(400);console.log('ZnP placed',await st());
// attach pyridine to an axial H (front-most axial)
await p.click('.frags button[data-f=lpy]');
const ax=await ev(()=>{const m=MB.S.mol;const zn=m.atoms.findIndex(a=>a.el==='Zn');const hs=m.atoms.map((a,i)=>i).filter(i=>m.atoms[i].el==='H'&&MB.C.nbrs(m,i)[0]===zn);hs.sort((a,b)=>MB.depth(a)-MB.depth(b));return MB.screen(hs[0]);});
await p.mouse.click(...ax);await sleep(300);console.log('axial py',await st());
// attach phenyl at meso H x4 using benzene
await p.click('.frags button[data-f=benzene]');
for(let k=0;k<4;k++){const h=await ev(()=>{const m=MB.S.mol,C=MB.C;const ok=i=>{if(m.atoms[i].el!=='H')return false;const nb=C.nbrs(m,i);if(nb.length!==1||m.atoms[nb[0]].el!=='C')return false;const cn=C.nbrs(m,nb[0]).filter(j=>m.atoms[j].el==='C');return cn.length===2&&cn.every(j=>C.nbrs(m,j).some(q=>m.atoms[q].el==='N'));};const c=m.atoms.map((a,i)=>i).filter(ok);return c.length?MB.screen(c[0]):null;});if(!h)break;await p.mouse.click(...h);await sleep(250);}
console.log('ZnTPP(py)',await st());
await p.click('#bFit');await sleep(300);
// Clean (all)
await p.click('#bClean');await sleep(100);console.log('button during run:',await ev(()=>document.getElementById('bClean').textContent));
for(let k=0;k<60;k++){await sleep(200);if(await ev(()=>document.getElementById('bClean').textContent)==='Clean')break;}
console.log('after Clean',await st());
await p.screenshot({path:'/tmp/z1.png'});
console.log('errors',errs);await b.close();})();
