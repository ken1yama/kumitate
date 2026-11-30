const puppeteer=require('puppeteer-core');const sleep=ms=>new Promise(r=>setTimeout(r,ms));
(async()=>{const b=await puppeteer.launch({executablePath:'/usr/bin/google-chrome',headless:'new',args:['--no-sandbox','--use-gl=swiftshader','--enable-webgl','--ignore-gpu-blocklist']});
const p=await b.newPage();await p.evaluateOnNewDocument(()=>{try{localStorage.setItem("kumitate.lang","ja")}catch(e){}});await p.setViewport({width:1400,height:900});const errs=[];p.on('pageerror',e=>errs.push(e.message));
await p.goto('file:///home/claude/mb/dist/index.html');await sleep(500);const ev=(f,...a)=>p.evaluate(f,...a);
await p.click('#bNew');await p.click('.tool[data-m=frag]');await sleep(100);
// place benzene
await p.mouse.click(560,450);await sleep(200);
// choose porphine, pick a beta H
await p.click('.frags button[data-f=porphine]');await sleep(200);
const beta=await ev(()=>{const F=MB.C.fragByKey('porphine');const nb=i=>F.bonds.filter(b=>b.a===i||b.b===i).map(b=>b.a===i?b.b:b.a);
 return F.atoms.map((a,i)=>i).find(i=>{if(F.atoms[i].el!=='H')return false;const c=nb(i)[0];if(F.atoms[c].el!=='C')return false;return nb(c).filter(j=>F.atoms[j].el==='C').every(j=>!nb(j).some(k=>F.atoms[k].el==='N'))&&false||nb(c).some(j=>F.atoms[j].el==='C'&&nb(j).some(k=>F.atoms[k].el==='N'))&&nb(c).filter(j=>F.atoms[j].el==='C').length===2&&!nb(c).filter(j=>F.atoms[j].el==='C').every(j=>nb(j).some(k=>F.atoms[k].el==='N'));});});
console.log('beta H index',beta);
await p.click(`.site [data-h="${beta}"]`);await sleep(200);
console.log('site info:',await p.$eval('#siteInfo',e=>e.textContent),'on=',await p.$$eval('.site .hs.on',els=>els.map(e=>e.dataset.h)));
await p.screenshot({path:'/tmp/site1.png',clip:{x:1060,y:48,width:340,height:600}});
// attach to a front H of benzene
const h=await ev(()=>{let best=-1,bz=9;MB.S.mol.atoms.forEach((a,i)=>{if(a.el==='H'){const z=MB.depth(i);if(z<bz){bz=z;best=i;}}});return best;});
const [x,y]=await ev(i=>MB.screen(i),h);await p.mouse.click(x,y);await sleep(300);
const res=await ev(()=>{const m=MB.S.mol,C=MB.C;const ph=m.atoms.map((a,i)=>i).slice(0,11);// benzene atoms first 11 after H removal
 const bond=m.bonds.find(b=>(b.a<5||b.b<5)&&Math.max(b.a,b.b)>=11);return {f:C.formula(m),bond,anchorEl:bond&&m.atoms[Math.max(bond.a,bond.b)].el};});
console.log(JSON.stringify(res));
// check anchor in molecule is beta: its C neighbors, how many bonded to N
const chk=await ev(()=>{const m=MB.S.mol,C=MB.C;const b=m.bonds.find(b=>Math.min(b.a,b.b)<6&&Math.max(b.a,b.b)>=11);const an=Math.max(b.a,b.b);const cn=C.nbrs(m,an).filter(j=>m.atoms[j].el==='C'&&j>=11);return cn.map(j=>C.nbrs(m,j).some(k=>m.atoms[k].el==='N'));});
console.log('anchor C-neighbours bonded to N:',chk,'(beta = [true,false] in some order)');
// cyclohexane panel screenshot
await p.click('.frags button[data-f=cyclohexane]');await sleep(200);
await p.screenshot({path:'/tmp/site2.png',clip:{x:1060,y:48,width:340,height:400}});
await p.click('#bFit');await sleep(300);await p.screenshot({path:'/tmp/site3.png',clip:{x:76,y:48,width:984,height:780}});
console.log('errors',errs);await b.close();})();
