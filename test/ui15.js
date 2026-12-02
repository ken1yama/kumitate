const puppeteer=require('puppeteer-core');const sleep=ms=>new Promise(r=>setTimeout(r,ms));const fs=require('fs');
(async()=>{const b=await puppeteer.launch({executablePath:'/usr/bin/google-chrome',headless:'new',args:['--no-sandbox','--use-gl=swiftshader']});
const p=await b.newPage();await p.evaluateOnNewDocument(()=>{try{localStorage.setItem("kumitate.lang","ja")}catch(e){}});{const _c=p.click.bind(p);p.click=async(sel,...a)=>{await p.evaluate(s_=>{const e=document.querySelector(s_);const t=e&&e.closest('.tabp');if(t&&t.hidden)document.querySelector('#tabs [data-t="'+t.dataset.t+'"]').click();},sel);return _c(sel,...a);};}await p.setViewport({width:1280,height:800});const errs=[];p.on('pageerror',e=>errs.push(e.message));p.on('console',m=>{if(m.type()==='error')errs.push(m.text().slice(0,150))});
const cdp=await p.createCDPSession();await cdp.send('Page.setDownloadBehavior',{behavior:'allow',downloadPath:'/tmp/dl'});
await p.goto('file:///home/claude/mb/dist/index.html');await sleep(500);const ev=(f,...a)=>p.evaluate(f,...a);
console.log('title',await p.title(),'| header overflow',await ev(()=>{const h=document.querySelector('header');return h.scrollWidth>h.clientWidth}));
await p.screenshot({path:'/tmp/k1.png'});
// shortcuts
await p.mouse.click(600,600);await p.keyboard.press('4');console.log('key 4 -> mode',await ev(()=>MB.S.mode));
await p.keyboard.press('1');await p.keyboard.press('n');console.log('key n -> showNum',await ev(()=>MB.S.showNum));
await p.keyboard.type('?');await sleep(150);console.log('? opens help',await ev(()=>document.getElementById('helpDlg').classList.contains('open')));
await p.screenshot({path:'/tmp/k2.png'});await p.keyboard.press('Escape');console.log('esc closes',!(await ev(()=>document.getElementById('helpDlg').classList.contains('open'))));
// clean feedback
await ev(()=>{const m=MB.S.mol;m.atoms[0].p[0]+=0.4;MB.build();});await p.click('#bClean');for(let k=0;k<40;k++){await sleep(100);if(await ev(()=>document.getElementById('bClean').textContent)==='Clean')break;}
console.log(await ev(()=>document.getElementById('msg').textContent));
// symmetrize feedback
await p.click('#bNew');await p.click('.tool[data-m=frag]');await p.click('.frags button[data-f=benzene]');await p.mouse.click(500,400);await sleep(200);
await ev(()=>{MB.S.mol.atoms.forEach((a,i)=>{a.p=a.p.map(v=>v+Math.sin(i*5+v)*0.02)});MB.build();});await p.click('#bSym');await sleep(300);console.log(await ev(()=>document.getElementById('msg').textContent));
// save dialog fields
await p.click('#bSave');await sleep(150);console.log('gjf fields visible',await ev(()=>getComputedStyle(document.getElementById('saveG')).display));
await p.$eval('#sCharge',e=>{e.value='1';e.dispatchEvent(new Event('input'))});await p.$eval('#sMult',e=>{e.value='2';e.dispatchEvent(new Event('input'))});
console.log('charge line in gjf:',await ev(()=>document.getElementById('outText').value.split('\n').find(l=>/^-?\d+ \d+$/.test(l))),'| dialog charge field',await ev(()=>document.getElementById('sCharge').value));
await p.click('#fmtSeg button[data-f=xyz]');console.log('xyz hides fields',await ev(()=>getComputedStyle(document.getElementById('saveG')).display));await p.click('#bClose');
// snapshot
await sleep(300);await ev(()=>document.getElementById('bShot').click());await sleep(200);await p.select('#shotScale','3');await p.select('#shotBg','none');await p.click('#shotSave');await sleep(1500);
const f=fs.existsSync('/tmp/dl')?fs.readdirSync('/tmp/dl'):[];console.log('downloaded',f);
if(f.length){const buf=fs.readFileSync('/tmp/dl/'+f.find(x=>x.endsWith('.png')));console.log('png size',buf.length,'w',buf.readUInt32BE(16),'h',buf.readUInt32BE(20),'colorType(6=RGBA)',buf[25]);fs.copyFileSync('/tmp/dl/'+f.find(x=>x.endsWith('.png')),'/tmp/shot.png');}
console.log(await ev(()=>document.getElementById('shotNote').textContent));
// sketch cancel
await ev(()=>document.getElementById('shotClose').click());await ev(()=>document.getElementById('bSketch').click());await sleep(300);await p.$eval('#skText',e=>{e.value='c1ccc(cc1)-c1c2ccc(n2)c(-c2ccccc2)c2ccc([nH]2)c(-c2ccccc2)c2ccc(n2)c(-c2ccccc2)c2ccc1[nH]2'});await p.click('#skLoad');await sleep(200);
await p.select('#skConf','24');await p.click('#skGo');await sleep(700);console.log('stop visible',await ev(()=>!document.getElementById('skStop').hidden));await p.click('#skStop');await sleep(200);
console.log('after stop:',await ev(()=>document.getElementById('skStatus').textContent),'| go enabled',await ev(()=>!document.getElementById('skGo').disabled));
console.log('errors',errs);await b.close();})();
