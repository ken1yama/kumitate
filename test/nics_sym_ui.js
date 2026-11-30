const puppeteer=require('puppeteer-core');const sleep=ms=>new Promise(r=>setTimeout(r,ms));
(async()=>{const b=await puppeteer.launch({executablePath:'/usr/bin/google-chrome',headless:'new',args:['--no-sandbox','--use-gl=swiftshader']});
const errs=[];
for(const lang of ['ja','en']){
const p=await b.newPage();await p.evaluateOnNewDocument(l=>{try{localStorage.setItem('kumitate.lang',l)}catch(e){}},lang);await p.setViewport({width:1280,height:800});p.on('pageerror',e=>errs.push(e.message));
const ev=(f,...a)=>p.evaluate(f,...a);
await p.goto('file:///home/claude/mb/dist/index.html');await sleep(600);
await ev(()=>{const C=MB.C,m=C.empty();C.placeFragment(m,C.fragByKey('porphine'),[0,0,0],null);MB.S.mol=m;MB.S.sel=[];MB.build();});
await ev(()=>document.querySelector('#tabs [data-t=nics]').click());await sleep(200);
await ev(()=>{document.getElementById('ngSym').click();});await sleep(300);
console.log(lang,'raw template:',await ev(()=>document.getElementById('nGridNote').textContent));
// symmetrize + standard orientation
await ev(()=>{document.querySelector('#tabs [data-t=sym]').click();document.getElementById('bSym').click();});await sleep(400);
await ev(()=>{document.querySelector('#tabs [data-t=nics]').click();});await sleep(300);
console.log(lang,'after symmetrize:',await ev(()=>document.getElementById('nGridNote').textContent));
await ev(()=>document.querySelector('#nics [data-n=grid]').click());await sleep(600);
console.log(lang,'msg:',await ev(()=>document.getElementById('msg').textContent));
console.log(lang,'Bq',await ev(()=>MB.S.mol.atoms.filter(a=>a.el==='Bq').length),'all x>=y>=0',await ev(()=>MB.S.mol.atoms.filter(a=>a.el==='Bq').every(a=>a.p[0]>=-1e-9&&a.p[0]>=a.p[1]-1e-9)));
if(lang==='ja')await p.screenshot({path:'/tmp/sym_grid.png'});
console.log(lang,'missing',await ev(()=>JSON.stringify([...I18N.missing])));
}
console.log('errors',errs);await b.close();})();
