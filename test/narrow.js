const puppeteer=require('puppeteer-core');const fs=require('fs');const sleep=ms=>new Promise(r=>setTimeout(r,ms));
(async()=>{const b=await puppeteer.launch({executablePath:'/usr/bin/google-chrome',headless:'new',args:['--no-sandbox','--use-gl=swiftshader','--enable-webgl','--ignore-gpu-blocklist']});
const p=await b.newPage();await p.evaluateOnNewDocument(()=>{try{localStorage.setItem("kumitate.lang","ja")}catch(e){}});await p.setViewport({width:400,height:820,deviceScaleFactor:2});const errs=[];p.on('pageerror',e=>errs.push(e.message));
await p.goto('file:///home/claude/mb/dist/index.html');await sleep(500);
// load a porphine gjf via paste path
const gjf=await p.evaluate(()=>{const F=MB.C.fragByKey('porphine');const m={atoms:F.atoms.map(a=>({el:a.el,p:a.p.slice()})),bonds:F.bonds.map(b=>({...b}))};return MB.C.writeGjf(m,MB.C.defaultMeta());});
fs.writeFileSync('/tmp/porphine.gjf',gjf);
const inp=await p.$('#file');await inp.uploadFile('/tmp/porphine.gjf');await sleep(800);
await p.click('.tool[data-m=view]');await sleep(300);
await p.screenshot({path:'/tmp/n1.png'});
await p.screenshot({path:'/tmp/n2.png',fullPage:true});
console.log(await p.evaluate(()=>document.getElementById('msg').textContent+' '+document.getElementById('pg').textContent),errs);
await b.close();})();
