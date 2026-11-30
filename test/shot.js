const puppeteer=require('puppeteer-core');
(async()=>{
const b=await puppeteer.launch({executablePath:'/usr/bin/google-chrome',headless:'new',args:['--no-sandbox','--use-gl=swiftshader','--enable-webgl','--ignore-gpu-blocklist']});
const p=await b.newPage();await p.evaluateOnNewDocument(()=>{try{localStorage.setItem("kumitate.lang","ja")}catch(e){}});await p.setViewport({width:1400,height:860});
const errs=[];p.on('pageerror',e=>errs.push(e.message));p.on('console',m=>{if(m.type()==='error')errs.push(m.text())});
await p.goto('file:///home/claude/mb/dist/index.html');await new Promise(r=>setTimeout(r,800));
await p.screenshot({path:'/tmp/s1.png'});
const steps=process.argv.slice(2);
for(const s of steps){ await p.evaluate(s); await new Promise(r=>setTimeout(r,500)); }
await p.screenshot({path:'/tmp/s2.png'});
console.log('errors',JSON.stringify(errs));
console.log(await p.evaluate(()=>document.getElementById('msg').textContent+' | '+document.getElementById('pg').textContent+' | '+document.getElementById('fFormula').textContent));
await b.close();})();
