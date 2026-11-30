const puppeteer=require('puppeteer-core');const sleep=ms=>new Promise(r=>setTimeout(r,ms));
(async()=>{const b=await puppeteer.launch({executablePath:'/usr/bin/google-chrome',headless:'new',args:['--no-sandbox','--use-gl=swiftshader','--lang=en-US']});
const errs=[];const p=await b.newPage();await p.setViewport({width:1280,height:800});p.on('pageerror',e=>errs.push(e.message));p.on('console',m=>{if(m.type()==='error')errs.push(m.text().slice(0,200))});
const ev=(f,...a)=>p.evaluate(f,...a);
await p.evaluateOnNewDocument(()=>{try{localStorage.setItem('kumitate.lang','en')}catch(e){}});
await p.goto('file:///home/claude/mb/dist/index.html');await sleep(700);
console.log('lang',await ev(()=>I18N.lang),'title',await ev(()=>document.title));
await p.screenshot({path:'/tmp/en_main.png'});
// exercise
for(const m of ['view','elem','frag','bond','angle','dihed','del']){await ev(m=>MB.setMode(m),m);await sleep(120);}
await ev(()=>{MB.setMode('frag');});await sleep(100);
await ev(()=>{MB.setMode('bond');MB.S.sel=[0,1];MB.build();MB.renderCtx();});await sleep(100);
await ev(()=>{MB.setMode('angle');MB.S.sel=[0,1,2];MB.build();MB.renderCtx();});await sleep(100);
await ev(()=>{MB.setMode('view');MB.S.sel=[0,1];MB.build();MB.renderCtx();});await sleep(100);
await ev(()=>{MB.S.sel=[0,1,2,3,4,5];MB.build();MB.renderCtx();});await sleep(100);
for(const t of ['sym','xf','nics','frz','gau','edit']){await p.click(`#tabs [data-t=${t}]`);await sleep(150);await p.screenshot({path:`/tmp/en_${t}.png`});}
for(const d of ['helpDlg','saveDlg','shotDlg','repDlg','skDlg','cifDlg']){await ev(d=>document.getElementById(d).classList.add('open'),d);await sleep(100);await ev(d=>document.getElementById(d).classList.remove('open'),d);}
await ev(()=>document.getElementById('bView').click());await sleep(100);await ev(()=>document.getElementById('bView').click());
await ev(()=>document.getElementById('bSym').click());await sleep(300);
await ev(()=>document.getElementById('bClean').click());await sleep(1500);
console.log('msg',await ev(()=>document.getElementById('msg').textContent));
console.log('missing',await ev(()=>JSON.stringify([...I18N.missing])));
// any visible japanese left
console.log('JA left:',await ev(()=>{const JA=/[ぁ-んァ-ヶ一-龠]/;const out=[];const tw=document.createTreeWalker(document.body,NodeFilter.SHOW_TEXT);for(let n=tw.nextNode();n;n=tw.nextNode()){if(JA.test(n.nodeValue)&&!n.parentElement.closest('script,style,[data-noi18n]'))out.push(n.nodeValue.trim().slice(0,60));}document.querySelectorAll('[title],[aria-label],[placeholder]').forEach(e=>['title','aria-label','placeholder'].forEach(a=>{const v=e.getAttribute(a);if(v&&JA.test(v)&&!e.closest('[data-noi18n]'))out.push(a+':'+v.slice(0,60))}));return out}));
// toggle back to ja
await ev(()=>document.getElementById('bLang').click());await sleep(300);
console.log('after ja: header',await ev(()=>document.getElementById('bNew').textContent),'tab',await ev(()=>document.querySelector('#tabs [data-t=sym]').textContent),'lang btn',await ev(()=>document.getElementById('bLang').textContent),'rail',await ev(()=>document.getElementById('rail').textContent.slice(0,30)));
await ev(()=>document.getElementById('bLang').click());await sleep(300);
console.log('en again: header',await ev(()=>document.getElementById('bNew').textContent),'rail',await ev(()=>document.getElementById('rail').textContent.slice(0,40)));
console.log('errors',errs);await b.close();})();
