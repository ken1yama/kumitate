const giz=p=>p.evaluate(()=>[...document.querySelectorAll('#gizmo line')].map((l,i)=>{const t=l.nextSibling.textContent;return t+':'+Math.round(+l.getAttribute('x2'))+','+Math.round(+l.getAttribute('y2'))}).sort().join(' '));
const puppeteer=require('puppeteer-core');const sleep=ms=>new Promise(r=>setTimeout(r,ms));
(async()=>{const b=await puppeteer.launch({executablePath:'/usr/bin/google-chrome',headless:'new',args:['--no-sandbox','--use-gl=swiftshader']});
const errs=[];const p=await b.newPage();await p.evaluateOnNewDocument(()=>{try{localStorage.setItem("kumitate.lang","ja")}catch(e){}});await p.setViewport({width:1280,height:800});p.on('pageerror',e=>errs.push(e.message));
const ev=(f,...a)=>p.evaluate(f,...a);
await p.goto('file:///home/claude/mb/dist/index.html');await sleep(600);
await ev(()=>{const C=MB.C,m=C.empty();C.placeFragment(m,C.fragByKey('porphine'),[0,0,0],null);MB.S.mol=m;MB.S.sel=[];MB.build();});
await ev(()=>MB.setMode('view'));const P0=await ev(()=>JSON.stringify(MB.S.mol.atoms.map(a=>a.p)));
// screen direction of +X axis etc. via MB.screen of atoms: use world-projected axis endpoints
const dir0=()=>ev(()=>{const s=MB.screen;const P=MB.S.mol.atoms;// find extreme atoms along x,y,z
 const ext=k=>{let bi=0;P.forEach((a,i)=>{if(a.p[k]>P[bi].p[k])bi=i});return bi};const c=P.findIndex(a=>a.el==='Zn');const o=s(c);
 return [0,1,2].map(k=>{const q=s(ext(k));return [Math.round(q[0]-o[0]),Math.round(q[1]-o[1])]})});
await p.click('#bView');await sleep(150);console.log('popover open',await ev(()=>!document.getElementById('vpop').hidden));
await p.screenshot({path:'/tmp/v_pop.png'});
await p.click('#vpop [data-va="+x"]');await sleep(400);console.log('+x view: screen vec of x,y,z extremes',await giz(p),await ev(()=>document.getElementById('msg').textContent));
await p.click('#vpop [data-va="+z"]');await sleep(400);console.log('+z view',await giz(p));
await p.click('#vpop [data-vr="r"]');await sleep(400);console.log('+z then right 90',await giz(p));
await p.mouse.click(300,700);await sleep(100);console.log('popover closed by outside click',await ev(()=>document.getElementById('vpop').hidden));
await p.keyboard.press('z');await sleep(400);await p.keyboard.press('ArrowUp');await p.keyboard.press('ArrowUp');await sleep(500);console.log('z, up, up (=-z view, y down)',await giz(p));
await p.keyboard.down('Shift');await p.keyboard.press('ArrowRight');await p.keyboard.up('Shift');await sleep(400);console.log('shift-right (cw)',await giz(p));
await p.keyboard.down('Shift');await p.keyboard.press('Y');await p.keyboard.up('Shift');await sleep(400);console.log('Shift+Y msg',await ev(()=>document.getElementById('msg').textContent));
console.log('coords unchanged',P0===await ev(()=>JSON.stringify(MB.S.mol.atoms.map(a=>a.p))),'undo disabled',await ev(()=>document.getElementById('bUndo').disabled));
// invert selection
await ev(()=>{MB.setMode('view');MB.S.sel=[0,1,2];MB.build();MB.renderCtx();});
await p.click('#ctx [data-act=inv]');await sleep(100);console.log('inv',await ev(()=>[MB.S.sel.length,MB.S.mol.atoms.length,MB.S.sel.includes(0)]));
await p.keyboard.down('Control');await p.keyboard.press('i');await p.keyboard.up('Control');await sleep(100);console.log('ctrl+i back',await ev(()=>MB.S.sel.join()));
await p.screenshot({path:'/tmp/v_sel.png'});
console.log('errors',errs);await b.close();})();
