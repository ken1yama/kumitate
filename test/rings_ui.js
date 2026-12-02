// Ring templates added in v0.1.1: cyclooctatetraene (D2d tub) and Zn phthalocyanine (D4h, axial H placeholders).
const E = require('./_env');
const puppeteer = require('puppeteer-core');
const sleep = ms => new Promise(r => setTimeout(r, ms));
let f = 0; const ok = (c, m) => { console.log((c ? 'OK  ' : 'FAIL') + ' ' + m); if (!c) f++; };
(async () => {
  const b = await puppeteer.launch({ executablePath: E.chrome, headless: 'new', args: ['--no-sandbox', '--use-gl=swiftshader', '--enable-webgl', '--ignore-gpu-blocklist'] });
  const p = await b.newPage();
  await p.evaluateOnNewDocument(() => { try { localStorage.setItem('kumitate.lang', 'ja'); } catch (e) {} });
  await p.setViewport({ width: 1280, height: 800 });
  const errs = []; p.on('pageerror', e => errs.push(e.message));
  await p.goto(E.url); await sleep(600);
  const ev = (fn, ...a) => p.evaluate(fn, ...a);
  const info = () => ev(() => ({ f: MB.C.formula(MB.S.mol), pg: MB.C.analyze(MB.S.mol, 0.1).pg }));
  const clickAtom = async i => { const [x, y] = await ev(i => MB.screen(i), i); await p.mouse.click(x, y); await sleep(200); };
  const pick = async k => { await ev(k => { document.querySelector('.tool[data-m=frag]').click(); }, k); await sleep(100);
    await ev(k => document.querySelector(`.frags button[data-f=${k}]`).click(), k); await sleep(150); };
  const labels = await ev(() => { document.querySelector('.tool[data-m=frag]').click(); return [...document.querySelectorAll('.frags button')].map(x => x.dataset.f); });
  ok(labels.includes('cot') && labels.includes('zn_pc'), 'buttons for cot and zn_pc');

  // place COT in empty space
  await ev(() => document.getElementById('bNew').click()); await sleep(200);
  await pick('cot'); await p.mouse.click(500, 400); await sleep(300);
  let r = await info(); ok(r.f === 'C8H8' && r.pg === 'D2d', `COT placed: ${r.f} ${r.pg}`);
  ok((await ev(() => MB.C.rings(MB.S.mol).map(x => x.length).join())) === '8', 'COT ring found for NICS');
  await p.screenshot({ path: E.tmp('rings_cot.png') });

  // Zn phthalocyanine: place, then phenyl on the default beta site and pyridine on an axial H
  await ev(() => document.getElementById('bNew').click()); await sleep(200);
  await pick('zn_pc'); await p.screenshot({ path: E.tmp('rings_panel.png') });
  await p.mouse.click(500, 400); await sleep(300);
  await sleep(500);   // the view zooms out by itself when the template sticks out
  ok(await ev(() => { const r = document.querySelector('canvas').getBoundingClientRect(); return MB.S.mol.atoms.every((a, i) => { const [x, y] = MB.screen(i); return x >= r.left && x <= r.right && y >= r.top && y <= r.bottom; }); }), 'whole ZnPc visible after placing');
  r = await info(); ok(r.f === 'C32H18N8Zn' && r.pg === 'D4h', `ZnPc placed: ${r.f} ${r.pg}`);
  const R = await ev(() => MB.C.rings(MB.S.mol).map(x => x.length).sort().join());
  ok(R === '5,5,5,5,6,6,6,6', 'ZnPc rings ' + R);
  const site = await ev(() => { const m = MB.S.mol, C = MB.C;
    return m.atoms.findIndex((a, i) => a.el === 'H' && C.nbrs(m, i).length === 1 && m.atoms[C.nbrs(m, i)[0]].el === 'C' &&
      C.nbrs(m, C.nbrs(m, i)[0]).filter(j => m.atoms[j].el === 'C').every(j => C.nbrs(m, j).some(k => m.atoms[k].el === 'H'))); });
  await pick('benzene'); await clickAtom(site);
  r = await info(); ok(r.f === 'C38H22N8Zn', `phenyl on beta H: ${r.f}`);
  await sleep(400);
  ok(await ev(() => { const r = document.querySelector('canvas').getBoundingClientRect(); return MB.S.mol.atoms.every((a, i) => { const [x, y] = MB.screen(i); return x >= r.left && x <= r.right && y >= r.top && y <= r.bottom; }); }), 'whole molecule visible after attaching phenyl');
  const ax = await ev(() => MB.S.mol.atoms.findIndex((a, i) => a.el === 'H' && MB.C.nbrs(MB.S.mol, i).some(j => MB.S.mol.atoms[j].el === 'Zn')));
  await pick('lpy'); await clickAtom(ax);
  r = await info(); ok(r.f === 'C43H26N9Zn', `pyridine on axial H: ${r.f}`);
  await p.screenshot({ path: E.tmp('rings_pc.png') });
  ok(errs.length === 0, 'no page errors ' + JSON.stringify(errs));
  console.log(f ? f + ' FAILED' : 'ALL PASSED');
  await b.close();
})();
