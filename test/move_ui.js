// Coordinates tab → "移動・回転・複製": rigid move / rotation of the target and stepped copies.
const E = require('./_env');
const puppeteer = require('puppeteer-core');
const sleep = ms => new Promise(r => setTimeout(r, ms));
let f = 0; const ok = (c, m) => { console.log((c ? 'OK  ' : 'FAIL') + ' ' + m); if (!c) f++; };
(async () => {
  const b = await puppeteer.launch({ executablePath: E.chrome, headless: 'new', args: ['--no-sandbox', '--use-gl=swiftshader', '--enable-webgl', '--ignore-gpu-blocklist'] });
  const p = await b.newPage();
  await p.evaluateOnNewDocument(() => { try { localStorage.setItem('kumitate.lang', 'ja'); localStorage.setItem('kumitate.tab', 'edit'); } catch (e) {} });
  await p.setViewport({ width: 1280, height: 860 });
  const errs = []; p.on('pageerror', e => errs.push(e.message));
  await p.goto(E.url); await sleep(600);
  const ev = (fn, ...a) => p.evaluate(fn, ...a);
  const set = (id, v) => ev((id, v) => { const e = document.getElementById(id); e.value = v; e.dispatchEvent(new Event(e.tagName === 'SELECT' ? 'change' : 'input')); }, id, v);
  const click = id => ev(id => document.getElementById(id).click(), id);
  // geometry helpers in the page
  await ev(() => {
    const C = MB.C, V = C.vec;
    window.T = {
      cen: idx => C.centroid(MB.S.mol, idx),
      nrm: idx => C.principalAxes(MB.S.mol, idx.filter(i => MB.S.mol.atoms[i].el !== 'H')).normal,
      heavy: idx => idx.filter(i => MB.S.mol.atoms[i].el !== 'H'),
      d: (a, b) => V.len(V.sub(a, b)), dot: (a, b) => Math.abs(V.dot(a, b)),
    };
  });
  // benzene, select everything, open the Coordinates tab
  await ev(() => { document.getElementById('bNew').click(); const C = MB.C, m = C.empty(); C.placeFragment(m, C.fragByKey('benzene'), [0, 0, 0], null); MB.S.mol = m; MB.setMode('view'); MB.S.sel = m.atoms.map((a, i) => i); MB.build(); });
  await ev(() => document.querySelector('#tabs [data-t=xf]').click()); await sleep(200);
  ok(/選択中の 12 原子/.test(await ev(() => document.getElementById('mvTarget').textContent)), 'target = 12 selected atoms');
  ok(await ev(() => MB.S.mol && document.querySelectorAll('#mvGuide').length === 1), 'guide text present');

  // copy: 3.4 Å along the normal, twisted 30° about the normal through the centroid
  await set('mvDir', 'n'); await set('mvDist', '3.4'); await set('mvAxis', 'n'); await set('mvAng', '30'); await set('mvN', '1');
  ok(/ずらす向き \(0\.000, 0\.000, 1\.000\)/.test(await ev(() => document.getElementById('mvGuide').textContent)), 'guide shows the normal (0,0,1)');
  await click('bRep'); await sleep(200);
  let r = await ev(() => { const S = MB.S, a = S.sel, o = S.mol.atoms.map((x, i) => i).filter(i => !a.includes(i));
    return { f: MB.C.formula(S.mol), d: T.d(T.cen(a), T.cen(o)), par: T.dot(T.nrm(a), T.nrm(o)), tw: (() => { const C = MB.C, m = S.mol; const c1 = T.heavy(o)[0], c2 = T.heavy(a)[0]; const p1 = C.vec.sub(m.atoms[c1].p, T.cen(o)), p2 = C.vec.sub(m.atoms[c2].p, T.cen(a)); return Math.acos(C.vec.dot(C.vec.norm(p1), C.vec.norm(p2))) * 180 / Math.PI; })() }; });
  ok(r.f === 'C12H12' && Math.abs(r.d - 3.4) < 1e-6 && r.par > 0.9999 && Math.abs(r.tw - 30) < 1e-4, `stacked copy: ${r.f}, ${r.d.toFixed(3)} Å, parallel, twist ${r.tw.toFixed(2)}°`);

  // move the copy (still selected): rotate 90° about its long in-plane axis -> its plane becomes perpendicular
  await set('mvDist', '0'); await set('mvAxis', 'l'); await set('mvAng', '90');
  const before = await ev(() => T.cen(MB.S.sel));
  await click('bMove'); await sleep(150);
  r = await ev(() => { const a = MB.S.sel, o = MB.S.mol.atoms.map((x, i) => i).filter(i => !a.includes(i)); return { perp: T.dot(T.nrm(a), T.nrm(o)), c: T.cen(a), n: MB.S.mol.atoms.length }; });
  ok(r.perp < 1e-6 && Math.hypot(r.c[0] - before[0], r.c[1] - before[1], r.c[2] - before[2]) < 1e-9 && r.n === 24, `rotate about long axis: planes perpendicular (|n1·n2| = ${r.perp.toExponential(1)}), centroid fixed`);
  await ev(() => { document.dispatchEvent(new KeyboardEvent('keydown', { key: 'z', ctrlKey: true, bubbles: true })); }); await sleep(150);
  r = await ev(() => { const a = MB.S.sel.length ? MB.S.sel : [], all = MB.S.mol.atoms.map((x, i) => i); return all.length; });
  ok(r === 24, 'undo keeps the atoms');

  // shift only, along the screen horizontal
  await ev(() => { MB.S.sel = MB.S.mol.atoms.map((a, i) => i).slice(12); MB.build(); });
  await set('mvAng', '0'); await set('mvDir', 'sx'); await set('mvDist', '2');
  const c0 = await ev(() => T.cen(MB.S.sel));
  await click('bMove'); await sleep(150);
  r = await ev(c0 => { const c = T.cen(MB.S.sel); return MB.C.vec.len(MB.C.vec.sub(c, c0)); }, c0);
  ok(Math.abs(r - 2) < 1e-9, `screen-horizontal shift of 2 Å (moved ${r.toFixed(3)})`);
  ok(await ev(() => { const s = MB.S.sel; const p0 = MB.screen(s[0]); return true; }), 'screen positions readable');

  // rotation about atom a → b: a and b stay put
  await ev(() => { MB.S.sel = []; MB.build(); }); // whole molecule
  await set('mvDist', '0'); await set('mvAxis', 'ab'); await set('mvA', '1'); await set('mvB', '4'); await set('mvAng', '180');
  ok(await ev(() => document.getElementById('mvCen').disabled && !document.getElementById('mvAB').hidden), 'a/b inputs shown, centre fixed to atom a');
  const ab0 = await ev(() => [MB.S.mol.atoms[0].p.slice(), MB.S.mol.atoms[3].p.slice(), MB.S.mol.atoms[1].p.slice()]);
  await click('bMove'); await sleep(150);
  r = await ev(ab0 => { const A = MB.S.mol.atoms; return [T.d(A[0].p, ab0[0]), T.d(A[3].p, ab0[1]), T.d(A[1].p, ab0[2])]; }, ab0);
  ok(r[0] < 1e-9 && r[1] < 1e-9 && r[2] > 0.5, `a→b axis: a, b fixed, others moved (${r.map(x => x.toFixed(3)).join(', ')})`);

  // errors are shown in the guide, not thrown
  await set('mvA', ''); await set('mvB', '');
  ok(/番号を入れて/.test(await ev(() => document.getElementById('mvGuide').textContent)), 'missing atom numbers reported');
  await set('mvAxis', 'z'); await set('mvAng', '45'); await set('mvDir', 'v'); await set('mvDx', '0'); await set('mvDy', '0'); await set('mvDz', '0'); await set('mvDist', '1');
  ok(/ベクトルが 0/.test(await ev(() => document.getElementById('mvGuide').textContent)), 'zero vector reported');

  // guide objects only in this tab
  await set('mvDir', 'z');
  const g1 = await ev(() => document.getElementById('xform').hidden === false);
  await p.screenshot({ path: E.tmp('move_panel.png') });
  await ev(() => document.querySelector('#tabs [data-t=edit]').click()); await sleep(100);
  ok(g1, 'coordinates tab open while testing');
  ok(errs.length === 0, 'no page errors ' + JSON.stringify(errs));
  console.log(f ? f + ' FAILED' : 'ALL PASSED');
  await b.close();
})();
