// Element replacement resets the H of the atom to the chosen geometry; H add/delete for selected atoms only.
const E = require('./_env');
const puppeteer = require('puppeteer-core');
const sleep = ms => new Promise(r => setTimeout(r, ms));
let f = 0; const ok = (c, m) => { console.log((c ? 'OK  ' : 'FAIL') + ' ' + m); if (!c) f++; };
(async () => {
  const b = await puppeteer.launch({ executablePath: E.chrome, headless: 'new', args: ['--no-sandbox', '--use-gl=swiftshader', '--enable-webgl', '--ignore-gpu-blocklist'] });
  const p = await b.newPage();
  await p.evaluateOnNewDocument(() => { try { localStorage.setItem('kumitate.lang', 'ja'); localStorage.setItem('kumitate.tab', 'edit'); } catch (e) {} });
  await p.setViewport({ width: 1280, height: 800 });
  const errs = []; p.on('pageerror', e => errs.push(e.message));
  await p.goto(E.url); await sleep(600);
  const ev = (fn, ...a) => p.evaluate(fn, ...a);
  const info = () => ev(() => ({ f: MB.C.formula(MB.S.mol), pg: MB.C.analyze(MB.S.mol, 0.1).pg, msg: document.getElementById('msg').textContent }));
  const load = k => ev(k => { const C = MB.C, m = C.empty(); C.placeFragment(m, C.fragByKey('benzene'), [0, 0, 0], null);
    if (k === 'toluene') C.attachFragment(m, m.atoms.findIndex(a => a.el === 'H'), C.elementFragment('C', 'tet'));
    MB.S.mol = m; MB.S.sel = []; MB.build(); }, k);
  const elem = (el, g) => ev((el, g) => { document.querySelector('.tool[data-m=elem]').click(); document.querySelector(`#ctx [data-el="${el}"]`).click(); if (g) document.querySelector(`#ctx [data-g="${g}"]`).click(); }, el, g);
  const clickAtom = async i => { await ev(() => document.getElementById('bFit').click()); await sleep(250); const [x, y] = await ev(i => MB.screen(i), i); await p.mouse.click(x, y); await sleep(200); };
  const methylC = () => ev(() => { const m = MB.S.mol, C = MB.C; return m.atoms.findIndex((a, i) => a.el === 'C' && C.nbrs(m, i).filter(j => m.atoms[j].el === 'H').length === 3); });

  // CH3 → Cl (1-coordinate): Cl, not ClH3
  await load('toluene'); await elem('Cl', 'g1'); await clickAtom(await methylC());
  let r = await info(); ok(r.f === 'C6H5Cl', `CH3 → Cl gives ${r.f} (${r.msg})`);
  // CH3 → N (trigonal pyramid): NH2
  await load('toluene'); await elem('N', 'pyr'); await clickAtom(await methylC());
  r = await info(); ok(r.f === 'C6H7N', `CH3 → N(pyr) gives aniline ${r.f}`);
  // CH3 → O (bent sp3): OH
  await load('toluene'); await elem('O', 'bent3'); await clickAtom(await methylC());
  r = await info(); ok(r.f === 'C6H6O', `CH3 → O gives phenol ${r.f}`);
  // ring CH → N: pyridine (valence caps the H count)
  await load('benzene'); await elem('N', 'pyr'); await clickAtom(0);
  r = await info(); ok(r.f === 'C5H5N' && r.pg === 'C2v', `ring CH → N gives pyridine ${r.f} ${r.pg}`);
  // same element: geometry change still applies, unchanged case just tells
  await elem('N', 'pyr'); await clickAtom(await ev(() => MB.S.mol.atoms.findIndex(a => a.el === 'N')));
  r = await info(); ok(r.f === 'C5H5N' && /すでに/.test(r.msg), `same element and H: no change (${r.msg})`);
  await load('toluene'); await elem('C', 'trig'); await clickAtom(await methylC());
  r = await info(); ok(r.f === 'C7H7', `C tet → C trig on the methyl: ${r.f}`);
  await p.keyboard.down('Control'); await p.keyboard.press('z'); await p.keyboard.up('Control'); await sleep(150);
  ok((await info()).f === 'C7H8', 'undo restores toluene');

  // H add / delete only for selected atoms
  await load('benzene');
  await ev(() => { document.getElementById('bDelH').click(); }); await sleep(100);
  ok((await info()).f === 'C6', 'H 削除 without selection removes all H');
  await ev(() => { document.querySelector('.tool[data-m=view]').click(); MB.S.sel = [0, 1]; MB.build(); }); await sleep(100);
  await ev(() => document.getElementById('bAddH').click()); await sleep(100);
  r = await info(); ok(r.f === 'C6H2' && /選択した原子/.test(r.msg), `H 付加 with 2 atoms selected: ${r.f} (${r.msg})`);
  await ev(() => { MB.S.sel = []; MB.build(); document.getElementById('bAddH').click(); }); await sleep(100);
  ok((await info()).f === 'C6H6', 'H 付加 without selection fills all');
  await ev(() => { MB.S.sel = [2]; MB.build(); document.getElementById('bDelH').click(); }); await sleep(100);
  r = await info(); ok(r.f === 'C6H5', `H 削除 with one C selected removes its H: ${r.f}`);
  // 結合を再認識: bond orders are reassigned from the structure
  await load('toluene'); await ev(() => { MB.S.mol.bonds.forEach(b => { b.o = 1; }); MB.build(); document.getElementById('bPerc').click(); }); await sleep(150);
  r = await ev(() => ({ ar: MB.S.mol.bonds.filter(b => b.o === 1.5).length, msg: document.getElementById('msg').textContent }));
  ok(r.ar === 6 && /結合次数/.test(r.msg), `rebuild bonds: toluene ring aromatic again (${r.ar} bonds; ${r.msg})`);
  await load('toluene'); await ev(() => { const m = MB.S.mol, C = MB.C; const me = m.atoms.findIndex((a, i) => a.el === 'C' && C.nbrs(m, i).filter(j => m.atoms[j].el === 'H').length === 3);
    MB.S.mol = m; C.deleteAtoms(m, [C.nbrs(m, me).find(j => m.atoms[j].el === 'H')]); document.querySelector('.tool[data-m=view]').click(); MB.build(); document.getElementById('bPerc').click(); }); await sleep(150);
  r = await ev(() => ({ sel: MB.S.sel.map(i => MB.S.mol.atoms[i].el).join(), msg: document.getElementById('msg').textContent }));
  ok(r.sel === 'C' && /1 個/.test(r.msg), `benzyl radical: the unsatisfied C is reported and selected (${r.msg})`);
  // forced hybridisation / number of H on the selected atoms
  const forceH = async (hy, hn) => { await ev(() => document.getElementById('bAddHMore').click()); await sleep(100);
    await ev((hy, hn) => { document.querySelector(`#hHyb [data-hy="${hy}"]`).click(); document.querySelector(`#hNum [data-hn="${hn}"]`).click(); document.getElementById('hApply').click(); }, hy, hn); await sleep(150); };
  await load('toluene'); await ev(() => { document.querySelector('.tool[data-m=view]').click(); const m = MB.S.mol, C = MB.C; MB.S.sel = [m.atoms.findIndex((a, i) => a.el === 'C' && C.nbrs(m, i).filter(j => m.atoms[j].el === 'H').length === 3)]; MB.build(); });
  await ev(() => document.getElementById('bAddHMore').click()); await sleep(100);
  ok(await ev(() => !document.getElementById('hPop').hidden), 'H popover opens');
  await p.screenshot({ path: E.tmp('hpop.png') });
  await ev(() => document.getElementById('bAddHMore').click()); await sleep(50);
  await forceH('sp2', '');
  r = await info(); let hh = await ev(() => { const m = MB.S.mol, k = MB.S.sel[0], h = MB.C.nbrs(m, k).filter(j => m.atoms[j].el === 'H'); return [h.length, MB.C.angle(m, h[0], k, h[1])]; });
  ok(r.f === 'C7H7' && hh[0] === 2 && Math.abs(hh[1] - 120) < 1, `methyl → sp2: ${r.f}, H–C–H ${hh[1].toFixed(1)}° (${r.msg})`);
  await forceH('sp3', '1');
  r = await info(); ok(r.f === 'C7H6', `sp3 with 1 H: ${r.f}`);
  await forceH('', '');
  r = await info(); ok(r.f === 'C7H8', `auto: back to CH3 ${r.f}`);
  await ev(() => { MB.S.sel = []; MB.build(); }); await forceH('', '');
  ok(/選んでください/.test((await info()).msg), 'no selection: asks to select');
  // bond-order modes
  await load('toluene'); await ev(() => { MB.S.mol.bonds.forEach(b => { b.o = 1; }); MB.build(); });
  await ev(() => { document.getElementById('bPercMore').click(); }); await sleep(100);
  await p.screenshot({ path: E.tmp('ppop.png') });
  await ev(() => document.querySelector('#pPop [data-pm=keep]').click()); await sleep(100);
  ok(await ev(() => MB.S.mol.bonds.every(b => b.o === 1) && document.getElementById('pPop').hidden), '"bonds only" keeps the orders, menu closes');
  await ev(() => { document.getElementById('bPercMore').click(); document.querySelector('#pPop [data-pm=h]').click(); }); await sleep(100);
  ok(await ev(() => MB.S.mol.bonds.filter(b => b.o === 1.5).length === 6), '"from the H count" makes the ring aromatic');
  ok(errs.length === 0, 'no page errors ' + JSON.stringify(errs));
  console.log(f ? f + ' FAILED' : 'ALL PASSED');
  await b.close();
})();
