// Ring fusion on a shared edge (fragment tool → "辺で縮環").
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
  const info = () => ev(() => ({ f: MB.C.formula(MB.S.mol), pg: MB.C.analyze(MB.S.mol, 0.1).pg, rings: MB.C.rings(MB.S.mol).map(r => r.length).sort().join(), msg: document.getElementById('msg').textContent }));
  const frag = async k => { await ev(k => { document.querySelector('.tool[data-m=frag]').click(); document.querySelector(`.frags button[data-f=${k}]`).click(); }, k); await sleep(100); };
  const fuseMode = async on => { await ev(on => document.querySelector(`#fuseSeg [data-fz="${on ? 1 : 0}"]`).click(), on); await sleep(100); };
  // click the midpoint of a fusable bond; pick(): index among fusable bonds, or a function choosing the bond
  const clickBond = async (pick = 0) => {
    const [x, y] = await ev(pk => {
      const m = MB.S.mol, C = MB.C, B = m.bonds.filter(b => C.fusableEdge(m, b.a, b.b));
      const b = typeof pk === 'number' ? B[pk] : (fn => B.find(b => fn(b, m, C)))(new Function('b', 'm', 'C', 'return ' + pk));
      const A = MB.screen(b.a), Q = MB.screen(b.b); return [(A[0] + Q[0]) / 2, (A[1] + Q[1]) / 2];
    }, pick);
    await p.mouse.click(x, y); await sleep(1200);
  };

  // benzene → naphthalene → anthracene
  await ev(() => document.getElementById('bNew').click()); await sleep(100);
  await frag('benzene'); await p.mouse.click(500, 400); await sleep(300);
  await fuseMode(true);
  ok(await ev(() => document.querySelectorAll('.site .es').length === 6 && document.querySelectorAll('.site .es.on').length === 1), 'six selectable edges, one chosen');
  await clickBond(0);
  let r = await info(); ok(r.f === 'C10H8' && r.pg === 'D2h' && r.rings === '6,6', `naphthalene: ${r.f} ${r.pg} (${r.msg})`);
  await clickBond('[b.a,b.b].every(x=>C.nbrs(m,x).filter(k=>m.atoms[k].el!=="H").every(k=>C.nbrs(m,k).some(q=>m.atoms[q].el==="H")))');
  r = await info(); ok(r.f === 'C14H10' && r.pg === 'D2h', `anthracene: ${r.f} ${r.pg}`);
  await p.screenshot({ path: E.tmp('fuse_anthracene.png') });
  await p.keyboard.down('Control'); await p.keyboard.press('z'); await p.keyboard.up('Control'); await sleep(200);
  r = await info(); ok(r.f === 'C10H8', 'undo goes back to naphthalene');

  // benzene + thiophene: default edge gives benzo[b]thiophene; the other C–C edge benzo[c]thiophene
  await ev(() => document.getElementById('bNew').click()); await sleep(100);
  await fuseMode(false); await frag('benzene'); await p.mouse.click(500, 400); await sleep(300);
  await frag('thiophene'); await fuseMode(true);
  await clickBond(0);
  r = await info(); ok(r.f === 'C8H6S' && r.pg === 'Cs', `benzo[b]thiophene: ${r.f} ${r.pg}`);
  const S1 = await ev(() => { const m = MB.S.mol, s = m.atoms.findIndex(a => a.el === 'S'); return MB.C.nbrs(m, s).map(k => MB.C.nbrs(m, k).filter(q => m.atoms[q].el === 'H').length).sort().join(); });
  ok(S1 === '0,1', 'S bonded to a ring-fusion C and a CH');
  ok(await ev(() => !document.getElementById('bFuseFlip').disabled), '"change orientation" enabled');
  await ev(() => document.getElementById('bFuseFlip').click()); await sleep(500);
  r = await info(); ok(r.f === 'C8H6S' && r.pg === 'Cs', `flipped: ${r.f} ${r.pg} (${r.msg})`);
  await ev(() => { document.getElementById('bNew').click(); }); await sleep(100);
  await fuseMode(false); await frag('benzene'); await p.mouse.click(500, 400); await sleep(300);
  await frag('thiophene'); await fuseMode(true);
  await ev(() => { const F = MB.C.fragByKey('thiophene'); const e = MB.C.fusableEdges(F).find(([a, b]) => MB.C.nbrs(F, a).every(k => F.atoms[k].el !== 'S') && MB.C.nbrs(F, b).every(k => F.atoms[k].el !== 'S')); document.querySelector(`.site .es[data-e="${e.join(',')}"]`).dispatchEvent(new MouseEvent('click', { bubbles: true })); });
  await sleep(100);
  await clickBond(0);
  r = await info(); ok(r.f === 'C8H6S' && r.pg === 'C2v', `benzo[c]thiophene: ${r.f} ${r.pg}`);

  // tetralin and trans-decalin (sp3 ring: H counts, orientation switch)
  await ev(() => document.getElementById('bNew').click()); await sleep(100);
  await fuseMode(false); await frag('benzene'); await p.mouse.click(500, 400); await sleep(300);
  await frag('cyclohexane'); await fuseMode(true); await clickBond(0);
  r = await info(); ok(r.f === 'C10H12' && r.rings === '6,6', `tetralin: ${r.f} ${r.pg}`);
  await ev(() => document.getElementById('bNew').click()); await sleep(100);
  await fuseMode(false); await frag('cyclohexane'); await p.mouse.click(500, 400); await sleep(300);
  await fuseMode(true); await clickBond(0);
  const hh = () => ev(() => { const m = MB.S.mol, C = MB.C; const sh = m.atoms.map((a, i) => i).filter(i => m.atoms[i].el === 'C' && C.nbrs(m, i).filter(k => m.atoms[k].el === 'C').length === 3);
    const H = sh.map(i => C.nbrs(m, i).find(k => m.atoms[k].el === 'H')); return Math.abs(C.dihedral(m, H[0], sh[0], sh[1], H[1])); });
  r = await info(); let d = await hh(); ok(r.f === 'C10H18' && d > 150, `decalin first = trans (H–C–C–H ${d.toFixed(0)}°)`);
  await ev(() => document.getElementById('bFuseFlip').click()); await sleep(800);
  r = await info(); ok(r.f === 'C10H18' && /2 番目/.test(r.msg), `change orientation: ${r.msg}`);

  // Zn porphyrin β–β edge + benzene (benzoporphyrin)
  await ev(() => document.getElementById('bNew').click()); await sleep(100);
  await fuseMode(false); await frag('porphine'); await p.mouse.click(500, 400); await sleep(400);
  await frag('benzene'); await fuseMode(true); await clickBond(0);
  r = await info(); ok(r.f === 'C24H16N4Zn' && r.pg === 'C2v', `benzoporphyrin: ${r.f} ${r.pg}`);
  await p.screenshot({ path: E.tmp('fuse_bzp.png') });

  // clicking an atom gives a hint, not an error
  await ev(() => document.getElementById('bNew').click()); await sleep(100);
  ok(errs.length === 0, 'no page errors ' + JSON.stringify(errs));
  console.log(f ? f + ' FAILED' : 'ALL PASSED');
  await b.close();
})();
