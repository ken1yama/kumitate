// Save dialog (Gaussian settings, connectivity checkbox, xyz/mol comment) and the help dialog (related tools, version).
const E = require('./_env');
const puppeteer = require('puppeteer-core'); const fs = require('fs');
const sleep = ms => new Promise(r => setTimeout(r, ms));
let f = 0; const ok = (c, m) => { console.log((c ? 'OK  ' : 'FAIL') + ' ' + m); if (!c) f++; };
const { version } = require('../package.json');
(async () => {
  const b = await puppeteer.launch({ executablePath: E.chrome, headless: 'new', args: ['--no-sandbox', '--use-gl=swiftshader'] });
  const errs = [];
  for (const lang of ['ja', 'en']) {
    const p = await b.newPage();
    await p.evaluateOnNewDocument(l => { try { localStorage.setItem('kumitate.lang', l); } catch (e) {} }, lang);
    await p.setViewport({ width: 1280, height: 800 }); p.on('pageerror', e => errs.push(e.message));
    const ev = (fn, ...a) => p.evaluate(fn, ...a);
    await p.goto(E.url); await sleep(600);
    const out = () => ev(() => document.getElementById('outText').value);
    await ev(() => document.getElementById('bSave').click()); await sleep(200);
    let o = await out();
    ok(/^#p opt b3lyp\/6-31g\(d\)$/m.test(o), `${lang}: default route #p opt b3lyp/6-31g(d)`);
    ok(!/connectivity/i.test(o) && !(await ev(() => document.getElementById('sConn').checked)), `${lang}: connectivity off by default`);
    await ev(() => document.getElementById('sConn').click()); await sleep(100);
    ok(/geom=connectivity/.test(await ev(() => document.getElementById('sRoute').value)), `${lang}: checkbox adds geom=connectivity`);
    await ev(() => document.getElementById('sConn').click()); await sleep(100);
    ok(!/connectivity/.test(await ev(() => document.getElementById('sRoute').value)), `${lang}: checkbox removes it again`);
    await ev(() => { const t = document.getElementById('sTitle'); t.value = 'my title'; t.dispatchEvent(new Event('input'));
      const l = document.getElementById('sLink'); l.value = '%chk=a.chk\n%mem=4GB'; l.dispatchEvent(new Event('input')); });
    o = await out(); ok(/^%chk=a\.chk\n%mem=4GB\n#p/.test(o) && /\nmy title\n/.test(o), `${lang}: Link 0 and title written`);
    await ev(() => document.querySelector('#fmtSeg [data-f=xyz]').click()); await sleep(100);
    ok(await ev(() => document.getElementById('saveG').hidden), `${lang}: Gaussian fields hidden for .xyz`);
    await ev(() => { const t = document.getElementById('sNote'); t.value = 'butane conformer A'; t.dispatchEvent(new Event('input')); });
    ok((await out()).split('\n')[1] === 'butane conformer A', `${lang}: xyz comment line`);
    await ev(() => document.getElementById('bClose') && document.getElementById('bClose').click());
    await p.keyboard.press('Escape'); await sleep(100);
    // help dialog: related tools and version
    await p.keyboard.press('?'); await sleep(300);
    const rel = await ev(() => [...document.querySelectorAll('#helpDlg .rel li b')].map(x => x.textContent));
    ok(rel.length === 3 && !rel.some(x => /CIF/.test(x)), `${lang}: related tools ${JSON.stringify(rel)}`);
    const ver = await ev(() => document.getElementById('verLine').textContent);
    ok(ver.includes('v' + version) && /MIT/.test(ver), `${lang}: version line "${ver}"`);
    ok((await ev(() => document.querySelector('header h1').title)) === 'Kumitate v' + version, `${lang}: version in title tooltip`);
    ok((await ev(() => JSON.stringify([...I18N.missing]))) === '[]', `${lang}: no missing translations`);
    await p.close();
  }
  // loading an .xyz keeps its comment line
  const p = await b.newPage(); await p.evaluateOnNewDocument(() => { try { localStorage.setItem('kumitate.lang', 'ja'); } catch (e) {} });
  p.on('pageerror', e => errs.push(e.message)); await p.goto(E.url); await sleep(500);
  fs.writeFileSync(E.tmp('w.xyz'), '3\nwater from somewhere\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n');
  await (await p.$('#file')).uploadFile(E.tmp('w.xyz')); await sleep(600);
  ok((await p.evaluate(() => MB.S.note)) === 'water from somewhere', 'xyz comment kept on load');
  ok(errs.length === 0, 'no page errors ' + JSON.stringify(errs));
  console.log(f ? f + ' FAILED' : 'ALL PASSED');
  await b.close();
})();
