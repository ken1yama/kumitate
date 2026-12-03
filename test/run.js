// Runs all tests.  npm test          (core + browser; needs `npm run build` and Chrome/Chromium)
//                  npm run test:core (Node-only tests of src/core.js and src/cif.js)
// Core tests and test/save.js print "ALL PASSED"; the other browser tests are smoke tests that
// drive the UI and must finish with "errors []" (no page errors) and no "FAIL" line.
const { spawnSync } = require('child_process');
const path = require('path'), fs = require('fs');
const core = ['test.js', 'cif.js', 'clean.js', 'ghost.js', 'nics.js', 'orient.js', 'xform.js'];
const browser = ['save.js', 'ui.js', 'ui15.js', 'view.js', 'clip.js', 'cut.js', 'i18n_ui.js', 'nics_sym_ui.js', 'rings_ui.js', 'fuse_ui.js', 'move_ui.js', 'hydro_ui.js'];
const onlyCore = process.argv.includes('--core');
if (!onlyCore && !fs.existsSync(path.join(__dirname, '..', 'dist', 'index.html'))) {
  console.error('dist/index.html not found: run `npm run build` first'); process.exit(1);
}
const res = [];
for (const f of onlyCore ? core : core.concat(browser)) {
  const t = Date.now();
  const r = spawnSync(process.execPath, [path.join(__dirname, f)], { encoding: 'utf8', timeout: 300000 });
  const o = (r.stdout || '') + (r.stderr || '');
  const asserted = /ALL PASSED|\d+ FAILED/.test(o);
  const pass = r.status === 0 && !/^FAIL\b/m.test(o) &&
    (asserted ? /ALL PASSED/.test(o) : /^errors (\[\]|\[\s*\])\s*$/m.test(o));
  res.push([f, pass]);
  console.log(`${pass ? 'pass' : 'FAIL'}  ${f}  (${((Date.now() - t) / 1000).toFixed(1)} s)`);
  if (!pass || process.argv.includes('-v')) console.log(o.split('\n').map(l => '    ' + l).join('\n'));
}
const bad = res.filter(r => !r[1]);
console.log(bad.length ? `\n${bad.length} of ${res.length} test files failed` : `\nall ${res.length} test files passed`);
process.exit(bad.length ? 1 : 0);
