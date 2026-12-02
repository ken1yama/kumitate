// Builds the single-file app: dist/index.html (and index.html at the repo root for GitHub Pages).
//   npm install && npm run build
const fs = require('fs');
const path = require('path');
const R = (...p) => path.join(__dirname, ...p);
const read = p => fs.readFileSync(R(p), 'utf8');

const { version } = JSON.parse(read('package.json'));

// OpenChemLib (2D sketcher / SMILES -> 3D) bundled as an IIFE exposing `OCL`
const oclOut = R('build/ocl.iife.js');
if (!fs.existsSync(oclOut) || process.argv.includes('--ocl')) {
  fs.mkdirSync(R('build'), { recursive: true });
  require('esbuild').buildSync({
    stdin: { contents: "export * from 'openchemlib';", resolveDir: __dirname },
    bundle: true, minify: true, format: 'iife', globalName: 'OCL', outfile: oclOut, logLevel: 'warning',
  });
}

let t = read('src/template.html');
const three = read('node_modules/three/build/three.min.js').replace(/^console\.warn\([^\n]*\),\n/, 'void ');
const en = 'const I18N_EN = ' + JSON.stringify(JSON.parse(read('gen/en.json'))) + ';';
const parts = [
  ['THREE', three],
  ['DATA', read('gen/data.json')],
  ['CORE', read('src/core.js')],
  ['CIF', read('src/cif.js')],
  ['SKETCH', read('src/sketch.js')],
  ['OCLRES', read('node_modules/openchemlib/dist/resources.json')],
  ['OCL', fs.readFileSync(oclOut, 'utf8')],
  ['UI', read('src/ui.js')],
  ['EN', en],
  ['I18N', read('src/i18n.js')],
];
t = t.replace(/__VERSION__/g, version);
for (const [k, v] of parts) t = t.replace('/*' + k + '*/', () => v);

fs.mkdirSync(R('dist'), { recursive: true });
fs.writeFileSync(R('dist/index.html'), t);
if (process.argv.includes('--pages')) fs.writeFileSync(R('index.html'), t);
console.log(`built Kumitate v${version}: ${(t.length / 1e6).toFixed(2)} MB`);
