// Shared settings for the browser (puppeteer-core) tests.
// Set CHROME to a Chrome/Chromium binary if it is not at the default path; run `npm run build` first.
const path = require('path'), os = require('os'), fs = require('fs'), { pathToFileURL } = require('url');
const out = path.join(os.tmpdir(), 'kumitate-test');
fs.mkdirSync(out, { recursive: true });
const guess = ['/usr/bin/google-chrome', '/usr/bin/chromium', '/usr/bin/chromium-browser',
  'C:/Program Files/Google/Chrome/Application/chrome.exe',
  '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome'].find(p => fs.existsSync(p));
module.exports = {
  chrome: process.env.CHROME || guess,
  url: pathToFileURL(path.join(__dirname, '..', 'dist', 'index.html')).href,
  tmp: f => path.join(out, f),   // screenshots and downloads go here
};
