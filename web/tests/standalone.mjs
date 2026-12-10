// Check of the standalone site in headless Chrome, served as plain static files under a
// sub-path and without CORS headers, the way an ordinary web server would.
//   node tests/standalone.mjs [dir]     (build it first)
import { spawn } from 'node:child_process';
import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { chromium } from 'playwright-core';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const site = path.resolve(root, process.argv[2] || 'dist');
const out = fs.mkdtempSync(path.join(os.tmpdir(), 'ab1tools-web-'));
const port = 9300 + Math.floor(Math.random() * 500);
const url = `http://localhost:${port}/ab1tools/app/`;

let failed = 0;
const check = (name, ok, detail = '') => {
  console.log(`${ok ? 'PASS' : 'FAIL'}  ${name}${detail ? '  ' + detail : ''}`);
  if (!ok) failed++;
};

// The site must hold nothing but the app: no extension, no reference to another service.
const texts = [];
(function walk(dir) {
  for (const f of fs.readdirSync(dir, { withFileTypes: true })) {
    const p = path.join(dir, f.name);
    if (f.isDirectory()) { if (f.name !== 'pyodide') walk(p); } else if (/\.(html|js|css|py|json)$/.test(f.name)) texts.push(p);
  }
})(site);
check('no extension in the site', !fs.existsSync(path.join(site, 'extension.js'))
  && !fs.readFileSync(path.join(site, 'index.html'), 'utf8').includes('extension.js'));
const hosts = new Set();
for (const p of texts) for (const m of fs.readFileSync(p, 'utf8').matchAll(/https?:\/\/([a-z0-9.-]+)/gi)) hosts.add(m[1].toLowerCase());
const allowed = ['www.ampseq.com', 'github.com', 'snailqh.github.io', 'doi.org', 'www.w3.org', 'www.inkscape.org', 'localhost'];
check('only known hosts are named', [...hosts].every((h) => allowed.includes(h)), [...hosts].join(' '));

const server = spawn('node', [path.join(root, 'scripts', 'serve-static.mjs'), site, String(port), '/ab1tools/app/'], { stdio: 'pipe' });
await new Promise((r) => server.stdout.once('data', r));
const browser = await chromium.launch({ channel: process.env.E2E_CHANNEL || 'chrome' });

async function download(page, selector) {
  const [d] = await Promise.all([page.waitForEvent('download'), page.click(selector)]);
  const file = path.join(out, d.suggestedFilename());
  await d.saveAs(file);
  return file;
}

try {
  const page = await browser.newPage({ viewport: { width: 1280, height: 900 }, acceptDownloads: true });
  const errors = [];
  const requests = [];
  page.on('pageerror', (e) => errors.push(e.message));
  page.on('console', (m) => { if (m.type() === 'error') errors.push(m.text()); });
  page.on('request', (r) => requests.push(r.url()));
  await page.goto(url);
  await page.waitForSelector('body[data-state]', { timeout: 120000 });
  const versions = await page.evaluate(() => window.__versions);
  check('engine started', /^\d+\.\d+\.\d+$/.test(versions.ab1tools), JSON.stringify(versions));
  check('upload is the only source', await page.evaluate(() =>
    !document.querySelector('.tab') && !document.querySelector('#pane-jobs') && !document.querySelector('#pane-server')
    && !!document.querySelector('#drop')));
  check('page text names no other source', !/\bAO\b|server folder|From the server/.test(await page.textContent('body')));

  const logo = await page.getAttribute('header .logo-link', 'href');
  check('logo links to the AmpSeq website', logo === 'https://www.ampseq.com/');
  const foot = (await page.textContent('footer')).replace(/\s+/g, ' ');
  check('footer: slogan', foot.includes('NGS Solutions for All'));
  check('footer: Nanopore line is shown', /Nanopore sequencing/.test(foot) && await page.isVisible('#promo'));
  check('footer: author and organization', /Qinghui Li/.test(foot) && /AmpSeq LLC/.test(foot));
  check('footer links open in a new tab', await page.evaluate(() =>
    [...document.querySelectorAll('footer a')].every((a) => a.target === '_blank' && a.rel.includes('noopener'))));

  await page.click('button[data-demo$=".ab1"]');
  await page.waitForSelector('#figures img', { timeout: 180000 });
  await page.waitForSelector('#convert-out a.download');
  const fq = fs.readFileSync(await download(page, '#convert-out a.download'), 'utf8').split('\n');
  check('AB1 demo: FASTQ', fq[0].startsWith('@') && fq[1].length === 272 && fq[3].length === 272);
  const png = fs.readFileSync(await download(page, '#figures a.download'));
  check('AB1 demo: figure is a PNG', png.subarray(1, 4).toString() === 'PNG' && png.length > 20000);

  await page.click('button[data-demo$=".fasta"]');
  await page.waitForFunction(() => /simulated/i.test(document.querySelector('#figure-note').textContent), null, { timeout: 60000 });
  const ab1 = fs.readFileSync(await download(page, '#convert-out a.download'));
  check('FASTA demo: AB1 file', ab1.subarray(0, 4).toString() === 'ABIF', `${ab1.length} bytes`);

  await page.setInputFiles('#file', { name: 'mine.fasta', mimeType: 'text/plain', buffer: Buffer.from('>mine\nACGTACGTACGTAGCTAGCTAGCATCGATCGATCG\n') });
  await page.waitForFunction(() => /mine\.fasta/.test(document.querySelector('#summary').textContent));
  check('own file: summary', /35/.test(await page.textContent('#summary')));

  const here = new URL(url).origin;
  check('every request stays on this site', requests.every((r) => r.startsWith(here) || r.startsWith('blob:') || r.startsWith('data:')),
    requests.filter((r) => !r.startsWith(here) && !r.startsWith('blob:') && !r.startsWith('data:')).slice(0, 3).join(' '));
  check('no request outside the app folder', requests.filter((r) => r.startsWith(here)).every((r) => new URL(r).pathname.startsWith('/ab1tools/app/')));

  await page.setViewportSize({ width: 390, height: 800 });
  check('no horizontal page scroll at phone width', await page.evaluate(() => document.documentElement.scrollWidth <= window.innerWidth));
  await page.setViewportSize({ width: 1280, height: 900 });
  await page.screenshot({ path: path.join(out, 'standalone.png'), fullPage: true });
  await page.click('#theme');
  await page.screenshot({ path: path.join(out, 'standalone-dark.png'), fullPage: true });
  check('no page or console errors', errors.length === 0, errors.slice(0, 3).join(' | '));
  console.log(`      screenshots and downloads: ${out}`);
} finally {
  await browser.close();
  server.kill();
}
console.log(failed ? `${failed} check(s) FAILED` : 'All checks passed');
process.exit(failed ? 1 : 0);
