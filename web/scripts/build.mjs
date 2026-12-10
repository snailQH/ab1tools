// Builds the static site: the page, the Pyodide runtime, the Python wheels it loads and the
// font. Every downloaded wheel is checked against the sha256 in Pyodide's own lock file.
//
//   node scripts/build.mjs [--out <dir>] [--extension <dir>]
//
// The ab1tools wheel is AB1TOOLS_WHEEL (a path), or the single wheel in vendor/ or .wheel/
// ("npm run wheel" builds one there from the repository this folder is in). A wheel in
// vendor/ must match vendor/SHA256SUMS.
// --extension copies a folder into the site and loads its extension.js after app.js; it is
// how a deployment adds its own file sources. The public site is built without one.
import { createHash } from 'node:crypto';
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const args = process.argv.slice(2);
const opt = (name) => (args.includes(name) ? args[args.indexOf(name) + 1] : null);
const dist = path.resolve(root, opt('--out') || 'dist');
const extension = opt('--extension') ? path.resolve(root, opt('--extension')) : null;
const cache = path.join(root, '.cache');
const pyDir = path.join(root, 'node_modules', 'pyodide');
const pyVersion = JSON.parse(fs.readFileSync(path.join(pyDir, 'package.json'), 'utf8')).version;
const lock = JSON.parse(fs.readFileSync(path.join(pyDir, 'pyodide-lock.json'), 'utf8'));
const CDN = `https://cdn.jsdelivr.net/pyodide/v${pyVersion}/full/`;

function findWheel() {
  if (process.env.AB1TOOLS_WHEEL) return { file: path.resolve(process.env.AB1TOOLS_WHEEL), sums: null };
  for (const dir of [path.join(root, 'vendor'), path.join(root, '.wheel')]) {
    const wheels = fs.existsSync(dir) ? fs.readdirSync(dir).filter((f) => /^ab1tools-.*\.whl$/.test(f)) : [];
    if (wheels.length > 1) throw new Error(`More than one ab1tools wheel in ${dir}`);
    const sums = path.join(dir, 'SHA256SUMS');
    if (!wheels.length) continue;
    // a wheel kept in vendor/ comes from elsewhere: it must have its checksum next to it
    if (dir.endsWith('vendor') && !fs.existsSync(sums)) throw new Error('vendor/SHA256SUMS is missing');
    return { file: path.join(dir, wheels[0]), sums: fs.existsSync(sums) ? fs.readFileSync(sums, 'utf8') : null };
  }
  throw new Error('No ab1tools wheel: run "npm run wheel", or set AB1TOOLS_WHEEL to a wheel file');
}
const wheelSource = findWheel();
const AB1TOOLS = {
  file: path.basename(wheelSource.file),
  version: path.basename(wheelSource.file).split('-')[1],
};
const CORE_PACKAGES = ['numpy', 'biopython'];   // needed for conversion
const PLOT_PACKAGES = ['matplotlib'];           // loaded afterwards, for figures

const sha256 = (buf) => createHash('sha256').update(buf).digest('hex');

function closure(names) {
  const seen = new Set();
  const visit = (n) => {
    if (seen.has(n)) return;
    const pkg = lock.packages[n];
    if (!pkg) throw new Error(`Package ${n} is not in the Pyodide ${pyVersion} lock file`);
    seen.add(n);
    pkg.depends.forEach(visit);
  };
  names.forEach(visit);
  return [...seen];
}

async function wheel(name) {
  const pkg = lock.packages[name];
  const cached = path.join(cache, pkg.file_name);
  let buf = fs.existsSync(cached) ? fs.readFileSync(cached) : null;
  if (!buf || sha256(buf) !== pkg.sha256) {
    const res = await fetch(CDN + pkg.file_name);
    if (!res.ok) throw new Error(`Download failed (${res.status}): ${CDN + pkg.file_name}`);
    buf = Buffer.from(await res.arrayBuffer());
    if (sha256(buf) !== pkg.sha256) throw new Error(`sha256 mismatch for ${pkg.file_name}`);
    fs.mkdirSync(cache, { recursive: true });
    fs.writeFileSync(cached, buf);
  }
  fs.writeFileSync(path.join(dist, 'pyodide', pkg.file_name), buf);
  return { path: `pyodide/${pkg.file_name}`, size: buf.length };
}

fs.rmSync(dist, { recursive: true, force: true });
fs.cpSync(path.join(root, 'src'), dist, { recursive: true });
fs.mkdirSync(path.join(dist, 'pyodide'), { recursive: true });
fs.mkdirSync(path.join(dist, 'fonts'), { recursive: true });

const core = [];
for (const f of ['pyodide.mjs', 'pyodide.asm.mjs', 'pyodide.asm.wasm', 'python_stdlib.zip', 'pyodide-lock.json']) {
  fs.copyFileSync(path.join(pyDir, f), path.join(dist, 'pyodide', f));
  core.push({ path: `pyodide/${f}`, size: fs.statSync(path.join(pyDir, f)).size });
}

const ab1 = fs.readFileSync(wheelSource.file);
if (wheelSource.sums && !wheelSource.sums.includes(`${sha256(ab1)}  ${AB1TOOLS.file}`)) {
  throw new Error(`sha256 of ${AB1TOOLS.file} is not in vendor/SHA256SUMS`);
}
fs.writeFileSync(path.join(dist, 'pyodide', AB1TOOLS.file), ab1);
core.push({ path: `pyodide/${AB1TOOLS.file}`, size: ab1.length });

const coreNames = closure(CORE_PACKAGES);
const plotNames = closure(PLOT_PACKAGES).filter((n) => !coreNames.includes(n));
for (const n of coreNames) core.push(await wheel(n));
const plot = [];
for (const n of plotNames) plot.push(await wheel(n));

fs.copyFileSync(
  path.join(root, 'node_modules', '@fontsource-variable', 'manrope', 'files', 'manrope-latin-wght-normal.woff2'),
  path.join(dist, 'fonts', 'manrope-latin-wght-normal.woff2'));

if (extension) {
  fs.cpSync(extension, dist, { recursive: true });
  const page = path.join(dist, 'index.html');
  fs.writeFileSync(page, fs.readFileSync(page, 'utf8')
    .replace('</body>', '<script type="module" src="extension.js"></script>\n</body>'));
}

const tool = JSON.parse(fs.readFileSync(path.join(root, 'package.json'), 'utf8'));
const manifest = {
  tool: tool.version,
  ab1tools: AB1TOOLS.version,
  ab1toolsWheel: `pyodide/${AB1TOOLS.file}`,
  pyodide: pyVersion,
  python: lock.info.python,
  corePackages: CORE_PACKAGES,
  plotPackages: PLOT_PACKAGES,
  core,
  plot,
};
fs.writeFileSync(path.join(dist, 'manifest.json'), JSON.stringify(manifest, null, 2));

const mb = (list) => (list.reduce((s, f) => s + f.size, 0) / 1e6).toFixed(1);
console.log(`Pyodide ${pyVersion} (Python ${lock.info.python}), ab1tools ${AB1TOOLS.version}`);
console.log(`core: ${core.length} files, ${mb(core)} MB; plotting: ${plot.length} files, ${mb(plot)} MB`);
console.log(`${extension ? 'with extension ' + path.basename(extension) : 'standalone'}: written to ${dist}`);
