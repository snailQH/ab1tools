const MAX_FILE_BYTES = 20 * 1024 * 1024;
const $ = (id) => document.getElementById(id);
const base = new URL('./', location.href).href;

// ---- theme (kept in memory only: storage is not available in the sandbox) ----
const media = window.matchMedia('(prefers-color-scheme: dark)');
function setTheme(dark) {
  document.documentElement.dataset.theme = dark ? 'dark' : 'light';
  $('theme').textContent = dark ? 'Light' : 'Dark';
}
setTheme(media.matches);
media.addEventListener('change', (e) => setTheme(e.matches));
$('theme').addEventListener('click', () => setTheme(document.documentElement.dataset.theme !== 'dark'));

// ---- worker ----
let worker = null;
let nextId = 1;
const readyHooks = [];
const pending = new Map();
let ready = false;
let plotLoaded = false;
let current = null;      // { name, info, record }
const urls = { convert: [], plot: [] };

const mb = (n) => (n / 1e6).toFixed(1);

function setStatus(text, side, fraction) {
  $('status-text').textContent = text;
  $('status-side').textContent = side || '';
  if (fraction != null) $('bar-fill').style.width = `${Math.min(100, fraction * 100).toFixed(1)}%`;
}

function onWorkerMessage(event) {
  const m = event.data;
  if (m.type === 'progress') {
    const fraction = m.total ? m.loaded / m.total : 0;
    if (m.stage === 'core' && !ready) {
      setStatus('Loading the tool…', `${mb(Math.min(m.loaded, m.total))} of ${mb(m.total)} MB`, fraction);
    } else if (m.stage === 'plot' && !plotLoaded) {
      setStatus('Ready to convert. Loading the plotting library…', `${mb(Math.min(m.loaded, m.total))} of ${mb(m.total)} MB`, fraction);
    }
  } else if (m.type === 'ready') {
    ready = true;
    const v = m.versions;
    $('about-versions').textContent = `ab1tools ${v.ab1tools} on Pyodide ${v.pyodide} (Python ${v.python}); tool version ${v.tool}`;
    window.__versions = v;
    setStatus('Ready to convert. Loading the plotting library…', '', 0);
    document.body.dataset.state = 'ready';
    refreshButtons();
    readyHooks.splice(0).forEach((fn) => fn());
  } else if (m.type === 'plotReady') {
    plotLoaded = true;
    $('status').classList.add('ready');
    setStatus('Ready.', `ab1tools ${window.__versions.ab1tools}`, 1);
    $('plot-wait').hidden = true;
    document.body.dataset.state = 'plot-ready';
  } else if (m.type === 'plotFailed') {
    setStatus('Ready to convert. The plotting library could not be loaded; reload the page to try again.', '', 0);
    showError('plot-error', `The plotting library could not be loaded: ${m.error}`);
  } else if (m.type === 'bootFailed') {
    setStatus('The tool could not start. Reload the page to try again.', '', 0);
    showError('file-error', `The tool could not start: ${m.error}`);
  } else if (m.type === 'done') {
    const resolve = pending.get(m.id);
    pending.delete(m.id);
    if (resolve) resolve(m);
  }
}

function request(msg, transfer) {
  return new Promise((resolve) => {
    const id = nextId++;
    pending.set(id, resolve);
    worker.postMessage({ ...msg, id }, transfer || []);
  });
}

// Pyodide needs a module worker. On a normal site it is started from its file. When the page
// is embedded with an opaque origin (a sandboxed frame), a file URL is refused: a data: URL
// works there, and a blob URL is the fallback for browsers that refuse data: workers.
function workerUrls(source) {
  return [
    ...(self.origin === 'null' ? [] : [() => base + 'worker.js']),
    () => 'data:text/javascript;charset=utf-8,' + encodeURIComponent(source),
    () => URL.createObjectURL(new Blob([source], { type: 'text/javascript' })),
  ];
}

function tryWorker(makers, index) {
  let started = false;
  const fail = (message) => {
    if (started) return;           // errors after start are reported by the worker itself
    worker.terminate();
    if (index + 1 < makers.length) tryWorker(makers, index + 1);
    else onWorkerMessage({ data: { type: 'bootFailed', error: message || 'this browser could not start the background worker' } });
  };
  try {
    worker = new Worker(makers[index](), { type: 'module' });   // may throw, or fail later
  } catch (err) {
    worker = { terminate() {} };
    fail(String(err && err.message || err));
    return;
  }
  worker.onmessage = (event) => { started = true; onWorkerMessage(event); };
  worker.onerror = (e) => fail(e.message);
  worker.postMessage({ type: 'init', base });
}

async function startWorker() {
  setStatus('Loading the tool…', '', 0);
  try {
    const source = await (await fetch(base + 'worker.js')).text();
    tryWorker(workerUrls(source), 0);
  } catch (err) {
    onWorkerMessage({ data: { type: 'bootFailed', error: String(err && err.message || err) } });
  }
}

// ---- helpers ----
function showError(id, text) {
  const el = $(id);
  el.textContent = text;
  el.hidden = !text;
}

function refreshButtons() {
  const usable = ready && !!current;
  $('convert').disabled = !usable;
  $('plot').disabled = !usable;
  document.querySelectorAll('.demo').forEach((b) => { b.disabled = !ready; });
}

function revoke(kind) {
  urls[kind].forEach((u) => URL.revokeObjectURL(u));
  urls[kind] = [];
}

function fileLink(kind, file, label) {
  const url = URL.createObjectURL(new Blob([file.bytes], { type: file.mime }));
  urls[kind].push(url);
  const a = document.createElement('a');
  a.className = 'download';
  a.href = url;
  a.download = file.name;
  a.textContent = label || `Download ${file.name}`;
  return { a, url };
}

const KIND_LABEL = { ab1: 'AB1 trace', fasta: 'FASTA', fastq: 'FASTQ', genbank: 'GenBank' };

// [value, label, hint]; value is "<target>:<sel|all>"
function targetsFor(info) {
  if (info.kind === 'ab1') {
    return [['fasta:sel', 'FASTA', 'base calls'], ['fastq:sel', 'FASTQ', 'base calls and quality'],
            ['csv:sel', 'CSV', 'peak height per base']];
  }
  const many = info.records > 1;
  const long = info.longest > 6000;
  const ab1 = [['ab1:sel', 'AB1', long ? 'simulated trace; over 6,000 bases: First to Last base'
    : many ? 'simulated trace, chosen sequence' : 'simulated trace']];
  if (many && info.records <= 50 && !long) ab1.push(['ab1:all', 'AB1, all', `${info.records} files in a ZIP`]);
  const fasta = [];
  if (info.kind !== 'fasta') {
    fasta.push(['fasta:sel', 'FASTA', many ? 'chosen sequence' : 'sequence only']);
    if (many) fasta.push(['fasta:all', 'FASTA, all', `${info.records.toLocaleString()} sequences`]);
  }
  // GenBank is usually an annotated assembly: FASTA first
  const list = info.kind === 'genbank' ? [...fasta, ...ab1] : [...ab1, ...fasta];
  return list;
}

function field(dl, term, value) {
  const div = document.createElement('div');
  const dt = document.createElement('dt');
  const dd = document.createElement('dd');
  dt.textContent = term;
  dd.textContent = value;
  div.append(dt, dd);
  dl.append(div);
}

function showSummary(name, info, source) {
  const box = $('summary');
  box.replaceChildren();
  const title = document.createElement('span');
  title.className = 'name';
  title.textContent = name;
  box.append(title);
  const dl = document.createElement('dl');
  field(dl, 'Type', KIND_LABEL[info.kind]);
  if (info.kind === 'ab1') {
    field(dl, 'Bases', info.bases.toLocaleString());
    field(dl, 'GC', `${info.gc}%`);
    field(dl, 'Quality values', info.has_quality ? `stored, mean ${info.mean_quality}` : 'none stored');
    field(dl, 'Sample', info.sample);
  } else {
    field(dl, 'Sequences', info.records.toLocaleString());
    if (info.records > 1) {
      field(dl, 'Total bases', info.total_bases.toLocaleString());
      field(dl, 'Longest', info.longest.toLocaleString());
    } else {
      field(dl, 'Bases', info.bases.toLocaleString());
    }
  }
  box.append(dl);
  if (info.kind === 'ab1' && (info.simulated || info.even_spacing)) {
    const badge = document.createElement('span');
    badge.className = 'badge';
    badge.textContent = info.simulated ? 'SIMULATED TRACE' : 'LIKELY SIMULATED: EVENLY SPACED PEAKS';
    box.append(badge);
  }
  if (source) {
    const src = document.createElement('span');
    src.className = 'source';
    src.textContent = source;
    box.append(src);
  }
  box.hidden = false;
}

// ---- sequence chooser (files with several sequences) ----
function showChooser(info) {
  const many = info.kind !== 'ab1' && info.records > 1;
  $('chooser').hidden = !many;
  if (!many) return;
  $('rec-q').value = '';
  fillChooser();
}

function fillChooser() {
  const info = current.info;
  const q = $('rec-q').value.trim().toLowerCase();
  const select = $('rec-list');
  select.replaceChildren();
  let shown = 0;
  let matches = 0;
  info.list.forEach(([id, len], i) => {
    if (q && !id.toLowerCase().includes(q)) return;
    matches++;
    if (shown >= 200) return;
    shown++;
    const o = document.createElement('option');
    o.value = String(i);
    o.textContent = `${id}  \u00b7  ${len.toLocaleString()} bases`;
    o.selected = i === current.record;
    select.append(o);
  });
  const listed = info.list.length;
  let text = `${matches.toLocaleString()} of ${info.records.toLocaleString()} sequences`;
  if (matches > shown) text += `, first ${shown} shown`;
  if (listed < info.records) text += ` (only the first ${listed.toLocaleString()} can be chosen)`;
  $('rec-count').textContent = text;
}

function chooseRecord(index) {
  current.record = index;
  setRange(current.info.list[index][1], null);
}

function setRange(n, demo) {
  $('start').value = demo ? demo.start : 1;
  $('end').value = demo ? Math.min(n, demo.end) : Math.min(n, 200);
  $('start').max = n;
  $('end').max = n;
}

function showTargets(info, preferred) {
  const list = targetsFor(info);
  const wrap = $('targets');
  wrap.replaceChildren();
  list.forEach(([value, label, hint], i) => {
    const l = document.createElement('label');
    const input = document.createElement('input');
    input.type = 'radio';
    input.name = 'target';
    input.value = value;
    input.checked = preferred ? value === `${preferred}:sel` : i === 0;
    const small = document.createElement('small');
    small.textContent = hint;
    l.append(input, label, small);
    wrap.append(l);
  });
}

// ---- actions ----
async function loadFile(name, bytes, demo, source) {
  showError('file-error', '');
  showError('convert-error', '');
  showError('plot-error', '');
  $('convert-out').hidden = true;
  $('figure-card').hidden = true;
  revoke('convert');
  revoke('plot');
  current = null;
  refreshButtons();
  const reply = await request({ op: 'load', name, bytes }, [bytes]);
  if (!reply.result.ok) {
    $('summary').hidden = true;
    $('chooser').hidden = true;
    $('work').hidden = true;
    showError('file-error', reply.result.error);
    return false;
  }
  const info = reply.result;
  current = { name, info, record: 0 };
  showSummary(name, info, source);
  showChooser(info);
  showTargets(info, demo && demo.target);
  setRange(info.bases, demo);
  $('work').hidden = false;
  refreshButtons();
  return true;
}

async function runConvert() {
  if (!current) return;
  const [target, scope] = document.querySelector('input[name=target]:checked').value.split(':');
  const record = scope === 'all' ? -1 : current.record;
  const button = $('convert');
  button.disabled = true;
  button.classList.add('busy');
  showError('convert-error', '');
  const reply = await request({
    op: 'convert', name: current.name, target, record,
    start: Number($('start').value) || 0, end: Number($('end').value) || 0,
  });
  button.classList.remove('busy');
  refreshButtons();
  const out = $('convert-out');
  if (!reply.result.ok) {
    out.hidden = true;
    showError('convert-error', reply.result.error);
    return;
  }
  revoke('convert');
  out.replaceChildren();
  const files = document.createElement('div');
  files.className = 'files';
  reply.files.forEach((f) => files.append(fileLink('convert', f).a));
  out.append(files);
  if (reply.result.count) {
    const p = document.createElement('p');
    p.textContent = `${reply.result.count} AB1 files, one per sequence, in one ZIP.`;
    out.append(p);
  }
  if (reply.result.note) {
    const p = document.createElement('p');
    p.className = 'muted';
    p.textContent = reply.result.note;
    out.append(p);
  }
  if (reply.result.preview) {
    const pre = document.createElement('pre');
    pre.textContent = reply.result.preview;
    out.append(pre);
  }
  out.hidden = false;
}

async function runPlot() {
  if (!current) return;
  const button = $('plot');
  button.disabled = true;
  button.classList.add('busy');
  $('plot-wait').hidden = plotLoaded;
  showError('plot-error', '');
  const reply = await request({
    op: 'plot', name: current.name, record: current.record,
    start: Number($('start').value) || 1,
    end: Number($('end').value) || 0,
    basesPerRow: Number($('bpr').value) || 50,
  });
  button.classList.remove('busy');
  $('plot-wait').hidden = true;
  refreshButtons();
  if (!reply.result.ok) {
    showError('plot-error', reply.result.error);
    return;
  }
  revoke('plot');
  const r = reply.result;
  $('figure-note').textContent =
    `Bases ${r.start.toLocaleString()} to ${r.end.toLocaleString()} of ${r.bases.toLocaleString()}` +
    (r.simulated ? '. This trace is simulated from the sequence, not measured.' : '.');
  const wrap = $('figures');
  wrap.replaceChildren();
  reply.files.forEach((f, i) => {
    const figure = document.createElement('figure');
    const { a, url } = fileLink('plot', f, 'Download PNG');
    const scroll = document.createElement('div');
    scroll.className = 'scroll';
    const img = document.createElement('img');
    img.src = url;
    img.alt = `Chromatogram, ${f.name}`;
    scroll.append(img);
    const cap = document.createElement('figcaption');
    const label = document.createElement('span');
    label.textContent = reply.files.length > 1 ? `Page ${i + 1} of ${reply.files.length}` : f.name;
    cap.append(a, label);
    figure.append(scroll, cap);
    wrap.append(figure);
  });
  $('figure-card').hidden = false;
}

const TOO_BIG = 'is larger than 20 MB once unpacked, the most this tool loads. For larger files use the ab1tools command line.';

// Bytes of a response or file; a .gz name is unpacked here. Stops at the 20 MB limit.
async function readBytes(stream, name) {
  let body = stream;
  if (/\.gz$/i.test(name)) {
    if (typeof DecompressionStream === 'undefined') throw new Error('This browser cannot unpack .gz files.');
    body = stream.pipeThrough(new DecompressionStream('gzip'));
  }
  const reader = body.getReader();
  const chunks = [];
  let size = 0;
  for (;;) {
    const { done, value } = await reader.read();
    if (done) break;
    size += value.byteLength;
    if (size > MAX_FILE_BYTES) {
      reader.cancel().catch(() => {});
      throw new Error(`This file ${TOO_BIG}`);
    }
    chunks.push(value);
  }
  const out = new Uint8Array(size);
  let at = 0;
  for (const c of chunks) { out.set(c, at); at += c.byteLength; }
  return out.buffer;
}

const plainName = (name) => name.replace(/\.gz$/i, '');

async function chooseFile(file) {
  if (!file) return;
  if (!ready) { showError('file-error', 'The tool is still loading. Please try again in a moment.'); return; }
  if (file.size > MAX_FILE_BYTES) {
    showError('file-error', `This file is ${mb(file.size)} MB. The limit is 20 MB; for larger files use the ab1tools command line.`);
    return;
  }
  try {
    await loadFile(plainName(file.name), await readBytes(file.stream(), file.name), null, null);
  } catch (err) {
    showError('file-error', err.message);
  }
}

async function runDemo(button) {
  const path = button.dataset.demo;
  button.classList.add('busy');
  try {
    const res = await fetch(base + path);
    if (!res.ok) throw new Error(`demo file not found (${res.status})`);
    const ok = await loadFile(path.split('/').pop(), await res.arrayBuffer(), {
      start: Number(button.dataset.start), end: Number(button.dataset.end), target: button.dataset.target,
    }, 'Demo file');
    if (ok) await Promise.all([runConvert(), runPlot()]);
  } catch (err) {
    showError('file-error', `The demo could not be loaded: ${err.message}`);
  }
  button.classList.remove('busy');
}

// ---- wiring ----
$('file').addEventListener('change', (e) => { chooseFile(e.target.files[0]); e.target.value = ''; });
const drop = $('drop');
['dragenter', 'dragover'].forEach((t) => drop.addEventListener(t, (e) => { e.preventDefault(); drop.classList.add('over'); }));
['dragleave', 'drop'].forEach((t) => drop.addEventListener(t, (e) => { e.preventDefault(); drop.classList.remove('over'); }));
drop.addEventListener('drop', (e) => chooseFile(e.dataTransfer.files[0]));
document.querySelectorAll('.demo').forEach((b) => b.addEventListener('click', () => runDemo(b)));
$('convert').addEventListener('click', runConvert);
$('plot').addEventListener('click', runPlot);
$('rec-q').addEventListener('input', fillChooser);
$('rec-list').addEventListener('change', (e) => chooseRecord(Number(e.target.value)));
$('year').textContent = String(new Date().getFullYear());

refreshButtons();
startWorker();

// For an extension that adds other file sources (see scripts/build.mjs --extension).
const isReady = () => ready;
const onReady = (fn) => { if (ready) fn(); else readyHooks.push(fn); };
export { $, base, mb, MAX_FILE_BYTES, KIND_LABEL, loadFile, readBytes, plainName, showError, isReady, onReady };
