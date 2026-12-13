// Runs Pyodide and ab1tools off the main thread. It may be started from a data: or blob URL
// (see app.js), so every URL here is absolute and comes from the page in the first message.

let base = '';
let pyodide = null;
let manifest = null;
let chain = Promise.resolve();
let plotReady = null;

// Count bytes of the files Pyodide fetches, for the progress bar.
const progress = { stage: 'core', loaded: 0, total: 0 };
const nativeFetch = self.fetch.bind(self);
let lastPost = 0;
function report(force) {
  const now = Date.now();
  if (!force && now - lastPost < 120) return;
  lastPost = now;
  self.postMessage({ type: 'progress', ...progress });
}
self.fetch = async (input, init) => {
  const res = await nativeFetch(input, init);
  if (!res.ok || !res.body) return res;
  const counted = res.body.pipeThrough(new TransformStream({
    transform(chunk, controller) {
      progress.loaded += chunk.byteLength;
      report(false);
      controller.enqueue(chunk);
    },
  }));
  return new Response(counted, { status: res.status, statusText: res.statusText, headers: res.headers });
};

const sum = (list) => list.reduce((s, f) => s + f.size, 0);

function call(fn, ...args) {
  const out = pyodide.globals.get(fn)(...args);
  return JSON.parse(out);
}

async function boot() {
  manifest = await (await nativeFetch(base + 'manifest.json')).json();
  // pyodide.asm.mjs is imported, not fetched, so it is not counted.
  progress.stage = 'core';
  progress.loaded = 0;
  progress.total = sum(manifest.core.filter((f) => !f.path.endsWith('.mjs')));
  report(true);

  const { loadPyodide } = await import(base + 'pyodide/pyodide.mjs');
  pyodide = await loadPyodide({ indexURL: base + 'pyodide/' });
  await pyodide.loadPackage(manifest.corePackages);
  const wheel = await (await self.fetch(base + manifest.ab1toolsWheel)).arrayBuffer();
  pyodide.unpackArchive(wheel, 'wheel');
  const bridge = await (await nativeFetch(base + 'py/bridge.py')).text();
  pyodide.FS.mkdirTree('/work/in');
  pyodide.FS.mkdirTree('/work/out');
  pyodide.FS.mkdirTree('/work/tmp');
  pyodide.runPython(bridge);
  const versions = JSON.parse(pyodide.globals.get('versions')());
  progress.loaded = progress.total;
  report(true);
  self.postMessage({ type: 'ready', versions: { ...versions, pyodide: manifest.pyodide, tool: manifest.tool } });

  plotReady = (async () => {
    progress.stage = 'plot';
    progress.loaded = 0;
    progress.total = sum(manifest.plot);
    report(true);
    await pyodide.loadPackage(manifest.plotPackages);
    call('enable_plot');
    progress.loaded = progress.total;
    report(true);
    self.postMessage({ type: 'plotReady' });
  })();
  plotReady.catch((err) => self.postMessage({ type: 'plotFailed', error: String(err && err.message || err) }));
}

function collect(names, mimeFor) {
  return names.map((name) => {
    const bytes = pyodide.FS.readFile('/work/out/' + name);
    return { name, bytes, mime: mimeFor(name) };
  });
}

const mime = (name) => {
  if (name.endsWith('.png')) return 'image/png';
  if (name.endsWith('.zip')) return 'application/zip';
  if (name.endsWith('.ab1')) return 'application/octet-stream';
  return 'text/plain';
};

async function handle(msg) {
  if (msg.op === 'load') {
    for (const old of pyodide.FS.readdir('/work/in')) {
      if (old !== '.' && old !== '..') pyodide.FS.unlink('/work/in/' + old);
    }
    pyodide.FS.writeFile('/work/in/' + msg.name, new Uint8Array(msg.bytes));
    return { result: call('inspect', msg.name), files: [] };
  }
  if (msg.op === 'convert') {
    const result = call('convert', msg.name, msg.target, msg.record ?? -1, msg.start || 0, msg.end || 0);
    return { result, files: result.ok ? collect(result.files, mime) : [] };
  }
  if (msg.op === 'plot') {
    await plotReady;
    const result = call('plot', msg.name, msg.start, msg.end, msg.basesPerRow, msg.record ?? 0);
    return { result, files: result.ok ? collect(result.files, mime) : [] };
  }
  throw new Error('Unknown operation: ' + msg.op);
}

self.onmessage = (event) => {
  const msg = event.data;
  if (msg.type === 'init') {
    base = msg.base;
    chain = boot().catch((err) => {
      self.postMessage({ type: 'bootFailed', error: String(err && err.message || err) });
      throw err;
    });
    return;
  }
  chain = chain.then(async () => {
    try {
      const { result, files } = await handle(msg);
      self.postMessage({ type: 'done', id: msg.id, result, files }, files.map((f) => f.bytes.buffer));
    } catch (err) {
      self.postMessage({ type: 'done', id: msg.id, result: { ok: false, error: String(err && err.message || err) }, files: [] });
    }
  }, () => {
    self.postMessage({ type: 'done', id: msg.id, result: { ok: false, error: 'The tool did not start.' }, files: [] });
  });
};
