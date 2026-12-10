# AB1 Tools: ab1tools in the browser

A small web app for AB1 chromatogram files. It runs the ab1tools Python package inside the
browser ([Pyodide](https://pyodide.org)), so a file you open never leaves your computer and no
server does any work.

**Use it now: <https://snailqh.github.io/ab1tools/app/>**

| It does | From | To |
|---|---|---|
| Convert | AB1 | FASTA, FASTQ (stored quality values), CSV (peak heights) |
| Convert | FASTA, FASTQ, GenBank | AB1 with a simulated trace, FASTA |
| Plot | AB1, FASTA, FASTQ, GenBank | chromatogram PNG for a chosen range of bases |

Three demo files are built in. Limits: 20 MB per file (`.gz` is unpacked), 50 sequences and
6,000 bases per AB1 file, 1,200 bases per figure. For BAM input, batches, variant calling and
everything else, use the command line: `pip install ab1tools`.

## Run your own copy

The app is a folder of static files (about 30 MB). Any web server can host it.

**From a release.** Download `ab1tools-web-<version>.zip` from the
[releases page](https://github.com/snailQH/ab1tools/releases), unpack it and serve the folder:

```bash
unzip ab1tools-web-*.zip
cd ab1tools-web
python3 -m http.server 8080        # then open http://localhost:8080/
```

Opening `index.html` by double-click does not work: browsers do not start the engine from a
`file://` page.

**From source.** Needs Node.js 20 or newer and Python 3.10 or newer.

```bash
cd web
npm ci
npm run wheel      # builds the ab1tools wheel from this repository into web/.wheel/
npm run build      # writes web/dist/
npm run serve      # http://localhost:8080/
npm test           # browser check; needs Google Chrome
```

`npm run build` downloads the Pyodide builds of numpy, biopython and matplotlib once and checks
each file against the sha256 in Pyodide's lock file.

## Put it on a website

See [INSTALL.md](INSTALL.md): what to copy, the web-server settings, and what it costs to run.

## Layout

| Path | Content |
|---|---|
| `src/index.html`, `app.js`, `style.css`, `tokens.css` | the page |
| `src/worker.js` | starts Pyodide in a web worker and runs the conversions |
| `src/py/bridge.py` | the Python side: reads the file, calls ab1tools, returns the results |
| `src/demo/` | demo files (sources in the app's About section) |
| `scripts/build.mjs` | builds the site |
| `scripts/serve-static.mjs` | minimal static server for a local check |
| `tests/standalone.mjs` | browser check of a built site |

## Credits

Developed by Qinghui Li and colleagues at [AmpSeq LLC](https://www.ampseq.com/). MIT licence,
as ab1tools. The AmpSeq name and logo are trademarks of AmpSeq LLC and are not covered by the
MIT licence: remove them if you publish a changed version. Font: Manrope (SIL Open Font
License, `licenses/Manrope-LICENSE`). Demo trace `PATH2_2F_A02.ab1`: Zenodo
[10.5281/zenodo.13756482](https://doi.org/10.5281/zenodo.13756482), CC BY 4.0.
