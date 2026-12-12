# Web App (no installation)

**Open it: <https://snailqh.github.io/ab1tools/app/>**

**Mirror for China and the rest of Asia: <https://nextseq.cn/en/tools/ab1tools>** (the same app, usually faster to load there).

AB1 Tools is ab1tools in the browser. It converts and plots small AB1, FASTA, FASTQ and GenBank
files without installing anything. The Python package itself runs inside the page (through
[Pyodide](https://pyodide.org)), so the file you choose stays on your computer: nothing is
uploaded, and no server does any work.

---

## What it does

| Task | Input | Output |
|------|-------|--------|
| Convert | AB1 | FASTA, FASTQ (with the quality values stored in the file), CSV (peak height per base) |
| Convert | FASTA, FASTQ, GenBank | AB1 with a simulated trace; FASTA |
| Plot | AB1, FASTA, FASTQ, GenBank | Chromatogram PNG for a chosen range of bases |

Three demo buttons load a Sanger trace, a FASTQ read and a FASTA sequence and run both steps.

An AB1 file made from a sequence carries a simulated trace: one clean peak per base. Its sample
name starts with `SIMULATED_`, and the app labels it as simulated.

## Limits

| Limit | Value |
|-------|-------|
| File size | 20 MB (`.gz` files are unpacked in the browser) |
| Sequences in one AB1 conversion | 50 |
| Bases in one AB1 file | 6,000 (for a longer sequence, the range First base to Last base) |
| Bases in one figure | 1,200 |

The web app covers conversion and plotting only. For BAM input, batch processing, `smart`,
variant calling and the other subcommands, use the command line: `pip install ab1tools`
([Installation](installation.md)).

## Requirements

A current Chrome, Edge, Firefox or Safari. The first visit downloads about 19 MB (about 10 MB
more for plotting, in the background); the browser caches it for later visits.

## Run your own copy

The app is a folder of static files. To use it offline or inside your own network:

```bash
# download ab1tools-web-<version>.zip from the releases page, then
unzip ab1tools-web-*.zip
cd ab1tools-web
python3 -m http.server 8080        # open http://localhost:8080/
```

Opening `index.html` by double-click does not work; browsers do not start the engine from a
`file://` page.

To host it on a website, copy the folder to any path of the site. The settings a web server
needs, and what the app costs to run, are in
[`web/INSTALL.md`](https://github.com/snailQH/ab1tools/blob/main/web/INSTALL.md). To build it
from source, see [`web/README.md`](https://github.com/snailQH/ab1tools/blob/main/web/README.md).

## Credits

AB1 Tools is developed by Qinghui Li and colleagues at [AmpSeq LLC](https://www.ampseq.com/)
and released with ab1tools under the MIT licence.
