# Installing AB1 Tools on a website

For the person who runs the web server. There is nothing to install on the server besides
copying files.

## 1. What it is

A folder of static files: one HTML page, scripts, styles, a font, three demo files and the
Python runtime (Pyodide) with the packages it needs. All conversion and plotting runs in the
visitor's browser. There is no backend, no database, no upload and no account.

## 2. Get the files

Download `ab1tools-web-<version>.zip` from <https://github.com/snailQH/ab1tools/releases> and
unpack it. (Or build it: see `README.md`, "From source"; the result is `web/dist/`.)

## 3. Put them on the server

Copy the unpacked folder to any path of the site, for example `/tools/ab1tools/`. All links
inside the app are relative, so it works under any path and any domain. Keep the folder
structure as it is.

## 4. Web-server settings

| Setting | Value | Needed |
|---|---|---|
| MIME type of `.wasm` | `application/wasm` | yes on Firefox and Safari; recommended everywhere |
| MIME type of `.mjs` and `.js` | `text/javascript` | yes |
| Compression (gzip or brotli) of `.wasm`, `.js`, `.mjs`, `.css`, `.json` | on | recommended: the first load shrinks from about 19 MB to about 12 MB |
| Caching of everything except `index.html` | long (for example 30 days) | recommended |
| Caching of `index.html` | `no-cache` | recommended, so an update is seen at once |
| HTTPS | on | recommended |
| Special headers (COOP, COEP, CORS) | none | not needed |

Example for nginx:

```nginx
location /tools/ab1tools/ {
    types {
        text/html html;  text/css css;  text/javascript js mjs;  application/json json;
        application/wasm wasm;  image/svg+xml svg;  font/woff2 woff2;  text/plain py fasta fastq;
        application/zip zip;  application/octet-stream whl ab1;
    }
    gzip on;
    gzip_types application/wasm text/javascript text/css application/json text/plain;
    location ~* \.(wasm|mjs|js|css|whl|zip|woff2|svg)$ { expires 30d; }
    location = /tools/ab1tools/index.html { add_header Cache-Control "no-cache"; }
}
```

If the site sends a `Content-Security-Policy` header, the page needs
`script-src 'self' 'wasm-unsafe-eval'`, `worker-src 'self'`, `connect-src 'self'`,
`img-src 'self' blob:`, `style-src 'self'` and `font-src 'self'` (tested with exactly this policy).

To embed the app in another page, use an ordinary `<iframe src="/tools/ab1tools/">`. A website
builder that only accepts pasted HTML (no file upload) cannot host it; link to the hosted app
instead: <https://snailqh.github.io/ab1tools/app/>.

## 5. Check

Open the page. Within some seconds the status line says "Ready." and shows the ab1tools
version. Click "Sanger trace (AB1)": a FASTQ download and a chromatogram figure appear.

## 6. What it costs to run

| Resource | Amount |
|---|---|
| Disk | about 30 MB |
| Server CPU and memory | none beyond serving files |
| Transfer, first visit | about 19 MB to start (about 12 MB compressed); about 10 MB more for plotting, loaded in the background |
| Transfer, later visits | a few kB (the browser cache holds the rest) |
| Visitor's computer | a current Chrome, Edge, Firefox or Safari; a few hundred MB of free memory |

The app contacts no other site: no CDN, no analytics, no fonts from elsewhere.

## 7. Update

Replace the folder with the new release. `index.html` loads the new files; nothing else to do.
