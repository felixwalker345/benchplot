# Benchplot

Paste experimental data, pick a figure type and download a journal-style figure, with the statistics and methods text worked out for you.

There are 25 figure types, covering statistics, lab assays, omics, genomes and sequences, and experimental design. Figures can be combined into one labelled multi-panel figure and saved as SVG or PNG.

Your data stays in your browser. The page has no server, and it keeps your last session in the browser's local storage.

## Run it locally

There is nothing to build or install. Open `index.html` in a browser, or serve the folder:

```
python3 -m http.server 8000
```

## Where things are

| File | Contents |
| --- | --- |
| `index.html` | Page layout and styles |
| `app.js` | Controls, saved state, downloads, multi-panel figures |
| `picker.js` | Figure type picker, reading `.xlsx` files |
| `common.js`, `stats.js` | Shared drawing, parsing, curve fitting and statistics |
| `groups.js`, `twoway.js`, `tests.js`, `research.js`, `clinical.js`, `assays.js`, `omics.js`, `more.js` | The figure types |
| `examples.js` | Made-up example data |

## Installing as an app

Benchplot is a web app. On iPhone or iPad, open it in Safari and choose Share > Add to Home Screen. In Chrome or Edge on a computer, choose the install icon in the address bar. The installed app opens in its own window, works offline, and on a computer can open CSV and Excel files directly.

`sw.js` caches every file for offline use. When you add a file that the page loads, add it to `FILES` in `sw.js`.
