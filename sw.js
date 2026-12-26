/* Benchplot offline support.
   Every file is cached on install, so the app opens without a connection.
   Requests go to the network first (so a new version shows as soon as it is live)
   and fall back to the cache when offline or when the network takes over 3 seconds.
   Add any new file the page loads to FILES. */
const CACHE = 'benchplot-v1';
const FILES = ['./', 'index.html', 'manifest.webmanifest',
  'stats.js', 'stats2.js', 'common.js', 'examples.js', 'groups.js', 'tests.js', 'assays.js', 'research.js',
  'twoway.js', 'repeated.js', 'omics.js', 'clinical.js', 'more.js', 'picker.js', 'export.js', 'app.js',
  'vendor/jspdf.umd.min.js', 'vendor/svg2pdf.umd.min.js',
  'vendor/LiberationSans-Regular.ttf', 'vendor/LiberationSans-Bold.ttf', 'vendor/LiberationSans-Italic.ttf',
  'icons/icon-192.png', 'icons/icon-512.png', 'icons/maskable-512.png', 'icons/apple-touch-icon.png', 'icons/favicon-32.png', 'icons/icon.svg'];

self.addEventListener('install', e => {
  e.waitUntil(caches.open(CACHE).then(c => Promise.all(FILES.map(f => c.add(new Request(f, { cache: 'reload' })).catch(() => {})))).then(() => self.skipWaiting()));
});
self.addEventListener('activate', e => {
  e.waitUntil(caches.keys().then(ks => Promise.all(ks.filter(k => k !== CACHE).map(k => caches.delete(k)))).then(() => self.clients.claim()));
});
self.addEventListener('fetch', e => {
  const req = e.request, url = new URL(req.url);
  if (req.method !== 'GET' || url.origin !== location.origin) return;
  const key = req.mode === 'navigate' ? 'index.html' : req;
  e.respondWith((async () => {
    const cache = await caches.open(CACHE);
    const net = fetch(req).then(r => { if (r.ok) cache.put(key, r.clone()); return r; });
    const timeout = new Promise(res => setTimeout(res, 3000));
    try {
      const r = await Promise.race([net, timeout]);
      if (r) return r;
    } catch (err) { /* offline: use the cache */ }
    const hit = await cache.match(key, { ignoreSearch: true });
    return hit || net;
  })());
});
