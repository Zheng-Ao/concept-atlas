// Concept Atlas — Persistent Media Cache Service Worker
// Caches /assets/ images (e.g. School of Athens fresco) with Cache-First so
// mobile & desktop revisits render instantaneously without waiting for
// GitHub Pages' 10-minute CDN cache expiry, while keeping HTML & Markdown live.

const CACHE_NAME = 'concept-atlas-assets-v1';

self.addEventListener('install', (event) => {
  const frescoUrl = new URL('assets/school-of-athens.jpg', self.registration.scope).href;
  event.waitUntil(
    caches.open(CACHE_NAME)
      .then((cache) => cache.add(frescoUrl))
      .then(() => self.skipWaiting())
      .catch(() => self.skipWaiting())
  );
});

self.addEventListener('activate', (event) => {
  event.waitUntil(
    caches.keys()
      .then((keys) => Promise.all(
        keys
          .filter((k) => k.startsWith('concept-atlas-assets-') && k !== CACHE_NAME)
          .map((k) => caches.delete(k))
      ))
      .then(() => self.clients.claim())
  );
});

self.addEventListener('fetch', (event) => {
  const req = event.request;
  if (req.method !== 'GET') return;

  const url = new URL(req.url);
  if (url.origin !== self.location.origin) return;

  // Only Cache-First static media under /assets/; keep HTML & README.md always fresh.
  const isAssetMedia = /\/assets\/[^/]+\.(jpe?g|png|webp|avif|svg)$/i.test(url.pathname);
  if (!isAssetMedia) return;

  event.respondWith(
    caches.open(CACHE_NAME).then((cache) =>
      cache.match(req).then((cached) => {
        if (cached) return cached;
        return fetch(req).then((resp) => {
          if (resp && resp.ok) {
            cache.put(req, resp.clone());
          }
          return resp;
        });
      })
    )
  );
});
