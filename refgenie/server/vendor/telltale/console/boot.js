// Starts the standalone console page (index.html). A file of its own so the page needs no inline script
// (the API serves /admin/ with Content-Security-Policy: default-src 'self').
import { mountConsole } from './console.js';
import './images.js'; // optional: pictures attached to feedback (SPEC 11)
// The API is always the folder above this page ({api}/admin/ -> {api}). Nothing in the address can change that,
// so a link cannot point the console, and a saved key, at another server.
const apiBase = new URL('..', location.href).href.replace(/\/+$/, '');
// No `fetch` option: the console first calls GET {apiBase}/whoami with the browser's cookies and no key,
// and shows the key prompt only when that answers no access (404, or what the app answers for a path it does not have).
mountConsole(document.getElementById('app'), { apiBase, hash: true });
