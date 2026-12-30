// External bootstrap for the strict CSP; no shell post-build hook.
import init, * as bindings from './ee_web.js';
const wasm = await init({ module_or_path: new URL('./ee_web_bg.wasm', import.meta.url) });
window.wasmBindings = bindings;
dispatchEvent(new CustomEvent('TrunkApplicationStarted', { detail: { wasm } }));
