/* V2 ONLY: usage trace. Off for everyone until the page is opened once with
 * ?trace in the address (the browser then remembers it; ?trace=off ends it).
 * Records which controls are pressed, where, and in what order, plus notes the
 * user writes or dictates. Kept in this browser (IndexedDB) until saved as a
 * file. Text typed into the app's own fields is never recorded, only its length.
 *
 * One line per batch in the saved file:
 *   {session, start, at, version, window, events:[[t, kind, where, what, detail], ...]}
 *   t      seconds since the page opened (one decimal); start is the clock time of t = 0
 *   kind   click | change | key | plot | scroll | idle | error | note
 *   where  the open popout, else the active results tab
 *   what   the control: its id, else the nearest ancestor id + its label
 */
(function () {
  "use strict";
  if (window.__usageTrace) return;
  const KEY = "correlateUsageTrace";
  let on = false;
  try {
    const q = new URLSearchParams(location.search);
    if (q.has("trace")) {
      if (/^(off|0|no)$/i.test(q.get("trace") || "")) localStorage.removeItem(KEY);
      else localStorage.setItem(KEY, "1");
    }
    on = localStorage.getItem(KEY) === "1";
  } catch (e) { on = false; }
  if (!on) return;

  const t0 = performance.now();
  const startClock = new Date().toISOString();
  const session = `${Date.now().toString(36)}${Math.random().toString(36).slice(2, 6)}`;
  const buf = [];
  let lastAct = t0;
  const now = () => Math.round((performance.now() - t0) / 100) / 10;
  const mine = (node) => node instanceof Element && !!node.closest("#usageTraceBox");

  function where() {
    const open = Array.from(document.querySelectorAll('.modal, [id$="Modal"]'))
      .filter((m) => m.getClientRects().length > 0);
    const m = open[open.length - 1];
    if (m) {
      let a = m;
      while (a && a !== document.body && !a.id) a = a.parentElement;
      return (a && a.id) || "popout";
    }
    const tab = document.querySelector(".nav-link.active[data-tab]");
    return tab ? `tab:${tab.dataset.tab}` : "";
  }

  function push(kind, what, detail) {
    const t = performance.now();
    if (t - lastAct > 15000) buf.push([now(), "idle", where(), "", Math.round((t - lastAct) / 1000)]);
    lastAct = t;
    buf.push([now(), kind, where(), String(what || "").slice(0, 160), detail == null ? "" : detail]);
  }

  function describe(node) {
    if (!(node instanceof Element)) return "";
    const ctl = node.closest(
      "button, input, select, textarea, summary, label, a, [role=button], [data-tab], canvas, td, th, li");
    const e = ctl || node;
    const tag = e.tagName.toLowerCase();
    let anc = e, ancId = "";
    while (anc && anc !== document.body) {
      if (anc.id) { ancId = anc.id; break; }
      anc = anc.parentElement;
    }
    let label = "";
    if (tag !== "input" && tag !== "textarea" && tag !== "select" && tag !== "canvas") {
      label = (e.getAttribute("aria-label") || e.textContent || "").replace(/\s+/g, " ").trim().slice(0, 40);
    }
    if (e.id) return `#${e.id}${label && tag === "button" ? ` "${label}"` : ""}`;
    return `${ancId ? `#${ancId} ` : ""}${tag}${label ? ` "${label}"` : ""}`;
  }

  // A press inside a chart (Plotly svg, network canvas) is named by the chart.
  function chartOf(node) {
    const c = node.closest(".js-plotly-plot, canvas, svg");
    if (!c) return "";
    let a = c;
    while (a && a !== document.body && !a.id) a = a.parentElement;
    return `#${(a && a.id) || "chart"}`;
  }

  document.addEventListener("click", (ev) => {
    const t = ev.target;
    if (!(t instanceof Element) || mine(t)) return;
    if (t instanceof HTMLInputElement && (t.type === "checkbox" || t.type === "radio")) return;
    const chart = chartOf(t);
    if (chart && !t.closest("button, a, [role=button]")) push("plot", chart, ev.shiftKey ? "shift-click" : "click");
    else push("click", describe(t));
  }, true);

  document.addEventListener("change", (ev) => {
    const t = ev.target;
    if (!(t instanceof Element) || mine(t)) return;
    let detail = "";
    if (t instanceof HTMLInputElement) {
      if (t.type === "checkbox" || t.type === "radio") detail = t.checked ? "on" : "off";
      else if (t.type === "range" || t.type === "number") detail = String(t.value).slice(0, 16);
      else detail = `text(${String(t.value || "").length})`;
    } else if (t instanceof HTMLSelectElement) {
      detail = `option ${t.selectedIndex}`;
    } else if (t instanceof HTMLTextAreaElement) {
      detail = `text(${String(t.value || "").length})`;
    }
    push("change", describe(t), detail);
  }, true);

  // Shortcuts and navigation keys only, never what is typed in a field.
  document.addEventListener("keydown", (ev) => {
    const t = ev.target;
    if (mine(t)) return;
    const typing = t instanceof Element && t.closest("input, textarea, [contenteditable]");
    const special = ev.key.length > 1;
    if (["Shift", "Control", "Meta", "Alt"].includes(ev.key)) return;
    if ((ev.ctrlKey || ev.metaKey) && String(ev.key).toLowerCase() === "m") return;
    if (!(ev.ctrlKey || ev.metaKey || ev.altKey) && (typing ? !["Enter", "Escape", "Tab"].includes(ev.key) : !special)) return;
    const mods = (ev.ctrlKey ? "Ctrl+" : "") + (ev.metaKey ? "Cmd+" : "") + (ev.altKey ? "Alt+" : "");
    push("key", mods + (typing && !special ? "letter" : ev.key), typing ? "in field" : "");
  }, true);

  let scrollTimer = null;
  window.addEventListener("scroll", (ev) => {
    if (mine(ev.target)) return;
    clearTimeout(scrollTimer);
    scrollTimer = setTimeout(() => push("scroll", ev.target === document ? "page" : describe(ev.target), ""), 500);
  }, { passive: true, capture: true });

  window.addEventListener("error", (ev) => push("error", String(ev.message || "").slice(0, 120)));

  // --- storage: one record per batch, in this browser ---
  let dbp = null;
  function db() {
    if (!dbp) {
      dbp = new Promise((resolve, reject) => {
        const rq = indexedDB.open(KEY, 1);
        rq.onupgradeneeded = () => rq.result.createObjectStore("batches", { autoIncrement: true });
        rq.onsuccess = () => resolve(rq.result);
        rq.onerror = () => { dbp = null; reject(rq.error); };
      });
    }
    return dbp;
  }
  function flush() {
    if (!buf.length) return Promise.resolve();
    const batch = buf.splice(0, buf.length);
    const badge = document.getElementById("versionBadge");
    const rec = {
      session, start: startClock, at: new Date().toISOString(),
      version: badge ? badge.textContent.trim() : "",
      window: [window.innerWidth, window.innerHeight], events: batch,
    };
    return db().then((d) => new Promise((resolve) => {
      const tx = d.transaction("batches", "readwrite");
      tx.objectStore("batches").add(rec);
      tx.oncomplete = resolve;
      tx.onerror = () => { buf.unshift(...batch); resolve(); };
    })).catch(() => { buf.unshift(...batch); });
  }
  function all() {
    return db().then((d) => new Promise((resolve, reject) => {
      const rq = d.transaction("batches").objectStore("batches").getAll();
      rq.onsuccess = () => resolve(rq.result || []);
      rq.onerror = () => reject(rq.error);
    }));
  }
  setInterval(flush, 10000);
  window.addEventListener("pagehide", flush);
  document.addEventListener("visibilitychange", () => { if (document.hidden) flush(); });

  // --- the note box and the save button, bottom right ---
  function box() {
    const isMac = /Mac/i.test(navigator.platform || navigator.userAgent || "");
    const wrap = document.createElement("div");
    wrap.id = "usageTraceBox";
    wrap.style.cssText = "position:fixed;right:14px;bottom:14px;z-index:100000;display:flex;" +
      "flex-direction:column;align-items:flex-end;gap:4px;font-size:12px;font-family:inherit";
    const btnCss = "font:inherit;padding:3px 10px;border:1px solid #9ca3af;border-radius:6px;" +
      "background:#fff;color:#374151;cursor:pointer;box-shadow:0 1px 3px rgba(0,0,0,.12)";
    wrap.innerHTML =
      '<textarea rows="3" placeholder="' +
      (isMac ? "Press the microphone key (F5) and talk, or type." : "Press Win + H and talk, or type.") +
      ' Enter saves the note." style="display:none;width:300px;font:13px/1.4 inherit;font-family:inherit;' +
      'padding:6px 8px;border:1px solid #9ca3af;border-radius:6px;background:#fff;color:#1f2937;resize:none;' +
      'box-shadow:0 2px 8px rgba(0,0,0,.15)"></textarea>' +
      '<div style="display:flex;gap:6px;align-items:center">' +
      '<span data-role="msg" style="color:#6b7280"></span>' +
      '<button data-role="save" style="' + btnCss + '" title="Save everything recorded in this browser as one file: the controls you pressed, in order, and your notes. To stop recording, open the page once with ?trace=off at the end of the address.">Save usage trace</button>' +
      '<button data-role="note" style="' + btnCss + '" title="Write or dictate a comment about what you are doing. It is stored with its time, next to the controls you press. Shortcut: Ctrl + M.">Note</button>' +
      "</div>";
    document.body.appendChild(wrap);
    const ta = wrap.querySelector("textarea");
    const noteBtn = wrap.querySelector("[data-role=note]");
    const saveBtn = wrap.querySelector("[data-role=save]");
    const msg = wrap.querySelector("[data-role=msg]");
    let started = null, startedClock = "", n = 0;
    const open = () => { ta.style.display = ""; ta.focus(); requestAnimationFrame(() => ta.focus()); };
    const save = () => {
      const txt = ta.value.replace(/\s+/g, " ").trim();
      ta.value = "";
      if (document.activeElement === ta) ta.blur();
      ta.style.display = "none";
      if (txt) {
        buf.push([started == null ? now() : started, "note", where(), txt.slice(0, 4000), startedClock]);
        n += 1;
        noteBtn.textContent = `Note (${n} saved)`;
        flush();
      }
      started = null;
    };
    noteBtn.addEventListener("click", () => { if (ta.style.display === "none") open(); else save(); });
    ta.addEventListener("input", () => {
      if (started == null && ta.value.trim()) {
        started = now();
        startedClock = new Date().toTimeString().slice(0, 8);
      }
    });
    ta.addEventListener("keydown", (ev) => {
      if (ev.key === "Enter" && !ev.shiftKey) { ev.preventDefault(); save(); }
      else if (ev.key === "Escape") { ta.value = ""; save(); }
      ev.stopPropagation();
    });
    ta.addEventListener("blur", () => setTimeout(() => { if (document.activeElement !== ta) save(); }, 150));
    document.addEventListener("keydown", (ev) => {
      if ((ev.ctrlKey || ev.metaKey) && !ev.altKey && String(ev.key).toLowerCase() === "m") {
        ev.preventDefault();
        open();
      }
    });
    saveBtn.addEventListener("click", () => {
      flush().then(all).then((rows) => {
        const text = rows.map((r) => JSON.stringify(r)).join("\n") + "\n";
        const a = document.createElement("a");
        a.href = URL.createObjectURL(new Blob([text], { type: "application/x-ndjson" }));
        a.download = `correlate_usage_trace_${new Date().toISOString().slice(0, 10)}.jsonl`;
        document.body.appendChild(a);
        a.click();
        a.remove();
        setTimeout(() => URL.revokeObjectURL(a.href), 2000);
        msg.textContent = `Saved ${rows.length} batches`;
      }).catch(() => { msg.textContent = "Could not read the trace"; });
    });
  }
  if (document.body) box(); else document.addEventListener("DOMContentLoaded", box);
  window.__usageTrace = { flush, all, push };
})();
