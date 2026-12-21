/* POET web interface. */
(() => {
  "use strict";

  const $ = (sel, root = document) => root.querySelector(sel);
  const $$ = (sel, root = document) => Array.from(root.querySelectorAll(sel));
  const PREFS_KEY = "poet.prefs.v1";
  const MAP_WIDTH = 80;

  const state = {
    defaults: null,
    prefs: null,
    results: {}, // mode -> { data, rows, request, selected, sort, enzymes, cloning }
  };

  // ------------------------------------------------------------------ utils

  const escapeHtml = (s) =>
    String(s ?? "").replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" })[c]);

  const fmt = (v, digits = 2) => (typeof v === "number" ? v.toFixed(digits) : v ?? "");

  // True while text is selected: a click that ends a drag-selection must not
  // select a row (which re-renders the table and drops the selection) or copy.
  const selectingText = () => !(window.getSelection()?.isCollapsed ?? true);

  async function copyText(text) {
    try {
      await navigator.clipboard.writeText(text);
      return true;
    } catch {
      // Clipboard API unavailable (e.g. some desktop webviews): legacy fallback.
      const area = document.createElement("textarea");
      area.value = text;
      area.setAttribute("readonly", "");
      area.style.cssText = "position:fixed;top:0;left:0;opacity:0";
      document.body.append(area);
      area.select();
      let ok = false;
      try {
        ok = document.execCommand("copy");
      } catch {}
      area.remove();
      return ok;
    }
  }

  let toastTimer;
  function toast(message) {
    let el = $(".toast");
    if (!el) {
      el = document.createElement("div");
      el.className = "toast";
      el.setAttribute("role", "status");
      document.body.append(el);
    }
    el.textContent = message;
    el.classList.add("show");
    clearTimeout(toastTimer);
    toastTimer = setTimeout(() => el.classList.remove("show"), 1800);
  }

  // Sequence cells in result tables (marked data-copy-seq) copy themselves on click.
  // Capture phase: runs before row handlers that re-render the table.
  const COPY_ATTRS = 'data-copy-seq title="Click to copy"';
  document.addEventListener(
    "click",
    async (event) => {
      const cell = event.target instanceof Element && event.target.closest("[data-copy-seq]");
      if (!cell || selectingText()) return;
      const seq = cell.textContent.trim();
      if (!seq) return;
      toast((await copyText(seq)) ? `Copied ${seq}` : "Copy failed");
    },
    true,
  );

  async function api(path, body, { method = body ? "POST" : "GET", raw = false } = {}) {
    const response = await fetch(`/api${path}`, {
      method,
      headers: body ? { "Content-Type": "application/json" } : {},
      body: body ? JSON.stringify(body) : undefined,
    });
    if (!response.ok) {
      let message = `Request failed (${response.status})`;
      let data = null;
      try {
        data = await response.json();
        message = data.error || message;
      } catch { /* not JSON */ }
      throw Object.assign(new Error(message), { data });
    }
    return raw ? response : response.json();
  }

  function storageGet(key) {
    try {
      return JSON.parse(localStorage.getItem(key));
    } catch {
      return null;
    }
  }

  function storageSet(key, value) {
    try {
      localStorage.setItem(key, JSON.stringify(value));
    } catch { /* storage unavailable */ }
  }

  const clone = (obj) => JSON.parse(JSON.stringify(obj));

  function getPath(obj, path) {
    return path.split(".").reduce((o, k) => (o == null ? undefined : o[k]), obj);
  }

  function setPath(obj, path, value) {
    const keys = path.split(".");
    let o = obj;
    keys.slice(0, -1).forEach((k) => {
      if (o[k] == null || typeof o[k] !== "object") o[k] = {};
      o = o[k];
    });
    o[keys[keys.length - 1]] = value;
  }

  function readInput(el) {
    if (el.type === "checkbox") return el.checked;
    if (el.dataset.type === "bool") return el.value === "true";
    if (el.dataset.type === "int") return Number(el.value);
    if (el.dataset.type === "intlist") {
      const parts = el.value.split(/[\s,;]+/).filter(Boolean);
      if (!parts.length) return null;
      const nums = parts.map(Number);
      if (nums.some((n) => !Number.isInteger(n))) throw new Error("Exon boundaries must be whole numbers");
      return nums;
    }
    if (el.dataset.type === "list") return el.value.split(/[,\n]/).map((v) => v.trim()).filter(Boolean);
    if (el.type === "number") return el.value === "" ? null : Number(el.value);
    return el.value;
  }

  function writeInput(el, value) {
    if (value === undefined) return;
    if (el.type === "checkbox") el.checked = Boolean(value);
    else if (el.dataset.type === "bool") el.value = String(Boolean(value));
    else if (el.tagName === "SELECT" && ![...el.options].some((o) => o.value === String(value ?? ""))) return;
    else if (Array.isArray(value)) el.value = value.join(", ");
    else el.value = value ?? "";
    if (el.tagName === "TEXTAREA") updateLength(el);
  }

  // Fractions shown as percentages: data-percent="" always, data-percent="path" unless the
  // boolean at that path (a "% / sequences" unit switch) is true.
  const showsPercent = (el, values) =>
    el.dataset.percent !== undefined && (el.dataset.percent === "" || !getPath(values, el.dataset.percent));
  const tidy = (v) => Math.round(v * 1e6) / 1e6;

  function readForm(form) {
    const out = {};
    $$("[data-path]", form).forEach((el) => setPath(out, el.dataset.path, readInput(el)));
    $$("[data-percent]", form).forEach((el) => {
      const v = getPath(out, el.dataset.path);
      if (typeof v === "number" && showsPercent(el, out)) setPath(out, el.dataset.path, tidy(v / 100));
    });
    return out;
  }

  function fillForm(form, obj) {
    // Unit switches first, so percent fields know how to show their values.
    const all = $$("[data-path]", form);
    const values = { ...readForm(form) };
    all.forEach((el) => {
      const v = getPath(obj, el.dataset.path);
      if (v !== undefined) setPath(values, el.dataset.path, v);
    });
    all.forEach((el) => {
      const v = getPath(obj, el.dataset.path);
      writeInput(el, typeof v === "number" && showsPercent(el, values) ? tidy(v * 100) : v);
    });
    updateUnits(form);
  }

  // Number fields with a "% / sequences" switch: 0-100 % or whole numbers of sequences.
  function updateUnits(form) {
    $$("[data-percent]", form).forEach((el) => {
      if (el.dataset.percent === "") return;
      const sw = $(`[data-path="${el.dataset.percent}"]`, form);
      const percent = !sw || sw.value !== "true";
      el.max = percent ? "100" : "";
      el.step = percent ? "any" : "1";
      el.min = percent ? "0" : el.dataset.minCount ?? "0";
    });
  }

  function field(panel, path) {
    return $(`[data-path="${path}"]`, panel);
  }

  function setStatus(root, message, kind = "") {
    const el = $('[data-role="status"]', root);
    if (!el) return;
    el.innerHTML = message ? `<p class="msg ${kind}">${escapeHtml(message)}</p>` : "";
  }

  function cleanSequence(text) {
    let body = text.trim();
    if (body.startsWith(">")) {
      const lines = body.split(/\r?\n/);
      const end = lines.findIndex((l, i) => i > 0 && l.startsWith(">"));
      body = lines.slice(1, end === -1 ? undefined : end).join("");
    }
    return body.replace(/[\s\d-]/g, "");
  }

  function updateLength(textarea) {
    const label = $(`[data-len-for="${textarea.dataset.path}"]`, textarea.closest(".panel"));
    if (label) label.textContent = `${cleanSequence(textarea.value).length.toLocaleString()} ${label.dataset.unit || "bp"}`;
  }

  function reverseComplement(seq) {
    const map = {
      A: "T", C: "G", G: "C", T: "A", a: "t", c: "g", g: "c", t: "a",
      R: "Y", Y: "R", K: "M", M: "K", B: "V", V: "B", D: "H", H: "D",
    };
    return seq.split("").reverse().map((c) => map[c] || c).join("");
  }

  function download(filename, text, type = "text/plain") {
    // Desktop window (poet-primers serve --window): use a native save dialog.
    if (window.pywebview?.api?.save_file) {
      window.pywebview.api.save_file(filename, text);
      return;
    }
    const url = URL.createObjectURL(new Blob([text], { type }));
    const a = Object.assign(document.createElement("a"), { href: url, download: filename });
    document.body.append(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }

  async function busy(button, fn) {
    if (button) button.disabled = true;
    try {
      return await fn();
    } finally {
      if (button) button.disabled = false;
    }
  }

  // ------------------------------------------------------------ preferences

  function defaultPrefs() {
    const d = state.defaults;
    return {
      conditions: clone(d.conditions),
      gc: clone(d.pcr.gc),
      repeats: clone(d.pcr.repeats),
      bis_repeats: clone(d.bisulphite.repeats),
      cpg: clone(d.cpg),
    };
  }

  function loadPrefs() {
    const saved = storageGet(PREFS_KEY);
    const prefs = defaultPrefs();
    if (saved && typeof saved === "object") {
      for (const key of Object.keys(prefs)) Object.assign(prefs[key], saved[key] || {});
    }
    return prefs;
  }

  function initPrefs() {
    const panel = $("#tab-prefs");
    const form = $("form", panel);
    fillForm(form, state.prefs);
    form.addEventListener("change", () => {
      state.prefs = readForm(form);
      storageSet(PREFS_KEY, state.prefs);
      setStatus(panel, "Saved in this browser");
    });
    $('[data-action="reset-prefs"]', panel).addEventListener("click", () => {
      state.prefs = defaultPrefs();
      fillForm(form, state.prefs);
      storageSet(PREFS_KEY, state.prefs);
      setStatus(panel, "Defaults restored");
    });
  }

  // ------------------------------------------------------------------- tabs

  function initTabs() {
    const tabs = $$(".tabs [role=tab]");
    const show = (name) => {
      tabs.forEach((t) => t.setAttribute("aria-selected", String(t.dataset.tab === name)));
      $$(".panel").forEach((p) => (p.hidden = p.id !== `tab-${name}`));
      storageSet("poet.tab", name);
    };
    tabs.forEach((t) => t.addEventListener("click", () => show(t.dataset.tab)));
    const saved = storageGet("poet.tab");
    if (saved && $(`#tab-${saved}`)) show(saved);
  }

  // ---------------------------------------------------------- design panels

  const PAIR_COLUMNS = [
    ["Forward", "forward", "seq"],
    ["Pos", "forward_pos", "num"],
    ["Len", "forward_len", "num"],
    ["Tm", "forward_tm", "tm"],
    ["Reverse", "reverse", "seq"],
    ["Pos", "reverse_end", "num"],
    ["Len", "reverse_len", "num"],
    ["Tm", "reverse_tm", "tm"],
    ["Amp", "amplicon", "num"],
    ["Ext. dimer ΔG", "dimer_dg", "tm"],
    ["Full dimer ΔG", "full_dimer_dg", "tm"],
  ];
  const SEQ_COLUMNS = [
    ["Primer", "seq", "seq"],
    ["Pos", "pos", "num"],
    ["Len", "length", "num"],
    ["Tm", "tm", "tm"],
    ["Self-dimer ΔG", "dimer_dg", "tm"],
  ];

  function buildRequest(mode, form) {
    const values = readForm(form);
    const prefs = state.prefs;
    const settings = { ...values.settings };
    if (mode === "bisulphite") settings.repeats = prefs.bis_repeats;
    else {
      settings.gc = prefs.gc;
      settings.repeats = prefs.repeats;
    }
    const req = { settings, conditions: prefs.conditions };
    if (mode === "qpcr") {
      Object.assign(req, { mrna: values.mrna, genomic: values.genomic, exon_boundaries: values.exon_boundaries });
    } else if (mode === "sequencing") {
      Object.assign(req, { sequence: values.sequence, start: values.start, end: values.end });
    } else {
      const t = values.target;
      const anySet = Object.values(t).some((v) => v !== null);
      Object.assign(req, { sequence: values.sequence, target: anySet ? t : null, search: values.search });
    }
    return req;
  }

  function initDesignPanel(panel) {
    const mode = panel.dataset.mode;
    const form = $("form", panel);
    const d = state.defaults;
    fillForm(form, { settings: d[mode], search: "outwards" });
    state.results[mode] = { sort: null };

    form.addEventListener("submit", (event) => {
      event.preventDefault();
      runDesign(mode, panel, form, event.submitter);
    });

    $$("[data-action=features]", panel).forEach((btn) =>
      btn.addEventListener("click", () => busy(btn, () => findFeatures(panel, btn.dataset.kind))),
    );
    $('[data-action="clear-target"]', panel)?.addEventListener("click", () => {
      ["outer_start", "inner_start", "inner_end", "outer_end"].forEach((k) => (field(panel, `target.${k}`).value = ""));
    });
    $('[data-action="map-exons"]', panel)?.addEventListener("click", (e) => busy(e.currentTarget, () => mapExons(panel)));
    $('[data-action="export"]', panel).addEventListener("click", () => exportTable(mode));
  }

  async function runDesign(mode, panel, form, button) {
    let request;
    try {
      request = buildRequest(mode, form);
    } catch (err) {
      setStatus(panel, err.message, "error");
      return;
    }
    const result = state.results[mode];
    setStatus(panel, "Searching for primers…", "busy");
    $('[data-role="details"]', panel).hidden = true;
    await busy(button, async () => {
      try {
        const data = await api(`/design/${mode}`, request);
        Object.assign(result, { data, request, rows: data.pairs || data.primers, selected: null, sort: null, enzymes: null });
        if (data.target && mode !== "qpcr" && mode !== "sequencing") fillForm(form, { target: data.target });
        if (mode === "qpcr" && data.exon_boundaries) {
          field(panel, "exon_boundaries").value = data.exon_boundaries.join(", ");
          if (data.exons) renderExons(panel, data.exons);
        }
        setStatus(panel, data.messages.join(" · "), result.rows.length ? "" : "error");
        renderTable(mode, panel);
        renderOverview(mode, panel);
      } catch (err) {
        setStatus(panel, err.message, "error");
      }
    });
  }

  async function findFeatures(panel, kind) {
    const textarea = field(panel, panel.dataset.mode === "qpcr" ? "mrna" : "sequence");
    try {
      const data = await api("/features", { sequence: textarea.value, kind, cpg: state.prefs.cpg });
      if (!data.regions.length) {
        setStatus(panel, kind === "orf" ? "No open reading frame found" : "No CpG island found", "error");
        return;
      }
      const header = textarea.value.trim().startsWith(">") ? textarea.value.trim().split(/\r?\n/)[0] + "\n" : "";
      textarea.value = header + data.highlighted;
      updateLength(textarea);
      const t = data.target;
      if (panel.dataset.mode === "sequencing") {
        fillForm($("form", panel), { start: t.inner_start, end: t.inner_end });
      } else {
        fillForm($("form", panel), { target: t });
      }
      const label = kind === "orf" ? "ORF" : `${data.regions.length} CpG island(s)`;
      const desc = data.regions.map((r) => `${r.start}–${r.end}`).join(", ");
      setStatus(panel, `${label}: ${desc} (shown in upper case)`);
    } catch (err) {
      setStatus(panel, err.message, "error");
    }
  }

  async function mapExons(panel) {
    setStatus(panel, "Aligning mRNA to genomic sequence…", "busy");
    try {
      const data = await api("/exons", { mrna: field(panel, "mrna").value, genomic: field(panel, "genomic").value });
      field(panel, "exon_boundaries").value = data.boundaries.join(", ");
      renderExons(panel, data.exons);
      const tail = data.unaligned_tail ? ` (${data.unaligned_tail} unaligned bases at the 3′ end, e.g. poly-A)` : "";
      setStatus(panel, `Found ${data.exons.length} exons${tail}`);
    } catch (err) {
      setStatus(panel, err.message, "error");
    }
  }

  function renderExons(panel, exons) {
    $('[data-role="exons"]', panel).innerHTML = `<table><thead><tr><th>Exon</th><th>mRNA</th><th>Genomic</th><th>Length</th></tr></thead><tbody>${exons
      .map((e, i) => `<tr><td>${i + 1}</td><td>${e.mrna_start + 1}–${e.mrna_end}</td><td>${e.genomic_start + 1}–${e.genomic_end}</td><td>${e.mrna_end - e.mrna_start}</td></tr>`)
      .join("")}</tbody></table>`;
  }

  // ---------------------------------------------------------- results table

  function columnsFor(mode) {
    return mode === "sequencing" ? SEQ_COLUMNS : PAIR_COLUMNS;
  }

  function renderTable(mode, panel) {
    const result = state.results[mode];
    const rows = result.rows;
    const wrap = $('[data-role="table-wrap"]', panel);
    const actions = $('[data-role="table-actions"]', panel);
    wrap.hidden = actions.hidden = !rows.length;
    if (!rows.length) return;
    const total = result.data.total;
    $('[data-role="count"]', panel).textContent =
      `${total.toLocaleString()} ${mode === "sequencing" ? "primers" : "primer pairs"}` +
      (result.data.truncated ? ` (showing ${rows.length.toLocaleString()})` : "");

    const cols = columnsFor(mode);
    const table = $('[data-role="table"]', panel);
    const sort = result.sort;
    table.innerHTML =
      `<thead><tr>${cols
        .map(([label, , kind], i) => {
          const s = sort && sort.col === i ? (sort.dir > 0 ? "ascending" : "descending") : "none";
          return `<th scope="col" data-col="${i}" aria-sort="${s}" class="${kind === "seq" ? "seq" : "num"}">${escapeHtml(label)}</th>`;
        })
        .join("")}</tr></thead>` +
      `<tbody>${rows
        .map(
          (row, r) =>
            `<tr data-row="${r}" aria-selected="${result.selected === row}">${cols
              .map(([, key, kind]) => `<td ${kind === "seq" ? `class="seq" ${COPY_ATTRS}` : 'class="num"'}>${escapeHtml(kind === "tm" ? fmt(row[key]) : row[key])}</td>`)
              .join("")}</tr>`,
        )
        .join("")}</tbody>`;

    $$("th", table).forEach((th) =>
      th.addEventListener("click", () => {
        const col = Number(th.dataset.col);
        const key = cols[col][1];
        const dir = result.sort && result.sort.col === col ? -result.sort.dir : 1;
        result.sort = { col, dir };
        result.rows = [...result.rows].sort((a, b) => (a[key] < b[key] ? -dir : a[key] > b[key] ? dir : 0));
        renderTable(mode, panel);
      }),
    );
    $$("tbody tr", table).forEach((tr) =>
      tr.addEventListener("click", () => selectingText() || selectRow(mode, panel, result.rows[Number(tr.dataset.row)])),
    );
  }

  function exportTable(mode) {
    const result = state.results[mode];
    const cols = columnsFor(mode);
    const lines = [cols.map(([label]) => label).join("\t")];
    result.rows.forEach((row) => lines.push(cols.map(([, key]) => row[key]).join("\t")));
    download(`primers_${mode}.tsv`, lines.join("\n") + "\n", "text/tab-separated-values");
  }

  // ----------------------------------------------------------------- details

  function detailsRequest(mode, result) {
    const r = result.request;
    const req = {
      mode,
      sequence: mode === "qpcr" ? r.mrna : r.sequence,
      conditions: state.prefs.conditions,
      cpg: state.prefs.cpg,
      title: document.title,
    };
    if (mode === "sequencing") req.primer = result.selected;
    else req.pair = result.selected;
    if (mode === "pcr" && result.cloning) req.cloning = result.cloning;
    return req;
  }

  async function selectRow(mode, panel, row) {
    const result = state.results[mode];
    result.selected = row;
    $$('[data-role="table"] tbody tr', panel).forEach((tr) =>
      tr.setAttribute("aria-selected", String(result.rows[Number(tr.dataset.row)] === row)),
    );
    renderOverview(mode, panel);
    await refreshDetails(mode, panel);
  }

  async function refreshDetails(mode, panel) {
    const result = state.results[mode];
    const box = $('[data-role="details"]', panel);
    try {
      const data = await api("/details", detailsRequest(mode, result));
      if (mode === "pcr" && !result.enzymes) {
        const t = result.data.target;
        const region = cleanSequence(result.request.sequence).slice(t.outer_start, t.outer_end + 1);
        result.enzymes = await api("/enzymes", { region, exclude_found: true }).catch(() => []);
      }
      box.innerHTML = renderDetails(mode, result, data);
      box.hidden = false;
      bindDetails(mode, panel, box, data);
    } catch (err) {
      box.hidden = false;
      box.innerHTML = `<p class="msg error">${escapeHtml(err.message)}</p>`;
    }
  }

  function primerCard(name, cls, analysis, alt, altLabel) {
    if (!analysis) return "";
    const warnings = [];
    if (analysis.run) warnings.push("Contains a run of identical bases");
    if (analysis.repeat) warnings.push(`Contains a repeat (${escapeHtml(analysis.repeat)})`);
    return `<div class="primer-card">
      <div class="name">${name}</div>
      <div class="seq ${cls}">5′-${escapeHtml(analysis.seq)}-3′</div>
      ${alt ? `<div class="alt" title="${escapeHtml(altLabel)}">${escapeHtml(altLabel)}: 5′-${escapeHtml(alt)}-3′</div>` : ""}
      <dl class="stats">
        <div><dt>Tm</dt><dd>${fmt(analysis.tm)} °C</dd></div>
        <div><dt>Length</dt><dd>${analysis.length} nt</dd></div>
        <div><dt>GC</dt><dd>${fmt(analysis.gc, 0)} %</dd></div>
        <div><dt>ΔH°</dt><dd>${fmt(analysis.dh)} kcal/mol</dd></div>
        <div><dt>ΔS°</dt><dd>${fmt(analysis.ds)} eu</dd></div>
        <div><dt>ΔG°</dt><dd>${fmt(analysis.dg)} kcal/mol</dd></div>
      </dl>
      ${warnings.map((w) => `<p class="warning">${w}</p>`).join("")}
    </div>`;
  }

  function dimerList(title, dimers, emptyText) {
    const items = dimers.length
      ? dimers
          .map((d) => `<div class="dimer ${d.dg < -5 ? "strong" : ""}"><div>${escapeHtml(d.label)}: <span class="dg">${fmt(d.dg)} kcal/mol</span></div><pre>${escapeHtml(d.diagram)}</pre></div>`)
          .join("")
      : `<p class="muted">${emptyText}</p>`;
    return `<div><h3>${title}</h3><div class="dimers">${items}</div></div>`;
  }

  function analysisHtml(analysis, alts = {}, altLabel = "") {
    const temp = state.prefs.conditions.dimer_temp_c;
    return `
      ${analysis.errors.map((e) => `<p class="msg error">${escapeHtml(e)}</p>`).join("")}
      <div class="primer-cards">
        ${primerCard("Forward primer", "fwd", analysis.forward, alts.forward, altLabel)}
        ${primerCard("Reverse primer", "rev", analysis.reverse, alts.reverse, altLabel)}
      </div>
      ${dimerList(`Extensible 3′ primer-dimers at ${temp} °C`, analysis.extensible, "None found")}
      ${dimerList("More stable non-extensible dimers", analysis.non_extensible, "None found")}`;
  }

  function blastUrl(primers) {
    const query = primers.filter(([, s]) => s).map(([n, s]) => `>${n}\n${s}`).join("\n");
    const params = new URLSearchParams({ PAGE_TYPE: "BlastSearch", PROGRAM: "blastn", QUERY: query, WORD_SIZE: "7", EXPECT: "1000" });
    return `https://blast.ncbi.nlm.nih.gov/Blast.cgi?${params}`;
  }

  function renderDetails(mode, result, data) {
    const row = result.selected;
    const title =
      mode === "sequencing"
        ? `Primer at ${row.pos}`
        : `Pair: ${row.forward_pos}–${row.reverse_end} · ${row.amplicon} bp amplicon`;
    const alts = data.cloned || data.degenerate || {};
    const altLabel = data.cloned ? "With cloning tail" : data.degenerate ? "Degenerate (CpG)" : "";
    const blast = blastUrl([["forward", row.forward || row.seq], ["reverse", row.reverse]]);
    return `
      <div class="detail-head">
        <h2>${escapeHtml(title)}</h2><span class="spacer"></span>
        <button type="button" class="btn ghost small" data-action="copy">Copy primers</button>
        <button type="button" class="btn ghost small" data-action="report">Download report</button>
        <a class="btn ghost small" href="${escapeHtml(blast)}" target="_blank" rel="noopener noreferrer">BLAST at NCBI ↗</a>
      </div>
      ${analysisHtml(data.analysis, alts, altLabel)}
      ${mode === "pcr" ? cloningHtml(result) : ""}
      <div>
        <h3>Sequence map</h3>
        <div class="legend">
          <span style="--c: var(--fwd)">Forward primer</span>
          ${mode === "sequencing" ? "" : '<span style="--c: var(--rev)">Reverse primer</span>'}
          ${mode === "pcr" || mode === "bisulphite" ? '<span style="--c: var(--inner)">Inner range</span><span style="--c: var(--outer)">Outer range</span>' : ""}
          <span style="--c: var(--feature-alt)">${mode === "bisulphite" ? "CpG island" : "ORF"}</span>
          ${mode === "bisulphite" ? '<span style="--c: var(--cpg)">CpG</span>' : ""}
          ${mode === "qpcr" ? '<span style="--c: var(--cpg)">Exon junction</span>' : ""}
        </div>
        <div class="seqmap">${renderMap(mode, result, data)}</div>
      </div>`;
  }

  function cloningHtml(result) {
    const c = result.cloning || { anchor: state.defaults.anchor, forward_enzyme: "", reverse_enzyme: "", forward_frame: null, reverse_frame: null };
    const options = (selected) =>
      `<option value="">none</option>` +
      (result.enzymes || [])
        .map((e) => `<option value="${escapeHtml(e.name)}" ${e.name === selected ? "selected" : ""}>${escapeHtml(e.name)} – ${escapeHtml(e.pattern)}</option>`)
        .join("");
    const frames = (selected) =>
      `<option value="">ignore frame</option>` + [0, 1, 2].map((f) => `<option value="${f}" ${selected === f ? "selected" : ""}>${f === 0 ? "in frame" : `+${f}`}</option>`).join("");
    return `<form class="cloning" data-role="cloning">
      <h3>Cloning sites</h3>
      <p class="help">Restriction sites that don't cut the amplicon, plus a 5′ anchor.</p>
      <div class="grid">
        <label class="field"><span>Forward site</span><select name="forward_enzyme">${options(c.forward_enzyme)}</select></label>
        <label class="field"><span>Frame</span><select name="forward_frame">${frames(c.forward_frame)}</select></label>
        <label class="field"><span>Reverse site</span><select name="reverse_enzyme">${options(c.reverse_enzyme)}</select></label>
        <label class="field"><span>Frame</span><select name="reverse_frame">${frames(c.reverse_frame)}</select></label>
        <label class="field"><span>5′ anchor</span><input name="anchor" class="mono" value="${escapeHtml(c.anchor)}"></label>
      </div>
    </form>`;
  }

  function bindDetails(mode, panel, box, data) {
    const result = state.results[mode];
    const row = result.selected;
    $('[data-action="copy"]', box).addEventListener("click", async (e) => {
      const alts = data.cloned || data.degenerate || {};
      const fwd = alts.forward || row.forward || row.seq;
      const rev = alts.reverse || row.reverse;
      const text = rev ? `${fwd}\t${rev}` : fwd;
      try {
        await navigator.clipboard.writeText(text);
        e.target.textContent = "Copied";
      } catch {
        window.prompt("Copy the primers:", text);
      }
    });
    $('[data-action="report"]', box).addEventListener("click", (e) =>
      busy(e.target, async () => {
        try {
          const response = await api("/report", detailsRequest(mode, result), { raw: true });
          const name = (response.headers.get("Content-Disposition") || "").match(/filename="([^"]+)"/);
          download(name ? name[1] : "primer_report.txt", await response.text());
        } catch (err) {
          setStatus(panel, err.message, "error");
        }
      }),
    );
    const cloning = $('[data-role="cloning"]', box);
    if (cloning) {
      cloning.addEventListener("change", () => {
        const f = new FormData(cloning);
        const frame = (v) => (v === "" ? null : Number(v));
        result.cloning = {
          forward_enzyme: f.get("forward_enzyme"),
          reverse_enzyme: f.get("reverse_enzyme"),
          anchor: f.get("anchor").toUpperCase().replace(/[^ACGT]/g, ""),
          forward_frame: frame(f.get("forward_frame")),
          reverse_frame: frame(f.get("reverse_frame")),
        };
        refreshDetails(mode, panel);
      });
      cloning.addEventListener("submit", (e) => e.preventDefault());
    }
  }

  // ------------------------------------------------------------ sequence map

  function renderMap(mode, result, data) {
    const m = data.map;
    const seq = m.sequence;
    const n = seq.length;
    const cls = Array.from({ length: n }, () => []);
    const mark = (start, end, c) => {
      for (let i = Math.max(0, start); i < Math.min(n, end); i++) cls[i].push(c);
    };
    data.regions.forEach((r) => mark(r.start, r.end, "s-feature"));
    const t = result.data.target;
    if (t && t.outer_start != null && (mode === "pcr" || mode === "bisulphite")) {
      mark(t.outer_start, t.outer_end + 1, "s-outer");
      mark(t.inner_start, t.inner_end + 1, "s-inner");
    }
    if (mode === "bisulphite") {
      for (let i = 0; i < n - 1; i++) if ((seq[i] === "C" || seq[i] === "c") && (seq[i + 1] === "G" || seq[i + 1] === "g")) mark(i, i + 2, "s-mark");
    }
    if (mode === "qpcr") (result.data.exon_boundaries || []).forEach((b) => mark(b - 1, b + 1, "s-mark"));
    const row = result.selected;
    if (mode === "sequencing") mark(row.pos, row.pos + row.length, "s-fwd");
    else {
      mark(row.forward_pos, row.forward_pos + row.forward_len, "s-fwd");
      mark(row.reverse_end - row.reverse_len + 1, row.reverse_end + 1, "s-rev");
    }

    const priority = ["s-fwd", "s-rev", "s-mark", "s-inner", "s-outer"];
    const classOf = (i) => {
      const c = cls[i];
      const main = priority.find((p) => c.includes(p)) || "";
      return [main, c.includes("s-feature") && main !== "s-fwd" && main !== "s-rev" && main !== "s-mark" ? "s-feature" : ""].filter(Boolean).join(" ");
    };

    const blocks = [];
    for (let start = 0; start < n; start += MAP_WIDTH) {
      const end = Math.min(start + MAP_WIDTH, n);
      let seqHtml = "";
      let runStart = start;
      for (let i = start + 1; i <= end; i++) {
        if (i === end || classOf(i) !== classOf(runStart)) {
          const c = classOf(runStart);
          const text = escapeHtml(seq.slice(runStart, i));
          seqHtml += c ? `<span class="${c}">${text}</span>` : text;
          runStart = i;
        }
      }
      const slice = (line) => escapeHtml((line || "").slice(start, end).replace(/\s+$/, ""));
      blocks.push(
        `<div class="block"><div class="ruler">${slice(m.ruler)}</div>` +
          `<div class="primers">${slice(m.primers) || " "}</div>` +
          `<div>${seqHtml}</div>` +
          `<div class="feat">${slice(m.features) || " "}</div></div>`,
      );
    }
    return blocks.join("");
  }

  // --------------------------------------------------------------- overview

  function renderOverview(mode, panel) {
    const svg = $('[data-role="overview"]', panel);
    const result = state.results[mode];
    const n = result.data && result.data.length;
    if (!n) {
      svg.toggleAttribute("hidden", true);
      return;
    }
    svg.toggleAttribute("hidden", false);
    const W = svg.clientWidth || 800;
    svg.setAttribute("viewBox", `0 0 ${W} 62`);
    const pad = 14;
    const x = (pos) => pad + (Math.max(0, Math.min(pos, n)) / n) * (W - 2 * pad);
    const parts = [`<rect class="dna" x="${pad}" y="26" width="${W - 2 * pad}" height="10" rx="3"/>`];
    const t = result.data.target;
    if (t && t.outer_start != null && (mode === "pcr" || mode === "bisulphite")) {
      parts.push(`<rect class="outer" x="${x(t.outer_start)}" y="20" width="${Math.max(1, x(t.outer_end) - x(t.outer_start))}" height="22" rx="3"/>`);
      parts.push(`<rect class="inner" x="${x(t.inner_start)}" y="23" width="${Math.max(1, x(t.inner_end) - x(t.inner_start))}" height="16" rx="2"/>`);
    }
    if (mode === "qpcr") (result.data.exon_boundaries || []).forEach((b) => parts.push(`<line class="boundary" x1="${x(b)}" x2="${x(b)}" y1="18" y2="44"/>`));
    if (mode === "sequencing") {
      result.rows.forEach((p) => parts.push(`<path class="fwd" d="M${x(p.pos)} 14 l7 4 l-7 4 z" opacity="${p === result.selected ? 1 : 0.45}"/>`));
    } else if (result.selected) {
      const p = result.selected;
      parts.push(`<path class="fwd" d="M${x(p.forward_pos)} 12 h${Math.max(4, x(p.forward_pos + p.forward_len) - x(p.forward_pos))} l5 5 h-${Math.max(4, x(p.forward_pos + p.forward_len) - x(p.forward_pos)) + 5} z"/>`);
      const rs = x(p.reverse_end - p.reverse_len + 1);
      const rw = Math.max(4, x(p.reverse_end) - rs);
      parts.push(`<path class="rev" d="M${rs - 5} 45 h${rw + 5} v5 h-${rw} z"/>`);
    }
    parts.push(`<text x="${pad}" y="58">0</text><text x="${W - pad}" y="58" text-anchor="end">${n.toLocaleString()} bp</text>`);
    svg.innerHTML = parts.join("");
  }

  // ---------------------------------------------------------- analysis tab

  function initAnalysis() {
    const panel = $("#tab-analyse");
    const form = $("form", panel);
    form.addEventListener("submit", async (event) => {
      event.preventDefault();
      const values = readForm(form);
      const box = $('[data-role="details"]', panel);
      setStatus(panel, "");
      await busy(event.submitter, async () => {
        try {
          const data = await api("/analyse", { ...values, conditions: state.prefs.conditions, repeats: state.prefs.repeats });
          const blast = blastUrl([["forward", data.forward?.seq], ["reverse", data.reverse?.seq]]);
          box.innerHTML = `<div class="detail-head"><h2>Primer analysis</h2><span class="spacer"></span>
            <a class="btn ghost small" href="${escapeHtml(blast)}" target="_blank" rel="noopener noreferrer">BLAST at NCBI ↗</a></div>
            ${analysisHtml(data)}`;
          box.hidden = false;
        } catch (err) {
          box.hidden = true;
          setStatus(panel, err.message, "error");
        }
      });
    });
  }

  // ------------------------------------------------------------ duplex Tm

  const DUPLEX_KEY = "poet.duplex.v1";
  const DUPLEX_SITE_KEY = "poet.duplex.site.v1";
  const GAP = "-";
  const PARAM_LABELS = {
    santalucia1998: "SantaLucia 1998", santalucia2004: "SantaLucia & Hicks 2004", sugimoto1996: "Sugimoto 1996",
    breslauer1986: "Breslauer 1986", chen2012: "Chen 2012", xia1998: "Xia 1998", freier1986: "Freier 1986",
    sugimoto1995: "Sugimoto 1995", banerjee2020: "Banerjee 2020", xiang2022: "Xiang 2022",
  };
  const PAIR_NAMES = {
    match: "Watson–Crick pair", wobble: "G·U wobble pair", inosine: "inosine pair", mismatch: "mismatch", unpaired: "unpaired",
    bulge: "bulge (unpaired base)",
  };

  // A binding site as the API writes it: the 3'→5' layout (one character per oligo base plus
  // a dangling position at each end) with extra target bases, between two oligo bases, in
  // lower case. `ins` maps the oligo position (0-based) the extra bases follow to the bases.
  function splitSite(site) {
    const layout = [];
    const ins = {};
    for (const ch of site) {
      if (ch >= "a" && ch <= "z") {
        const after = layout.length - 2;
        ins[after] = (ins[after] ?? "") + ch.toUpperCase();
      } else layout.push(ch);
    }
    return { layout: layout.join(""), ins };
  }

  function joinSite(layout, ins) {
    return [...layout].map((ch, c) => ch + (ins[c - 1] ?? "").toLowerCase()).join("");
  }

  // The target strand 5'→3' of a binding site.
  const siteStrand = (site) => [...site.replace(/-/g, "").toUpperCase()].reverse().join("");

  // Pair kinds of an oligo on a layout: unpaired at the ends, bulges inside.
  function pairKinds(oligo, layout, hybrid) {
    const core = layout.slice(1, -1);
    const first = core.search(/[^-]/), last = core.length - 1 - [...core].reverse().join("").search(/[^-]/);
    return [...oligo].map((b, i) =>
      core[i] === GAP ? (i > first && i < last ? "bulge" : "unpaired") : pairKind(b, core[i], hybrid));
  }
  const chemOf = (hybrid) => hybrid.split("/");
  const chemTag = (chem, role = "") =>
    `<span class="chem-tag ${chem}">${chem.toUpperCase()}${role ? `<small>${role}</small>` : ""}</span>`;

  // Target base pairing with an oligo base, in the target's chemistry.
  function complementBase(base, targetChem) {
    const comp = { A: "T", C: "G", G: "C", T: "A", U: "A", I: "C" }[base];
    return targetChem === "rna" && comp === "T" ? "U" : comp;
  }

  function pairKind(oligoBase, targetBase, hybrid) {
    if (targetBase === GAP) return "unpaired";
    if (oligoBase === "I") return "inosine";
    const [, tc] = chemOf(hybrid);
    if (complementBase(oligoBase, tc) === targetBase) return "match";
    if (hybrid === "rna/rna" && [oligoBase, targetBase].sort().join("") === "GU") return "wobble";
    return "mismatch";
  }

  function bondHtml(kind, oligoBase) {
    if (kind === "unpaired" || kind === "bulge") return "";
    if (kind === "mismatch") return '<span class="x" aria-hidden="true">×</span>';
    const n = kind === "match" && "GC".includes(oligoBase) ? 3 : 2;
    return "<i></i>".repeat(n);
  }

  function curveSvg(data, width) {
    const W = Math.max(320, width || 700), H = 230;
    const left = 40, right = 14, top = 26, bottom = 30;
    const pw = W - left - right, ph = H - top - bottom;
    const pts = data.curve;
    const t0 = pts[0].t, t1 = pts[pts.length - 1].t;
    const x = (t) => left + ((t - t0) / (t1 - t0)) * pw;
    const y = (f) => top + ph * (1 - f);
    const yTicks = [0, 0.5, 1]
      .map((f) => `<line class="grid" x1="${left}" x2="${left + pw}" y1="${y(f)}" y2="${y(f)}"/><text x="${left - 5}" y="${y(f) + 3.5}" text-anchor="end">${f.toFixed(1)}</text>`)
      .join("");
    const xTicks = [];
    for (let t = Math.ceil(t0 / 10) * 10; t <= t1; t += 10) {
      xTicks.push(`<line class="grid" x1="${x(t)}" x2="${x(t)}" y1="${top}" y2="${top + ph}"/><text x="${x(t)}" y="${top + ph + 14}" text-anchor="middle">${t}</text>`);
    }
    const line = (points) => points.map((p, i) => `${i ? "L" : "M"}${x(p.t).toFixed(1)} ${y(p.fraction).toFixed(1)}`).join("");
    const area = `${line(pts)}L${x(t1).toFixed(1)} ${y(0)}L${x(t0).toFixed(1)} ${y(0)}Z`;
    const marker = (tm, cls, label) => {
      if (tm < t0 || tm > t1) return "";
      const flip = x(tm) > left + pw - 110;
      return `<line class="tm-line ${cls}" x1="${x(tm)}" x2="${x(tm)}" y1="${top}" y2="${top + ph}"/><circle class="tm-dot ${cls}" cx="${x(tm)}" cy="${y(0.5)}" r="4"/>
        <text class="tm-label ${cls}" x="${x(tm) + (flip ? -7 : 7)}" y="${y(0.5) - 8}" text-anchor="${flip ? "end" : "start"}">${label} ${tm.toFixed(1)} °C</text>`;
    };
    const perfect = data.perfect && data.perfect_curve.length
      ? `<path class="curve perfect" d="${line(data.perfect_curve)}"/>${marker(data.perfect.tm, "perfect", "perfect")}`
      : "";
    const legend = data.perfect
      ? `<g class="legend" transform="translate(${left + pw - 210} 8)"><line class="curve" x1="0" x2="18" y1="0" y2="0"/><text x="23" y="3.5">this binding site</text>
         <line class="curve perfect" x1="118" x2="136" y1="0" y2="0"/><text x="141" y="3.5">perfect match</text></g>`
      : "";
    return `<svg class="curve-plot" viewBox="0 0 ${W} ${H}" height="${H}" role="img" aria-label="Melting curve">
      <defs><linearGradient id="curve-fill" x1="0" x2="0" y1="0" y2="1"><stop offset="0" stop-color="var(--accent)" stop-opacity=".22"/><stop offset="1" stop-color="var(--accent)" stop-opacity="0"/></linearGradient></defs>
      ${yTicks}${xTicks.join("")}<path class="curve-area" d="${area}"/>${perfect}<path class="curve" d="${line(pts)}"/>${marker(data.thermo.tm, "", "Tm")}${legend}
      <text x="${left + pw / 2}" y="${H - 3}" text-anchor="middle">temperature (°C)</text>
      <text transform="translate(11 ${top + ph / 2}) rotate(-90)" text-anchor="middle">fraction in duplex</text></svg>`;
  }

  // Opens an oligo and its binding site in the Duplex Tm tab (set by initDuplex).
  let openInDuplex = () => {};

  function initDuplex() {
    const panel = $("#tab-duplex");
    const form = $("form", panel);
    const box = $('[data-role="details"]', panel);
    const hybridInput = field(panel, "hybrid");
    let result = null;
    // Edited binding site (3'→5', oligo length + 2, extra target bases in lower case) for
    // `site.oligo`; "" is the perfect complement. `strand` is the binding strand it stands for.
    let site = { oligo: "", target: "", strand: null };
    // Earlier binding sites (for Undo), and the last result that calculated.
    let history = [];
    let lastGood = null;
    const savedSite = storageGet(DUPLEX_SITE_KEY);
    if (savedSite && typeof savedSite.oligo === "string" && typeof savedSite.target === "string") site = savedSite;

    const prefsConditions = () => {
      const { oligo_nm, monovalent_mm, mg_mm, dntp_mm } = state.prefs.conditions;
      return { oligo_nm, monovalent_mm, mg_mm, dntp_mm };
    };
    // The salt correction method is a global preference, not a field of this tab.
    const saltCorrection = () => state.prefs.conditions.salt_correction ?? state.defaults.conditions.salt_correction;
    fillForm(form, {
      sequence: "", hybrid: "dna/dna", dna_params: "santalucia1998", rna_params: "chen2012",
      rna_dna_params: "sugimoto1995", opposite: "C", dmso_percent: 0, conditions: prefsConditions(),
    });
    const saved = storageGet(DUPLEX_KEY);
    if (saved && typeof saved === "object") fillForm(form, saved);
    if (!/^(dna|rna)\/(dna|rna)$/.test(hybridInput.value)) hybridInput.value = "dna/dna";

    const save = () => storageSet(DUPLEX_KEY, readForm(form));
    const saveSite = () => storageSet(DUPLEX_SITE_KEY, { ...site, strand: synced });
    const normalisedOligo = () => field(panel, "sequence").value.replace(/\s/g, "").toUpperCase();

    // ---- binding strand (5'→3'): the oligo's reverse complement until edited
    const strandField = field(panel, "binding_strand");
    const strandState = $('[data-role="strand-state"]', panel);
    const targetChem = () => chemOf(hybridInput.value)[1];
    const normStrand = (value) => {
      const v = value.replace(/\s/g, "").toUpperCase();
      return targetChem() === "rna" ? v.replace(/T/g, "U") : v.replace(/U/g, "T");
    };
    const reverseComplement = (opposite = field(panel, "opposite").value) => {
      const tc = targetChem();
      const partner = tc === "rna" && opposite === "T" ? "U" : opposite;
      return [...normalisedOligo()].reverse().map((b) => (b === "I" ? partner : complementBase(b, tc) ?? b)).join("");
    };
    // The binding strand the current binding site stands for: no new alignment needed.
    let synced = site.target && site.oligo === normalisedOligo() && typeof site.strand === "string" ? normStrand(site.strand) : null;
    const showStrandState = () => {
      const strand = normStrand(strandField.value);
      const plain = !strand || strand === reverseComplement();
      strandState.textContent = plain ? "reverse complement" : strand === synced ? "aligned" : "edited";
      strandState.classList.toggle("custom", !plain);
    };
    const setStrand = (value) => {
      strandField.value = value;
      save();
      showStrandState();
    };
    if (!strandField.value.trim()) strandField.value = reverseComplement();
    // A binding strand that is not the reverse complement stays in view.
    if (normStrand(strandField.value) !== reverseComplement()) strandField.closest("details").open = true;
    showStrandState();
    field(panel, "sequence").addEventListener("input", () => setStrand(reverseComplement()));
    strandField.addEventListener("input", showStrandState);
    $('[data-action="strand-revcomp"]', panel).addEventListener("click", () => {
      setStrand(reverseComplement());
      if (result) run(null);
    });
    let lastOpposite = field(panel, "opposite").value;

    // Strand chemistry toggles, the parameter set that applies, and RNA inosines (only I·C).
    const syncHybrid = () => {
      const hybrid = hybridInput.value;
      const [oc, tc] = chemOf(hybrid);
      $$(".strand-pick", panel).forEach((row) => {
        const chem = row.dataset.strand === "oligo" ? oc : tc;
        row.dataset.chem = chem;
        $$(".chem-btn", row).forEach((b) => b.setAttribute("aria-checked", String(b.dataset.chem === chem)));
      });
      const kind = oc === tc ? hybrid : "hybrid";
      $$("[data-params]", panel).forEach((el) => (el.hidden = el.dataset.params !== kind));
      const opposite = field(panel, "opposite");
      $$("option", opposite).forEach((o) => (o.disabled = hybrid === "rna/rna" && o.value !== "C"));
      if (opposite.selectedOptions[0]?.disabled) opposite.value = "C";
    };
    $$(".strand-pick", panel).forEach((row) =>
      $$(".chem-btn", row).forEach((button) =>
        button.addEventListener("click", () => {
          const [oc, tc] = chemOf(hybridInput.value);
          hybridInput.value = row.dataset.strand === "oligo" ? `${button.dataset.chem}/${tc}` : `${oc}/${button.dataset.chem}`;
          syncHybrid();
          strandField.value = normStrand(strandField.value);
          if (synced) synced = normStrand(synced);
          save();
          showStrandState();
          if (result) run(null);
        }),
      ),
    );
    syncHybrid();
    form.addEventListener("input", save);
    form.addEventListener("change", save);
    $('[data-action="duplex-prefs"]', panel).addEventListener("click", () => {
      fillForm(form, { conditions: prefsConditions() });
      save();
      if (result) run(null);
    });

    const tile = (label, value, note = "", cls = "") =>
      `<div class="tile ${cls}"><span class="label">${label}</span><span class="value">${value}</span>${note ? `<span class="note">${note}</span>` : ""}</div>`;

    // ---- binding site view
    const CELL = 28;

    function siteHtml(data, problem = null) {
      const [oc, tc] = chemOf(data.hybrid);
      const bad = new Set(problem?.columns ?? []);
      const badIns = new Set(problem?.insertions ?? []);
      const flag = (c) => (bad.has(c) ? " bad" : "") + (data.target[c] !== data.complement[c] ? " edited" : "");
      const n = data.oligo.length;
      const target = data.target;
      const ins = Object.fromEntries(data.insertions.map((x) => [x.after, x.bases]));
      const firstPaired = target.slice(1, -1).search(/[^-]/);
      const lastPaired = n - 1 - [...target.slice(1, -1)].reverse().join("").search(/[^-]/);
      // Visual column of each layout column (extra target bases take columns of their own).
      const vis = [];
      let cols = 0;
      for (let c = 0; c < n + 2; c++) {
        vis[c] = cols++;
        cols += (ins[c - 1] ?? "").length;
      }
      let ruler = "", oligo = "", bonds = "", strand = "";
      for (let c = 0; c < n + 2; c++) {
        const i = c - 1;
        const flank = c === 0 || c === n + 1;
        const t = target[c];
        ruler += `<span class="dx-num">${!flank && (i === 0 || (i + 1) % 5 === 0) ? i + 1 : ""}</span>`;
        if (flank) {
          oligo += '<span class="dx-cell"></span>';
          bonds += '<span class="dx-bond"></span>';
          const end = c === 0 ? firstPaired === 0 : lastPaired === n - 1;
          const where = c === 0 ? "past the oligo's 5′ end" : "past the oligo's 3′ end";
          strand += t === GAP
            ? (end ? `<button type="button" class="dx-cell dx-base slot" data-col="${c}" title="Add a dangling target base ${where}">+</button>` : '<span class="dx-cell"></span>')
            : `<button type="button" class="dx-cell dx-base ${tc} dangle${flag(c)}" data-col="${c}" title="Dangling base ${where}">${t}</button>`;
        } else {
          const b = data.oligo[i];
          const kind = data.pairs[i];
          oligo += `<span class="dx-cell dx-base ${oc} k-${kind}${b === "I" ? " ino" : ""}" title="${b}${i + 1}${kind === "bulge" ? ": bulge" : ""}">${b}</span>`;
          bonds += `<span class="dx-bond k-${kind}${bad.has(c) ? " bad" : ""}" title="${b}${i + 1}·${t === GAP ? "–" : t}: ${PAIR_NAMES[kind]}">${bondHtml(kind, b)}</span>`;
          strand += t === GAP
            ? `<button type="button" class="dx-cell dx-base slot${kind === "bulge" ? " k-bulge" : ""}${flag(c)}" data-col="${c}" title="${kind === "bulge" ? "Bulge" : "Unpaired"}: no target base opposite ${b}${i + 1}">·</button>`
            : `<button type="button" class="dx-cell dx-base ${tc} k-${kind}${flag(c)}" data-col="${c}" title="${PAIR_NAMES[kind]} opposite ${b}${i + 1}: click to change">${t}</button>`;
        }
        [...(ins[i] ?? "")].forEach((base, k) => {
          ruler += '<span class="dx-num"></span>';
          oligo += '<span class="dx-cell"></span>';
          bonds += '<span class="dx-bond"></span>';
          strand += `<button type="button" class="dx-cell dx-base ${tc} ins${badIns.has(i) ? " bad" : ""}" data-ins="${i}:${k}" title="Extra target base (bulge) between ${data.oligo[i]}${i + 1} and ${data.oligo[i + 1]}${i + 2}: click to change or remove">${base}</button>`;
        });
      }
      const span = (from, to) => `style="left:${vis[from] * CELL + CELL / 2}px;width:${(vis[to] - vis[from]) * CELL}px"`;
      const tFirst = target.search(/[^-]/), tLast = target.length - 1 - [...target].reverse().join("").search(/[^-]/);
      const row = (cls, label, cells, end, backbone = "") =>
        `<div class="dx-row ${cls}"><span class="dx-lab">${label}</span><span class="dx-cells" style="width:${cols * CELL}px">${backbone}${cells}</span><span class="dx-end">${end}</span></div>`;
      const custom = data.site !== data.complement;
      return `<div class="duplex-site">
        <div class="dx-head"><h3>Binding site</h3>
          <span class="dx-summary">${data.mismatches ? `<span class="pill bad">${data.mismatches} mismatch${data.mismatches === 1 ? "" : "es"}</span>` : ""}
          ${data.pairs.includes("wobble") ? `<span class="pill wob">${data.pairs.filter((p) => p === "wobble").length} G·U</span>` : ""}
          ${data.bulges.length ? `<span class="pill bad">${data.bulges.length} bulge${data.bulges.length === 1 ? "" : "s"}</span>` : ""}
          ${data.pairs.includes("unpaired") ? `<span class="pill">${data.pairs.filter((p) => p === "unpaired").length} unpaired</span>` : ""}
          ${data.target[0] !== GAP || data.target[n + 1] !== GAP ? `<span class="pill">dangling end${data.target[0] !== GAP && data.target[n + 1] !== GAP ? "s" : ""}</span>` : ""}
          ${!custom ? '<span class="pill good">perfect match</span>' : ""}</span>
          <span class="spacer"></span>
          <button type="button" class="btn ghost small" data-action="site-undo" ${history.length ? "" : "disabled"} title="Undo the last change to the binding site">↶ Undo</button>
          <button type="button" class="btn ghost small" data-action="site-reset" ${custom ? "" : "disabled"}>Reset to perfect match</button></div>
        ${problem ? `<div class="site-warning" role="alert">
          <span class="sw-icon" aria-hidden="true">!</span>
          <div class="sw-body"><strong>This binding site can't be calculated.</strong> ${escapeHtml(problem.message)}.
            ${bad.size || badIns.size ? "The bases involved are outlined in red; change one of them, or:" : ""}
            <div class="sw-actions">
              ${history.length ? '<button type="button" class="btn small" data-action="site-undo">↶ Undo last change</button>' : ""}
              ${[...bad].some((c) => data.target[c] !== data.complement[c]) || badIns.size ? '<button type="button" class="btn small" data-action="site-revert">Set outlined bases back to the perfect match</button>' : ""}
            </div></div></div>` : ""}
        <div class="dx-scroll">
          ${row("ruler", "", ruler, "")}
          ${row(`strand ${oc}`, `${chemTag(oc, "oligo")}<b>5′</b>`, oligo, "<b>3′</b>", `<span class="dx-backbone" ${span(1, n)}></span>`)}
          ${row("bonds", "", bonds, "")}
          ${row(`strand ${tc} target`, `${chemTag(tc, "target")}<b>3′</b>`, strand, "<b>5′</b>", tFirst < 0 ? "" : `<span class="dx-backbone" ${span(tFirst, tLast)}></span>`)}
        </div>
        <div class="dx-legend">
          <span><span class="lg-strand dna"></span>DNA</span><span><span class="lg-strand rna"></span>RNA</span>
          <span><span class="dx-bond k-match"><i></i><i></i></span>Watson–Crick</span>
          <span><span class="dx-bond k-wobble"><i></i><i></i></span>G·U wobble</span>
          <span><span class="dx-bond k-inosine"><i></i><i></i></span>inosine</span>
          <span><span class="dx-bond k-mismatch"><span class="x">×</span></span>mismatch</span>
          <span class="muted">Click a target base to introduce a mismatch, unpair or bulge a base, or add a dangling base; edit the binding strand to add target bases.</span>
        </div>
      </div>`;
    }

    // ---- base picker popover
    let popover = null;
    const closePopover = () => {
      popover?.remove();
      popover = null;
    };

    function openPopover(button) {
      closePopover();
      if (button.dataset.ins) return openInsertionPopover(button);
      const { data } = result;
      const [, tc] = chemOf(data.hybrid);
      const c = Number(button.dataset.col);
      const n = data.oligo.length;
      const flank = c === 0 || c === n + 1;
      const i = c - 1;
      const oligoBase = flank ? null : data.oligo[i];
      const current = data.target[c];
      const bases = ["A", "C", "G", tc === "rna" ? "U" : "T"];
      const paired = data.pairs.filter((p) => p !== "unpaired" && p !== "bulge").length;
      const options = bases.map((base) => {
        const kind = flank ? "dangle" : pairKind(oligoBase, base, data.hybrid);
        const label = flank ? "dangling base" : PAIR_NAMES[kind];
        return `<button type="button" class="pop-base ${tc} k-${kind}${base === current ? " current" : ""}" data-base="${base}" title="${label}"><b>${base}</b><small>${flank ? "dangling" : kind === "match" ? "match" : kind === "mismatch" ? "mismatch" : kind}</small></button>`;
      });
      const canRemove = flank ? current !== GAP : current !== GAP && paired > 2;
      const inside = !flank && i > data.pairs.findIndex((p) => p !== "unpaired") && i < data.pairs.findLastIndex((p) => p !== "unpaired");
      options.push(`<button type="button" class="pop-base none${current === GAP ? " current" : ""}" data-base="${GAP}" ${canRemove || current === GAP ? "" : "disabled"} title="${flank ? "No dangling base" : inside ? "Leave unpaired (a bulge in the oligo)" : "Leave unpaired"}"><b>–</b><small>${!flank && inside ? "bulge" : "none"}</small></button>`);
      const title = flank
        ? `Target base past the oligo's ${c === 0 ? "5′" : "3′"} end`
        : `Target base opposite <b>${oligoBase}${i + 1}</b>`;
      showPopover(button, title, options, (base) => editSite(c, base));
    }

    // Extra target base (a bulge in the target): change it, or remove it.
    function openInsertionPopover(button) {
      const { data } = result;
      const [, tc] = chemOf(data.hybrid);
      const [after, k] = button.dataset.ins.split(":").map(Number);
      const current = button.textContent;
      const options = ["A", "C", "G", tc === "rna" ? "U" : "T"].map((base) =>
        `<button type="button" class="pop-base ${tc}${base === current ? " current" : ""}" data-base="${base}" title="Extra target base"><b>${base}</b><small>bulge</small></button>`);
      options.push(`<button type="button" class="pop-base none" data-base="${GAP}" title="Remove this target base"><b>–</b><small>remove</small></button>`);
      const title = `Extra target base between <b>${data.oligo[after]}${after + 1}</b> and <b>${data.oligo[after + 1]}${after + 2}</b>`;
      showPopover(button, title, options, (base) => {
        const ins = Object.fromEntries(data.insertions.map((x) => [x.after, x.bases]));
        const bases = [...ins[after]];
        if (base === GAP) bases.splice(k, 1);
        else bases[k] = base;
        if (bases.length) ins[after] = bases.join("");
        else delete ins[after];
        setSite(data.oligo, joinSite(data.target, ins));
      });
    }

    function showPopover(button, title, options, pick) {
      popover = document.createElement("div");
      popover.className = "dx-pop";
      popover.setAttribute("role", "menu");
      popover.innerHTML = `<div class="pop-title">${title}</div><div class="pop-bases">${options.join("")}</div>`;
      // Placed in the (unclipped) site card, under the clicked cell.
      const host = $(".duplex-site", box);
      host.append(popover);
      const cell = button.getBoundingClientRect(), frame = host.getBoundingClientRect();
      const leftPos = cell.left - frame.left + cell.width / 2 - popover.offsetWidth / 2;
      popover.style.left = `${Math.max(6, Math.min(leftPos, host.clientWidth - popover.offsetWidth - 6))}px`;
      popover.style.top = `${cell.bottom - frame.top + 8}px`;
      popover.style.setProperty("--arrow", `${cell.left - frame.left + cell.width / 2 - parseFloat(popover.style.left)}px`);
      $(".pop-base:not([disabled])", popover)?.focus();
      popover.addEventListener("click", (event) => {
        event.stopPropagation();
        const choice = event.target.closest(".pop-base");
        if (!choice || choice.disabled) return;
        closePopover();
        pick(choice.dataset.base);
      });
    }

    document.addEventListener("click", (event) => {
      if (popover && !popover.contains(event.target) && !event.target.closest("[data-col], [data-ins]")) closePopover();
    });
    document.addEventListener("keydown", (event) => {
      if (event.key === "Escape") closePopover();
    });

    // Extra target bases must sit between two paired oligo bases.
    const keepInsertions = (layout, ins) =>
      Object.fromEntries(Object.entries(ins).filter(([after]) => layout[Number(after) + 1] !== GAP && layout[Number(after) + 2] !== GAP));

    function editSite(c, base) {
      const { data } = result;
      const [, tc] = chemOf(data.hybrid);
      const n = data.oligo.length;
      const t = [...data.target];
      const core = t.slice(1, -1);
      const first = core.findIndex((x) => x !== GAP), last = n - 1 - [...core].reverse().findIndex((x) => x !== GAP);
      const i = c - 1;
      if (c === 0 || c === n + 1) {
        t[c] = base;
      } else if (base === GAP) {
        // Inside the duplex this is a bulge; at an end of it, the duplex gets shorter.
        t[c] = GAP;
        if (i === first) t[0] = GAP;
        if (i === last) t[n + 1] = GAP;
        if (t.slice(1, -1).filter((x) => x !== GAP).length < 2) return;
      } else {
        t[c] = base;
        // Pairing a base past an end pairs everything between it and the duplex.
        const [from, to] = i < first ? [i, first] : i > last ? [last, i] : [i, i];
        for (let k = from; k <= to; k++) if (t[k + 1] === GAP) t[k + 1] = complementBase(data.oligo[k], tc);
      }
      const ins = Object.fromEntries(data.insertions.map((x) => [x.after, x.bases]));
      setSite(data.oligo, joinSite(t.join(""), keepInsertions(t.join(""), ins)));
    }

    // Change the binding site (remembering the old one for Undo) and recalculate.
    function setSite(oligo, target) {
      history.push(site.target && site.oligo === oligo ? site.target : "");
      if (history.length > 100) history.shift();
      site = { oligo, target };
      saveSite();
      run(null, { siteEdit: true });
    }

    function undoSite() {
      if (!history.length) return;
      const target = history.pop();
      site = { oligo: target ? result.data.oligo : "", target };
      saveSite();
      run(null, { siteEdit: true });
    }

    // Put the outlined (unsupported) target bases back to the perfect complement.
    function revertProblem() {
      const { data, problem } = result;
      const t = [...data.target];
      for (const c of problem?.columns ?? []) t[c] = data.complement[c];
      const n = data.oligo.length;
      if (t[1] === GAP) t[0] = GAP;
      if (t[n] === GAP) t[n + 1] = GAP;
      const ins = Object.fromEntries(data.insertions.filter((x) => !(problem?.insertions ?? []).includes(x.after)).map((x) => [x.after, x.bases]));
      setSite(data.oligo, joinSite(t.join(""), keepInsertions(t.join(""), ins)));
    }

    box.addEventListener("click", (event) => {
      const cell = event.target.closest("[data-col], [data-ins]");
      if (cell && result) {
        event.stopPropagation();
        const key = cell.dataset.col ?? `i${cell.dataset.ins}`;
        if (popover && popover.dataset.for === key) closePopover();
        else {
          openPopover(cell);
          popover.dataset.for = key;
        }
        return;
      }
      if (event.target.closest('[data-action="site-reset"]')) resetSite();
      if (event.target.closest('[data-action="site-undo"]')) undoSite();
      if (event.target.closest('[data-action="site-revert"]')) revertProblem();
    });

    function resetSite() {
      if (site.target) history.push(site.target);
      site = { oligo: "", target: "" };
      saveSite();
      run(null, { siteEdit: true });
    }

    // ---- results
    // A binding site the parameters don't cover: keep it editable, with the last valid numbers greyed out.
    function renderProblem() {
      const { data, problem } = result;
      const [oc, tc] = chemOf(data.hybrid);
      const stale = lastGood && lastGood.oligo === data.oligo && lastGood.hybrid === data.hybrid ? lastGood : null;
      const scroll = $(".dx-scroll", box)?.scrollLeft ?? 0;
      box.innerHTML = `
        <div class="detail-head"><h2 class="duplex-title">${chemTag(oc)} oligo <span class="on">on</span> ${chemTag(tc)} target</h2><span class="spacer"></span>
          <span class="muted">${data.length} nt · ${fmt(data.gc, 1)} % GC · ${PARAM_LABELS[data.params] ?? data.params} (Biopython)</span></div>
        ${stale ? `<div class="tiles stale" title="Results for the last binding site that could be calculated">
          ${tile("Tm · last valid site", `${fmt(stale.thermo.tm, 1)}<span class="unit">°C</span>`, "not updated for this binding site", "hero")}
          ${tile("ΔG₃₇ (kcal/mol)", fmt(stale.thermo.dg37, 2))}
          ${tile("ΔH (kcal/mol)", fmt(stale.thermo.dh, 1))}
          ${tile("ΔS (cal/K·mol)", fmt(stale.thermo.ds, 1))}
        </div>` : ""}
        ${siteHtml(data, problem)}`;
      const view = $(".dx-scroll", box);
      if (view) {
        view.scrollLeft = scroll;
        view.addEventListener("scroll", closePopover, { passive: true });
      }
    }

    function render() {
      if (result.problem) return renderProblem();
      const { data } = result;
      const [oc, tc] = chemOf(data.hybrid);
      const t = data.thermo;
      const conditions =
        `${fmt(data.oligo_nm, 0)} nM oligo · ` +
        (data.salt_correction === "owczarzy"
          ? "Owczarzy salt correction"
          : `Na⁺ equivalent ${fmt(data.sodium_equivalent * 1000, 1)} mM`) +
        (data.dmso_percent ? ` · ${fmt(data.dmso_percent, 1)} % DMSO` : "") +
        (data.self_complementary ? " · self-complementary" : "");
      let delta = "";
      if (data.perfect) {
        const d = t.tm - data.perfect.tm;
        delta = `<span class="delta ${d < 0 ? "down" : "up"}">${d < 0 ? "−" : "+"}${fmt(Math.abs(d), 1)} °C</span> vs perfect match (${fmt(data.perfect.tm, 1)} °C)`;
      }
      let inosine = "";
      if (data.partners.length) {
        const facing = [...data.oligo].map((b, i) => (b === "I" ? data.target[i + 1] : null)).filter((b) => b && b !== GAP);
        const same = facing.every((b) => b === facing[0]) ? facing[0]?.replace("U", "T") : null;
        const rows = data.partners
          .map((p) => `<tr${p.base === same ? ' aria-selected="true"' : ""}><td class="seq">I·${tc === "rna" && p.base === "T" ? "U" : p.base}</td>
            <td class="num">${fmt(p.thermo.tm, 1)}</td><td class="num">${fmt(p.thermo.dg37, 2)}</td><td class="num">${fmt(p.thermo.dh, 1)}</td><td class="num">${fmt(p.thermo.ds, 1)}</td></tr>`)
          .join("");
        const spread = data.combination_tm
          ? `<p class="muted">Over all ${data.combinations.toLocaleString()} combinations of opposing bases: Tm ${fmt(data.combination_tm.min, 1)} / ${fmt(data.combination_tm.avg, 1)} / ${fmt(data.combination_tm.max, 1)} °C (min / avg / max).</p>`
          : data.inosines > 1 ? `<p class="muted">Too many inosines to list every combination of opposing bases.</p>` : "";
        inosine = `<div class="inosine">
          <h3>Inosine pairs</h3>
          <p class="muted">${data.inosines} inosine${data.inosines === 1 ? "" : "s"}, each facing the base shown, the rest of the binding site unchanged (${data.hybrid === "rna/rna" ? "Wright et al. 2018; only I·C pairs have RNA parameters" : "Watkins &amp; SantaLucia 2005"}).</p>
          <div class="table-wrap"><table class="results-table partners">
            <thead><tr><th>Pair</th><th class="num">Tm (°C)</th><th class="num">ΔG₃₇ (kcal/mol)</th><th class="num">ΔH (kcal/mol)</th><th class="num">ΔS (cal/K·mol)</th></tr></thead>
            <tbody>${rows}</tbody></table></div>${spread}
        </div>`;
      }
      const scroll = $(".dx-scroll", box)?.scrollLeft ?? 0;
      box.innerHTML = `
        <div class="detail-head"><h2 class="duplex-title">${chemTag(oc)} oligo <span class="on">on</span> ${chemTag(tc)} target</h2><span class="spacer"></span>
          <span class="muted">${data.length} nt · ${fmt(data.gc, 1)} % GC · ${PARAM_LABELS[data.params] ?? data.params} (Biopython)</span></div>
        ${data.notes.map((note) => `<p class="warning">${escapeHtml(note)}</p>`).join("")}
        <div class="tiles">
          ${tile("Tm", `${fmt(t.tm, 1)}<span class="unit">°C</span>`, delta || conditions, "hero")}
          ${tile("ΔG₃₇ (kcal/mol)", fmt(t.dg37, 2), data.perfect ? `perfect ${fmt(data.perfect.dg37, 2)}` : "")}
          ${tile("ΔH (kcal/mol)", fmt(t.dh, 1))}
          ${tile("ΔS (cal/K·mol)", fmt(t.ds, 1), "salt-corrected")}
        </div>
        ${data.perfect ? `<p class="muted conditions-line">${conditions}</p>` : ""}
        ${siteHtml(data)}
        ${inosine}
        <div class="curve-wrap" data-role="curve"></div>`;
      const view = $(".dx-scroll", box);
      if (view) {
        view.scrollLeft = scroll;
        view.addEventListener("scroll", closePopover, { passive: true });
      }
      renderCurve();
    }

    function renderCurve() {
      const wrap = $('[data-role="curve"]', box);
      if (wrap && !result.problem) wrap.innerHTML = curveSvg(result.data, wrap.clientWidth);
    }

    function showError(message) {
      setStatus(panel, message, "error");
      if (!site.target) return;
      const status = $('[data-role="status"] .msg', panel);
      const reset = Object.assign(document.createElement("button"), {
        type: "button", className: "btn ghost small", textContent: "Reset binding site to perfect match",
      });
      reset.addEventListener("click", resetSite);
      status?.append(" ", reset);
    }

    // A binding site in a target chemistry (lower-case extra bases included).
    const siteChem = (value, tc) =>
      tc === "rna" ? value.replace(/T/g, "U").replace(/t/g, "u") : value.replace(/U/g, "T").replace(/u/g, "t");

    // `siteEdit`: the binding site was changed in the view, so the binding strand follows it.
    async function run(button, { siteEdit = false } = {}) {
      setStatus(panel, "");
      closePopover();
      await busy(button, async () => {
        try {
          const values = readForm(form);
          const conditions = { ...prefsConditions(), salt_correction: saltCorrection() };
          for (const [k, v] of Object.entries(values.conditions)) if (v !== null) conditions[k] = v;
          const oligo = normalisedOligo();
          if (site.target && site.oligo.replace(/U/g, "T") !== oligo.replace(/U/g, "T")) {
            site = { oligo: "", target: "" };
            history = [];
          }
          // An edited binding strand is aligned to the oligo; otherwise the binding site is used.
          const strand = normStrand(strandField.value);
          const revcomp = reverseComplement();
          let bindingStrand = "";
          if (!siteEdit && strand && strand !== synced) {
            if (strand !== revcomp) bindingStrand = strand;
            else if (site.target) {
              history.push(site.target);
              site = { oligo: "", target: "" };
              saveSite();
            }
          }
          const body = {
            sequence: values.sequence,
            hybrid: values.hybrid,
            target: bindingStrand ? "" : site.target,
            binding_strand: bindingStrand,
            dna_params: values.dna_params,
            rna_params: values.rna_params,
            rna_dna_params: values.rna_dna_params,
            opposite: values.opposite,
            dmso_percent: values.dmso_percent ?? 0,
            conditions,
          };
          try {
            result = { data: await api("/duplex", body) };
            lastGood = result.data;
          } catch (err) {
            if (bindingStrand || !site.target || !err.data?.columns) throw err;
            // The oligo is fine; only the edited binding site isn't covered by the parameters.
            const perfect = await api("/duplex", { ...body, target: "" });
            const [, tc] = chemOf(perfect.hybrid);
            const edited = siteChem(site.target, tc);
            const { layout, ins } = splitSite(edited);
            const pairs = pairKinds(perfect.oligo, layout, perfect.hybrid);
            result = {
              data: {
                ...perfect, target: layout, site: edited, pairs, bulges: [],
                insertions: Object.entries(ins).map(([after, bases]) => ({ after: Number(after), bases })),
                mismatches: pairs.filter((p) => p === "mismatch").length,
              },
              problem: { message: err.message.replace(/\.$/, ""), columns: err.data.columns, insertions: err.data.insertions ?? [] },
            };
          }
          const data = result.data;
          if (bindingStrand) {
            if (site.target) history.push(site.target);
            site = { oligo: data.oligo, target: data.site };
            synced = strand;
          } else if (site.target) {
            site = { oligo: data.oligo, target: data.site };
          }
          if (siteEdit) {
            // The binding strand follows the edited site (without flanks past the dangling bases).
            const edited = siteStrand(site.target || data.site);
            strandField.value = edited;
            save();
            synced = edited;
          } else if (!site.target) synced = revcomp;
          saveSite();
          showStrandState();
          box.hidden = false;
          render();
        } catch (err) {
          box.hidden = true;
          showError(err.message);
        }
      });
    }

    form.addEventListener("submit", (event) => {
      event.preventDefault();
      run(event.submitter);
    });
    // From another tab: a DNA oligo and its DNA binding site (3′→5′, as `target` in the
    // API: oligo length + 2, "-" for no base, extra target bases in lower case). The
    // binding strand follows the site, so the site is used as given, not realigned.
    openInDuplex = (oligo, target) => {
      field(panel, "sequence").value = oligo;
      hybridInput.value = "dna/dna";
      syncHybrid();
      history = [];
      site = { oligo, target, strand: null };
      synced = null;
      save();
      saveSite();
      $('.tabs [data-tab="duplex"]').click();
      window.scrollTo({ top: 0 });
      run(null, { siteEdit: true });
    };
    // Parameter sets are quick to recalculate.
    ["dna_params", "rna_params", "rna_dna_params"].forEach((path) =>
      field(panel, path).addEventListener("change", () => {
        if (result) run(null);
      }),
    );
    // "Inosine pairs with" sets the base opposite every inosine, also in an edited binding site.
    field(panel, "opposite").addEventListener("change", () => {
      // A binding strand that was the reverse complement stays one.
      if (normStrand(strandField.value) === reverseComplement(lastOpposite)) setStrand(reverseComplement());
      lastOpposite = field(panel, "opposite").value;
      if (site.target && result) {
        const [, tc] = chemOf(result.data.hybrid);
        const base = field(panel, "opposite").value;
        const { layout, ins } = splitSite(site.target);
        const t = [...layout];
        [...result.data.oligo].forEach((b, i) => {
          if (b === "I" && t[i + 1] !== GAP) t[i + 1] = tc === "rna" && base === "T" ? "U" : base;
        });
        setSite(site.oligo, joinSite(t.join(""), ins));
        return;
      }
      if (result) run(null);
    });
    window.addEventListener("resize", () => {
      if (result && !panel.hidden) renderCurve();
    });
    // The curve is sized to its container, which has no width while the tab is hidden.
    $('.tabs [data-tab="duplex"]').addEventListener("click", () => {
      if (result) requestAnimationFrame(renderCurve);
    });
  }

  // ---------------------------------------------------------------- RNAfold

  const RNAFOLD_KEY = "poet.rnafold.v1";
  const STRUCTURE_NAMES = { mfe: "MFE", centroid: "Centroid", mea: "MEA" };
  const PARAM_NAMES = {
    turner2004: "Turner 2004", andronescu2007: "Andronescu 2007", langdon2018: "Langdon 2018",
    turner1999: "Turner 1999", dna_mathews2004: "DNA Mathews 2004", dna_mathews1999: "DNA Mathews 1999",
  };

  // Partner of every base (0-based; -1 if unpaired) from dot-bracket.
  function pairTable(structure) {
    const table = new Array(structure.length).fill(-1);
    const stack = [];
    [...structure].forEach((c, i) => {
      if (c === "(") stack.push(i);
      else if (c === ")") {
        const j = stack.pop();
        table[i] = j;
        table[j] = i;
      }
    });
    return table;
  }

  // t in [0, 1]: 0 blue (uncertain) … 1 red (well defined), as RNAfold's plots.
  const confidenceColour = (t) => `hsl(${Math.round(240 * (1 - Math.max(0, Math.min(1, t))))} 80% 66%)`;

  function structurePlotSvg(data, s, colouring) {
    const seq = data.sequence;
    const n = seq.length;
    const table = pairTable(s.structure);
    const ens = data.ensemble;
    let value = null; // base -> t in [0, 1]
    if (ens && colouring === "pair") {
      const prob = new Map(ens.pairs.map(([i, j, p]) => [(i - 1) * n + (j - 1), p]));
      value = (i) => {
        const j = table[i];
        if (j < 0) return 1 - ens.paired[i];
        return prob.get(Math.min(i, j) * n + Math.max(i, j)) ?? 0;
      };
    } else if (ens && colouring === "entropy") {
      const max = Math.max(...ens.entropy, 0.01);
      value = (i) => 1 - ens.entropy[i] / max;
    }
    const pts = s.coordinates;
    const xs = pts.map((p) => p[0]), ys = pts.map((p) => p[1]);
    const pad = 30, r = 6.4;
    const minX = Math.min(...xs) - pad, minY = Math.min(...ys) - pad;
    const w = Math.max(...xs) - minX + pad, h = Math.max(...ys) - minY + pad;
    const P = (i) => [pts[i][0] - minX, pts[i][1] - minY];
    const cx = xs.reduce((a, b) => a + b, 0) / n - minX, cy = ys.reduce((a, b) => a + b, 0) / n - minY;
    const backbone = pts.map((_, i) => P(i).map((v) => v.toFixed(1)).join(",")).join(" ");
    const bonds = table
      .map((j, i) => (j > i ? `<line x1="${P(i)[0]}" y1="${P(i)[1]}" x2="${P(j)[0]}" y2="${P(j)[1]}"/>` : ""))
      .join("");
    // Number every tenth base (and the 3′ end), pointing away from its neighbours.
    const labels = [];
    for (let i = 0; i < n; i++) {
      const k = i + 1;
      if (!(k === 1 || k % 10 === 0 || k === n)) continue;
      const [x, y] = P(i);
      const a = P(Math.max(0, i - 1)), b = P(Math.min(n - 1, i + 1));
      let dx = x - (a[0] + b[0]) / 2, dy = y - (a[1] + b[1]) / 2;
      const end = (i === 0 || i === n - 1) && n > 2 && !data.settings.circular;
      if (end) {
        // Point away from the neighbour and from the partner, or from the other end
        // when it is close (layouts often put both ends side by side).
        const unit = (q) => {
          const ex = x - q[0], ey = y - q[1], l = Math.hypot(ex, ey) || 1;
          return [ex / l, ey / l, l];
        };
        const u1 = unit(P(i === 0 ? 1 : n - 2));
        const other = unit(P(i === 0 ? n - 1 : 0));
        const u2 = table[i] >= 0 ? unit(P(table[i])) : other[2] < 40 ? other : [0, 0];
        dx = u1[0] + u2[0];
        dy = u1[1] + u2[1];
      }
      if (!end && (Math.hypot(dx, dy) < 1e-3 || table[i] >= 0)) {
        // Inside a helix, point away from the partner; otherwise away from the centre.
        const q = table[i] >= 0 ? P(table[i]) : [cx, cy];
        dx = x - q[0];
        dy = y - q[1];
      }
      const len = Math.hypot(dx, dy) || 1;
      const ux = dx / len, uy = dy / len;
      const text = k === 1 ? "5′" : k === n ? `${k} 3′` : String(k);
      labels.push(`<line x1="${(x + ux * (r + 1)).toFixed(1)}" y1="${(y + uy * (r + 1)).toFixed(1)}" x2="${(x + ux * (r + 6)).toFixed(1)}" y2="${(y + uy * (r + 6)).toFixed(1)}" stroke="#888" stroke-width="0.8"/>`
        + `<text x="${(x + ux * (r + 13)).toFixed(1)}" y="${(y + uy * (r + 13) + 3).toFixed(1)}" text-anchor="middle" font-size="9" fill="#555">${text}</text>`);
    }
    const bases = [...seq]
      .map((c, i) => {
        const [x, y] = P(i);
        const fill = value ? confidenceColour(value(i)) : "#fff";
        return `<g><title>${c}${i + 1}${table[i] >= 0 ? ` · paired with ${seq[table[i]]}${table[i] + 1}` : " · unpaired"}${value ? ` · ${colouring === "entropy" ? `entropy ${fmt(ens.entropy[i], 2)}` : `p = ${fmt(value(i), 3)}`}` : ""}</title>`
          + `<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="${r}" fill="${fill}" stroke="#555" stroke-width="0.7"/>`
          + `<text x="${x.toFixed(1)}" y="${(y + 3.2).toFixed(1)}" text-anchor="middle" font-size="9" font-weight="600" fill="#1d2422">${c}</text></g>`;
      })
      .join("");
    const zoom = Math.max(1, Math.min(2.5, 520 / Math.max(w, h)));
    const closing = data.settings.circular ? `<line x1="${P(n - 1)[0]}" y1="${P(n - 1)[1]}" x2="${P(0)[0]}" y2="${P(0)[1]}"/>` : "";
    return `<svg xmlns="http://www.w3.org/2000/svg" class="rna-plot-svg" viewBox="0 0 ${w.toFixed(1)} ${h.toFixed(1)}" width="${Math.round(w * zoom)}" height="${Math.round(h * zoom)}" font-family="Helvetica, Arial, sans-serif" role="img" aria-label="${STRUCTURE_NAMES[s.kind]} structure">
      <rect width="100%" height="100%" fill="#fff"/>
      <g fill="none" stroke="#9aa39f" stroke-width="1.6"><polyline points="${backbone}"/>${closing}</g>
      <g stroke="#2b3330" stroke-width="2.2" stroke-linecap="round">${bonds}</g>
      ${labels.join("")}${bases}</svg>`;
  }

  function colourLegend(colouring) {
    if (colouring === "none") return "";
    const stops = [0, 0.25, 0.5, 0.75, 1].map((t) => `${confidenceColour(t)} ${t * 100}%`).join(", ");
    const [lo, hi] = colouring === "pair" ? ["0", "1"] : ["high", "0"];
    const label = colouring === "pair" ? "Probability of the pair (paired bases) or of being unpaired" : "Positional entropy";
    return `<div class="rna-legend"><span>${label}</span><span class="rna-scale"><span>${lo}</span><span class="bar" style="background: linear-gradient(90deg, ${stops})"></span><span>${hi}</span></span></div>`;
  }

  // Base-pair probabilities above the diagonal (square area ∝ p), MFE pairs below.
  function dotPlotSvg(data) {
    const seq = data.sequence;
    const n = seq.length;
    const cell = Math.max(0.2, Math.min(14, 640 / n));
    const left = 34, top = 34, size = n * cell;
    const sq = (row, col, side) => {
      const off = (cell - side) / 2;
      return `M${(left + col * cell + off).toFixed(2)} ${(top + row * cell + off).toFixed(2)}h${side.toFixed(2)}v${side.toFixed(2)}h${(-side).toFixed(2)}z`;
    };
    const upper = data.ensemble.pairs.map(([i, j, p]) => sq(i - 1, j - 1, cell * Math.sqrt(p))).join("");
    const lower = pairTable(data.structures[0].structure).map((j, i) => (j > i ? sq(j, i, cell * 0.9) : "")).join("");
    const step = n <= 60 ? 10 : n <= 300 ? 50 : n <= 1500 ? 100 : 500;
    const ticks = [];
    for (let k = step; k <= n; k += step) {
      const c = left + (k - 0.5) * cell, d = top + (k - 0.5) * cell;
      ticks.push(`<text x="${c.toFixed(1)}" y="${top - 6}" text-anchor="middle">${k}</text><text x="${left - 5}" y="${(d + 3).toFixed(1)}" text-anchor="end">${k}</text>`);
    }
    const letters = cell >= 9
      ? [...seq].map((c, i) => `<text x="${(left + (i + 0.5) * cell).toFixed(1)}" y="${top + size + 11}" text-anchor="middle" class="dp-base">${c}</text>`).join("")
      : "";
    const width = left + size + 10, height = top + size + (letters ? 16 : 8);
    return `<svg xmlns="http://www.w3.org/2000/svg" class="dot-plot-svg" viewBox="0 0 ${width} ${height}" width="${Math.round(width)}" font-family="Helvetica, Arial, sans-serif" font-size="9" data-cell="${cell}" data-left="${left}" data-top="${top}" role="img" aria-label="Dot plot">
      <rect width="100%" height="100%" fill="#fff"/>
      <rect x="${left}" y="${top}" width="${size}" height="${size}" fill="none" stroke="#555" stroke-width="0.8"/>
      <line x1="${left}" y1="${top}" x2="${left + size}" y2="${top + size}" stroke="#bbb" stroke-width="0.6"/>
      <path d="${upper}" fill="#1d2422"/><path d="${lower}" fill="#176b5b"/>
      <g fill="#555">${ticks.join("")}</g><g fill="#555">${letters}</g></svg>`;
  }

  function initRnafold() {
    const panel = $("#tab-rnafold");
    const form = $("form", panel);
    const box = $('[data-role="details"]', panel);
    const defaults = { sequence: "", settings: state.defaults.rnafold };
    let result = null; // { data, kind, colouring }

    $('[data-len-for="sequence"]', panel).dataset.unit = "nt";
    fillForm(form, defaults);
    const saved = storageGet(RNAFOLD_KEY);
    if (saved && typeof saved === "object") fillForm(form, saved);
    const save = () => storageSet(RNAFOLD_KEY, readForm(form));
    form.addEventListener("input", save);
    form.addEventListener("change", save);
    $('[data-action="rnafold-defaults"]', panel).addEventListener("click", () => {
      fillForm(form, { settings: defaults.settings });
      save();
    });

    const tile = (label, value, note = "", cls = "") =>
      `<div class="tile ${cls}"><span class="label">${label}</span><span class="value">${value}</span>${note ? `<span class="note">${note}</span>` : ""}</div>`;
    const kcal = (v) => `${fmt(v, 2)}<span class="unit">kcal/mol</span>`;

    function structureNote(s) {
      if (s.kind === "centroid") return `${fmt(s.energy, 2)} kcal/mol · mean distance to the ensemble ${fmt(s.distance, 2)}`;
      if (s.kind === "mea") return `${fmt(s.energy, 2)} kcal/mol · expected accuracy ${fmt(s.accuracy, 2)} (γ = ${fmt(result.data.settings.mea_gamma, 2)})`;
      return `${fmt(s.energy, 2)} kcal/mol`;
    }

    function renderPlot() {
      const { data } = result;
      const s = data.structures.find((x) => x.kind === result.kind) || data.structures[0];
      $$("[data-kind]", box).forEach((b) => b.setAttribute("aria-checked", String(b.dataset.kind === s.kind)));
      $('[data-role="dotbracket"]', box).innerHTML = `<div>${escapeHtml(data.sequence)}</div><div>${escapeHtml(s.structure)}</div>`;
      $('[data-role="structure-note"]', box).textContent = structureNote(s);
      $('[data-role="plot"]', box).innerHTML = structurePlotSvg(data, s, result.colouring);
      $('[data-role="legend"]', box).innerHTML = colourLegend(data.ensemble ? result.colouring : "none");
    }

    function render() {
      const { data } = result;
      const ens = data.ensemble;
      const st = data.settings;
      const options = [
        PARAM_NAMES[st.params], `${fmt(st.temperature, 1)} °C`, `${fmt(st.salt_mm, 0)} mM Na⁺`, `-d${st.dangles}`,
        st.no_lonely_pairs && "--noLP", st.no_gu && "--noGU", st.no_closing_gu && "--noClosingGU", st.circular && "circular",
        st.constraint && `constraint${st.enforce_constraint ? " (enforced)" : ""}`,
      ].filter(Boolean).join(" · ");
      box.innerHTML = `
        <div class="detail-head"><h2>${escapeHtml(data.name)}</h2><span class="muted">${data.sequence.length} nt</span><span class="spacer"></span>
          <span class="muted">${escapeHtml(options)}</span></div>
        <div class="tiles">
          ${tile("MFE", kcal(data.structures[0].energy), "minimum free energy structure", "hero")}
          ${ens ? tile("Ensemble free energy", kcal(ens.free_energy)) : ""}
          ${ens ? tile("MFE frequency", `${fmt(ens.mfe_frequency * 100, 1)}<span class="unit">%</span>`, "of the ensemble") : ""}
          ${ens ? tile("Ensemble diversity", fmt(ens.diversity, 2), "mean base-pair distance") : ""}
        </div>
        <div class="rna-controls">
          <span class="seg" role="radiogroup" aria-label="Structure">
            ${data.structures.map((s) => `<button type="button" role="radio" class="chem-btn struct-btn" data-kind="${s.kind}">${STRUCTURE_NAMES[s.kind]}</button>`).join("")}
          </span>
          <span class="muted" data-role="structure-note"></span>
          <span class="spacer"></span>
          ${ens ? `<label class="field inline"><span>Colour</span><select data-role="colouring">
            <option value="pair">Pair probability</option><option value="entropy">Positional entropy</option><option value="none">None</option></select></label>` : ""}
          <button type="button" class="btn ghost small" data-action="svg">Download SVG</button>
        </div>
        <div class="dotbracket mono" data-role="dotbracket"></div>
        <div class="rna-figure" data-role="plot"></div>
        <div data-role="legend"></div>
        ${ens ? `<h3>Dot plot</h3>
        <p class="muted">Above the diagonal: base-pair probabilities (square area proportional to p). Below: pairs of the MFE structure.</p>
        <div class="rna-figure dot" data-role="dotplot">${dotPlotSvg(data)}</div>
        <p class="muted mono" data-role="dp-readout">&nbsp;</p>` : ""}
        <div class="detail-head"><h3>RNAfold output</h3><span class="spacer"></span>
          <button type="button" class="btn ghost small" data-action="copy-text">Copy</button>
          <button type="button" class="btn ghost small" data-action="download-text">Download</button></div>
        <pre class="rnafold-text">${escapeHtml(data.text)}</pre>
        <p class="muted">ViennaRNA ${escapeHtml(data.version)} (Lorenz et al. 2011, Algorithms Mol Biol 6:26).</p>`;
      const colouring = $('[data-role="colouring"]', box);
      if (colouring) {
        colouring.value = result.colouring;
        colouring.addEventListener("change", () => {
          result.colouring = colouring.value;
          renderPlot();
        });
      }
      $$("[data-kind]", box).forEach((b) => b.addEventListener("click", () => {
        result.kind = b.dataset.kind;
        renderPlot();
      }));
      $('[data-action="svg"]', box).addEventListener("click", () => {
        download(`${data.name.replace(/[^\w.-]+/g, "_")}_${result.kind}.svg`, $(".rna-plot-svg", box).outerHTML, "image/svg+xml");
      });
      $('[data-action="copy-text"]', box).addEventListener("click", async (event) => {
        event.target.textContent = (await copyText(data.text)) ? "Copied" : "Copy failed";
      });
      $('[data-action="download-text"]', box).addEventListener("click", () => {
        download(`${data.name.replace(/[^\w.-]+/g, "_")}.fold`, data.text);
      });
      const dot = $(".dot-plot-svg", box);
      if (dot) {
        const prob = new Map(ens.pairs.map(([i, j, p]) => [`${i},${j}`, p]));
        const mfe = pairTable(data.structures[0].structure);
        const readout = $('[data-role="dp-readout"]', box);
        dot.addEventListener("mousemove", (event) => {
          const rect = dot.getBoundingClientRect();
          const scale = dot.viewBox.baseVal.width / rect.width;
          const cell = Number(dot.dataset.cell);
          const col = Math.floor(((event.clientX - rect.left) * scale - Number(dot.dataset.left)) / cell);
          const row = Math.floor(((event.clientY - rect.top) * scale - Number(dot.dataset.top)) / cell);
          if (row < 0 || col < 0 || row >= data.sequence.length || col >= data.sequence.length || row === col) {
            readout.innerHTML = "&nbsp;";
            return;
          }
          const i = Math.min(row, col), j = Math.max(row, col);
          const pair = `${data.sequence[i]}${i + 1}–${data.sequence[j]}${j + 1}`;
          readout.textContent = `${pair}: p = ${fmt(prob.get(`${i + 1},${j + 1}`) ?? 0, 4)}${mfe[i] === j ? " · in the MFE structure" : ""}`;
        });
        dot.addEventListener("mouseleave", () => (readout.innerHTML = "&nbsp;"));
      }
      renderPlot();
    }

    async function run(button) {
      setStatus(panel, "");
      await busy(button, async () => {
        try {
          const values = readForm(form);
          const data = await api("/rnafold", { sequence: values.sequence, settings: values.settings });
          const kind = result && data.structures.some((s) => s.kind === result.kind) ? result.kind : "mfe";
          result = { data, kind, colouring: result?.colouring ?? "pair" };
          box.hidden = false;
          render();
        } catch (err) {
          box.hidden = true;
          setStatus(panel, err.message, "error");
        }
      });
    }

    form.addEventListener("submit", (event) => {
      event.preventDefault();
      run(event.submitter);
    });
  }

  // ---------------------------------------------------- degenerate primers

  const DEGENERATE_KEY = "poet.degenerate.v1";
  const LOGO_BASES = "ACGT";
  const VARIANT_COLUMNS = [
    // label, key, numeric
    ["#", "index", true],
    ["Oligo", "seq", false],
    ["Tm (°C)", "tm", true],
    ["%GC", "gc", true],
  ];

  const SUPERSCRIPT = "⁰¹²³⁴⁵⁶⁷⁸⁹";
  const formatCount = (n) => {
    if (n < 1e9) return n.toLocaleString();
    const [mantissa, exp] = n.toExponential(2).split("e+");
    return `${mantissa} × 10${[...exp].map((d) => SUPERSCRIPT[d]).join("")}`;
  };

  function logoSvg(probabilities) {
    const col = 22, height = 110, left = 34, top = 8, bottom = 22;
    const width = left + probabilities.length * col + 6;
    const y = (p) => top + height * (1 - p);
    const ticks = [0, 0.5, 1]
      .map((p) => `<line class="tick" x1="${left - 4}" x2="${left}" y1="${y(p)}" y2="${y(p)}"/>
        <text class="axis" x="${left - 6}" y="${y(p) + 3.5}" text-anchor="end">${p.toFixed(1)}</text>`)
      .join("");
    const letters = probabilities
      .map((probs, i) => {
        // Stack the least likely base at the bottom; ties put A on top.
        const stack = Object.entries(probs).sort((a, b) => a[1] - b[1] || b[0].localeCompare(a[0]));
        let base = 0;
        return stack
          .map(([b, p]) => {
            const rect = { x: left + i * col + 1, y: y(base + p), w: col - 2, h: height * p };
            base += p;
            return `<text class="glyph b-${b}" data-rect="${rect.x},${rect.y},${rect.w},${rect.h}">${b}</text>`;
          })
          .join("");
      })
      .join("");
    const positions = probabilities
      .map((_, i) => ((i + 1) % 5 === 0 || i === 0 ? `<text class="axis" x="${left + i * col + col / 2}" y="${top + height + 15}" text-anchor="middle">${i + 1}</text>` : ""))
      .join("");
    return `<svg class="logo-svg" viewBox="0 0 ${width} ${top + height + bottom}" width="${width}" role="img" aria-label="Sequence logo">
      <line class="tick" x1="${left}" x2="${left}" y1="${top}" y2="${top + height}"/>${ticks}${letters}${positions}
      <text class="axis" transform="translate(9 ${top + height / 2}) rotate(-90)" text-anchor="middle">probability</text></svg>`;
  }

  // Scale each glyph so its ink fills its rectangle exactly (needs layout, so
  // it runs after the SVG is in the visible document).
  function fitGlyphs(svg) {
    $$(".glyph", svg).forEach((t) => {
      const [x, y, w, h] = t.dataset.rect.split(",").map(Number);
      t.setAttribute("font-size", "100");
      const bb = t.getBBox();
      // getBBox covers the em box; letters' ink is about 72% of it, from the baseline up.
      const ink = { x: bb.x, y: -72, w: bb.width || 66, h: 72 };
      t.setAttribute("transform", `translate(${x} ${y}) scale(${w / ink.w} ${h / ink.h}) translate(${-ink.x} ${-ink.y})`);
    });
  }

  function initDegenerate() {
    const panel = $("#tab-degenerate");
    const form = $("form", panel);
    const box = $('[data-role="details"]', panel);
    let result = null; // { data, rows, sort, expanded }

    fillForm(form, { sequence: "", inosine_threshold: 2 });
    const saved = storageGet(DEGENERATE_KEY);
    if (saved && typeof saved === "object") fillForm(form, saved);
    const save = () => storageSet(DEGENERATE_KEY, readForm(form));
    form.addEventListener("input", save);

    const spread = (s, digits = 1) => (s ? `${fmt(s.min, digits)} / ${fmt(s.avg, digits)} / ${fmt(s.max, digits)}` : "—");
    const tile = (label, value, note = "") =>
      `<div class="tile"><span class="label">${label}</span><span class="value">${value}</span>${note ? `<span class="note">${note}</span>` : ""}</div>`;
    // Show the oligo with the positions that vary across the pool highlighted.
    const marked = (seq) =>
      seq.split("").map((c, i) => (result.data.probabilities[i] && Object.keys(result.data.probabilities[i]).length > 1 ? `<span class="wob">${c}</span>` : c)).join("");
    const inosineHtml = (seq) => escapeHtml(seq).replace(/I+/g, (m) => `<span class="ino">${m}</span>`);

    function variantsHtml() {
      const { data, rows, sort } = result;
      if (!data.variants) {
        return `<p class="msg">The pool has ${formatCount(data.complexity)} oligos, more than the ${data.max_variants.toLocaleString()} that are listed and used for Tm. %GC above is exact.</p>`;
      }
      if (!result.expanded) {
        return `<button type="button" class="btn" data-action="disambiguate">Disambiguate: list all ${data.variants.length.toLocaleString()} oligos</button>`;
      }
      const tms = data.variants.map((v) => v.tm);
      return `<div class="table-actions"><span>${data.variants.length.toLocaleString()} oligos · ${data.length} nt · Tm ${fmt(Math.min(...tms), 1)}–${fmt(Math.max(...tms), 1)} °C</span>
          <span class="spacer"></span><button type="button" class="btn ghost small" data-action="export-variants">Export table (TSV)</button></div>
        <div class="table-wrap"><table class="results-table variants">
          <thead><tr>${VARIANT_COLUMNS.map(([label, , numeric], i) => {
            const s = sort && sort.col === i ? (sort.dir > 0 ? "ascending" : "descending") : "none";
            return `<th scope="col" data-col="${i}" aria-sort="${s}" class="${numeric ? "num" : "seq"}">${escapeHtml(label)}</th>`;
          }).join("")}</tr></thead>
          <tbody>${rows.map((r) => `<tr><td class="num">${r.index}</td><td class="seq" ${COPY_ATTRS}>${marked(r.seq)}</td><td class="num">${fmt(r.tm, 1)}</td><td class="num">${fmt(r.gc, 1)}</td></tr>`).join("")}</tbody>
        </table></div>`;
    }

    function render() {
      const { data } = result;
      const ino = data.inosine;
      box.innerHTML = `
        <div class="detail-head"><h2>Oligo pool</h2><span class="spacer"></span>
          <span class="muted mono">${escapeHtml(data.sequence)}</span></div>
        <div class="tiles">
          ${tile("Pool complexity", formatCount(data.complexity), `${data.length} nt`)}
          ${tile("Tm min / avg / max (°C)", spread(data.tm), data.tm ? "" : "pool too large")}
          ${tile("%GC min / avg / max", spread(data.gc))}
        </div>
        <div class="logo-wrap">${logoSvg(data.probabilities)}</div>
        <div class="inosine">
          <h3>Inosine replacement</h3>
          <div class="ino-row"><span class="ino-seq">${inosineHtml(ino.sequence)}</span>
            <button type="button" class="btn ghost small" data-action="copy-inosine">Copy</button></div>
          <p class="muted">${ino.replaced} position${ino.replaced === 1 ? "" : "s"} replaced · pool complexity ${formatCount(ino.complexity)} · Tm is not calculated for inosine primers</p>
        </div>
        <div data-role="variants">${variantsHtml()}</div>`;
      fitGlyphs($(".logo-svg", box));
      bindVariants();
      $('[data-action="copy-inosine"]', box).addEventListener("click", async (event) => {
        try {
          await navigator.clipboard.writeText(ino.sequence);
          event.target.textContent = "Copied";
        } catch {
          event.target.textContent = "Copy failed";
        }
      });
    }

    function renderVariants() {
      $('[data-role="variants"]', box).innerHTML = variantsHtml();
      bindVariants();
    }

    function bindVariants() {
      const root = $('[data-role="variants"]', box);
      $('[data-action="disambiguate"]', root)?.addEventListener("click", () => {
        result.expanded = true;
        renderVariants();
      });
      $('[data-action="export-variants"]', root)?.addEventListener("click", () => {
        const lines = ["oligo\ttm\tgc", ...result.data.variants.map((v) => `${v.seq}\t${v.tm.toFixed(2)}\t${v.gc.toFixed(1)}`)];
        download(`degenerate_${result.data.sequence}.tsv`, lines.join("\n") + "\n", "text/tab-separated-values");
      });
      $$("th", root).forEach((th) =>
        th.addEventListener("click", () => {
          const col = Number(th.dataset.col);
          const key = VARIANT_COLUMNS[col][1];
          const dir = result.sort && result.sort.col === col ? -result.sort.dir : 1;
          result.sort = { col, dir };
          result.rows = [...result.rows].sort((a, b) => (a[key] < b[key] ? -dir : a[key] > b[key] ? dir : 0));
          renderVariants();
        }),
      );
    }

    async function run(button) {
      setStatus(panel, "");
      await busy(button, async () => {
        try {
          const values = readForm(form);
          const body = { sequence: values.sequence, inosine_threshold: values.inosine_threshold ?? 2, conditions: state.prefs.conditions };
          const data = await api("/degenerate", body);
          const rows = (data.variants || []).map((v, i) => ({ ...v, index: i + 1 }));
          result = { data, rows, sort: null, expanded: result?.expanded && result.data.sequence === data.sequence };
          box.hidden = false;
          render();
        } catch (err) {
          box.hidden = true;
          setStatus(panel, err.message, "error");
        }
      });
    }

    form.addEventListener("submit", (event) => {
      event.preventDefault();
      run(event.submitter);
    });
    // A new threshold only changes the inosine primer, so update it in place.
    field(panel, "inosine_threshold").addEventListener("change", () => {
      if (result) run(null);
    });
  }

  // ------------------------------------------------- universal primers tab

  const UNIVERSAL_KEY = "poet.universal.v1";
  const UNIVERSAL_SAVE_LIMIT = 200000; // characters of alignment kept in localStorage
  const UNIVERSAL_COLUMNS = [
    // label, key, kind, title
    ["Pos", "pos", "num", "0-based position in the trimmed alignment (DegePrime's Pos)"],
    ["Column", "column", "num", "1-based column of the first base in the alignment as given"],
    ["Spanning", "spanning", "num", "Sequences spanning the window, including those with gaps"],
    ["Unique", "unique", "num", "Distinct gap-free oligos in the window"],
    ["Entropy", "entropy", "fixed", "Shannon entropy (bits) of the oligos in the window"],
    ["Deg.", "degeneracy", "num", "Degeneracy of the primer"],
    ["Primer (5′→3′)", "primer", "seq", "Best degenerate primer found (as forward primer)"],
    ["Rev. comp. (5′→3′)", "reverse", "seq", "Reverse complement of the primer (as reverse primer)"],
    ["Matching", "matching", "num", "Sequences the primer matches"],
    ["Coverage", "fraction", "pct", "Matching ÷ spanning"],
  ];

  const pct = (v) => (v == null ? "—" : `${(v * 100).toFixed(1)}%`);
  // Numbers as Perl prints them (15 significant digits), for DegePrime-compatible output.
  const perlNum = (v) => String(parseFloat(v.toPrecision(15)));

  function alignmentSize(text) {
    let n = 0, cols = 0, first = true;
    for (const line of text.split(/\r?\n/)) {
      if (line.startsWith(">")) {
        if (n++ === 1) first = false;
      } else if (n === 1 && first) cols += line.replace(/\s/g, "").length;
    }
    return { n, cols };
  }

  // DegePrime.pl's output file, plus a PrimerRevComp column after PrimerSeq.
  function degeprimeTsv(data) {
    const head = ["Pos", "NumberSpanning", "UniqueMers", "Entropy", "PrimerDeg", "PrimerSeq", "PrimerRevComp", "NumberMatching", "FractionMatching"];
    data.taxa.forEach((t) => head.push(`Spanning ${t}`, `Matching ${t}`, `Fraction ${t}`));
    const lines = [head.join("\t")];
    data.windows.forEach((w) => {
      const cells = [w.pos, w.spanning, w.unique, perlNum(w.entropy), w.degeneracy, w.primer, reverseComplement(w.primer), w.matching, perlNum(w.fraction)];
      w.taxa.forEach((c) => cells.push(c.spanning, c.matching, c.matching && c.spanning ? perlNum(c.matching / c.spanning) : "NA"));
      lines.push(cells.join("\t"));
    });
    return lines.join("\n") + "\n";
  }

  // The window whose primer matches the most sequences (then the highest coverage).
  const bestWindow = (windows) =>
    windows.reduce((a, w) => (!a || w.matching > a.matching || (w.matching === a.matching && w.fraction > a.fraction) ? w : a), null);

  function initUniversal() {
    const panel = $("#tab-universal");
    const form = $("form", panel);
    const textarea = field(panel, "alignment");
    const sizeLabel = $('[data-role="alignment-size"]', panel);
    const source = field(panel, "taxonomy_source");
    const taxBox = $('[data-role="taxonomy-box"]', panel);
    const summary = $('[data-role="summary"]', panel);
    const plotWrap = $('[data-role="plot-wrap"]', panel);
    const plot = $('[data-role="plot"]', panel);
    const tableWrap = $('[data-role="table-wrap"]', panel);
    const table = $('[data-role="table"]', panel);
    const actions = $('[data-role="table-actions"]', panel);
    const minFraction = $('[data-role="min-fraction"]', panel);
    const box = $('[data-role="details"]', panel);
    let result = null; // { data, rows, sort, selected }

    const defaults = () => ({
      alignment: "",
      trim: state.defaults.universal.trim,
      settings: state.defaults.universal.settings,
      taxonomy_source: "none",
      taxonomy: "",
      taxonomy_level: 2,
    });
    const save = () => {
      const values = readForm(form);
      if (values.alignment.length > UNIVERSAL_SAVE_LIMIT) values.alignment = "";
      if (values.taxonomy.length > UNIVERSAL_SAVE_LIMIT) values.taxonomy = "";
      storageSet(UNIVERSAL_KEY, values);
    };
    const updateSize = () => {
      const { n, cols } = alignmentSize(textarea.value);
      sizeLabel.textContent = n ? `${n.toLocaleString()} sequence${n === 1 ? "" : "s"} · ${cols.toLocaleString()} columns` : "no sequences";
    };
    const updateTaxonomy = () => {
      const kind = source.value;
      taxBox.hidden = kind !== "table" && kind !== "rdp";
      field(panel, "taxonomy").placeholder =
        kind === "rdp" ? "LOCUS       S000000001 …\n  ORGANISM  …\n            Root; Bacteria; …\n//" : "seq1\tBacteria;Firmicutes;Bacilli\nseq2\tBacteria;Proteobacteria;Gammaproteobacteria";
    };

    fillForm(form, defaults());
    const saved = storageGet(UNIVERSAL_KEY);
    if (saved && typeof saved === "object") fillForm(form, saved);
    updateSize();
    updateTaxonomy();
    textarea.addEventListener("input", () => (updateSize(), save()));
    form.addEventListener("input", save);
    form.addEventListener("change", save);
    source.addEventListener("change", updateTaxonomy);
    $('[data-action="universal-defaults"]', panel).addEventListener("click", () => {
      const { trim, settings, taxonomy_level } = defaults();
      fillForm(form, { trim, settings, taxonomy_level });
      save();
    });

    // Drop blank number fields so the server uses its defaults.
    const prune = (obj) =>
      Object.fromEntries(
        Object.entries(obj)
          .filter(([, v]) => v !== null)
          .map(([k, v]) => [k, v && typeof v === "object" && !Array.isArray(v) ? prune(v) : v]),
      );
    const request = () => {
      const values = prune(readForm(form));
      if (values.taxonomy_source === "none" || values.taxonomy_source === "headers") values.taxonomy = "";
      return values;
    };

    const tile = (label, value, note = "") =>
      `<div class="tile"><span class="label">${label}</span><span class="value">${value}</span>${note ? `<span class="note">${note}</span>` : ""}</div>`;

    function renderSummary() {
      const { data } = result;
      const best = bestWindow(data.windows);
      const rounded = data.max_degeneracy !== data.max_degeneracy_requested;
      summary.innerHTML = `<div class="tiles">
        ${tile("Sequences", data.sequences.toLocaleString())}
        ${tile("Columns", `${data.columns_in.toLocaleString()} → ${data.columns_out.toLocaleString()}`, "as given → trimmed")}
        ${tile("Windows", data.windows.length.toLocaleString(), `${data.length} nt primers`)}
        ${tile("Max. degeneracy", data.max_degeneracy, rounded ? `rounded down from ${data.max_degeneracy_requested}` : "")}
        ${tile("Best window", best ? `${best.matching.toLocaleString()} matched` : "—", best ? `${pct(best.fraction)} coverage at position ${best.pos}` : "")}
      </div>`;
      summary.hidden = false;
    }

    function renderPlot() {
      const { data } = result;
      const n = Math.max(1, data.columns_out - data.length + 1);
      plotWrap.hidden = !data.windows.length;
      if (!data.windows.length) return;
      const W = Math.max(320, plotWrap.clientWidth || 800), H = 180;
      const left = 38, right = 40, top = 24, bottom = 26;
      const pw = W - left - right, ph = H - top - bottom;
      const x = (pos) => left + (pos / n) * pw;
      const bw = Math.max(1, pw / n);
      const maxH = Math.max(1, ...data.windows.map((w) => w.entropy));
      const y = (f) => top + ph * (1 - f);
      const bars = data.windows
        .map((w, i) => `<rect class="bar${w === result.selected ? " sel" : ""}" data-i="${i}" x="${x(w.pos).toFixed(2)}" y="${y(w.fraction).toFixed(2)}" width="${bw.toFixed(2)}" height="${(ph * w.fraction).toFixed(2)}"><title>Position ${w.pos} · ${pct(w.fraction)} · ${escapeHtml(w.primer)}</title></rect>`)
        .join("");
      const line = data.windows.map((w, i) => `${i ? "L" : "M"}${(x(w.pos) + bw / 2).toFixed(2)} ${(top + ph * (1 - w.entropy / maxH)).toFixed(2)}`).join("");
      const ticks = [0, 0.5, 1]
        .map((f) => `<line class="grid" x1="${left}" x2="${left + pw}" y1="${y(f)}" y2="${y(f)}"/><text x="${left - 5}" y="${y(f) + 3.5}" text-anchor="end">${f * 100}%</text>`)
        .join("");
      const eticks = [0, maxH]
        .map((h) => `<text x="${left + pw + 5}" y="${top + ph * (1 - h / maxH) + 3.5}">${h.toFixed(1)}</text>`)
        .join("");
      const sel = result.selected
        ? `<line class="sel-line" x1="${x(result.selected.pos) + bw / 2}" x2="${x(result.selected.pos) + bw / 2}" y1="${top}" y2="${top + ph}"/>`
        : "";
      plot.setAttribute("viewBox", `0 0 ${W} ${H}`);
      plot.setAttribute("height", H);
      plot.innerHTML = `${ticks}${bars}<path class="entropy" d="${line}"/>${eticks}${sel}
        <text x="${left}" y="${H - 6}">0</text><text x="${left + pw}" y="${H - 6}" text-anchor="end">${(n - 1).toLocaleString()}</text>
        <text x="${left + pw / 2}" y="${H - 6}" text-anchor="middle">window position (trimmed alignment)</text>
        <g class="legend"><rect class="bar" x="${left}" y="4" width="10" height="8"/><text x="${left + 14}" y="11.5">coverage (left axis)</text>
        <line class="entropy" x1="${left + 130}" x2="${left + 144}" y1="8" y2="8"/><text x="${left + 148}" y="11.5">entropy, bits (right axis)</text></g>`;
      $$(".bar[data-i]", plot).forEach((r) => r.addEventListener("click", () => select(data.windows[Number(r.dataset.i)], true)));
    }

    function renderTable() {
      const { data } = result;
      const threshold = (Number(minFraction.value) || 0) / 100;
      const rows = result.rows.filter((w) => w.fraction >= threshold);
      actions.hidden = tableWrap.hidden = !data.windows.length;
      $('[data-role="count"]', panel).textContent =
        `${data.windows.length.toLocaleString()} window${data.windows.length === 1 ? "" : "s"}` +
        (rows.length < data.windows.length ? ` · ${rows.length.toLocaleString()} shown` : "");
      const sort = result.sort;
      const cell = (w, key, kind) => {
        if (kind === "pct") return pct(w[key]);
        if (kind === "fixed") return fmt(w[key], 3);
        return escapeHtml(w[key]);
      };
      table.innerHTML =
        `<thead><tr>${UNIVERSAL_COLUMNS.map(([label, , kind, title], i) => {
          const s = sort && sort.col === i ? (sort.dir > 0 ? "ascending" : "descending") : "none";
          return `<th scope="col" data-col="${i}" aria-sort="${s}" class="${kind === "seq" ? "seq" : "num"}" title="${escapeHtml(title)}">${escapeHtml(label)}</th>`;
        }).join("")}</tr></thead>` +
        `<tbody>${rows
          .map((w) => `<tr data-pos="${w.pos}" aria-selected="${w === result.selected}">${UNIVERSAL_COLUMNS.map(([, key, kind]) => `<td ${kind === "seq" ? `class="seq" ${COPY_ATTRS}` : 'class="num"'}>${cell(w, key, kind)}</td>`).join("")}</tr>`)
          .join("")}</tbody>`;
      $$("th", table).forEach((th) =>
        th.addEventListener("click", () => {
          const col = Number(th.dataset.col);
          const key = UNIVERSAL_COLUMNS[col][1];
          const dir = result.sort && result.sort.col === col ? -result.sort.dir : key === "pos" || key === "column" || key === "primer" || key === "reverse" ? 1 : -1;
          result.sort = { col, dir };
          result.rows = [...result.rows].sort((a, b) => (a[key] < b[key] ? -dir : a[key] > b[key] ? dir : a.pos - b.pos));
          renderTable();
        }),
      );
      const byPos = new Map(data.windows.map((w) => [w.pos, w]));
      $$("tbody tr", table).forEach((tr) => tr.addEventListener("click", () => selectingText() || select(byPos.get(Number(tr.dataset.pos)))));
    }

    function copyButton(text) {
      return `<button type="button" class="btn ghost small" data-copy="${escapeHtml(text)}">Copy</button>`;
    }

    async function renderDetails() {
      const w = result.selected;
      if (!w) {
        box.hidden = true;
        return;
      }
      const { data } = result;
      const rc = reverseComplement(w.primer);
      const taxa = data.taxa.length
        ? `<h3>Coverage by taxon <span class="muted">(level ${escapeHtml(result.level)})</span></h3>
          <div class="table-wrap taxa-wrap"><table class="results-table taxa">
            <thead><tr><th>Taxon</th><th class="num">Spanning</th><th class="num">Matching</th><th>Coverage</th></tr></thead>
            <tbody>${data.taxa
              .map((t, i) => {
                const c = w.taxa[i];
                const f = c.spanning ? c.matching / c.spanning : null;
                return `<tr><td class="taxon" title="${escapeHtml(t)}">${escapeHtml(t)}</td><td class="num">${c.spanning}</td><td class="num">${c.matching}</td>
                  <td class="cov"><span class="meter"><span style="width:${((f ?? 0) * 100).toFixed(1)}%"></span></span>${pct(f)}</td></tr>`;
              })
              .join("")}</tbody></table></div>`
        : "";
      box.innerHTML = `
        <div class="detail-head"><h2>Window at position ${w.pos}</h2><span class="muted">alignment column ${w.column.toLocaleString()}</span><span class="spacer"></span>
          <button type="button" class="btn small" data-action="open-degenerate">Open in Degenerate analysis</button></div>
        <div class="primer-cards">
          <div class="primer-card fwd"><h3>As forward primer (5′→3′)</h3><div class="ino-row"><span class="ino-seq">${escapeHtml(w.primer)}</span>${copyButton(w.primer)}</div></div>
          <div class="primer-card rev"><h3>As reverse primer (5′→3′)</h3><div class="ino-row"><span class="ino-seq">${escapeHtml(rc)}</span>${copyButton(rc)}</div></div>
        </div>
        <div class="tiles">
          ${tile("Coverage", pct(w.fraction), `${w.matching.toLocaleString()} of ${w.spanning.toLocaleString()} spanning`)}
          ${tile("Degeneracy", w.degeneracy, `${w.unique.toLocaleString()} distinct oligos in window`)}
          ${tile("Entropy", `${fmt(w.entropy, 2)} bits`)}
          <div data-role="pool">${tile("Tm min / avg / max (°C)", "…")}</div>
        </div>
        ${taxa}`;
      box.hidden = false;
      $$("[data-copy]", box).forEach((b) =>
        b.addEventListener("click", async () => {
          try {
            await navigator.clipboard.writeText(b.dataset.copy);
            b.textContent = "Copied";
          } catch {
            b.textContent = "Copy failed";
          }
        }),
      );
      $('[data-action="open-degenerate"]', box).addEventListener("click", () => {
        const deg = $("#tab-degenerate");
        const input = field(deg, "sequence");
        input.value = w.primer;
        input.dispatchEvent(new Event("input", { bubbles: true }));
        $('.tabs [data-tab="degenerate"]').click();
        $("form", deg).requestSubmit();
      });
      const poolBox = $('[data-role="pool"]', box);
      try {
        const pool = await api("/degenerate", { sequence: w.primer, conditions: state.prefs.conditions });
        if (result.selected !== w) return;
        const spread = (s, d = 1) => (s ? `${fmt(s.min, d)} / ${fmt(s.avg, d)} / ${fmt(s.max, d)}` : "—");
        poolBox.outerHTML = `${tile("Tm min / avg / max (°C)", spread(pool.tm), "conditions from Preferences")}${tile("%GC min / avg / max", spread(pool.gc))}`;
      } catch (err) {
        poolBox.innerHTML = tile("Tm", "—", escapeHtml(err.message));
      }
    }

    function select(w, scroll = false) {
      result.selected = w;
      renderTable();
      renderPlot();
      renderDetails();
      const row = scroll && $(`tr[data-pos="${w.pos}"]`, table);
      if (row) {
        // Scroll the table only, not the page.
        const head = $("thead", table).offsetHeight;
        if (row.offsetTop - head < tableWrap.scrollTop || row.offsetTop + row.offsetHeight > tableWrap.scrollTop + tableWrap.clientHeight) {
          tableWrap.scrollTop = row.offsetTop - head - tableWrap.clientHeight / 3;
        }
      }
    }

    function clearResults() {
      result = null;
      [summary, plotWrap, actions, tableWrap, box].forEach((el) => (el.hidden = true));
    }

    async function run(button) {
      setStatus(panel, "");
      const body = request();
      const { n } = alignmentSize(body.alignment || "");
      await busy(button, async () => {
        setStatus(panel, `Searching ${n.toLocaleString()} sequences for universal primers…`, "busy");
        try {
          const data = await api("/universal", body);
          setStatus(panel, data.windows.length ? "" : "No window has enough gap-free sequences. Lower the minimum depth or the skipped ends, or trim more columns.", data.windows.length ? "" : "error");
          data.windows.forEach((w) => (w.reverse = reverseComplement(w.primer)));
          const best = bestWindow(data.windows);
          result = { data, rows: data.windows, sort: null, selected: best, level: body.taxonomy_level ?? 2 };
          renderSummary();
          if (best) select(best, true);
          else [plotWrap, actions, tableWrap, box].forEach((el) => (el.hidden = true));
        } catch (err) {
          clearResults();
          setStatus(panel, err.message, "error");
        }
      });
    }

    form.addEventListener("submit", (event) => {
      event.preventDefault();
      run(event.submitter);
    });
    minFraction.addEventListener("input", () => result && renderTable());
    $('[data-action="export"]', panel).addEventListener("click", () => {
      if (result) download("degeprime.tsv", degeprimeTsv(result.data), "text/tab-separated-values");
    });
    $('[data-action="download-trimmed"]', panel).addEventListener("click", async (event) => {
      const { alignment, trim } = request();
      setStatus(panel, "");
      await busy(event.currentTarget, async () => {
        try {
          const data = await api("/universal/trim", { alignment, trim });
          download("trimmed_alignment.fasta", data.fasta);
        } catch (err) {
          setStatus(panel, err.message, "error");
        }
      });
    });
    window.addEventListener("resize", () => {
      if (result && !panel.hidden) renderPlot();
    });
    // The plot is sized from its container, which has no width while the tab is hidden.
    $('.tabs [data-tab="universal"]').addEventListener("click", () => result && requestAnimationFrame(renderPlot));
  }

  // ------------------------------------------------------ OligoN-Design tab

  const OLIGON_KEY = "poet.oligon.v1";
  const OLIGON_SAVE_LIMIT = 200000; // characters of pasted FASTA kept in localStorage
  const OLIGON_COLUMNS = [
    // label, key, kind, title
    ["Rank", "rank", "num", "Rank by the mean rank of the ranking columns (selectLog)"],
    ["ID", "identifier", "text", "OligoN-Design's identifier"],
    ["Oligo (5′→3′)", "sequence", "seq", "Oligo as it occurs in the target (sense) sequences; use as forward primer"],
    ["Probe (5′→3′)", "revCom", "seq", "Reverse complement: FISH probe on the rRNA, or reverse primer"],
    ["Len.", "length", "num", ""],
    ["GC", "GC", "pct", "GC content"],
    ["Tm", "Tm", "fixed1", "OligoN-Design's Tm (GC formula, °C)"],
    ["Tm NN", "Tm_NN", "fixed1", "Nearest-neighbour Tm of the probe on the target, as in the Duplex Tm tab (°C)"],
    ["F35t", "F35t", "fixed1", "Formamide (%) for hybridisation at 35 °C, from OligoN-Design's Tm"],
    ["Target", "hitsT_prop", "pct", "Fraction of target sequences containing the oligo (occurrences)"],
    ["Excl.", "hitsE", "num", "Exact occurrences in the excluding set"],
    // Substitution hits (findOligo): occurrences with exactly m substitutions.
    ...[1, 2, 3, 4].map((m) => [`${m} sub.`, `mismatch${m}`, "num",
      `Substitution hits: excluding occurrences with exactly ${m} substitution${m > 1 ? "s" : ""} (no indels; a sequence can count more than once)`]),
    // Near matches (testOligo): sequences within m edits, cumulative.
    ...[1, 2, 3, 4].map((m) => [`≤${m} edit${m > 1 ? "s" : ""}`, `mismatch${m}_indel`, "num",
      `Near matches: excluding sequences matched with at most ${m} substitution${m > 1 ? "s" : ""}, insertions or deletions (each sequence once)`]),
    ["Region", "region", "text", "Variable/conserved region(s) on the accessibility map"],
    ["Map pos.", "@template", "num", "Start position on the E. coli / S. cerevisiae template"],
    ["Brightness", "average_brightness", "pct0", "Mean relative brightness on the accessibility map"],
    ["Class", "class", "cls", "Accessibility class, I (brightest) to VI"],
    ["Dimers", "self-dimer_count", "num", "Self-dimers scoring at least the minimum (AutoDimer)"],
    ["Hairpins", "hairpin_count", "num", "Hairpins scoring at least the minimum (AutoDimer)"],
    ["Run", "max_consecutive", "num", "Longest run of one base"],
    ["1 wild.", "mismatch1_thorough", "num", "Excluding sequences matched with 1 wildcard position (testThorough)"],
    ["2 wild.", "mismatch2_thorough", "num", "Excluding sequences matched with 2 wildcard positions (testThorough)"],
  ];
  const OLIGON_ROW_LIMIT = 1000;

  // "18 20" (older saved forms) or "18 , 21 - 23" -> "18,20" / "18,21-23".
  const canonicalLengths = (text) =>
    text.trim().replace(/\s*-\s*/g, "-").split(/[\s,]+/).filter(Boolean).join(",");

  function fastaCount(text) {
    let n = 0;
    for (const line of text.split(/\r?\n/)) if (line.startsWith(">")) n++;
    return n;
  }

  // ------------------------------------------------------ reference databases

  // The databases listed by the server, shared by the OligoN-Design tab and Preferences.
  const refdbs = {
    info: null,
    listeners: [],
    subscribe(fn) {
      this.listeners.push(fn);
      if (this.info) fn(this.info);
    },
    set(info) {
      this.info = info;
      for (const fn of this.listeners) fn(info);
    },
    async load() {
      this.set(await api("/oligon/databases"));
    },
  };

  // Default database name for a path (as the server picks it: the file name without extension).
  const fileStem = (path) => (path.trim().split(/[\\/]/).pop() || "").replace(/(.)\.[^.]*$/, "$1");

  // The "Add reference database" dialog; addDatabase() resolves to the new name, or null.
  let addDatabase = async () => null;
  function initDatabaseDialog() {
    const dialog = $("#database-dialog");
    const form = $("form", dialog);
    const pathInput = $("input[name=path]", dialog);
    const nameInput = $("input[name=name]", dialog);
    const browse = $('[data-action="browse-database"]', dialog);
    const submit = $('[data-action="confirm-add-database"]', dialog);
    const status = (msg, kind = "") => {
      $('[data-role="database-status"]', dialog).innerHTML = msg ? `<p class="msg ${kind}">${escapeHtml(msg)}</p>` : "";
    };
    let resolve = null;
    const finish = (name) => {
      const r = resolve;
      resolve = null;
      if (r) r(name);
    };
    const showBrowse = () => (browse.hidden = !window.pywebview?.api?.choose_fasta);
    showBrowse();
    window.addEventListener("pywebviewready", showBrowse);
    const updatePlaceholder = () => (nameInput.placeholder = fileStem(pathInput.value) || "file name");
    pathInput.addEventListener("input", updatePlaceholder);
    browse.addEventListener("click", async () => {
      const chosen = await window.pywebview?.api?.choose_fasta?.();
      if (chosen) {
        pathInput.value = chosen;
        updatePlaceholder();
        nameInput.focus();
      }
    });
    $('[data-action="cancel-database"]', dialog).addEventListener("click", () => dialog.close());
    form.addEventListener("submit", async (e) => {
      e.preventDefault();
      submit.disabled = true;
      status("Checking the file…", "busy");
      try {
        const info = await api("/oligon/databases", { path: pathInput.value, name: nameInput.value.trim() });
        refdbs.set(info);
        status("");
        finish(info.added);
        dialog.close();
      } catch (err) {
        status(err.message, "error");
      } finally {
        submit.disabled = false;
      }
    });
    dialog.addEventListener("close", () => finish(null));

    addDatabase = () => {
      finish(null);
      form.reset();
      updatePlaceholder();
      status("");
      $('[data-role="db-config-path"]', dialog).textContent = refdbs.info?.config ?? "databases.ini";
      dialog.showModal();
      pathInput.focus();
      return new Promise((r) => (resolve = r));
    };
  }

  function initDatabasePrefs() {
    const panel = $("#tab-prefs");
    const list = $('[data-role="db-list"]', panel);
    const config = $('[data-role="db-config"]', panel);
    const add = $('[data-action="add-database"]', panel);
    const status = (msg, kind = "") => {
      $('[data-role="db-status"]', panel).innerHTML = msg ? `<p class="msg ${kind}">${escapeHtml(msg)}</p>` : "";
    };
    const SOURCES = { environment: "POET_REFERENCE_DBS", "command line": "--reference-db" };

    refdbs.subscribe((info) => {
      list.innerHTML = info.databases.length
        ? `<table class="db-table"><tbody>${info.databases
            .map(
              (d) => `<tr>
                <td class="db-name">${escapeHtml(d.name)}</td>
                <td class="db-path muted" title="${escapeHtml(d.path)}">${escapeHtml(d.path)}</td>
                <td class="db-action">${
                  d.source === "config"
                    ? info.editable
                      ? `<button type="button" class="btn ghost small" data-remove="${escapeHtml(d.name)}">Remove</button>`
                      : ""
                    : `<span class="badge" title="Set by ${escapeHtml(d.source)}; not stored in databases.ini">${escapeHtml(SOURCES[d.source] ?? d.source)}</span>`
                }</td></tr>`,
            )
            .join("")}</tbody></table>`
        : '<p class="muted">No databases yet.</p>';
      config.innerHTML = info.editable
        ? `Stored in <code>${escapeHtml(info.config)}</code>.`
        : `Databases can only be added or removed on the computer running POET (in <code>${escapeHtml(info.config)}</code>).`;
      add.hidden = !info.editable;
    });

    list.addEventListener("click", async (e) => {
      const button = e.target instanceof Element && e.target.closest("[data-remove]");
      if (!button) return;
      const name = button.dataset.remove;
      button.disabled = true;
      try {
        refdbs.set(await api(`/oligon/databases/${encodeURIComponent(name)}`, null, { method: "DELETE" }));
        status(`Removed ${name} (the file is kept)`);
      } catch (err) {
        status(err.message, "error");
        button.disabled = false;
      }
    });
    add.addEventListener("click", async () => {
      const name = await addDatabase();
      if (name) status(`Added ${name}`);
    });
  }

  // Suggestions for a comma-separated list input, shown in a scrollable list
  // under it. (A native <datalist> with tens of thousands of taxa crashed the
  // desktop window's popup.) Filters on the entry under the caret, prefix
  // matches first, and renders at most SUGGEST_LIMIT rows.
  const SUGGEST_LIMIT = 200;
  let suggestCount = 0;
  function attachSuggest(input, getItems) {
    const list = document.createElement("ul");
    list.className = "suggest";
    list.id = `suggest-${++suggestCount}`;
    list.setAttribute("role", "listbox");
    list.hidden = true;
    input.after(list);
    input.parentElement.classList.add("has-suggest");
    input.setAttribute("role", "combobox");
    input.setAttribute("aria-autocomplete", "list");
    input.setAttribute("aria-controls", list.id);
    input.setAttribute("aria-expanded", "false");
    let matches = [];
    let active = -1;

    const entry = () => {
      const v = input.value;
      const caret = input.selectionStart ?? v.length;
      const start = caret > 0 ? v.lastIndexOf(",", caret - 1) + 1 : 0;
      const comma = v.indexOf(",", caret);
      const end = comma < 0 ? v.length : comma;
      return { start, end, text: v.slice(start, end).trim().toLowerCase() };
    };
    const setActive = (i) => {
      $(".active", list)?.classList.remove("active");
      active = i;
      const li = list.children[i];
      if (!li) return input.removeAttribute("aria-activedescendant");
      li.classList.add("active");
      li.scrollIntoView({ block: "nearest" });
      input.setAttribute("aria-activedescendant", li.id);
    };
    const close = () => {
      list.hidden = true;
      input.setAttribute("aria-expanded", "false");
      setActive(-1);
    };
    const open = (all = false) => {
      const q = entry().text;
      const items = getItems();
      if ((!q && !all) || !items.length) return close();
      const starts = [];
      const contains = [];
      for (const it of items) {
        const at = q ? it.lower.indexOf(q) : 0;
        if (at === 0) starts.push(it);
        else if (at > 0) contains.push(it);
      }
      matches = starts.concat(contains);
      if (!matches.length) return close();
      const shown = matches.slice(0, SUGGEST_LIMIT);
      list.innerHTML =
        shown
          .map(
            (it, i) =>
              `<li role="option" id="${list.id}-${i}" data-i="${i}" title="${escapeHtml(it.name)}">` +
              `<span class="name">${escapeHtml(it.name)}</span><span class="n">${it.sequences.toLocaleString()}</span></li>`,
          )
          .join("") +
        (matches.length > shown.length
          ? `<li class="more">${(matches.length - shown.length).toLocaleString()} more: keep typing to narrow down</li>`
          : "");
      list.hidden = false;
      list.scrollTop = 0;
      input.setAttribute("aria-expanded", "true");
      setActive(-1);
    };
    const pick = (i) => {
      const it = matches[i];
      if (!it) return;
      const { start, end } = entry();
      const head = start > 0 ? `${input.value.slice(0, start)} ` : "";
      input.value = head + it.name + input.value.slice(end);
      input.setSelectionRange(head.length + it.name.length, head.length + it.name.length);
      close();
      // Not trusted, so the input handler below does not reopen the list.
      input.dispatchEvent(new Event("input", { bubbles: true }));
      input.dispatchEvent(new Event("change", { bubbles: true }));
    };

    input.addEventListener("input", (e) => e.isTrusted && open());
    input.addEventListener("blur", close);
    input.addEventListener("keydown", (e) => {
      if (e.key === "ArrowDown" || e.key === "ArrowUp") {
        e.preventDefault();
        if (list.hidden) open(true);
        const n = Math.min(matches.length, SUGGEST_LIMIT);
        if (list.hidden || !n) return;
        setActive(e.key === "ArrowDown" ? (active + 1) % n : (active < 1 ? n : active) - 1);
      } else if (e.key === "Enter" && !list.hidden && active >= 0) {
        e.preventDefault();
        pick(active);
      } else if (e.key === "Escape" && !list.hidden) {
        e.preventDefault();
        e.stopPropagation();
        close();
      }
    });
    list.addEventListener("mousedown", (e) => e.preventDefault()); // keep the focus in the input
    list.addEventListener("click", (e) => {
      const li = e.target.closest("li[data-i]");
      if (li) pick(Number(li.dataset.i));
    });
  }

  function initOligon() {
    const panel = $("#tab-oligon");
    const form = $("form", panel);
    const dbSelect = $('[data-role="database"]', panel);
    const dbHelp = $('[data-role="database-help"]', panel);
    const selection = $('[data-role="selection-count"]', panel);
    const mafftStatus = $('[data-role="mafft-status"]', panel);
    const summary = $('[data-role="summary"]', panel);
    const plotWrap = $('[data-role="plot-wrap"]', panel);
    const plot = $('[data-role="plot"]', panel);
    const actions = $('[data-role="table-actions"]', panel);
    const showSelect = $('[data-role="show"]', panel);
    const tableWrap = $('[data-role="table-wrap"]', panel);
    const table = $('[data-role="table"]', panel);
    const box = $('[data-role="details"]', panel);
    const maps = {};
    let result = null; // { data, columns, rows, sort, selected, map, gene, name }
    let databases = [];
    let taxaTimer, taxaFor = null;
    let taxa = []; // { name, lower, sequences }, one per name, in the API's order

    const sourceKind = () => $('input[name="oligon-source"]:checked', panel).value;
    const setSourceKind = (kind) => {
      $(`input[name="oligon-source"][value="${kind}"]`, panel).checked = true;
      $('[data-role="source-database"]', panel).hidden = kind !== "database";
      $('[data-role="source-fasta"]', panel).hidden = kind !== "fasta";
    };
    // Tm concentrations start from Preferences, as in the Duplex Tm tab.
    const prefsConditions = () => {
      const { oligo_nm, monovalent_mm, mg_mm, dntp_mm } = state.prefs.conditions;
      return { oligo_nm, monovalent_mm, mg_mm, dntp_mm };
    };
    const defaults = () => {
      const settings = clone(state.defaults.oligon);
      settings.tm.conditions = prefsConditions();
      // The tab's own defaults: thorough test on, no exact hits in the excluding set.
      settings.thorough = true;
      settings.max_thorough = 200;
      settings.find.max_excluding = 0;
      settings.find.max_excluding_absolute = false;
      return { source: { database: "", patterns: [], excluding_patterns: [], target: "", excluding: "" }, settings };
    };
    const save = () => {
      const values = readForm(form);
      for (const k of ["target", "excluding"]) if (values.source[k].length > OLIGON_SAVE_LIMIT) values.source[k] = "";
      values.kind = sourceKind();
      values.version = 5;
      storageSet(OLIGON_KEY, values);
    };
    const updateCounts = () => {
      for (const path of ["source.target", "source.excluding"]) {
        const n = fastaCount(field(panel, path).value);
        $(`[data-count-for="${path}"]`, panel).textContent = `${n.toLocaleString()} sequence${n === 1 ? "" : "s"}`;
      }
    };

    // Defaults: 16S map (the tab is mostly used with 16S databases); otherwise oligoNdesign's.
    const initial = defaults();
    initial.settings.access.gene = "16S";
    fillForm(form, initial);
    const saved = storageGet(OLIGON_KEY);
    if (saved && typeof saved === "object") {
      // Forms saved without a version carry the old defaults (lengths 18,20; thorough
      // self-dimer 5, hairpin 3): move those, and only those, to the new ones.
      if (!(saved.version >= 2) && saved.settings) {
        const { find, thorough_settings: th } = saved.settings;
        const now = state.defaults.oligon;
        if (find && canonicalLengths(String(find.lengths ?? "")) === "18,20") find.lengths = now.find.lengths;
        if (th && Number(th.self_dimer) === 5) th.self_dimer = now.thorough_settings.self_dimer;
        if (th && Number(th.hairpin) === 3) th.hairpin = now.thorough_settings.hairpin;
      }
      // Version 3 turned the thorough test on by default.
      if (!(saved.version >= 3) && saved.settings) saved.settings.thorough = true;
      // Version 4: "In excluded, at most" defaults to 0 % instead of 1 %.
      const f = saved.settings?.find;
      if (!(saved.version >= 4) && f && !f.max_excluding_absolute && Number(f.max_excluding) === 0.01) f.max_excluding = 0;
      // Version 5: 200 candidates tested and ranked instead of 20.
      if (!(saved.version >= 5) && saved.settings && Number(saved.settings.max_thorough) === 20) saved.settings.max_thorough = 200;
      fillForm(form, saved);
    }
    const lengthsField = field(panel, "settings.find.lengths");
    lengthsField.value = canonicalLengths(lengthsField.value);
    lengthsField.addEventListener("change", () => (lengthsField.value = canonicalLengths(lengthsField.value)));
    setSourceKind(saved?.kind === "fasta" ? "fasta" : "database");
    updateCounts();
    form.addEventListener("input", save);
    form.addEventListener("change", save);
    $$('input[name="oligon-source"]', panel).forEach((r) => r.addEventListener("change", () => (setSourceKind(r.value), save())));
    $$("textarea", panel).forEach((ta) => ta.addEventListener("input", updateCounts));
    // Accessibility filters do nothing without a map: dim and disable them.
    const mapField = field(panel, "settings.access.gene");
    const syncMap = () => {
      for (const el of $$("[data-needs-map]", panel)) {
        el.classList.toggle("off", !mapField.value);
        $$("input, select", el).forEach((i) => (i.disabled = !mapField.value));
      }
    };
    mapField.addEventListener("change", syncMap);
    syncMap();
    $('[data-action="oligon-defaults"]', panel).addEventListener("click", () => {
      const { settings } = defaults();
      settings.access.gene = field(panel, "settings.access.gene").value;
      fillForm(form, { settings });
      syncTm();
      syncMap();
      save();
    });

    // Melting temperature (expert options): probe/target chemistry toggles and
    // the parameter set that applies.
    const tmHybrid = field(panel, "settings.tm.hybrid");
    const tmBox = $('[data-role="tm-expert"]', panel);
    const syncTm = () => {
      if (!/^(dna|rna)\/(dna|rna)$/.test(tmHybrid.value)) tmHybrid.value = state.defaults.oligon.tm.hybrid;
      const [pc, tc] = chemOf(tmHybrid.value);
      $$(".strand-pick", tmBox).forEach((row) => {
        const chem = row.dataset.strand === "oligo" ? pc : tc;
        row.dataset.chem = chem;
        $$(".chem-btn", row).forEach((b) => b.setAttribute("aria-checked", String(b.dataset.chem === chem)));
      });
      const kind = pc === tc ? tmHybrid.value : "hybrid";
      $$("[data-params]", tmBox).forEach((el) => (el.hidden = el.dataset.params !== kind));
    };
    $$(".strand-pick", tmBox).forEach((row) =>
      $$(".chem-btn", row).forEach((button) =>
        button.addEventListener("click", () => {
          const [pc, tc] = chemOf(tmHybrid.value);
          tmHybrid.value = row.dataset.strand === "oligo" ? `${button.dataset.chem}/${tc}` : `${pc}/${button.dataset.chem}`;
          syncTm();
          save();
        }),
      ),
    );
    $('[data-action="oligon-tm-prefs"]', panel).addEventListener("click", () => {
      fillForm(form, { settings: { tm: { conditions: prefsConditions() } } });
      save();
    });
    syncTm();

    // The select lists the databases, then (below a separator) "Add database…".
    const addChosen = () => dbSelect.selectedOptions[0]?.hasAttribute("data-add") ?? false;
    let dbValue = saved?.source?.database ?? "";
    let rendered = null;
    refdbs.subscribe((info) => {
      databases = info.databases;
      const options = databases.length
        ? databases.map((d) => `<option value="${escapeHtml(d.name)}" title="${escapeHtml(d.path)}">${escapeHtml(d.name)}</option>`).join("")
        : '<option value="">(no databases configured)</option>';
      dbSelect.innerHTML = options + (info.editable ? '<hr><option value="" data-add>Add database…</option>' : "");
      if (info.editable && !$("hr", dbSelect)) {
        // Browsers without <hr> in <select>: a disabled line instead.
        const line = new Option("──────────", "", false, false);
        line.disabled = true;
        dbSelect.insertBefore(line, dbSelect.lastElementChild);
      }
      if (dbValue && databases.some((d) => d.name === dbValue)) dbSelect.value = dbValue;
      else dbSelect.value = databases[0]?.name ?? "";
      dbValue = dbSelect.value;
      dbHelp.hidden = databases.length > 0;
      dbHelp.innerHTML = info.editable
        ? "No databases yet: choose <em>Add database…</em> above, or add them in Preferences."
        : `No databases yet: add <code>Name = /path/file.fasta</code> lines to <code>${escapeHtml(info.config)}</code>.`;
      mafftStatus.hidden = info.mafft.available;
      mafftStatus.textContent = "MAFFT not found: accessibility is approximate.";
      if (dbValue !== rendered) {
        rendered = dbValue;
        taxaFor = null;
        refreshTaxa();
      }
    });

    async function refreshTaxa() {
      const database = dbSelect.value;
      if (!database) {
        selection.textContent = "";
        taxa = [];
        return;
      }
      const source = readForm(form).source;
      try {
        const data = await api("/oligon/taxa", {
          source: { database, patterns: source.patterns, excluding_patterns: source.excluding_patterns },
        });
        if (taxaFor !== database) {
          taxaFor = database;
          const seen = new Set();
          taxa = [];
          for (const t of data.taxa) {
            if (seen.has(t.name)) continue;
            seen.add(t.name);
            taxa.push({ name: t.name, lower: t.name.toLowerCase(), sequences: t.sequences });
          }
        }
        selection.textContent = source.patterns.length
          ? `${data.target.toLocaleString()} target · ${data.excluding.toLocaleString()} excluded · ${data.sequences.toLocaleString()} in total`
          : `${data.sequences.toLocaleString()} sequences`;
        selection.classList.toggle("warn", source.patterns.length > 0 && data.target === 0);
      } catch (err) {
        selection.textContent = err.message;
      }
    }
    dbSelect.addEventListener("change", async () => {
      if (!addChosen()) {
        dbValue = rendered = dbSelect.value;
        taxaFor = null;
        refreshTaxa();
        return;
      }
      dbSelect.value = dbValue; // before the form's change handler saves it
      const name = await addDatabase();
      if (name && databases.some((d) => d.name === name)) {
        dbSelect.value = dbValue = rendered = name;
        save();
        taxaFor = null;
        refreshTaxa();
      }
    });
    for (const path of ["source.patterns", "source.excluding_patterns"]) {
      attachSuggest(field(panel, path), () => taxa);
      field(panel, path).addEventListener("input", () => {
        clearTimeout(taxaTimer);
        taxaTimer = setTimeout(refreshTaxa, 300);
      });
    }
    refdbs.load().catch((err) => {
      dbHelp.hidden = false;
      dbHelp.textContent = err.message;
    });

    // --------------------------------------------------------------- run

    const prune = (obj) =>
      Object.fromEntries(
        Object.entries(obj)
          .filter(([, v]) => v !== null && v !== "")
          .map(([k, v]) => [k, v && typeof v === "object" && !Array.isArray(v) ? prune(v) : v]),
      );
    function request() {
      const values = readForm(form);
      const settings = prune(values.settings);
      settings.access = { gene: values.settings.access.gene }; // "" = no accessibility
      if (!settings.access.gene && settings.filter) {
        // The map's filters are disabled (and would fail) without a map.
        const { min_class, min_brightness, regions, ...rest } = settings.filter;
        settings.filter = rest;
      }
      if (values.settings.rank) settings.rank = { ...settings.rank, columns: values.settings.rank.columns, orders: values.settings.rank.orders, weights: values.settings.rank.weights };
      const source =
        sourceKind() === "database"
          ? { database: values.source.database, patterns: values.source.patterns, excluding_patterns: values.source.excluding_patterns }
          : { target: values.source.target, excluding: values.source.excluding };
      // The salt correction method is a global preference, as for the Duplex Tm tab.
      const saltCorrection = state.prefs.conditions.salt_correction ?? state.defaults.conditions.salt_correction;
      settings.tm = { ...settings.tm, conditions: { ...settings.tm?.conditions, salt_correction: saltCorrection } };
      return { source, settings, conditions: state.prefs.conditions };
    }

    const tile = (label, value, note = "") =>
      `<div class="tile"><span class="label">${label}</span><span class="value">${value}</span>${note ? `<span class="note">${note}</span>` : ""}</div>`;

    function renderSummary() {
      const { data } = result;
      const ranked = data.candidates.filter((c) => c.rank != null).length;
      const time = data.timings.reduce((s, [, t]) => s + t, 0);
      summary.innerHTML = `${data.warnings.map((w) => `<p class="msg warn">${escapeHtml(w)}</p>`).join("")}
        <div class="tiles">
        ${tile("Target", data.target_sequences.toLocaleString(), "sequences")}
        ${tile("Excluding", data.excluding_sequences.toLocaleString(), "sequences")}
        ${tile("Candidates", data.candidates.length.toLocaleString(), ranked !== data.candidates.length ? `${ranked.toLocaleString()} ranked` : "all ranked")}
        ${tile("Time", `${time.toFixed(1)} s`, data.timings.map(([k, t]) => `${k} ${t.toFixed(1)} s`).join(" · "))}
      </div>`;
      summary.hidden = false;
    }

    const value = (c, key) => {
      if (key === "rank") return c.rank;
      if (key === "identifier") return c.identifier;
      if (key === "sequence") return c.sequence;
      if (key === "@template") return result.template ? c.values[result.template] : null;
      return c.values[key];
    };
    const cell = (c, key, kind) => {
      const v = value(c, key);
      if (v === null || v === undefined) return '<span class="muted">—</span>';
      if (kind === "pct") return `${(v * 100).toFixed(1)}%`;
      if (kind === "pct0") return `${Math.round(v * 100)}%`;
      if (kind === "fixed1") return fmt(v, 1);
      if (kind === "fixed2") return fmt(v, 2);
      if (kind === "cls") return `<span class="class-chip cls-${escapeHtml(v)}">${escapeHtml(v)}</span>`;
      if (kind === "num" && typeof v === "number") return v.toLocaleString();
      return escapeHtml(v);
    };

    function visibleRows() {
      const show = showSelect.value;
      if (show === "ranked") return result.rows.filter((c) => c.rank != null);
      return result.rows;
    }

    function renderTable() {
      const { data } = result;
      const rows = visibleRows();
      const shown = rows.slice(0, OLIGON_ROW_LIMIT);
      actions.hidden = tableWrap.hidden = false;
      $('[data-role="count"]', panel).textContent =
        `${rows.length.toLocaleString()} candidate${rows.length === 1 ? "" : "s"}` +
        (shown.length < rows.length ? ` · first ${shown.length.toLocaleString()} shown` : "");
      const sort = result.sort;
      table.innerHTML =
        `<thead><tr>${result.columns
          .map(([label, key, kind, title], i) => {
            const s = sort && sort.col === i ? (sort.dir > 0 ? "ascending" : "descending") : "none";
            const head = key === "@template" ? (result.gene === "18S" ? "S. cer. pos." : "E. coli pos.") : label;
            return `<th scope="col" data-col="${i}" aria-sort="${s}" class="${kind === "seq" || kind === "text" ? "text" : "num"}" title="${escapeHtml(title)}">${escapeHtml(head)}</th>`;
          })
          .join("")}</tr></thead>` +
        `<tbody>${shown
          .map(
            (c) => `<tr data-id="${escapeHtml(c.identifier)}" aria-selected="${c === result.selected}" class="${c.passed_filter ? "" : "out"}">${result.columns
              .map(([, key, kind]) => `<td class="${kind === "seq" ? "seq" : kind === "text" ? "text" : kind === "cls" ? "cls" : "num"}" ${kind === "seq" ? COPY_ATTRS : ""}>${cell(c, key, kind)}</td>`)
              .join("")}</tr>`,
          )
          .join("")}</tbody>`;
      $$("th", table).forEach((th) =>
        th.addEventListener("click", () => {
          const col = Number(th.dataset.col);
          const [, key, kind] = result.columns[col];
          const ascendingFirst = key === "rank" || kind === "text" || kind === "seq" || /mismatch|hitsE|count|consecutive|@template/.test(key);
          const dir = result.sort && result.sort.col === col ? -result.sort.dir : ascendingFirst ? 1 : -1;
          const missing = dir > 0 ? Infinity : -Infinity;
          const v = (c) => value(c, key) ?? (kind === "text" || kind === "seq" ? "" : missing);
          result.sort = { col, dir };
          result.rows = [...result.rows].sort((a, b) => (v(a) < v(b) ? -dir : v(a) > v(b) ? dir : 0));
          renderTable();
        }),
      );
      const byId = new Map(data.candidates.map((c) => [c.identifier, c]));
      $$("tbody tr", table).forEach((tr) => tr.addEventListener("click", () => selectingText() || select(byId.get(tr.dataset.id))));
    }

    function renderPlot() {
      const map = result.map;
      plotWrap.hidden = !map;
      if (!map) return;
      const W = Math.max(320, plotWrap.clientWidth || 800), H = 150;
      // Map brightness from Behrens et al. (2003); lines mark the ranked candidates.
      const left = 34, right = 12, top = 22, bottom = 30;
      const pw = W - left - right, ph = H - top - bottom;
      const x = (pos) => left + ((pos - 1) / map.length) * pw;
      const y = (f) => top + ph * (1 - f);
      const runs = map.runs
        .map((r) => `<rect class="cls cls-${r.shade}" x="${x(r.start).toFixed(2)}" width="${Math.max(0.5, x(r.end + 1) - x(r.start)).toFixed(2)}" y="${y(r.level).toFixed(2)}" height="${(ph * r.level).toFixed(2)}"><title>${r.start}–${r.end}: class ${r.class}</title></rect>`)
        .join("");
      const regions = map.regions
        .filter((r) => r.name.startsWith("V"))
        .map((r) => `<text x="${((x(r.start) + x(r.end + 1)) / 2).toFixed(1)}" y="${H - 16}" text-anchor="middle">${escapeHtml(r.name)}</text>`)
        .join("");
      const hits = result.data.candidates
        .filter((c) => c.rank != null && result.template && c.values[result.template] != null)
        .map((c) => {
          const px = x(c.values[result.template]).toFixed(2);
          const cls = `hit${c === result.selected ? " sel" : ""}`;
          return `<line class="${cls}" data-id="${escapeHtml(c.identifier)}" x1="${px}" x2="${px}" y1="${top - 8}" y2="${top + ph}"><title>${escapeHtml(c.identifier)} · ${escapeHtml(c.sequence)} · rank ${c.rank}</title></line>`;
        })
        .join("");
      const ticks = [0, 0.5, 1]
        .map((f) => `<line class="grid" x1="${left}" x2="${left + pw}" y1="${y(f)}" y2="${y(f)}"/><text x="${left - 5}" y="${y(f) + 3.5}" text-anchor="end">${f * 100}%</text>`)
        .join("");
      plot.setAttribute("viewBox", `0 0 ${W} ${H}`);
      plot.setAttribute("height", H);
      plot.innerHTML = `${ticks}${runs}${hits}${regions}
        <text x="${left}" y="${H - 3}">1</text><text x="${left + pw}" y="${H - 3}" text-anchor="end">${map.length}</text>
        <text x="${left + pw / 2}" y="${H - 3}" text-anchor="middle">${result.gene === "18S" ? "S. cerevisiae 18S" : "E. coli 16S"} position</text>`;
      $$(".hit", plot).forEach((l) => l.addEventListener("click", () => select(result.data.candidates.find((c) => c.identifier === l.dataset.id), true)));
    }

    const copyButton = (text) => `<button type="button" class="btn ghost small" data-copy="${escapeHtml(text)}">Copy</button>`;

    function taxonSummary(names) {
      // Hit identities are whole headers: count them by genus (second-last rank) when SILVA-style.
      const counts = new Map();
      for (const name of names) {
        const tax = name.split(/\s+/).slice(1).join(" ").split(";").map((t) => t.trim()).filter(Boolean);
        const key = tax.length >= 2 ? tax[tax.length - 2] : tax[0] || name.split(/\s+/)[0];
        counts.set(key, (counts.get(key) || 0) + 1);
      }
      return [...counts].sort((a, b) => b[1] - a[1]);
    }

    function thoroughHtml(t) {
      if (!t) return "";
      const parts = [];
      // AutoDimer hits: lineup, score and ΔG, the strongest (most negative ΔG) first.
      const hits = (list, label, min) => {
        const sorted = [...list].sort((x, y) => (x.dg ?? 0) - (y.dg ?? 0) || y.score - x.score);
        return `<div><h3>${label} (score ≥ ${escapeHtml(min)}): ${list.length}</h3>${sorted
          .slice(0, 6)
          .map((h) => `<p class="muted">Score ${h.score} · ΔG ${h.dg == null ? "> 0" : `${fmt(h.dg, 2)} kcal/mol`}${h.loop ? ` · ${h.loop}-base loop` : ""}</p><pre>${escapeHtml(h.lineup)}</pre>`)
          .join("")}${list.length > 6 ? `<p class="muted">… ${list.length - 6} more</p>` : ""}</div>`;
      };
      const ts = result.request?.settings?.thorough_settings ?? {};
      const dflt = state.defaults.oligon.thorough_settings;
      if (t.self_dimers) parts.push(hits(t.self_dimers, "Self-dimers", ts.self_dimer ?? dflt.self_dimer));
      if (t.hairpins) parts.push(hits(t.hairpins, "Hairpins", ts.hairpin ?? dflt.hairpin));
      const mm = t.mismatches
        .map((m) => {
          const taxa = taxonSummary(m.identities);
          return `<div><h3>${m.mismatches} wildcard${m.mismatches === 1 ? "" : "s"}: ${m.hits} excluding sequence${m.hits === 1 ? "" : "s"}</h3>
            ${m.positions.length ? `<p class="muted">Positions (hits): ${m.positions.map(([p, n]) => `${escapeHtml(p)} (${n})`).join(", ")}</p>` : ""}
            ${taxa.length ? `<div class="table-wrap taxa-wrap"><table class="results-table taxa"><thead><tr><th>Hit taxon</th><th class="num">Sequences</th></tr></thead>
              <tbody>${taxa.map(([n, c]) => `<tr><td class="taxon" title="${escapeHtml(n)}">${escapeHtml(n)}</td><td class="num">${c}</td></tr>`).join("")}</tbody></table></div>` : ""}</div>`;
        })
        .join("");
      return `<div class="two-col">${parts.join("")}${mm}</div>`;
    }

    function renderDetails() {
      const c = result.selected;
      if (!c) {
        box.hidden = true;
        return;
      }
      const v = c.values;
      const probe = v.revCom;
      const pos = result.template ? v[result.template] : null;
      const tm = (x) => (x == null ? "—" : `${fmt(x, 1)} °C`);
      const tmLabel = (t) => {
        const [pc, tc] = chemOf(t?.hybrid ?? state.defaults.oligon.tm.hybrid);
        return `${pc.toUpperCase()} probe on ${tc.toUpperCase()}`;
      };
      box.innerHTML = `
        <div class="detail-head"><h2>${escapeHtml(c.identifier)}</h2>
          <span class="muted">${c.rank != null ? `rank ${c.rank}` : c.passed_filter ? "not ranked" : "filtered out"}${pos != null ? ` · ${result.gene === "18S" ? "S. cerevisiae" : "E. coli"} position ${pos}` : ""}${v.region ? ` · ${escapeHtml(v.region)}` : ""}</span>
          <span class="spacer"></span>
          <button type="button" class="btn small" data-action="analyse-oligo">Primer analysis</button>
          <button type="button" class="btn small" data-action="to-autodimer">Add to AutoDimer</button></div>
        <div class="primer-cards">
          <div class="primer-card fwd"><h3>Oligo, target sense (forward primer)</h3><div class="ino-row"><span class="ino-seq">${escapeHtml(c.sequence)}</span>${copyButton(c.sequence)}</div></div>
          <div class="primer-card rev"><h3>Probe / reverse primer (5′→3′)</h3><div class="ino-row"><span class="ino-seq">${escapeHtml(probe)}</span>${copyButton(probe)}</div></div>
        </div>
        <div class="tiles">
          ${tile("Target coverage", `${(v.hitsT_prop * 100).toFixed(1)}%`, `${v.hitsT.toLocaleString()} occurrences in ${result.data.target_sequences.toLocaleString()} sequences`)}
          ${tile("Excluding hits", v.hitsE.toLocaleString(), [1, 2, 3, 4].filter((k) => v[`mismatch${k}_indel`] != null).map((k) => `≤${k} edit${k > 1 ? "s" : ""}: ${v[`mismatch${k}_indel`]}`).join(" · ") || "exact matches")}
          ${tile("Tm", tm(v.Tm_NN), `${tmLabel(result.request?.settings?.tm)} · GC formula ${tm(v.Tm)}`)}
          ${tile("Formamide", v.F35t == null ? "—" : `${fmt(v.F35t, 1)} %`, "at 35 °C")}
          ${v.class ? tile("Accessibility", `<span class="class-chip cls-${escapeHtml(v.class)}">${escapeHtml(v.class)}</span> ${Math.round(v.average_brightness * 100)}%`, `brightness ${Math.round(v.average_min_brightness * 100)}–${Math.round(v.average_max_brightness * 100)}%`) : ""}
          ${tile("Self-dimer ΔG", v.dimer_dG == null ? "—" : `${fmt(v.dimer_dG, 2)}`, `kcal/mol; probe ${v.probe_dimer_dG == null ? "—" : fmt(v.probe_dimer_dG, 2)}`)}
        </div>
        <div class="oligo-hits" data-role="hits"><h3>Matches</h3><p class="muted">Searching the target and excluded sequences…</p></div>
        ${c.thorough ? `<h3>Thorough test</h3>${thoroughHtml(c.thorough)}` : ""}`;
      box.hidden = false;
      loadHits(c);
      $$("[data-copy]", box).forEach((b) =>
        b.addEventListener("click", async () => {
          b.textContent = (await copyText(b.dataset.copy)) ? "Copied" : "Copy failed";
        }),
      );
      $('[data-action="analyse-oligo"]', box).addEventListener("click", () => {
        const tab = $("#tab-analyse");
        field(tab, "forward").value = c.sequence;
        field(tab, "reverse").value = probe;
        $('.tabs [data-tab="analyse"]').click();
        $("form", tab).requestSubmit();
      });
      $('[data-action="to-autodimer"]', box).addEventListener("click", () => {
        const ta = field($("#tab-autodimer"), "sequences");
        const text = ta.value.trim();
        ta.value = `${text ? `${text}\n` : ""}>${c.identifier} probe\n${probe}\n`;
        ta.dispatchEvent(new Event("input", { bubbles: true }));
        toast(`Added ${c.identifier} probe to AutoDimer`);
      });
    }

    // ---- which sequences the selected oligo matches

    // Edits listed: the run's near-match setting, at least 2.
    const hitEdits = () => {
      const text = result.request.settings.test?.mismatches ?? state.defaults.oligon.test.mismatches;
      return Math.max(2, ...String(text).match(/\d+/g)?.map(Number) ?? []);
    };
    // Header "ID Domain;...;Genus;Species" -> { id, species } (species = last rank).
    const strainOf = (name) => {
      const [id, ...rest] = name.trim().split(/\s+/);
      const tax = rest.join(" ").split(";").map((t) => t.trim()).filter(Boolean);
      return { id, species: tax.length ? tax[tax.length - 1] : rest.join(" ") || id };
    };
    function hitGroup(title, names, total, note = "") {
      if (!names.length) return `<div class="hit-group"><h4>${escapeHtml(title)} <span class="muted">· none</span></h4></div>`;
      const bySpecies = new Map();
      for (const n of names) {
        const { id, species } = strainOf(n);
        if (!bySpecies.has(species)) bySpecies.set(species, []);
        bySpecies.get(species).push(id);
      }
      const rows = [...bySpecies].sort((a, b) => b[1].length - a[1].length || a[0].localeCompare(b[0]));
      const SHOW = 6;
      return `<div class="hit-group"><h4>${escapeHtml(title)} <span class="muted">· ${names.length.toLocaleString()}${total != null ? ` of ${total.toLocaleString()}` : ""} sequence${names.length === 1 && total == null ? "" : "s"}${note}</span></h4>
        <div class="table-wrap taxa-wrap"><table class="results-table taxa hits"><thead><tr><th>Species</th><th class="num">Seqs</th><th>Sequence IDs (strains)</th></tr></thead><tbody>${rows
          .map(
            ([sp, ids]) => `<tr><td class="taxon" title="${escapeHtml(sp)}">${escapeHtml(sp)}</td><td class="num">${ids.length}</td>
              <td class="ids" title="${escapeHtml(ids.slice(0, 300).join(", "))}${ids.length > 300 ? " …" : ""}">${escapeHtml(ids.slice(0, SHOW).join(", "))}${ids.length > SHOW ? ` <span class="muted">+${ids.length - SHOW} more</span>` : ""}</td></tr>`,
          )
          .join("")}</tbody></table></div></div>`;
    }
    function renderHits(c, h) {
      const el = $('[data-role="hits"]', box);
      if (!el || result.selected !== c) return;
      const near = h.excluding_hits.reduce((s, g) => s + g.names.length, 0);
      el.innerHTML = `<div class="detail-head"><h3>Matches</h3><span class="muted">bound = exact match of the target-sense oligo; edits = substitutions, insertions or deletions</span></div>
        <div class="two-col">
          ${hitGroup("Target, bound", h.target_hits, h.target)}
          ${h.target_missed.length ? hitGroup("Target, not bound", h.target_missed, h.target) : ""}
          ${h.excluding_hits.map((g) => hitGroup(`Excluded, ${g.edits ? `${g.edits} edit${g.edits > 1 ? "s" : ""}` : "exact match"}`, g.names, null, g.edits ? ` · ≤${g.edits}: ${h.excluding_hits.filter((x) => x.edits <= g.edits).reduce((s, x) => s + x.names.length, 0).toLocaleString()}` : "")).join("")}
        </div>
        <p class="muted">${near.toLocaleString()} of ${h.excluding.toLocaleString()} excluded sequences within ${h.max_edits} edits.</p>`;
    }
    async function loadHits(c) {
      result.hits ??= new Map();
      const cached = result.hits.get(c.identifier);
      if (cached) return renderHits(c, cached);
      try {
        const h = await api("/oligon/hits", { source: result.request.source, oligo: c.sequence, max_edits: hitEdits() });
        result.hits.set(c.identifier, h);
        renderHits(c, h);
      } catch (err) {
        const el = $('[data-role="hits"]', box);
        if (el && result.selected === c) el.innerHTML = `<h3>Matches</h3><p class="msg error">${escapeHtml(err.message)}</p>`;
      }
    }

    function select(c, scroll = false) {
      if (!c) return;
      result.selected = c;
      renderTable();
      renderPlot();
      renderDetails();
      const row = scroll && $(`tr[data-id="${CSS.escape(c.identifier)}"]`, table);
      if (row) {
        const head = $("thead", table).offsetHeight;
        if (row.offsetTop - head < tableWrap.scrollTop || row.offsetTop + row.offsetHeight > tableWrap.scrollTop + tableWrap.clientHeight) {
          tableWrap.scrollTop = row.offsetTop - head - tableWrap.clientHeight / 3;
        }
      }
    }

    function clearResults() {
      result = null;
      [summary, plotWrap, actions, tableWrap, box].forEach((el) => (el.hidden = true));
    }

    form.addEventListener("submit", async (event) => {
      event.preventDefault();
      if (!form.reportValidity()) return;
      const button = event.submitter;
      setStatus(panel, "");
      clearResults();
      const body = request();
      await busy(button, async () => {
        setStatus(panel, "Searching…", "busy");
        try {
          const data = await api("/oligon", body);
          const gene = body.settings.access.gene;
          if (gene && !maps[gene]) maps[gene] = await api(`/oligon/map/${gene}`);
          const template = data.columns.find((k) => k.endsWith("_start_position") && k !== "start_position") || null;
          const columns = OLIGON_COLUMNS.filter(([, key]) => ["rank", "identifier", "sequence"].includes(key) || (key === "@template" ? template : data.columns.includes(key)));
          const rows = [...data.candidates].sort((a, b) => (a.rank ?? Infinity) - (b.rank ?? Infinity));
          result = { data, columns, rows, sort: null, selected: null, map: gene ? maps[gene] : null, gene, template, request: body };
          setStatus(panel, data.candidates.length ? "" : "No oligos found. Lower “In target, at least” or raise “In excluded, at most”.", data.candidates.length ? "" : "error");
          if (!data.candidates.length) return;
          showSelect.value = data.candidates.some((c) => c.rank != null) ? "ranked" : "all";
          renderSummary();
          select(rows[0], true); // rows are sorted by rank
        } catch (err) {
          clearResults();
          setStatus(panel, err.message, "error");
        }
      });
    });
    showSelect.addEventListener("change", () => result && renderTable());
    const base = () => (result ? (result.request.source.patterns?.[0] || "oligoN").replace(/[^\w.-]+/g, "_") : "oligoN");
    const tsv = (rows, withRank) => {
      const cols = result.data.columns;
      const head = ["identifier", "sequence", ...cols, ...(withRank ? ["rank"] : [])];
      const lines = rows.map((c) => [c.identifier, c.sequence, ...cols.map((k) => c.values[k] ?? ""), ...(withRank ? [c.rank] : [])].join("\t"));
      return [head.join("\t"), ...lines].join("\n") + "\n";
    };
    const rankedRows = () => result.data.candidates.filter((c) => c.rank != null).sort((a, b) => a.rank - b.rank);
    $('[data-action="export-log"]', panel).addEventListener("click", () => result && download(`${base()}_log.tsv`, tsv(result.data.candidates, false), "text/tab-separated-values"));
    $('[data-action="export-ranked"]', panel).addEventListener("click", () => result && download(`${base()}_ranked.tsv`, tsv(rankedRows(), true), "text/tab-separated-values"));
    $('[data-action="export-fasta"]', panel).addEventListener("click", () => result && download(`${base()}_candidates.fasta`, visibleRows().map((c) => `>${c.identifier}\n${c.sequence}\n`).join("")));
    $('[data-action="export-probes"]', panel).addEventListener("click", () => result && download(`${base()}_probes.fasta`, visibleRows().map((c) => `>${c.identifier}_revCom\n${c.values.revCom}\n`).join("")));

    window.addEventListener("resize", () => result && !panel.hidden && renderPlot());
    $('.tabs [data-tab="oligon"]').addEventListener("click", () => result && requestAnimationFrame(renderPlot));
  }

  // ---------------------------------------------------------- AutoDimer tab

  const AUTODIMER_KEY = "poet.autodimer.v1";
  const AUTODIMER_COLUMNS = [
    // label, key, numeric
    ["Oligos", "labels", false],
    ["Score", "score", true],
    ["Matches", "matches", true],
    ["Tm (°C)", "tm", true],
    ["ΔG (kcal/mol)", "dg", true],
    ["Alignment", "lineup", false],
  ];
  const AUTODIMER_KINDS = {
    dimers: { name: "primer-dimers", scorePath: "settings.min_score", lower: (s) => s - 1 },
    // Hairpin stems are short, so drop straight to a typical hairpin score.
    hairpins: { name: "hairpins", scorePath: "settings.hairpin_min_score", lower: (s) => Math.min(s - 1, 3) },
  };

  function countOligos(text) {
    const lines = text.split(/\r?\n/).map((l) => l.trim()).filter(Boolean);
    const labels = lines.filter((l) => l.startsWith(">")).length;
    return labels || lines.length;
  }

  function initAutoDimer() {
    const panel = $("#tab-autodimer");
    const form = $("form", panel);
    const textarea = field(panel, "sequences");
    const counter = $('[data-role="oligo-count"]', panel);
    let result = null; // { data, settings, sections: { dimers: {rows, sort}, hairpins: {rows, sort} } }

    const updateCount = () => {
      const n = countOligos(textarea.value);
      counter.textContent = `${n} sequence${n === 1 ? "" : "s"}`;
    };
    const save = () => storageSet(AUTODIMER_KEY, readForm(form));
    fillForm(form, { sequences: "", settings: state.defaults.autodimer });
    const saved = storageGet(AUTODIMER_KEY);
    if (saved && typeof saved === "object") fillForm(form, saved);
    updateCount();
    textarea.addEventListener("input", () => (updateCount(), save()));
    form.addEventListener("change", save);
    $('[data-action="autodimer-defaults"]', panel).addEventListener("click", () => {
      fillForm(form, { settings: state.defaults.autodimer });
      save();
    });

    const value = (row, key) => (key === "labels" ? row.label ?? `${row.label_1} vs ${row.label_2}` : row[key]);
    const shown = (v, missing) => (v === null ? missing : v.toFixed(1));
    const labelsHtml = (row) => {
      if (row.label !== undefined) return escapeHtml(row.label);
      if (row.self_dimer) return `${escapeHtml(row.label_1)}<br><span class="vs">self-dimer</span>`;
      return `${escapeHtml(row.label_1)}<br><span class="vs">vs</span> ${escapeHtml(row.label_2)}`;
    };

    function renderSection(kind) {
      const section = $(`[data-section="${kind}"]`, panel);
      const { rows, sort } = result.sections[kind];
      const { comparisons } = result.data[kind];
      const score = getPath(result.settings, AUTODIMER_KINDS[kind].scorePath);
      section.hidden = false;
      $('[data-role="section-count"]', section).textContent =
        `${rows.length.toLocaleString()} hit${rows.length === 1 ? "" : "s"} · score ≥ ${score} · ` +
        `${comparisons.toLocaleString()} ${kind === "dimers" ? "pairs" : "oligos"} screened`;
      const empty = $('[data-role="section-empty"]', section);
      const wrap = $('[data-role="table-wrap"]', section);
      empty.hidden = rows.length > 0;
      wrap.hidden = !rows.length;
      if (!rows.length) {
        empty.innerHTML = `No ${AUTODIMER_KINDS[kind].name} found at score ${escapeHtml(score)}. <a href="#" data-action="lower-score">Try a lower score</a>`;
        $('[data-action="lower-score"]', empty).addEventListener("click", (event) => {
          event.preventDefault();
          const input = field(panel, AUTODIMER_KINDS[kind].scorePath);
          input.value = AUTODIMER_KINDS[kind].lower(score);
          save();
          form.requestSubmit();
        });
        return;
      }
      const table = $('[data-role="table"]', section);
      table.innerHTML =
        `<thead><tr>${AUTODIMER_COLUMNS.map(([label, , numeric], i) => {
          const s = sort && sort.col === i ? (sort.dir > 0 ? "ascending" : "descending") : "none";
          const text = i === 4 ? `ΔG at ${result.settings.settings.dg_temp_c} °C (kcal/mol)` : label;
          return `<th scope="col" data-col="${i}" aria-sort="${s}" class="${numeric ? "num" : "text"}">${escapeHtml(text)}</th>`;
        }).join("")}</tr></thead>` +
        `<tbody>${rows
          .map(
            (row) => `<tr>
              <td class="labels">${labelsHtml(row)}</td>
              <td class="num">${row.score}</td>
              <td class="num">${row.matches}</td>
              <td class="num">${shown(row.tm, "< 0")}</td>
              <td class="num">${shown(row.dg, "> 0")}</td>
              <td class="seq"><pre>${escapeHtml(row.lineup)}</pre></td>
            </tr>`,
          )
          .join("")}</tbody>`;
      $$("th", table).forEach((th) =>
        th.addEventListener("click", () => {
          const col = Number(th.dataset.col);
          const key = AUTODIMER_COLUMNS[col][1];
          const current = result.sections[kind];
          const dir = current.sort && current.sort.col === col ? -current.sort.dir : 1;
          // "< 0" and "> 0" (null) sort as the least and most stable values.
          const missing = key === "tm" ? -Infinity : key === "dg" ? Infinity : "";
          const v = (row) => value(row, key) ?? missing;
          current.sort = { col, dir };
          current.rows = [...current.rows].sort((a, b) => (v(a) < v(b) ? -dir : v(a) > v(b) ? dir : 0));
          renderSection(kind);
        }),
      );
    }

    function render() {
      $('[data-role="table-actions"]', panel).hidden = false;
      $('[data-role="count"]', panel).textContent =
        `${result.data.sequences} sequence${result.data.sequences === 1 ? "" : "s"} screened`;
      Object.keys(AUTODIMER_KINDS).forEach(renderSection);
    }

    form.addEventListener("submit", async (event) => {
      event.preventDefault();
      setStatus(panel, "");
      $('[data-role="table-actions"]', panel).hidden = true;
      $$("[data-section]", panel).forEach((s) => (s.hidden = true));
      const button = $("button[type=submit]", form);
      await busy(button, async () => {
        try {
          const values = readForm(form);
          setStatus(panel, "Screening…", "busy");
          const data = await api("/autodimer", values);
          setStatus(panel, "");
          result = {
            data,
            settings: values,
            sections: {
              dimers: { rows: data.dimers.hits, sort: null },
              hairpins: { rows: data.hairpins.hits, sort: null },
            },
          };
          render();
        } catch (err) {
          setStatus(panel, err.message, "error");
        }
        revealResults();
      });
    });

    // The button sits below a tall form, so bring the results (at the top of
    // their column, possibly under the sticky header) into view.
    function revealResults() {
      const box = $(".results", panel);
      const header = $(".topbar").offsetHeight;
      const top = box.getBoundingClientRect().top;
      if (top < header || top > window.innerHeight - 60) {
        window.scrollTo(0, Math.max(0, window.scrollY + top - header - 12));
      }
    }

    $('[data-action="save-text"]', panel).addEventListener("click", () => {
      if (result) download("autodimer.txt", result.data.text);
    });
  }

  // ---------------------------------------------------------- sequence boxes

  function initSequenceBoxes() {
    $$("textarea[data-path]").forEach((ta) => ta.addEventListener("input", () => updateLength(ta)));
    $$("input[type=file][data-load-into]").forEach((input) =>
      input.addEventListener("change", async () => {
        const file = input.files[0];
        if (!file) return;
        const ta = field(input.closest(".panel"), input.dataset.loadInto);
        ta.value = await file.text();
        ta.dispatchEvent(new Event("input"));
        input.value = "";
      }),
    );
    $$("[data-action=revcomp]").forEach((btn) =>
      btn.addEventListener("click", () => {
        const ta = field(btn.closest(".panel"), btn.dataset.target);
        const seq = cleanSequence(ta.value);
        const header = ta.value.trim().startsWith(">") ? ta.value.trim().split(/\r?\n/)[0] + " (reverse complement)\n" : "";
        ta.value = header + reverseComplement(seq);
        updateLength(ta);
      }),
    );
  }

  // ----------------------------------------------------------------- Ensembl

  function initEnsembl() {
    const dialog = $("#ensembl-dialog");
    const status = (msg, kind = "") => {
      $('[data-role="ensembl-status"]', dialog).innerHTML = msg ? `<span class="msg ${kind}">${escapeHtml(msg)}</span>` : "";
    };
    let target = null;

    $$("[data-action=ensembl]").forEach((btn) =>
      btn.addEventListener("click", () => {
        target = { panel: btn.closest(".panel"), path: btn.dataset.target };
        $('[data-role="ensembl-gene"]', dialog).innerHTML = "";
        status("");
        dialog.showModal();
        $("input[name=q]", dialog).focus();
      }),
    );

    const search = async () => {
      const species = $("input[name=species]", dialog).value;
      const q = $("input[name=q]", dialog).value;
      status("Searching Ensembl…", "busy");
      try {
        const gene = await api(`/ensembl/gene?${new URLSearchParams({ species, q })}`);
        status("");
        renderGene(gene);
      } catch (err) {
        status(err.message, "error");
      }
    };
    $('[data-action="ensembl-search"]', dialog).addEventListener("click", search);
    $("input[name=q]", dialog).addEventListener("keydown", (e) => {
      if (e.key === "Enter") {
        e.preventDefault();
        search();
      }
    });

    function renderGene(gene) {
      const qpcr = target.panel.dataset.mode === "qpcr";
      const box = $('[data-role="ensembl-gene"]', dialog);
      box.innerHTML = `
        <p><strong>${escapeHtml(gene.name)}</strong> · ${escapeHtml(gene.id)} · ${escapeHtml(gene.location)}<br>
        <span class="muted">${escapeHtml(gene.description)}</span></p>
        <div class="transcripts">${gene.transcripts
          .map(
            (t, i) => `<label><input type="radio" name="transcript" value="${i}" ${i === 0 ? "checked" : ""}>
              <span>${escapeHtml(t.name)} <span class="muted">${escapeHtml(t.id)} · ${escapeHtml(t.biotype)} · ${t.exon_lengths.length} exons</span></span>
              ${t.canonical ? '<span class="badge">canonical</span>' : ""}</label>`,
          )
          .join("")}</div>
        <div class="row">
          ${qpcr ? "" : `<label class="field"><span>Sequence</span><select name="seqtype">
            <option value="cdna">cDNA (transcript)</option><option value="cds">CDS (transcript)</option>
            <option value="genomic">Genomic (gene)</option></select></label>`}
          <span class="spacer"></span>
          <button type="button" class="btn primary" data-action="ensembl-load">${qpcr ? "Load cDNA and exon junctions" : "Load sequence"}</button>
        </div>`;
      $('[data-action="ensembl-load"]', box).addEventListener("click", (e) =>
        busy(e.target, async () => {
          const t = gene.transcripts[Number($("input[name=transcript]:checked", box).value)];
          const type = qpcr ? "cdna" : $("select[name=seqtype]", box).value;
          const id = type === "genomic" ? gene.id : t.id;
          status("Downloading sequence…", "busy");
          try {
            const data = await api(`/ensembl/sequence?${new URLSearchParams({ id, type })}`);
            const ta = field(target.panel, target.path);
            ta.value = `>${type === "genomic" ? gene.name : t.name} ${id} ${type}\n${data.sequence}`;
            updateLength(ta);
            if (qpcr) field(target.panel, "exon_boundaries").value = t.exon_boundaries.join(", ");
            dialog.close();
          } catch (err) {
            status(err.message, "error");
          }
        }),
      );
    }
  }

  // ---------------------------------------------------------- oligo search

  const SEARCH_KEY = "poet.search.v1";
  // Longer records show only the lines around their sites.
  const SEARCH_FULL_LIMIT = 20000;
  const COMPLEMENT = { A: "T", C: "G", G: "C", T: "A", N: "N" };
  const complementOf = (s) => s.replace(/./g, (c) => COMPLEMENT[c] ?? c);
  const reverseComplementOf = (s) => complementOf(s).split("").reverse().join("");

  // Accession, then the header's last field (the species in SILVA-style taxonomies).
  function headerParts(name) {
    const [id, ...rest] = name.split(/\s+/);
    const desc = rest.join(" ");
    const last = desc.split(";").map((s) => s.trim()).filter(Boolean).pop() ?? "";
    return { id, desc, last };
  }

  function initSearch() {
    const panel = $("#tab-search");
    const form = $("form", panel);
    const dbSelect = $('[data-role="database"]', panel);
    const dbHelp = $('[data-role="database-help"]', panel);
    const summary = $('[data-role="hit-summary"]', panel);
    const tableWrap = $('[data-role="table-wrap"]', panel);
    const table = $('[data-role="table"]', panel);
    const box = $('[data-role="record"]', panel);
    const recordStatus = (msg, kind = "") => {
      $('[data-role="record-status"]', panel).innerHTML = msg ? `<p class="msg ${kind}">${escapeHtml(msg)}</p>` : "";
    };
    let search = null; // { request, data, selected }
    let record = null; // the shown record (API response)
    let loading = 0;

    const values = () => {
      const v = readForm(form);
      return { database: v.database, oligo: v.oligo.replace(/\s+/g, "").toUpperCase(), patterns: v.patterns, max_edits: Number(v.max_edits), strands: v.strands || "both" };
    };
    const save = () => storageSet(SEARCH_KEY, readForm(form));
    const saved = storageGet(SEARCH_KEY);
    if (saved && typeof saved === "object") fillForm(form, saved);
    form.addEventListener("input", save);
    form.addEventListener("change", save);

    let dbValue = saved?.database ?? "";
    refdbs.subscribe((info) => {
      const dbs = info.databases;
      dbSelect.innerHTML = dbs.length
        ? dbs.map((d) => `<option value="${escapeHtml(d.name)}" title="${escapeHtml(d.path)}">${escapeHtml(d.name)}</option>`).join("")
        : '<option value="">(no databases configured)</option>';
      dbSelect.value = dbValue && dbs.some((d) => d.name === dbValue) ? dbValue : dbs[0]?.name ?? "";
      dbHelp.hidden = dbs.length > 0;
      dbHelp.innerHTML = "No databases yet: add them in Preferences.";
    });
    dbSelect.addEventListener("change", () => (dbValue = dbSelect.value));

    form.addEventListener("submit", (event) => {
      event.preventDefault();
      busy(event.submitter, run);
    });

    async function run() {
      const request = values();
      setStatus(panel, "Searching…", "busy");
      try {
        const data = await api("/search", request);
        setStatus(panel, "");
        search = { request, data, selected: null };
        renderHits();
        if (data.hits.length) await show(data.hits[0]);
        else {
          box.hidden = true;
          record = null;
        }
      } catch (err) {
        setStatus(panel, err.message, "error");
      }
    }

    function renderHits() {
      const { data, request } = search;
      const n = (v, one, many) => `${v.toLocaleString()} ${v === 1 ? one : many}`;
      // Only what the table cannot show: no match at all, or a cut-off list.
      summary.innerHTML = !data.total
        ? `None of the ${data.sequences.toLocaleString()}${request.patterns.length ? " selected" : ""} sequences holds ${escapeHtml(data.oligo)}${data.max_edits ? ` within ${n(data.max_edits, "edit", "edits")}` : ""}.`
        : data.hits.length < data.total
          ? `The first ${data.hits.length.toLocaleString()} of ${n(data.total, "sequence", "sequences")} are listed.`
          : "";
      summary.hidden = !summary.innerHTML;
      $('[data-role="hit-count"]', panel).textContent = ` (${data.total.toLocaleString()})`;
      summary.classList.toggle("warn", !data.total);
      tableWrap.hidden = !data.hits.length;
      tableWrap.scrollTop = 0;
      table.innerHTML = `<thead><tr><th>Sequence</th><th class="num" title="Edits of the best site">Edits</th><th class="num" title="Start of the best site">Pos</th><th title="+: the oligo as given; −: its reverse complement">Strand</th></tr></thead>
        <tbody>${data.hits
          .map((h, i) => {
            const p = headerParts(h.name);
            return `<tr data-row="${i}" aria-selected="${search.selected === i}" title="${escapeHtml(h.name)}">
              <td class="hit-name"><span class="hit-id">${escapeHtml(p.id)}</span> <span class="muted">${escapeHtml(p.last)}</span></td>
              <td class="num">${h.edits}</td><td class="num">${h.position.toLocaleString()}</td>
              <td>${h.strands.replace("-", "−")}${h.sites > 1 ? ` <span class="muted">×${h.sites}</span>` : ""}</td></tr>`;
          })
          .join("")}</tbody>`;
    }

    table.addEventListener("click", (event) => {
      const tr = event.target.closest("tr[data-row]");
      if (!tr || selectingText()) return;
      show(search.data.hits[Number(tr.dataset.row)]);
    });
    table.addEventListener("keydown", (event) => {
      if (!search || !["ArrowDown", "ArrowUp"].includes(event.key)) return;
      event.preventDefault();
      const next = Math.max(0, Math.min(search.data.hits.length - 1, (search.selected ?? -1) + (event.key === "ArrowDown" ? 1 : -1)));
      show(search.data.hits[next]);
    });
    table.tabIndex = 0;

    // Site cards scroll to their arrow; the Duplex Tm buttons and the arrows open the site there.
    box.addEventListener("click", (event) => {
      if (!(event.target instanceof Element) || selectingText()) return;
      const duplex = event.target.closest("[data-duplex], .sv-feature");
      if (duplex) {
        const s = record.sites[Number(duplex.dataset.duplex ?? duplex.dataset.site)];
        const input = duplexInput(s);
        if (input.error) toast(input.error);
        else openInDuplex(input.oligo, input.target);
        return;
      }
      const card = event.target.closest(".site-card");
      if (!card) return;
      const arrow = $(`.sv-feature[data-site="${card.dataset.site}"]`, box);
      arrow?.scrollIntoView({ block: "center", behavior: "smooth" });
      arrow?.classList.add("flash");
      setTimeout(() => arrow?.classList.remove("flash"), 1200);
    });

    // The Duplex Tm input for a site: the oligo, and the strand it binds written 3′→5′
    // under it with the neighbouring bases as dangling ends. An oligo base the record
    // lacks is unpaired ("-", a bulge in the oligo); a record base the oligo lacks is an
    // extra target base (lower case, a bulge in the target).
    function duplexInput(s) {
      const seq = record.sequence;
      const base = (b) => (/^[ACGT]$/.test(b) ? b : "-");
      // Columns in oligo order (5′→3′), each with the target base it faces.
      const cols = s.strand === "+" ? siteColumns(s) : siteColumns(s).reverse();
      const facing = (b) => (s.strand === "+" ? complementOf(b) : b);
      const odd = [...new Set(cols.filter((c) => !c.ins && !/^[ACGT]$/.test(c.db)).map((c) => c.db))];
      if (odd.length) return { error: `Duplex Tm cannot model this site: the sequence has ${odd.join(", ")} in it` };
      const core = cols.map((c) => (c.ins ? "-" : c.ol === "-" ? facing(c.db).toLowerCase() : facing(c.db))).join("");
      let d5, d3;
      if (s.strand === "+") {
        // The oligo reads as the database sequence and binds the complementary strand.
        d5 = s.start > 0 ? complementOf(base(seq[s.start - 1])) : "-";
        d3 = s.end < seq.length ? complementOf(base(seq[s.end])) : "-";
      } else {
        // The oligo reads as the reverse complement and binds the database sequence.
        d5 = s.end < seq.length ? base(seq[s.end]) : "-";
        d3 = s.start > 0 ? base(seq[s.start - 1]) : "-";
      }
      return { oligo: record.oligo, target: d5 + core + d3 };
    }

    async function show(hit) {
      search.selected = search.data.hits.indexOf(hit);
      for (const tr of $$("tbody tr", table)) tr.setAttribute("aria-selected", String(Number(tr.dataset.row) === search.selected));
      $(`tbody tr[data-row="${search.selected}"]`, table)?.scrollIntoView({ block: "nearest" });
      const token = ++loading;
      const { database, oligo, max_edits, strands } = search.request;
      recordStatus("Loading sequence…", "busy");
      try {
        const data = await api("/search/record", { database, oligo, max_edits, strands, index: hit.index, name: hit.name });
        if (token !== loading) return;
        recordStatus("");
        record = data;
        renderRecord();
      } catch (err) {
        if (token === loading) recordStatus(err.message, "error");
      }
    }

    function renderRecord() {
      const r = record;
      const p = headerParts(r.name);
      const plural = (v, w) => `${v.toLocaleString()} ${w}${v === 1 ? "" : "s"}`;
      box.hidden = false;
      box.innerHTML = `
        <div class="detail-head">
          <h2>${escapeHtml(p.id)}</h2>
          <span class="muted">${plural(r.sequence.length, "base")} · ${plural(r.sites.length, "site")}</span>
        </div>
        ${p.desc ? `<p class="search-desc">${escapeHtml(p.desc)}</p>` : ""}
        <div class="site-list">${r.sites.map((s, i) => siteCard(s, i)).join("")}</div>
        <div class="sv-legend">
          <span><i class="sw-seq top">ACGT</i><b>Database sequence</b> <span class="muted">5′→3′, top line</span></span>
          <span><i class="sw-seq comp">TGCA</i><b>Complementary strand</b> <span class="muted">3′←5′, below the ruler; its reverse complement</span></span>
          <span><i class="sw plus"></i>oligo matching the database sequence</span>
          <span><i class="sw minus"></i>oligo matching its reverse complement (drawn 3′←5′)</span>
        </div>
        <div class="seqview" data-role="seqview"></div>`;
      renderSeqView();
    }

    // A site's alignment columns in top-strand sense: { pos, db, ol, ins }. Columns
    // with ins are oligo bases the record lacks (before record position pos);
    // db "-" there, ol "-" where the record has a base the oligo lacks.
    function siteColumns(s) {
      const seq = record.sequence;
      const sense = s.strand === "+" ? record.oligo : reverseComplementOf(record.oligo);
      const ins = new Map();
      for (const pos of s.insertions) ins.set(pos, (ins.get(pos) ?? 0) + 1);
      const cols = [];
      let o = 0;
      for (let pos = s.start; pos <= s.end; pos++) {
        for (let k = 0; k < (ins.get(pos) ?? 0); k++) cols.push({ pos, db: "-", ol: sense[o++], ins: true });
        if (pos === s.end) break;
        const a = s.aligned[pos - s.start];
        if (a !== "-") o++;
        cols.push({ pos, db: seq[pos], ol: a, ins: false });
      }
      return cols;
    }

    const siteMatch = (s) => (s.strand === "+" ? "the database sequence" : "the reverse complement of the database sequence");

    // The site as a duplex: the oligo 5′→3′ on top, paired with the strand it
    // binds, written 3′→5′ beneath it (G over C, not G over G).
    function siteCard(s, i) {
      let cols = siteColumns(s);
      if (s.strand === "-") cols = cols.reverse().map((c) => ({ db: complementOf(c.db), ol: complementOf(c.ol) }));
      let top = "", mid = "", bottom = "";
      for (const { db, ol } of cols) {
        const pairs = db === ol;
        const partner = complementOf(db);
        top += pairs ? ol : `<b>${ol}</b>`;
        mid += pairs ? "|" : " ";
        bottom += pairs ? partner : `<b>${partner}</b>`;
      }
      const edits = s.edits === 0 ? "exact" : `${s.edits} edit${s.edits === 1 ? "" : "s"}`;
      const target = s.strand === "+" ? "complementary strand" : "database sequence";
      return `<div class="site-card ${s.strand === "+" ? "plus" : "minus"}" data-site="${i}" title="Show in the sequence">
        <span class="site-head"><span><b>Site ${i + 1}</b> · ${(s.start + 1).toLocaleString()}–${s.end.toLocaleString()} · ${edits}</span>
          <button type="button" class="btn ghost small" data-duplex="${i}" title="Open this oligo and its binding site in the Duplex Tm tab">Duplex Tm →</button></span>
        <pre><span class="muted">5′ </span>${top}<span class="muted"> 3′  oligo</span>\n   ${mid}\n<span class="muted">3′ </span>${bottom}<span class="muted"> 5′  ${target}</span></pre></div>`;
    }

    // Characters per line: as many whole tens as fit beside the position gutter.
    function lineWidth(view, gutter) {
      const probe = document.createElement("span");
      probe.className = "sv-probe";
      probe.textContent = "0".repeat(100);
      view.append(probe);
      const ch = probe.getBoundingClientRect().width / 100 || 7.8;
      probe.remove();
      // 3 more characters for the 3′/5′ tag after each strand.
      return Math.max(1, Math.floor((view.clientWidth - 8) / ch - gutter - 3) / 10 | 0) * 10;
    }

    function renderSeqView() {
      const view = $('[data-role="seqview"]', box);
      if (!view || !record) return;
      const seq = record.sequence;
      // Position, a space, the 5′/3′ tag and a space.
      const gutter = Math.max(seq.length.toLocaleString().length, 3) + 5;
      const width = lineWidth(view, gutter);
      const lines = Math.ceil(seq.length / width);
      view.style.setProperty("--gutter", `${gutter}ch`);
      // Lines to draw: all, or for long records those near a site.
      let shown = [...Array(lines).keys()];
      if (seq.length > SEARCH_FULL_LIMIT) {
        const keep = new Set();
        for (const s of record.sites) {
          for (let l = Math.floor(s.start / width) - 1; l <= Math.floor((s.end - 1) / width) + 1; l++) if (l >= 0 && l < lines) keep.add(l);
        }
        shown = [...keep].sort((a, b) => a - b);
      }
      // Per-position marks: site cover on each strand, mismatches, insertions.
      const cover = { "+": new Uint8Array(seq.length), "-": new Uint8Array(seq.length) };
      const mis = { "+": new Uint8Array(seq.length), "-": new Uint8Array(seq.length) };
      const ins = []; // [pos, site]
      const columns = record.sites.map(siteColumns);
      record.sites.forEach((s, i) => {
        cover[s.strand].fill(1, s.start, s.end);
        for (const pos of s.mismatches) mis[s.strand][pos] = 1;
        for (const pos of s.insertions) ins.push([pos, i]);
      });
      // Bases of [from, to) as spans of equal class.
      const runs = (bases, from, to, fn) => {
        let html = "", cls = null, text = "";
        const flush = () => {
          if (text) html += cls ? `<span class="${cls}">${text}</span>` : text;
          text = "";
        };
        for (let p = from; p < to; p++) {
          const c = fn(p);
          if (c !== cls) flush();
          cls = c;
          text += escapeHtml(bases[p]);
        }
        flush();
        return html;
      };
      const comp = complementOf(seq);
      const gap = (n) => `<div class="sv-gap">⋯ ${n.toLocaleString()} bases ⋯</div>`;
      let html = "";
      let prev = -1;
      for (const l of shown) {
        if (l !== prev + 1) html += gap((l - prev - 1) * width);
        prev = l;
        const from = l * width, to = Math.min(seq.length, from + width);
        const n = to - from;
        const topFn = (p) => (cover["+"][p] ? `sv-site plus${mis["+"][p] ? " sv-mis" : ""}` : null);
        const botFn = (p) => (cover["-"][p] ? `sv-site minus${mis["-"][p] ? " sv-mis" : ""}` : null);
        // Ruler: minor ticks every 5, major every 10 (numbered).
        let ticks = "", nums = "";
        for (let p = from; p < to; p++) {
          const pos = p + 1;
          if (pos % 10 === 0) {
            ticks += `<span class="sv-tick major" style="left:${p - from + 0.5}ch"></span>`;
            nums += `<span class="sv-num" style="left:${p - from + 0.5}ch"><i>${pos.toLocaleString()}</i></span>`;
          }
          else if (pos % 5 === 0) ticks += `<span class="sv-tick" style="left:${p - from + 0.5}ch"></span>`;
        }
        // Oligo bases the record lacks: carets between bases, across both strands.
        let marks = "";
        for (const [pos, site] of ins) {
          if (pos < from || pos > to || (pos === to && to !== seq.length && pos !== from)) continue;
          marks += `<span class="sv-insert" style="left:${pos - from}ch" title="Site ${site + 1}: the oligo has an extra base here"></span>`;
        }
        // Feature lanes: sites on this line, stacked when they overlap; + arrows
        // above the database sequence (lane 0 nearest to it), − arrows below
        // the complementary strand.
        const lanes = { "+": [], "-": [] };
        const placed = []; // [strand, lane, html with LANE_TOP placeholder]
        record.sites.forEach((s, i) => {
          if (s.end <= from || s.start >= to) return;
          const a = Math.max(s.start, from) - from, b = Math.min(s.end, to) - from;
          const strandLanes = lanes[s.strand];
          let lane = strandLanes.findIndex((end) => end <= a);
          if (lane < 0) lane = strandLanes.push(0) - 1;
          strandLanes[lane] = b + 1;
          const cut = `${s.start < from ? " cut-start" : ""}${s.end > to ? " cut-end" : ""}`;
          // The oligo's bases under the strand it matches: as given on +, complemented
          // (read 3′→5′) on −, so each sits under the base it is compared with.
          const plus = s.strand === "+";
          const lo = a + from;
          let letters = "", carets = "";
          for (const c of columns[i]) {
            if (c.pos < lo || c.pos > b + from || (c.pos === b + from && !c.ins)) continue;
            const ol = plus ? c.ol : complementOf(c.ol);
            const db = plus ? c.db : complementOf(c.db);
            if (c.ins) {
              carets += `<span class="sv-feat-ins" style="left:${c.pos - lo}ch" title="The oligo has an extra ${escapeHtml(ol)} here"></span>`;
            } else if (c.db === c.ol) letters += escapeHtml(ol);
            else {
              const tip = c.ol === "-" ? `The oligo lacks the ${db} here` : `Oligo ${ol}, ${plus ? "database" : "complementary strand"} ${db}`;
              letters += `<span class="mm" title="${tip}">${escapeHtml(ol)}</span>`;
            }
          }
          const edits = s.edits === 0 ? "exact" : `${s.edits} edit${s.edits === 1 ? "" : "s"}`;
          placed.push([s.strand, lane, `<span class="sv-feature ${plus ? "plus" : "minus"}${cut}" data-site="${i}" style="left:${a}ch;width:${b - a}ch;top:LANE_TOPpx" title="Site ${i + 1}: ${(s.start + 1).toLocaleString()}–${s.end.toLocaleString()}, matches ${siteMatch(s)}, ${edits}. Click to open it in Duplex Tm">${letters}${carets}</span>`]);
        });
        const features = (strand) => {
          const count = lanes[strand].length;
          if (!count) return "";
          const html = placed
            .filter(([st]) => st === strand)
            .map(([, lane, h]) => h.replace("LANE_TOP", String((strand === "+" ? count - 1 - lane : lane) * 20)))
            .join("");
          return `<div class="sv-features ${strand === "+" ? "above" : "below"}" style="width:${n}ch;height:${count * 20}px">${html}</div>`;
        };
        html += `<div class="sv-line">
          <div class="sv-row sv-scale"><span class="sv-pos"></span><span class="sv-seq" style="width:${n}ch">${nums}</span></div>
          ${features("+")}
          <div class="sv-row sv-top"><span class="sv-pos"><span class="sv-n">${(from + 1).toLocaleString()}</span><span class="sv-end">5′</span></span><span class="sv-seq">${runs(seq, from, to, topFn)}</span><span class="sv-end">3′</span></div>
          <div class="sv-row sv-ruler"><span class="sv-pos"></span><span class="sv-seq" style="width:${n}ch">${ticks}</span></div>
          <div class="sv-row sv-comp"><span class="sv-pos"><span class="sv-end">3′</span></span><span class="sv-seq">${runs(comp, from, to, botFn)}</span><span class="sv-end">5′</span></div>
          <div class="sv-marks" style="width:${n}ch;top:calc(var(--sv-scale) + ${lanes["+"].length ? lanes["+"].length * 20 + 4 : 0}px)">${marks}</div>
          ${features("-")}
        </div>`;
      }
      if (prev < lines - 1) html += gap(seq.length - (prev + 1) * width);
      view.innerHTML = html;
      view.dataset.width = width;
    }

    let resizeTimer;
    window.addEventListener("resize", () => {
      clearTimeout(resizeTimer);
      resizeTimer = setTimeout(() => {
        const view = !panel.hidden && $('[data-role="seqview"]', box);
        if (view && lineWidth(view, parseFloat(view.style.getPropertyValue("--gutter"))) !== Number(view.dataset.width)) renderSeqView();
      }, 150);
    });
    // Drawn while hidden, the view had no width: redraw when the tab is shown.
    $('.tabs [data-tab="search"]').addEventListener("click", () => requestAnimationFrame(renderSeqView));
  }

  // ------------------------------------------------------------------- init

  async function init() {
    initTabs();
    try {
      state.defaults = await api("/defaults");
    } catch (err) {
      document.querySelector("main").insertAdjacentHTML("afterbegin", `<p class="msg error">Could not load settings: ${escapeHtml(err.message)}</p>`);
      return;
    }
    state.prefs = loadPrefs();
    initPrefs();
    initDatabaseDialog();
    initDatabasePrefs();
    $$(".panel[data-mode]").forEach((panel) => {
      if (["pcr", "bisulphite", "qpcr", "sequencing"].includes(panel.dataset.mode)) initDesignPanel(panel);
    });
    initAnalysis();
    initDuplex();
    initRnafold();
    initDegenerate();
    initUniversal();
    initOligon();
    initSequenceBoxes();
    initAutoDimer();
    initSearch();
    document.addEventListener("change", (event) => {
      if (event.target instanceof HTMLSelectElement && event.target.dataset.type === "bool") updateUnits(event.target.closest("form"));
    });
    initEnsembl();
    window.addEventListener("resize", () => {
      for (const mode of Object.keys(state.results)) {
        const panel = $(`#tab-${mode}`);
        if (!panel.hidden) renderOverview(mode, panel);
      }
    });
  }

  init();
})();
