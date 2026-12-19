(() => {
  // Password gate (same lab password: BCEAD)
  const EXPECTED_PW = "BCEAD";
  const STORAGE_KEY = "cps_enzymes_unlocked_v1";

  let DATA = null;
  let activeEnzymeId = "st2_wchA";
  let currentViewer = null;
  let netState = { tx: 36, ty: 50, scale: 0.92, dragging: false, sx: 0, sy: 0 };
  // Click-to-expand state: start clean at Und-P -> WchA -> β-D-Glcp-PP-Und so nothing is cluttered!
  let expandedNodes = new Set(["undp", "undpp_glc"]);

  const $ = (sel) => document.querySelector(sel);
  const $$ = (sel) => Array.from(document.querySelectorAll(sel));

  function initGate() {
    const gate = $("#gate");
    const form = $("#gateform");
    const pwInput = $("#gatepw");
    const note = $("#gatenote");

    const unlock = () => {
      document.body.classList.remove("locked");
      gate.hidden = true;
      sessionStorage.setItem(STORAGE_KEY, "1");
      loadApp();
    };

    if (sessionStorage.getItem(STORAGE_KEY) === "1") {
      unlock();
      return;
    }

    form.addEventListener("submit", (e) => {
      e.preventDefault();
      if (pwInput.value.trim() === EXPECTED_PW) {
        unlock();
      } else {
        note.textContent = "Incorrect password. Please try again.";
        pwInput.select();
      }
    });
  }

  async function loadApp() {
    if (DATA) return;
    const res = await fetch("data/cps_data.json");
    DATA = await res.json();

    $("#snfg-mini-legend").innerHTML = window.SNFG.renderMiniLegend();
    setupTabs();
    renderNetwork();
    renderCatalog();
    renderLocusTab();
  }

  function switchTab(tabName) {
    $$(".navlink").forEach((b) => {
      const on = b.dataset.tab === tabName;
      b.classList.toggle("on", on);
      b.setAttribute("aria-selected", on ? "true" : "false");
    });
    $$(".view-panel").forEach((p) => p.classList.toggle("on", p.id === `panel-${tabName}`));
    if (tabName === "catalog") {
      // Ensure 3Dmol resizes cleanly when tab becomes visible
      setTimeout(() => { if (currentViewer) { currentViewer.resize(); currentViewer.render(); } }, 60);
    }
  }

  function openEnzyme(tfId) {
    activeEnzymeId = tfId;
    switchTab("catalog");
    renderCatalogSelection();
  }

  function setupTabs() {
    $$(".navlink").forEach((b) => b.addEventListener("click", () => switchTab(b.dataset.tab)));
    $("#brand-home").addEventListener("click", () => switchTab("network"));
  }

  /* ================= TAB 1: BIOSYNTHETIC NETWORK (CLICK-TO-EXPAND, ZERO OVERLAP) ================= */
  function renderNetwork() {
    const svg = $("#network-svg");
    const stage = $("#network-stage");
    const root = DATA.network.root;

    const COL_STEP = 450; // generous room: 264px card + 186px edge/pill gap = zero text overflow or overlap!
    const ROW_STEP = 158; // generous vertical room for branched SNFG cards
    const CARD_W = 264;
    const clip = (str, max) => (str && str.length > max ? str.slice(0, max - 1) + "…" : (str || ""));

    const nodes = [];
    const edges = [];
    let leafRow = 0;

    function layout(node, depth) {
      const n = { ...node, depth, childrenLayout: [] };
      const allChildren = node.children || [];
      const isExpanded = expandedNodes.has(node.id);
      const visibleChildren = isExpanded ? allChildren : [];

      if (visibleChildren.length === 0) {
        n.row = leafRow++;
      } else {
        visibleChildren.forEach((c) => {
          const cn = layout(c, depth + 1);
          n.childrenLayout.push(cn);
          edges.push({ from: n, to: cn });
        });
        n.row = (n.childrenLayout[0].row + n.childrenLayout[n.childrenLayout.length - 1].row) / 2;
      }
      n.hasHiddenChildren = allChildren.length > 0 && !isExpanded;
      n.childCount = allChildren.length;
      n.isExpanded = isExpanded && allChildren.length > 0;
      n.x = 24 + depth * COL_STEP;
      n.y = 85 + n.row * ROW_STEP;
      nodes.push(n);
      return n;
    }
    layout(root, 0);

    const tierColor = (tier) => {
      if (tier === "experimentally confirmed") return "#059669";
      if (tier === "tentatively assigned") return "#2563eb";
      if (tier === "assigned with ambiguity") return "#d97706";
      return "#94a3b8";
    };

    let edgeSvg = "";
    edges.forEach(({ from, to }) => {
      const col = tierColor(to.edge_tier);
      const isPrev = to.edge_tier === "preview";
      const x1 = from.x + CARD_W;
      const y1 = from.y;
      const x2 = to.x - 4;
      const y2 = to.y;
      const mx = (x1 + x2) / 2;
      const pathD = `M ${x1} ${y1} C ${mx} ${y1}, ${mx} ${y2}, ${x2} ${y2}`;
      const dash = isPrev ? 'stroke-dasharray="5,4"' : "";
      const clickAttr = to.transferase_id ? `data-tf="${to.transferase_id}"` : "";
      const topLine = clip(`${to.edge_step} · ${to.edge_enzyme}`, 25);
      const botLine = clip(to.edge_linkage, 24);
      const pillW = Math.max(118, Math.min(176, Math.max(topLine.length, botLine.length) * 6.5 + 22));
      // Place enzyme pill cleanly in the open corridor between cards so it never touches a card or sibling pill
      const pillX = x1 + (x2 - x1) * 0.52;
      const pillY = y1 + (y2 - y1) * 0.72;
      edgeSvg += `
        <g class="net-edge-hit" ${clickAttr}>
          <path d="${pathD}" fill="none" stroke="${col}" stroke-width="${isPrev ? 1.7 : 2.5}" ${dash}/>
          <polygon points="${x2},${y2} ${x2 - 8},${y2 - 4.5} ${x2 - 8},${y2 + 4.5}" fill="${col}"/>
          <rect class="edge-pill" x="${pillX - pillW / 2}" y="${pillY - 19}" width="${pillW}" height="38" rx="7" fill="#ffffff" stroke="${col}" stroke-width="1.4"/>
          <text x="${pillX}" y="${pillY - 3}" text-anchor="middle" font-size="10.5" font-weight="800" fill="#0f172a">${topLine}</text>
          <text x="${pillX}" y="${pillY + 12}" text-anchor="middle" font-size="9.8" font-weight="600" fill="${col}">${botLine}</text>
        </g>`;
    });

    let nodeSvg = "";
    nodes.forEach((n) => {
      const isPrev = !!n.is_preview;
      const isLeaf = !!n.is_leaf;
      const hasBranch = n.snfg_chain && n.snfg_chain.some((s) => s.branch && s.branch.length);
      const h = hasBranch ? 142 : 98;
      const yTop = n.y - h / 2;
      const stroke = isLeaf ? "#0f4c81" : (n.hasHiddenChildren ? "#0f4c81" : (isPrev ? "#cbd5e1" : "#94a3b8"));
      const fill = isLeaf ? "#eff6ff" : (isPrev ? "#f8fafc" : "#ffffff");
      const dash = isPrev ? 'stroke-dasharray="4,3"' : "";
      const chainY = hasBranch ? (yTop + 82) : (yTop + 34);
      const canToggle = n.childCount > 0;
      const toggleAttr = canToggle ? `data-toggle="${n.id}"` : (n.transferase_id ? `data-tf="${n.transferase_id}"` : "");

      const actionBadge = canToggle
        ? `<rect x="${n.x + CARD_W - 86}" y="${yTop + h - 24}" width="78" height="17" rx="8" fill="${n.hasHiddenChildren ? '#0f4c81' : '#e2e8f0'}"/>
           <text x="${n.x + CARD_W - 47}" y="${yTop + h - 12}" text-anchor="middle" font-size="9" font-weight="700" fill="${n.hasHiddenChildren ? '#ffffff' : '#334155'}">${n.hasHiddenChildren ? `+ ${n.childCount} next` : "− collapse"}</text>`
        : "";

      nodeSvg += `
        <g class="net-node" ${toggleAttr}>
          <rect class="node-card" x="${n.x}" y="${yTop}" width="${CARD_W}" height="${h}" rx="10" fill="${fill}" stroke="${stroke}" stroke-width="${(isLeaf || n.hasHiddenChildren) ? 2 : 1.3}" ${dash}/>
          ${n.snfg_chain ? window.SNFG.renderChainSVG(n.snfg_chain, n.x + 28, chainY, 7.5, 42) : ""}
          <text x="${n.x + 12}" y="${yTop + h - 30}" font-size="11.5" font-weight="700" fill="${isPrev ? '#64748b' : '#0f172a'}">${clip(n.label, 34)}</text>
          <text x="${n.x + 12}" y="${yTop + h - 13}" font-size="9.5" fill="#64748b">${clip(n.subtitle, canToggle ? 24 : 36)}</text>
          ${actionBadge}
        </g>`;
    });

    svg.innerHTML = `<g id="net-viewport">${edgeSvg}${nodeSvg}</g>`;
    applyNetTransform();

    // Click product card -> expand/collapse next enzymes!
    svg.querySelectorAll("[data-toggle]").forEach((el) => {
      el.addEventListener("click", (e) => {
        e.stopPropagation();
        const id = el.getAttribute("data-toggle");
        if (expandedNodes.has(id)) expandedNodes.delete(id);
        else expandedNodes.add(id);
        renderNetwork();
      });
    });

    // Click enzyme pill or leaf -> open Transferase Catalog
    svg.querySelectorAll("[data-tf]").forEach((el) => {
      el.addEventListener("click", (e) => {
        e.stopPropagation();
        openEnzyme(el.getAttribute("data-tf"));
      });
    });

    // Toolbar actions
    $("#btn-expand-st2").onclick = () => {
      expandedNodes = new Set(["undp", "undpp_glc", "st2_step1", "st2_step2a", "st2_step2b", "st2_step3"]);
      netState = { tx: 20, ty: 40, scale: 0.58, dragging: false, sx: 0, sy: 0 };
      renderNetwork();
    };
    $("#btn-collapse-all").onclick = () => {
      expandedNodes = new Set(["undp"]);
      netState = { tx: 40, ty: 80, scale: 1.0, dragging: false, sx: 0, sy: 0 };
      renderNetwork();
    };

    // Pan & Zoom
    stage.onmousedown = (e) => {
      if (e.target.closest("[data-tf]") || e.target.closest("[data-toggle]")) return;
      netState.dragging = true;
      netState.sx = e.clientX - netState.tx;
      netState.sy = e.clientY - netState.ty;
    };
    window.onmousemove = (e) => {
      if (!netState.dragging) return;
      netState.tx = e.clientX - netState.sx;
      netState.ty = e.clientY - netState.sy;
      applyNetTransform();
    };
    window.onmouseup = () => { netState.dragging = false; };
    stage.onwheel = (e) => {
      e.preventDefault();
      const factor = e.deltaY < 0 ? 1.1 : 0.9;
      netState.scale = Math.max(0.32, Math.min(2.2, netState.scale * factor));
      applyNetTransform();
    };

    $("#btn-zoom-in").onclick = () => { netState.scale = Math.min(2.2, netState.scale * 1.18); applyNetTransform(); };
    $("#btn-zoom-out").onclick = () => { netState.scale = Math.max(0.32, netState.scale * 0.85); applyNetTransform(); };
    $("#btn-zoom-reset").onclick = () => { netState = { tx: 36, ty: 50, scale: 0.92, dragging: false, sx: 0, sy: 0 }; applyNetTransform(); };
    $("#btn-export-net").onclick = () => downloadSVG(svg, "CPS_enzymes_network_serotype2.svg");
  }

  function applyNetTransform() {
    const vp = $("#net-viewport");
    if (vp) vp.setAttribute("transform", `translate(${netState.tx}, ${netState.ty}) scale(${netState.scale})`);
  }

  /* ================= TAB 2: TRANSFERASE CATALOG ================= */
  function renderCatalog() {
    const pillsHost = $("#step-pills");
    const steps = ["All", ...DATA.transferases.map((t) => t.step_role)];
    pillsHost.innerHTML = steps.map((s, i) => `<button class="step-pill ${i === 0 ? 'on' : ''}" data-step="${s}">${s}</button>`).join("");
    pillsHost.querySelectorAll(".step-pill").forEach((b) => {
      b.addEventListener("click", () => {
        pillsHost.querySelectorAll(".step-pill").forEach((x) => x.classList.remove("on"));
        b.classList.add("on");
        renderEnzymeList(b.dataset.step);
      });
    });
    renderEnzymeList("All");
    renderCatalogSelection();
  }

  function renderEnzymeList(filterStep) {
    const host = $("#enzyme-list");
    const list = filterStep === "All" ? DATA.transferases : DATA.transferases.filter((t) => t.step_role === filterStep);
    host.innerHTML = list.map((t) => `
      <button class="enzyme-item ${t.id === activeEnzymeId ? 'on' : ''}" data-id="${t.id}">
        <div class="ei-top">
          <span class="step-badge ${t.step_role === 'iGT' ? 'igt' : 'gt'}">${t.step_role}</span>
          <span class="ei-alias">${t.d39_alias} &middot; ${t.uniprot}</span>
        </div>
        <div class="ei-name">${t.protein} <span style="font-weight:400;font-size:13px;color:#64748b">(<em>${t.gene}</em>)</span></div>
        <div class="ei-meta">${t.cazy} &middot; ${t.fold} &middot; ${t.reactions.length} reaction${t.reactions.length > 1 ? 's' : ''}</div>
      </button>`).join("");
    host.querySelectorAll(".enzyme-item").forEach((btn) => {
      btn.addEventListener("click", () => {
        activeEnzymeId = btn.dataset.id;
        renderCatalogSelection();
      });
    });
  }

  function renderCatalogSelection() {
    $$(".enzyme-item").forEach((b) => b.classList.toggle("on", b.dataset.id === activeEnzymeId));
    const tf = DATA.transferases.find((t) => t.id === activeEnzymeId) || DATA.transferases[0];
    const detail = $("#enzyme-detail");

    const rxnHTML = tf.reactions.map((r, i) => `
      <div class="rxn-box">
        <div class="rxn-top">
          <strong>${tf.reactions.length > 1 ? `Reaction ${i + 1}: ` : ""}${r.product_label}</strong>
          <span class="badge ${r.tier.includes('confirmed') ? 'confirmed' : 'tentative'}">${r.tier}</span>
        </div>
        <div class="rxn-svg-host">${window.SNFG.renderReactionSVG(r, tf.donor_nucleotide)}</div>
        <p class="rxn-note">${r.note} (PMID ${r.pmid})</p>
      </div>`).join("");

    detail.innerHTML = `
      <div class="card">
        <div class="detail-head">
          <div class="detail-title">
            <span class="step-badge ${tf.step_role === 'iGT' ? 'igt' : 'gt'}" style="font-size:13px;padding:4px 10px">${tf.step_role}</span>
            <h1>${tf.protein} <span style="font-weight:400;color:#475569">(<em>${tf.gene}</em> / ${tf.d39_alias})</span></h1>
          </div>
          <div class="toolbar">
            <button class="btn" id="btn-jump-locus" type="button">View in Locus Map &rarr;</button>
          </div>
        </div>
        <p class="detail-summary">${tf.summary}</p>
        <div class="badge-row">
          <span class="badge">${tf.class_label}</span>
          <span class="badge mono">Fold: ${tf.fold}</span>
          <span class="badge mono">CAZy: ${tf.cazy}</span>
          <span class="badge mono">Bentley HG${tf.bentley_hg}</span>
          <span class="badge mono">${tf.length_aa} aa</span>
        </div>
        <div class="id-grid">
          <div class="id-cell"><span>Serotype / Locus</span><strong>Serotype ${tf.serotype} (${tf.locus_accession})</strong></div>
          <div class="id-cell"><span>Locus Tag / D39</span><strong>${tf.locus_tag} / ${tf.d39_locus}</strong></div>
          <div class="id-cell"><span>NCBI Protein</span><a href="https://www.ncbi.nlm.nih.gov/protein/${tf.protein_id}" target="_blank" rel="noopener">${tf.protein_id} &nearr;</a></div>
          <div class="id-cell"><span>UniProt</span><a href="https://www.uniprot.org/uniprotkb/${tf.uniprot}" target="_blank" rel="noopener">${tf.uniprot} &nearr;</a></div>
          <div class="id-cell"><span>InterPro</span><strong>${tf.interpro.join(", ") || "—"}</strong></div>
        </div>
      </div>

      <div class="detail-grid-2">
        <div class="card">
          <h2>SNFG Reaction &amp; Linkage Specificity</h2>
          ${rxnHTML}
        </div>

        <div class="card">
          <div class="detail-head" style="margin-bottom:8px">
            <h2 style="margin:0">3D Structure (AlphaFold DB)</h2>
            <a class="btn" id="afdb-link" href="https://alphafold.ebi.ac.uk/entry/${tf.uniprot}" target="_blank" rel="noopener">AlphaFold DB &nearr;</a>
          </div>
          <div class="viewer-wrap">
            <div class="viewer-canvas" id="af-viewer"></div>
            <div class="viewer-status" id="af-status">Loading AlphaFold structure for ${tf.protein} (${tf.uniprot})&hellip;</div>
          </div>
          <div class="viewer-controls">
            <label>Surface <input id="af-opac" type="range" min="0" max="100" value="35"></label>
            <label><input id="af-cartoon" type="checkbox" checked> Cartoon</label>
            <label><input id="af-spin" type="checkbox"> Spin</label>
            <span id="af-plddt-note" style="margin-left:auto;font-family:var(--font-mono)"></span>
          </div>
        </div>
      </div>

      <div class="card">
        <h2>Related Enzymes Phylogeny (${tf.relatives_tree.method})</h2>
        <p class="lead" style="margin-bottom:12px">${tf.relatives_tree.note}</p>
        <div class="phylo-wrap" id="phylo-host"></div>
      </div>`;

    $("#btn-jump-locus").onclick = () => switchTab("locus");
    renderPhyloTree(tf.relatives_tree.root, $("#phylo-host"));
    loadAlphaFoldStructure(tf);
  }

  async function loadAlphaFoldStructure(tf) {
    const status = $("#af-status");
    const host = $("#af-viewer");
    const afLink = $("#afdb-link");
    const plddtNote = $("#af-plddt-note");

    if (typeof $3Dmol === "undefined") {
      status.textContent = "3Dmol.js viewer unavailable.";
      return;
    }

    let pdbText = null;
    let resolvedUid = tf.uniprot;
    let plddt = null;

    for (const uid of tf.af_uniprot_candidates) {
      try {
        const metaRes = await fetch(`https://alphafold.ebi.ac.uk/api/prediction/${uid}`);
        if (!metaRes.ok) continue;
        const arr = await metaRes.json();
        if (arr && arr[0] && arr[0].pdbUrl) {
          const pdbRes = await fetch(arr[0].pdbUrl);
          if (pdbRes.ok) {
            pdbText = await pdbRes.text();
            resolvedUid = uid;
            plddt = arr[0].globalMetricValue;
            break;
          }
        }
      } catch (_) {}
    }

    if (!pdbText) {
      status.innerHTML = `AlphaFold DB model could not be fetched directly in this session (network/CORS). <br><a href="https://alphafold.ebi.ac.uk/entry/${tf.uniprot}" target="_blank" rel="noopener">Open ${tf.uniprot} on AlphaFold DB &nearr;</a>`;
      return;
    }

    afLink.href = `https://alphafold.ebi.ac.uk/entry/${resolvedUid}`;
    if (plddt) plddtNote.textContent = `Mean pLDDT: ${Number(plddt).toFixed(1)} (${resolvedUid})`;

    host.innerHTML = "";
    const viewer = $3Dmol.createViewer(host, { backgroundColor: "white" });
    currentViewer = viewer;
    viewer.addModel(pdbText, "pdb");

    // Color by AlphaFold pLDDT B-factor
    const plddtColor = (atom) => {
      const b = atom.b;
      if (b >= 90) return "#0053d6";
      if (b >= 70) return "#65cbf3";
      if (b >= 50) return "#ffdb13";
      return "#ff7d45";
    };

    const applyStyle = () => {
      const showCartoon = $("#af-cartoon").checked;
      const opac = Number($("#af-opac").value) / 100;
      viewer.setStyle({}, showCartoon ? { cartoon: { colorfunc: plddtColor } } : {});
      viewer.removeAllSurfaces();
      if (opac > 0.02) {
        viewer.addSurface($3Dmol.SurfaceType.VDW, { opacity: opac, colorfunc: plddtColor });
      }
      viewer.render();
    };

    applyStyle();
    viewer.zoomTo();
    viewer.render();
    status.style.display = "none";

    $("#af-cartoon").onchange = applyStyle;
    $("#af-opac").oninput = applyStyle;
    $("#af-spin").onchange = (e) => viewer.spin(e.target.checked ? "y" : false);
  }

  function renderPhyloTree(root, host) {
    const leaves = [];
    function countLeaves(n, depth) {
      n._depth = depth;
      if (!n.children || !n.children.length) {
        n._y = leaves.length;
        leaves.push(n);
      } else {
        n.children.forEach((c) => countLeaves(c, depth + 1));
        n._y = (n.children[0]._y + n.children[n.children.length - 1]._y) / 2;
      }
    }
    countLeaves(root, 0);

    const rowH = 38;
    const h = Math.max(180, leaves.length * rowH + 36);
    const w = 880;
    const colX = [24, 210, 420];
    let svg = "";

    function draw(n) {
      const x = colX[Math.min(n._depth, 2)];
      const y = 26 + n._y * rowH;
      if (n.children) {
        n.children.forEach((c) => {
          const cx = colX[Math.min(c._depth, 2)];
          const cy = 26 + c._y * rowH;
          svg += `<path d="M ${x} ${y} L ${x} ${cy} L ${cx} ${cy}" fill="none" stroke="${c.highlight ? '#0f4c81' : '#94a3b8'}" stroke-width="${c.highlight ? 2.4 : 1.5}"/>`;
          draw(c);
        });
      }
      if (!n.children || !n.children.length) {
        const bg = n.highlight ? "#e0f2fe" : "#ffffff";
        const bd = n.highlight ? "#0f4c81" : "#e2e8f0";
        svg += `
          <rect x="${x + 6}" y="${y - 14}" width="445" height="28" rx="6" fill="${bg}" stroke="${bd}" stroke-width="${n.highlight ? 1.6 : 1}"/>
          <circle cx="${x}" cy="${y}" r="4" fill="${n.highlight ? '#0f4c81' : '#64748b'}"/>
          <text x="${x + 14}" y="${y - 1}" font-size="11.5" font-weight="${n.highlight ? 800 : 600}" fill="#0f172a">${n.name}</text>
          <text x="${x + 14}" y="${y + 10}" font-size="10" fill="#475569">${n.reaction || ""} &middot; ${n.serotypes || ""}</text>`;
      } else {
        svg += `<circle cx="${x}" cy="${y}" r="3.5" fill="#475569"/>`;
        svg += `<text x="${x + 6}" y="${y - 6}" font-size="10.5" font-weight="700" fill="#334155">${n.name}</text>`;
      }
    }
    draw(root);
    host.innerHTML = `<svg viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" xmlns="http://www.w3.org/2000/svg">${svg}</svg>`;
  }

  /* ================= TAB 3: NATURE-STYLE GENETIC ORGANIZATION ================= */
  function renderLocusTab() {
    const sel = $("#serotype-select");
    sel.innerHTML = DATA.serotypes.map((s) => `<option value="${s.serotype}">Serotype ${s.serotype} — ${s.strain} (${s.locus_length_bp.toLocaleString()} bp)</option>`).join("");
    renderLocus(DATA.serotypes[0]);
  }

  function renderLocus(st) {
    const CAT = {
      flanking:   { label: "Flanking (dexB/aliA)", color: "#cbd5e1", stroke: "#64748b" },
      regulatory: { label: "Regulation & Attachment (wzg–wze)", color: "#93c5fd", stroke: "#1d4ed8" },
      igt:        { label: "Initiating PGT (iGT)", color: "#0f4c81", stroke: "#082f49" },
      gt:         { label: "Glycosyltransferases (1GT–5GT)", color: "#059669", stroke: "#064e3b" },
      polymerase: { label: "Polymerase (wzy)", color: "#a855f7", stroke: "#581c87" },
      flippase:   { label: "Flippase (wzx)", color: "#ec4899", stroke: "#831843" },
      precursor:  { label: "Sugar Precursor Pathways", color: "#f59e0b", stroke: "#78350f" },
      pseudo:     { label: "Pseudogene / Transposase", color: "#e2e8f0", stroke: "#94a3b8" },
    };

    $("#locus-meta").innerHTML = `
      <span><strong>Serotype:</strong> ${st.serotype} (${st.strain})</span>
      <span><strong>Accession:</strong> <a href="https://www.ncbi.nlm.nih.gov/nuccore/${st.locus_accession}" target="_blank" rel="noopener">${st.locus_accession} &nearr;</a></span>
      <span><strong>Length:</strong> ${(st.locus_length_bp / 1000).toFixed(2)} kb</span>
      <span><strong>Repeat unit:</strong> ${st.repeat_unit_residues} residues, ${st.intra_repeat_bonds} intra-repeat bonds, Wzy ${st.wzy_bond}</span>`;

    $("#locus-legend").innerHTML = Object.entries(CAT).map(([, v]) =>
      `<span><span class="locus-swatch" style="background:${v.color};border:1px solid ${v.stroke}"></span>${v.label}</span>`
    ).join("");

    const W = 1240, H = 185, padL = 36, padR = 36;
    const scale = (W - padL - padR) / st.locus_length_bp;
    const midY = 92, arrowH = 26;

    let svg = `<line x1="${padL}" y1="${midY}" x2="${W - padR}" y2="${midY}" stroke="#475569" stroke-width="1.5"/>`;

    // Scale ticks every 2 kb
    for (let kb = 0; kb <= Math.floor(st.locus_length_bp / 1000); kb += 2) {
      const tx = padL + kb * 1000 * scale;
      svg += `<line x1="${tx}" y1="146" x2="${tx}" y2="154" stroke="#64748b" stroke-width="1.2"/>`;
      svg += `<text x="${tx}" y="168" text-anchor="middle" font-size="10.5" font-family="Helvetica, Arial, sans-serif" fill="#475569">${kb} kb</text>`;
    }
    svg += `<line x1="${padL}" y1="150" x2="${W - padR}" y2="150" stroke="#94a3b8" stroke-width="1"/>`;

    st.genes.forEach((g, idx) => {
      const x1 = padL + g.start * scale;
      const x2 = padL + g.end * scale;
      const gw = Math.max(8, x2 - x1);
      const head = Math.min(11, gw * 0.45);
      const c = CAT[g.category] || CAT.pseudo;
      const clickable = !!g.transferase_id;
      const pts = g.strand === "+"
        ? `${x1},${midY - arrowH/2} ${x1 + gw - head},${midY - arrowH/2} ${x1 + gw},${midY} ${x1 + gw - head},${midY + arrowH/2} ${x1},${midY + arrowH/2}`
        : `${x1 + head},${midY - arrowH/2} ${x1 + gw},${midY - arrowH/2} ${x1 + gw},${midY + arrowH/2} ${x1 + head},${midY + arrowH/2} ${x1},${midY}`;

      const cx = x1 + gw / 2;
      const labelY = idx % 2 === 0 ? (midY - 22) : (midY + 34);
      const stepTag = g.step_role ? `<text x="${cx}" y="${midY + 4}" text-anchor="middle" font-size="9.5" font-weight="800" fill="#ffffff">${g.step_role}</text>` : "";

      svg += `
        <g class="gene-arrow ${clickable ? 'clickable' : ''}" data-idx="${idx}" ${clickable ? `data-tf="${g.transferase_id}"` : ""}>
          <polygon points="${pts}" fill="${c.color}" stroke="${c.stroke}" stroke-width="${clickable ? 1.5 : 1}" ${g.pseudo ? 'stroke-dasharray="3,2"' : ""}/>
          ${stepTag}
          <text x="${cx}" y="${labelY}" text-anchor="middle" font-size="11" font-style="italic" font-weight="${clickable ? 700 : 500}" fill="${clickable ? '#0f172a' : '#475569'}">${g.gene}</text>
        </g>`;
    });

    const wrap = $("#locus-svg-wrap");
    wrap.innerHTML = `<svg id="locus-svg" viewBox="0 0 ${W} ${H}" width="100%" style="min-width:920px;display:block" xmlns="http://www.w3.org/2000/svg">${svg}</svg>`;

    const tip = $("#locus-tooltip");
    wrap.querySelectorAll(".gene-arrow").forEach((el) => {
      const g = st.genes[Number(el.dataset.idx)];
      el.addEventListener("mouseenter", (e) => {
        tip.hidden = false;
        tip.innerHTML = `<strong><em>${g.gene}</em> ${g.step_role ? `(${g.step_role})` : ""}</strong><br>${g.product}<br>${g.start.toLocaleString()}–${g.end.toLocaleString()} bp (${g.strand})<br>${g.transferase_id ? "<em>Click to open in Transferase Catalog</em>" : ""}`;
      });
      el.addEventListener("mousemove", (e) => {
        const rect = $(".locus-card").getBoundingClientRect();
        tip.style.left = `${Math.min(rect.width - 290, e.clientX - rect.left + 14)}px`;
        tip.style.top = `${e.clientY - rect.top - 10}px`;
      });
      el.addEventListener("mouseleave", () => { tip.hidden = true; });
      if (g.transferase_id) {
        el.addEventListener("click", () => openEnzyme(g.transferase_id));
      }
    });

    $("#btn-export-locus").onclick = () => downloadSVG($("#locus-svg"), `Serotype_${st.serotype}_cps_locus.svg`);

    // Populate table
    const tbody = $("#locus-table tbody");
    tbody.innerHTML = st.genes.map((g) => `
      <tr class="${g.transferase_id ? 'is-tf' : ''}">
        <td>${g.step_role ? `<span class="step-badge ${g.step_role === 'iGT' ? 'igt' : 'gt'}">${g.step_role}</span>` : "—"}</td>
        <td>${g.transferase_id ? `<button class="link-btn" data-tf="${g.transferase_id}"><em>${g.gene}</em></button>` : `<em>${g.gene}</em>`}</td>
        <td style="font-family:var(--font-mono)">${g.locus_tag || "—"}</td>
        <td style="font-family:var(--font-mono)">${g.start.toLocaleString()}–${g.end.toLocaleString()} (${g.strand})</td>
        <td>${g.category}</td>
        <td style="font-family:var(--font-mono)">${g.protein_id || "—"} ${g.uniprot ? `/ ${g.uniprot}` : ""}</td>
        <td>${g.product}</td>
      </tr>`).join("");
    tbody.querySelectorAll("[data-tf]").forEach((b) => b.addEventListener("click", () => openEnzyme(b.dataset.tf)));
  }

  function downloadSVG(svgEl, filename) {
    const serializer = new XMLSerializer();
    const str = serializer.serializeToString(svgEl);
    const blob = new Blob([str], { type: "image/svg+xml;charset=utf-8" });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = filename;
    a.click();
    URL.revokeObjectURL(url);
  }

  initGate();
})();
