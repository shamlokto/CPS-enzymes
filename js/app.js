(() => {
  const EXPECTED_PW = "BCEAD";
  const STORAGE_KEY = "cps_enzymes_unlocked_v1";

  const SP_INFO = {
    spn: { abbr: "SPN", name: "S. pneumoniae", color: "#0f4c81" },
    gbs: { abbr: "GBS", name: "S. agalactiae", color: "#0d9488" },
    gas: { abbr: "GAS", name: "S. pyogenes", color: "#be123c" },
  };

  let DATA = null;
  let activeEnzymeId = "spn_2_wcha";
  let activeFactorId = null;
  let activeFactorHighlightSt = null;
  let currentViewer = null;
  let factorViewer = null;
  let netState = { tx: 22, ty: 26, scale: 0.88, dragging: false, sx: 0, sy: 0 };
  let lastNetBounds = null;
  let expandedNodes = new Set(["undp"]);
  let netSpeciesFilter = "all";
  let catFilter = { species: "all", step: "All", serotype: "All", query: "" };
  let facFilter = { species: "all", category: "All", status: "all", query: "" };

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

    if (sessionStorage.getItem(STORAGE_KEY) === "1") { unlock(); return; }

    form.addEventListener("submit", (e) => {
      e.preventDefault();
      if (pwInput.value.trim() === EXPECTED_PW) unlock();
      else { note.textContent = "Incorrect password. Please try again."; pwInput.select(); }
    });
  }

  async function loadApp() {
    if (DATA) return;
    const res = await fetch("data/cps_data.json");
    DATA = await res.json();

    const totalFactorsLabel = DATA.meta.total_cps_factors
      ? `${DATA.meta.total_cps_factors} CPS Factor Families`
      : `${DATA.meta.total_transferases} Enzymes`;
    $("#meta-pill").textContent = `${DATA.meta.species.length} Species · ${DATA.meta.total_serotypes} Loci · ${totalFactorsLabel}`;
    $("#net-title").textContent = `Unified Biosynthetic Network (${DATA.meta.solved_total} Solved Types)`;
    $("#locus-title").innerHTML = `Genetic Organization (${DATA.meta.total_serotypes} <em>Streptococcus</em> Loci)`;
    if (DATA.meta.spn_summary) {
      const s = DATA.meta.spn_summary;
      if (s.linkages_confirmed != null) $("#leg-confirmed").textContent = s.linkages_confirmed;
      if (s.linkages_tentative != null) $("#leg-tentative").textContent = s.linkages_tentative;
      if (s.linkages_ambiguous != null) $("#leg-ambiguous").textContent = s.linkages_ambiguous;
    }
    $("#snfg-mini-legend").innerHTML = window.SNFG.renderMiniLegend();

    // Start ultra-clean at Und-P only (just 6 initiation hubs visible — zero clutter on load!)
    expandedNodes = new Set(["undp"]);

    setupTabs();
    initNetworkControls();
    renderNetwork(true);
    initCatalog();
    initFactorsTab();
    initLocusTab();
  }

  function switchTab(tabName) {
    $$(".navlink").forEach((b) => {
      const on = b.dataset.tab === tabName;
      b.classList.toggle("on", on);
      b.setAttribute("aria-selected", on ? "true" : "false");
    });
    $$(".view-panel").forEach((p) => p.classList.toggle("on", p.id === `panel-${tabName}`));
    if (tabName === "catalog") {
      setTimeout(() => { if (currentViewer) { currentViewer.resize(); currentViewer.render(); } }, 60);
    } else if (tabName === "factors") {
      setTimeout(() => { if (factorViewer) { factorViewer.resize(); factorViewer.render(); } }, 60);
    }
  }

  function openEnzyme(tfId) {
    const found = DATA.transferases.find((t) => t.id === tfId);
    if (!found) return;
    activeEnzymeId = tfId;
    catFilter = { species: found.species, step: "All", serotype: found.serotype, query: "" };
    $("#cat-species").value = found.species;
    populateCatalogSerotypes();
    $("#cat-serotype").value = found.serotype;
    $("#cat-search").value = "";
    $$("#step-pills .step-pill").forEach((p) => p.classList.toggle("on", p.dataset.step === "All"));
    switchTab("catalog");
    renderEnzymeList();
    renderCatalogSelection();
    const activeBtn = $("#enzyme-list .enzyme-item.on");
    if (activeBtn) activeBtn.scrollIntoView({ block: "nearest" });
  }

  function openLocus(species, serotype) {
    const key = `${species}::${serotype}`;
    $("#serotype-select").value = key;
    const stObj = DATA.serotypes.find((s) => s.species === species && s.serotype === serotype);
    if (stObj) renderLocus(stObj);
    switchTab("locus");
  }

  function setupTabs() {
    $$(".navlink").forEach((b) => b.addEventListener("click", () => switchTab(b.dataset.tab)));
    $("#brand-home").addEventListener("click", () => switchTab("network"));
  }

  /* ================= TAB 1: UNIFIED CROSS-SPECIES BIOSYNTHETIC NETWORK ================= */
  function initNetworkControls() {
    // Species filter pills
    const pillsHost = $("#net-species-pills");
    const spBtns = [
      { code: "all", label: "All (3 spp.)" },
      { code: "spn", label: "S. pneumoniae" },
      { code: "gbs", label: "S. agalactiae (GBS)" },
      { code: "gas", label: "S. pyogenes (GAS)" },
    ];
    pillsHost.innerHTML = spBtns.map((s, i) =>
      `<button class="step-pill ${i === 0 ? 'on' : ''}" data-sp="${s.code}">${s.label}</button>`
    ).join("");
    pillsHost.querySelectorAll(".step-pill").forEach((b) => {
      b.addEventListener("click", () => {
        pillsHost.querySelectorAll(".step-pill").forEach((x) => x.classList.remove("on"));
        b.classList.add("on");
        netSpeciesFilter = b.dataset.sp;
        // Auto-expand Und-P + root hub when filtering to a single species
        if (netSpeciesFilter === "gbs") {
          const p = DATA.network.serotype_paths["GBS III"] || ["undp"];
          expandedNodes = new Set(p.slice(0, 2));
        } else if (netSpeciesFilter === "gas") {
          expandedNodes = new Set(DATA.network.serotype_paths["GAS HA"] || ["undp"]);
        } else {
          const p = DATA.network.serotype_paths["SPN 2"] || ["undp"];
          expandedNodes = new Set(p.slice(0, 2));
        }
        renderNetwork();
      });
    });

    // Trace serotype dropdown grouped by species
    const sel = $("#net-serotype-jump");
    const keys = Object.keys(DATA.network.serotype_paths);
    const grp = { SPN: [], GBS: [], GAS: [] };
    keys.forEach((k) => { const p = k.split(" ")[0]; if (grp[p]) grp[p].push(k); });
    sel.innerHTML = `<option value="">Trace a type (${keys.length})…</option>` +
      `<optgroup label="S. agalactiae GBS (${grp.GBS.length})">${grp.GBS.map((k) => `<option value="${k}">${k}</option>`).join("")}</optgroup>` +
      `<optgroup label="S. pyogenes GAS (${grp.GAS.length})">${grp.GAS.map((k) => `<option value="${k}">${k}</option>`).join("")}</optgroup>` +
      `<optgroup label="S. pneumoniae (${grp.SPN.length})">${grp.SPN.map((k) => `<option value="${k}">${k}</option>`).join("")}</optgroup>`;

    sel.addEventListener("change", () => {
      const k = sel.value;
      if (!k) return;
      const path = DATA.network.serotype_paths[k] || ["undp"];
      expandedNodes = new Set(path);
      netState = { tx: 18, ty: 24, scale: 0.68, dragging: false, sx: 0, sy: 0 };
      renderNetwork();
    });

    $("#btn-collapse-all").onclick = () => {
      sel.value = "";
      expandedNodes = new Set(["undp"]);
      renderNetwork(true);
    };
    $("#btn-zoom-in").onclick = () => { netState.scale = Math.min(2.2, netState.scale * 1.18); applyNetTransform(); };
    $("#btn-zoom-out").onclick = () => { netState.scale = Math.max(0.22, netState.scale * 0.85); applyNetTransform(); };
    $("#btn-zoom-reset").onclick = () => { fitNetworkToStage(); };
    $("#btn-export-net").onclick = () => downloadSVG($("#network-svg"), "CPS_enzymes_Streptococcus_network.svg");

    const stage = $("#network-stage");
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
      if (e.ctrlKey || e.metaKey) {
        // Native MacBook trackpad pinch-to-zoom (centered around cursor!)
        const rect = stage.getBoundingClientRect();
        const cx = e.clientX - rect.left;
        const cy = e.clientY - rect.top;
        const factor = Math.exp(-e.deltaY * 0.01);
        const nextScale = Math.max(0.25, Math.min(2.4, netState.scale * factor));
        netState.tx = cx - (cx - netState.tx) * (nextScale / netState.scale);
        netState.ty = cy - (cy - netState.ty) * (nextScale / netState.scale);
        netState.scale = nextScale;
      } else {
        // Native MacBook trackpad two-finger swipe = smooth 2D panning!
        netState.tx -= e.deltaX;
        netState.ty -= e.deltaY;
      }
      applyNetTransform();
    };
  }

  function fitNetworkToStage() {
    if (!lastNetBounds) { applyNetTransform(); return; }
    const stage = $("#network-stage");
    const stageW = (stage && stage.clientWidth) || 1200;
    const stageH = (stage && stage.clientHeight) || 640;
    const { minX, minY, maxX, maxY } = lastNetBounds;
    const contentW = Math.max(300, maxX - minX);
    const contentH = Math.max(160, maxY - minY);
    const padX = 44, padY = 32;
    const scale = Math.max(0.32, Math.min(0.95, (stageW - padX) / contentW, (stageH - padY) / contentH));
    netState.scale = scale;
    netState.tx = 22 - minX * scale;
    netState.ty = Math.max(16, (stageH - contentH * scale) / 2 - minY * scale);
    applyNetTransform();
  }

  function renderNetwork(autoFit = false) {
    const svg = $("#network-svg");
    const root = DATA.network.root;

    const COL_STEP = 470;
    const ROW_STEP = 160;
    const CARD_W = 290;
    const clip = (str, max) => (str && str.length > max ? str.slice(0, max - 1) + "…" : (str || ""));

    const matchesSpecies = (n) => netSpeciesFilter === "all" || (n.species_list && n.species_list.includes(netSpeciesFilter));

    const nodes = [];
    const edges = [];
    const parentById = {};
    let leafRow = 0;

    function layout(node, depth, parentId) {
      if (parentId) parentById[node.id] = parentId;
      const n = { ...node, depth, childrenLayout: [] };
      const allChildren = (node.children || []).filter(matchesSpecies);
      const isExpanded = expandedNodes.has(node.id);
      const visibleChildren = isExpanded ? allChildren : [];

      if (visibleChildren.length === 0) {
        n.row = leafRow++;
      } else {
        visibleChildren.forEach((c) => {
          const cn = layout(c, depth + 1, node.id);
          n.childrenLayout.push(cn);
          edges.push({ from: n, to: cn });
        });
        n.row = (n.childrenLayout[0].row + n.childrenLayout[n.childrenLayout.length - 1].row) / 2;
      }
      n.hasHiddenChildren = allChildren.length > 0 && !isExpanded;
      n.childCount = allChildren.length;
      n.x = 22 + depth * COL_STEP;
      n.y = 92 + n.row * ROW_STEP;
      nodes.push(n);
      return n;
    }
    layout(root, 0, null);

    const tierColor = (tier) => {
      if (tier === "experimentally confirmed") return "#059669";
      if (tier === "tentatively assigned") return "#2563eb";
      if (tier === "assigned with ambiguity") return "#d97706";
      return "#64748b";
    };

    let edgePathSvg = "";
    let edgePillSvg = "";
    edges.forEach(({ from, to }) => {
      const col = tierColor(to.edge_tier);
      const x1 = from.x + CARD_W;
      const y1 = from.y;
      const x2 = to.x - 5;
      const y2 = to.y;
      const mx = (x1 + x2) / 2;
      const pathD = `M ${x1} ${y1} C ${mx} ${y1}, ${mx} ${y2}, ${x2} ${y2}`;
      const clickAttr = to.transferase_id ? `data-tf="${to.transferase_id}"` : "";
      const topLine = clip(`${to.edge_step} · ${to.edge_enzyme}`, 20);
      const botLine = clip(to.edge_linkage, 18);
      const pillW = Math.max(114, Math.min(162, Math.max(topLine.length, botLine.length) * 7.2 + 22));
      // Place pill cleanly near target entry so fanned sibling edges NEVER collide!
      const pillX = x1 + (x2 - x1) * 0.52;
      const pillY = y1 + (y2 - y1) * 0.78;
      edgePathSvg += `
        <g class="net-edge-path">
          <path d="${pathD}" fill="none" stroke="${col}" stroke-width="2.4"/>
          <polygon points="${x2},${y2} ${x2 - 8},${y2 - 4.5} ${x2 - 8},${y2 + 4.5}" fill="${col}"/>
        </g>`;
      edgePillSvg += `
        <g class="net-edge-hit" ${clickAttr}>
          <rect class="edge-pill" x="${pillX - pillW / 2}" y="${pillY - 21}" width="${pillW}" height="42" rx="7" fill="#ffffff" stroke="${col}" stroke-width="1.5"/>
          <text x="${pillX}" y="${pillY - 3}" text-anchor="middle" font-size="12" font-weight="800" fill="#0f172a">${topLine}</text>
          <text x="${pillX}" y="${pillY + 13}" text-anchor="middle" font-size="11" font-weight="700" fill="${col}">${botLine}</text>
        </g>`;
    });

    let nodeSvg = "";
    let minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
    nodes.forEach((n) => {
      const isLeaf = !!n.is_leaf;
      const isCrossSp = !isLeaf && n.id !== "undp" && (n.species_list || []).length > 1;
      const spColor = isLeaf && n.species ? (SP_INFO[n.species]?.color || "#0f4c81") : "#0f4c81";
      const chain = n.snfg_chain || [];
      const maxBranch = Math.max(...chain.map((s) => (s.branch ? s.branch.length : 0)), 0);
      const h = maxBranch > 0 ? (108 + maxBranch * 34) : 106;
      const yTop = n.y - h / 2;
      minX = Math.min(minX, n.x);
      minY = Math.min(minY, yTop);
      maxX = Math.max(maxX, n.x + CARD_W);
      maxY = Math.max(maxY, yTop + h);
      const stroke = isLeaf ? spColor : (isCrossSp ? "#0d9488" : (n.hasHiddenChildren ? "#0f4c81" : "#94a3b8"));
      const fill = isLeaf ? "#f8fafc" : (isCrossSp ? "#f0fdfa" : "#ffffff");
      const chainY = maxBranch > 0 ? (yTop + 30 + maxBranch * 34) : (yTop + 38);
      const canToggle = n.childCount > 0;
      const toggleAttr = canToggle ? `data-toggle="${n.id}"` : (n.transferase_id ? `data-tf="${n.transferase_id}"` : "");

      const stepX = chain.length > 5 ? Math.max(30, Math.floor((CARD_W - 48) / Math.max(1, chain.length - 1))) : 44;
      const rSym = chain.length > 5 ? 7.2 : 8.5;

      const spPills = isLeaf && n.species
        ? `<rect x="${n.x + CARD_W - 48}" y="${yTop + 6}" width="40" height="18" rx="4" fill="${spColor}"/><text x="${n.x + CARD_W - 28}" y="${yTop + 18.5}" text-anchor="middle" font-size="10" font-weight="800" fill="#fff">${SP_INFO[n.species].abbr}</text>`
        : (isCrossSp
          ? `<rect x="${n.x + CARD_W - 76}" y="${yTop + 6}" width="68" height="18" rx="4" fill="#0d9488"/><text x="${n.x + CARD_W - 42}" y="${yTop + 18.5}" text-anchor="middle" font-size="9.5" font-weight="800" fill="#fff">${n.species_list.map((c) => SP_INFO[c].abbr).join("+")}</text>`
          : "");

      const actionBadge = canToggle
        ? `<rect x="${n.x + CARD_W - 86}" y="${yTop + h - 26}" width="78" height="19" rx="9" fill="${n.hasHiddenChildren ? '#0f4c81' : '#e2e8f0'}"/>
           <text x="${n.x + CARD_W - 47}" y="${yTop + h - 13}" text-anchor="middle" font-size="10.2" font-weight="700" fill="${n.hasHiddenChildren ? '#ffffff' : '#334155'}">${n.hasHiddenChildren ? `+ ${n.childCount} next` : "− hide"}</text>`
        : "";

      nodeSvg += `
        <g class="net-node" ${toggleAttr}>
          <rect class="node-card" x="${n.x}" y="${yTop}" width="${CARD_W}" height="${h}" rx="10" fill="${fill}" stroke="${stroke}" stroke-width="${(isLeaf || isCrossSp || n.hasHiddenChildren) ? 2 : 1.3}"/>
          ${spPills}
          ${chain.length ? window.SNFG.renderChainSVG(chain, n.x + 28, chainY, rSym, stepX) : ""}
          <text x="${n.x + 12}" y="${yTop + h - 31}" font-size="13" font-weight="800" fill="#0f172a">${clip(n.label, 28)}</text>
          <text x="${n.x + 12}" y="${yTop + h - 13}" font-size="11" fill="#475569">${clip(n.subtitle, canToggle ? 21 : 32)}</text>
          ${actionBadge}
        </g>`;
    });

    lastNetBounds = isFinite(minX) ? { minX, minY, maxX, maxY } : null;
    svg.innerHTML = `<g id="net-viewport">${edgePathSvg}${nodeSvg}${edgePillSvg}</g>`;
    if (autoFit) fitNetworkToStage();
    else applyNetTransform();

    svg.querySelectorAll("[data-toggle]").forEach((el) => {
      el.addEventListener("click", (e) => {
        e.stopPropagation();
        const id = el.getAttribute("data-toggle");
        const focusMode = $("#chk-focus-mode")?.checked;
        if (expandedNodes.has(id)) {
          expandedNodes.delete(id);
        } else {
          if (focusMode) {
            // Keep ONLY the ancestor chain of this clicked node + this node itself -> zero clutter!
            const keep = new Set([id]);
            let p = parentById[id];
            while (p) { keep.add(p); p = parentById[p]; }
            expandedNodes = keep;
          } else {
            expandedNodes.add(id);
          }
        }
        renderNetwork();
      });
    });

    svg.querySelectorAll("[data-tf]").forEach((el) => {
      el.addEventListener("click", (e) => {
        e.stopPropagation();
        openEnzyme(el.getAttribute("data-tf"));
      });
    });
  }

  function applyNetTransform() {
    const vp = $("#net-viewport");
    if (vp) vp.setAttribute("transform", `translate(${netState.tx}, ${netState.ty}) scale(${netState.scale})`);
  }

  /* ================= TAB 2: TRANSFERASE CATALOG (562 TRANSFERASES ACROSS 3 SPECIES) ================= */
  function populateCatalogSerotypes() {
    const stSel = $("#cat-serotype");
    const list = DATA.transferases.filter((t) => catFilter.species === "all" || t.species === catFilter.species);
    const sts = [...new Set(list.map((t) => t.serotype))];
    stSel.innerHTML = `<option value="All">All types (${sts.length})</option>` +
      sts.map((st) => `<option value="${st}">${st}</option>`).join("");
  }

  function initCatalog() {
    const spSel = $("#cat-species");
    spSel.innerHTML = `<option value="all">All 3 Species</option>` +
      DATA.meta.species.map((s) => `<option value="${s.code}">${s.short} (${s.abbr})</option>`).join("");
    spSel.addEventListener("change", () => {
      catFilter.species = spSel.value;
      catFilter.serotype = "All";
      populateCatalogSerotypes();
      renderEnzymeList();
    });

    const steps = ["All", "iGT", "1GT", "2GT", "3GT", "4GT", "5GT+", "PT", "Modifier", "Boltz-2"];
    const pillsHost = $("#step-pills");
    pillsHost.innerHTML = steps.map((s, i) => `<button class="step-pill ${i === 0 ? 'on' : ''}" data-step="${s}">${s}</button>`).join("");
    pillsHost.querySelectorAll(".step-pill").forEach((b) => {
      b.addEventListener("click", () => {
        pillsHost.querySelectorAll(".step-pill").forEach((x) => x.classList.remove("on"));
        b.classList.add("on");
        catFilter.step = b.dataset.step;
        renderEnzymeList();
      });
    });

    populateCatalogSerotypes();
    $("#cat-serotype").addEventListener("change", (e) => { catFilter.serotype = e.target.value; renderEnzymeList(); });
    $("#cat-search").addEventListener("input", (e) => {
      catFilter.query = e.target.value.trim().toLowerCase();
      if (catFilter.query) { catFilter.serotype = "All"; $("#cat-serotype").value = "All"; }
      renderEnzymeList();
    });

    renderEnzymeList();
    renderCatalogSelection();
    const activeBtn = $("#enzyme-list .enzyme-item.on");
    if (activeBtn) activeBtn.scrollIntoView({ block: "nearest" });
  }

  function badgeClass(stepRole) {
    if (stepRole.includes("iGT") || stepRole.includes("Synth")) return "igt";
    if (stepRole.includes("PT")) return "pt";
    if (stepRole.includes("Pyr") || stepRole.includes("Ser") || stepRole.includes("Enh") || stepRole.includes("Mod")) return "mod";
    return "gt";
  }

  function renderEnzymeList() {
    const host = $("#enzyme-list");
    const q = catFilter.query;
    const list = DATA.transferases.filter((t) => {
      if (catFilter.species !== "all" && t.species !== catFilter.species) return false;
      if (catFilter.serotype !== "All" && t.serotype !== catFilter.serotype) return false;
      if (catFilter.step !== "All") {
        if (catFilter.step === "5GT+") {
          const m = t.primary_step.match(/^(\d+)GT$/);
          if (!m || Number(m[1]) < 5) return false;
        } else if (catFilter.step === "PT") {
          if (!t.step_role.includes("PT")) return false;
        } else if (catFilter.step === "Modifier") {
          if (!t.step_role.includes("Pyr") && !t.step_role.includes("Ser") && !t.step_role.includes("Synth") && !t.step_role.includes("Enh") && !t.step_role.includes("Mod")) return false;
        } else if (catFilter.step === "Boltz-2") {
          if (!t.boltz2_complex) return false;
        } else if (!t.step_role.includes(catFilter.step)) {
          return false;
        }
      }
      if (q) {
        const hay = `${t.species} ${SP_INFO[t.species].name} ${t.gene} ${t.protein} ${t.serotype} ${t.cazy} ${t.fold} ${t.uniprot} ${t.protein_id} ${t.audit_note || ""} ${t.boltz2_complex ? "boltz2 boltz-2 heterodimer" : ""} ${t.reactions.map((r) => r.product_label).join(" ")}`.toLowerCase();
        if (!hay.includes(q)) return false;
      }
      return true;
    });

    $("#catalog-count").textContent = `(${list.length} of ${DATA.transferases.length})`;
    const shown = list.slice(0, 120);
    host.innerHTML = shown.map((t) => `
      <button class="enzyme-item ${t.id === activeEnzymeId ? 'on' : ''}" data-id="${t.id}">
        <div class="ei-top">
          <span class="step-badge ${badgeClass(t.step_role)}">${t.step_role}</span>
          <span class="sp-badge ${t.species}">${SP_INFO[t.species].abbr} ${t.serotype}</span>
          ${t.boltz2_complex ? `<span class="boltz-pill">Boltz-2</span>` : ""}
        </div>
        <div class="ei-name">${t.protein} <span style="font-weight:400;font-size:12px;color:#64748b">(<em>${t.gene}</em>)</span></div>
        <div class="ei-meta">${t.cazy} &middot; ${t.fold}</div>
      </button>`).join("") + (list.length > 120 ? `<div style="padding:8px;font-size:11.5px;color:#64748b;text-align:center">Showing first 120 of ${list.length} — filter by species or search</div>` : "");

    host.querySelectorAll(".enzyme-item").forEach((btn) => {
      btn.addEventListener("click", () => { activeEnzymeId = btn.dataset.id; renderCatalogSelection(); });
    });
  }

  function renderCatalogSelection() {
    $$(".enzyme-item").forEach((b) => b.classList.toggle("on", b.dataset.id === activeEnzymeId));
    const tf = DATA.transferases.find((t) => t.id === activeEnzymeId) || DATA.transferases[0];
    const detail = $("#enzyme-detail");
    const sp = SP_INFO[tf.species];

    const tierCls = (tier) => tier.includes("confirmed") ? "confirmed" : (tier.includes("ambiguity") ? "ambiguous" : "tentative");
    const rxnHTML = tf.reactions.length ? tf.reactions.map((r) => `
      <div class="rxn-box">
        <div class="rxn-top">
          <strong>${r.step_label}: ${r.product_label}</strong>
          <span class="badge ${tierCls(r.tier)}">${r.tier}</span>
        </div>
        <div class="rxn-svg-host">${window.SNFG.renderReactionSVG(r)}</div>
        <p class="rxn-note">Primary NMR PMID: ${r.pmid || "—"}</p>
        ${r.pgt_anomer_note ? `<p class="rxn-note" style="margin-top:4px;color:#0f4c81"><strong>PGT stereochemistry:</strong> ${r.pgt_anomer_note}</p>` : ""}
      </div>`).join("") : `
      <div class="rxn-box">
        <div class="rxn-top"><strong>Cooperative Partner Subunit (${tf.class_label})</strong><span class="badge confirmed">Boltz-2 Verified</span></div>
        <p class="rxn-note" style="margin-top:6px;line-height:1.45">${tf.boltz2_complex ? tf.boltz2_complex.summary : (tf.audit_note || "Obligate complex partner.")}</p>
      </div>`;

    const bz = tf.boltz2_complex || null;
    const fsHTML = (tf.foldseek_hits && tf.foldseek_hits.length) ? `
      <div class="audit-box" style="margin-top:10px">
        <div style="font-weight:700;font-size:12px;margin-bottom:4px;color:#0f4c81">Foldseek Web Structural Homologs (PDB100 / AFDB50)</div>
        <ul style="margin:0;padding-left:16px;font-size:11.5px;line-height:1.45;color:#334155">
          ${tf.foldseek_hits.map((h) => `<li><strong>${h.db.toUpperCase()}</strong>: <code>${h.target}</code> (prob=${h.prob}, id=${h.seqId}%, E=${h.eval}${h.taxName ? `, <em>${h.taxName}</em>` : ""})</li>`).join("")}
        </ul>
      </div>` : "";
    const auditHTML = tf.audit_note ? `<div class="audit-box" style="margin-top:10px"><strong style="color:#0f4c81">Structural Audit Note:</strong> ${tf.audit_note}</div>` : "";
    const specHTML = tf.specificity_note ? `<div class="audit-box" style="margin-top:8px"><strong style="color:#0f766e">Specificity Switch Note:</strong> ${tf.specificity_note}</div>` : "";

    detail.innerHTML = `
      <div class="card">
        <div class="detail-head">
          <div class="detail-title">
            <span class="sp-badge ${tf.species}" style="font-size:11.5px;padding:3px 8px">${sp.abbr}</span>
            <span class="step-badge ${badgeClass(tf.step_role)}" style="font-size:12px;padding:3px 9px">${tf.step_role}</span>
            <h1>${tf.protein} <span style="font-weight:400;color:#475569">(<em>${tf.gene}</em> &middot; ${sp.name} ${tf.serotype})</span></h1>
          </div>
          <div class="toolbar">
            ${tf.factor_id ? `<button class="btn" id="btn-jump-factor" type="button">All CPS Factors</button>` : ""}
            <button class="btn" id="btn-jump-net" type="button">Trace in Network</button>
            <button class="btn" id="btn-jump-locus" type="button">View Locus Map &rarr;</button>
          </div>
        </div>
        <div class="badge-row">
          <span class="badge">${tf.class_label}</span>
          <span class="badge mono">Fold: ${tf.fold}</span>
          <span class="badge mono">CAZy: ${tf.cazy}</span>
          ${tf.bentley_hg ? `<span class="badge mono">HG${tf.bentley_hg}</span>` : ""}
          ${tf.length_aa ? `<span class="badge mono">${tf.length_aa} aa</span>` : ""}
          ${tf.afdb_plddt ? `<span class="badge mono">AFDB pLDDT ${tf.afdb_plddt}</span>` : ""}
          ${bz ? `<span class="boltz-pill" style="padding:3px 9px;font-size:11.5px">Boltz-2 ipTM ${bz.iptm}</span>` : ""}
        </div>
        <div class="id-grid">
          <div class="id-cell"><span>Species / Type</span><strong>${sp.abbr} ${tf.serotype} (${tf.locus_accession || "—"})</strong></div>
          <div class="id-cell"><span>Locus Tag</span><strong>${tf.locus_tag || "—"}</strong></div>
          <div class="id-cell"><span>NCBI Protein</span>${tf.protein_id ? `<a href="https://www.ncbi.nlm.nih.gov/protein/${tf.protein_id}" target="_blank" rel="noopener">${tf.protein_id} &nearr;</a>` : "<strong>—</strong>"}</div>
          <div class="id-cell"><span>UniProt</span>${tf.uniprot ? `<a href="https://www.uniprot.org/uniprotkb/${tf.uniprot}" target="_blank" rel="noopener">${tf.uniprot} &nearr;</a>` : "<strong>—</strong>"}</div>
          <div class="id-cell"><span>InterPro</span><strong>${(tf.interpro || []).slice(0, 3).join(", ") || "—"}</strong></div>
        </div>
        ${auditHTML}
        ${specHTML}
      </div>

      <div class="detail-grid-2">
        <div class="card">
          <h2>SNFG Reaction &amp; Full Acceptor Specificity</h2>
          ${rxnHTML}
          ${fsHTML}
        </div>

        <div class="card">
          <div class="detail-head" style="margin-bottom:6px">
            <h2 style="margin:0" id="viewer-title">${bz ? `3D Structure — ${bz.label}` : "3D Structure (AlphaFold DB)"}</h2>
            <div style="display:flex;gap:6px;align-items:center">
              ${bz ? `<button class="btn primary" id="btn-mode-boltz" type="button" style="padding:4px 9px;font-size:11.5px">Boltz-2 Complex</button><button class="btn" id="btn-mode-afdb" type="button" style="padding:4px 9px;font-size:11.5px">AFDB Monomer</button>` : ""}
              ${tf.uniprot ? `<a class="btn" id="afdb-link" href="https://alphafold.ebi.ac.uk/entry/${tf.uniprot}" target="_blank" rel="noopener">AlphaFold DB &nearr;</a>` : ""}
            </div>
          </div>
          <div class="viewer-wrap">
            <div class="viewer-canvas" id="af-viewer"></div>
            <div class="viewer-status" id="af-status">${bz ? `Loading Boltz-2 complex (${bz.label})…` : (tf.uniprot ? `Loading AlphaFold model for ${tf.protein} (${tf.uniprot})…` : "No UniProt accession in GenBank deposit for this allele.")}</div>
          </div>
          <div class="viewer-controls">
            <label>Surface <input id="af-opac" type="range" min="0" max="100" value="${bz ? 0 : 30}"></label>
            <label><input id="af-cartoon" type="checkbox" checked> Cartoon</label>
            <label><input id="af-spin" type="checkbox"> Spin</label>
            <span id="af-plddt-note" style="margin-left:auto;font-family:var(--font-mono)"></span>
          </div>
          ${bz ? `<div class="boltz-meta" id="boltz-meta"><strong>Chains:</strong> ${Object.entries(bz.chains).map(([k, v]) => `<span class="chain-tag chain-${k}">${k}: ${v}</span>`).join(" ")}<div style="margin-top:4px">${bz.summary}</div></div>` : ""}
        </div>
      </div>

      <div class="card">
        <h2>Related Enzymes &amp; Cross-Species Homologs (${tf.gene} / ${tf.cazy})</h2>
        <div class="phylo-wrap" id="phylo-host"></div>
      </div>`;

    if (tf.factor_id && $("#btn-jump-factor")) {
      $("#btn-jump-factor").onclick = () => openFactor(tf.factor_id, tf.serotype);
    }
    $("#btn-jump-locus").onclick = () => openLocus(tf.species, tf.serotype);
    $("#btn-jump-net").onclick = () => {
      const dispKey = `${sp.abbr} ${tf.serotype}`;
      const path = DATA.network.serotype_paths[dispKey];
      if (path) {
        netSpeciesFilter = "all";
        $$("#net-species-pills .step-pill").forEach((x) => x.classList.toggle("on", x.dataset.sp === "all"));
        expandedNodes = new Set(path);
        $("#net-serotype-jump").value = dispKey;
        netState = { tx: 18, ty: 24, scale: 0.68, dragging: false, sx: 0, sy: 0 };
        renderNetwork();
      }
      switchTab("network");
    };

    renderDynamicPhyloTree(tf, $("#phylo-host"));
    if (bz) {
      loadBoltz2Structure(bz);
      $("#btn-mode-boltz").onclick = () => {
        $("#btn-mode-boltz").classList.add("primary");
        $("#btn-mode-afdb").classList.remove("primary");
        $("#viewer-title").textContent = `3D Structure — ${bz.label}`;
        $("#boltz-meta").style.display = "block";
        loadBoltz2Structure(bz);
      };
      $("#btn-mode-afdb").onclick = () => {
        $("#btn-mode-afdb").classList.add("primary");
        $("#btn-mode-boltz").classList.remove("primary");
        $("#viewer-title").textContent = "3D Structure (AlphaFold DB)";
        $("#boltz-meta").style.display = "none";
        if (tf.uniprot) loadAlphaFoldStructure(tf);
      };
    } else if (tf.uniprot) {
      loadAlphaFoldStructure(tf);
    }
  }

  async function loadBoltz2Structure(bz) {
    const status = $("#af-status");
    const host = $("#af-viewer");
    const plddtNote = $("#af-plddt-note");
    if (typeof $3Dmol === "undefined") { status.textContent = "3Dmol.js unavailable."; return; }
    status.style.display = "flex";
    status.textContent = `Loading Boltz-2 complex (${bz.label})…`;
    let cifText = null;
    try {
      const res = await fetch(bz.cif_url);
      if (res.ok) cifText = await res.text();
    } catch (_) {}
    if (!cifText) { status.textContent = "Could not load local Boltz-2 mmCIF."; return; }

    plddtNote.textContent = `ipTM ${bz.iptm}${bz.lig_iptm ? ` · lig ${bz.lig_iptm}` : ""} · pLDDT ${(bz.plddt * 100).toFixed(1)}`;
    host.innerHTML = "";
    let viewer;
    try {
      viewer = $3Dmol.createViewer(host, { backgroundColor: "white" });
      currentViewer = viewer;
      viewer.addModel(cifText, "cif");
    } catch (_) {
      status.style.display = "grid";
      status.innerHTML = `Interactive 3D viewer requires WebGL.<br><span>Boltz-2 complex (${bz.label}, ipTM ${bz.iptm})</span>`;
      return;
    }

    const applyStyle = () => {
      const showCartoon = $("#af-cartoon").checked;
      const opac = Number($("#af-opac").value) / 100;
      viewer.setStyle({}, {});
      if (showCartoon) {
        viewer.setStyle({ chain: "A", hetflag: false }, { cartoon: { color: "#0f4c81" } });
        viewer.setStyle({ chain: "B", hetflag: false }, { cartoon: { color: "#0d9488" } });
      }
      // Render bound nucleotide-sugars / PRPP / ATP as bold sticks and Mg2+ as lime spheres
      viewer.setStyle({ hetflag: true, elem: "Mg" }, { sphere: { color: "#22c55e", radius: 1.0 } });
      viewer.setStyle({ hetflag: true, not: { elem: "Mg" } }, { stick: { colorscheme: "orangeCarbon", radius: 0.24 } });
      viewer.removeAllSurfaces();
      if (opac > 0.02) {
        viewer.addSurface($3Dmol.SurfaceType.VDW, { opacity: opac, color: "#93c5fd" }, { chain: "A", hetflag: false });
        viewer.addSurface($3Dmol.SurfaceType.VDW, { opacity: opac, color: "#99f6e4" }, { chain: "B", hetflag: false });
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

  async function loadAlphaFoldStructure(tf) {
    const status = $("#af-status");
    const host = $("#af-viewer");
    const plddtNote = $("#af-plddt-note");
    if (typeof $3Dmol === "undefined") { status.textContent = "3Dmol.js unavailable."; return; }

    let pdbText = null, plddt = null;
    try {
      const metaRes = await fetch(`https://alphafold.ebi.ac.uk/api/prediction/${tf.uniprot}`);
      if (metaRes.ok) {
        const arr = await metaRes.json();
        if (arr && arr[0] && arr[0].pdbUrl) {
          const pdbRes = await fetch(arr[0].pdbUrl);
          if (pdbRes.ok) { pdbText = await pdbRes.text(); plddt = arr[0].globalMetricValue; }
        }
      }
    } catch (_) {}

    if (!pdbText) {
      status.innerHTML = `No precomputed AFDB entry for ${tf.uniprot}.<br><a href="https://alphafold.ebi.ac.uk/search/text/${tf.gene}%20Streptococcus" target="_blank" rel="noopener">Search ${tf.protein} on AlphaFold DB &nearr;</a>`;
      return;
    }

    if (plddt) plddtNote.textContent = `pLDDT: ${Number(plddt).toFixed(1)}`;
    host.innerHTML = "";
    let viewer;
    try {
      viewer = $3Dmol.createViewer(host, { backgroundColor: "white" });
      currentViewer = viewer;
      viewer.addModel(pdbText, "pdb");
    } catch (_) {
      status.style.display = "grid";
      status.innerHTML = `Interactive 3D viewer requires WebGL.<br><a href="https://alphafold.ebi.ac.uk/entry/${tf.uniprot}" target="_blank" rel="noopener">Open ${tf.protein} (${tf.uniprot}) on AlphaFold DB &nearr;</a>`;
      return;
    }

    const plddtColor = (atom) => atom.b >= 90 ? "#0053d6" : atom.b >= 70 ? "#65cbf3" : atom.b >= 50 ? "#ffdb13" : "#ff7d45";
    const applyStyle = () => {
      const showCartoon = $("#af-cartoon").checked;
      const opac = Number($("#af-opac").value) / 100;
      viewer.setStyle({}, showCartoon ? { cartoon: { colorfunc: plddtColor } } : {});
      viewer.removeAllSurfaces();
      if (opac > 0.02) viewer.addSurface($3Dmol.SurfaceType.VDW, { opacity: opac, colorfunc: plddtColor });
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

  function renderDynamicPhyloTree(tf, host) {
    const sp = SP_INFO[tf.species];
    const orthList = tf.ortholog_serotypes || [tf.serotype];
    const orthChildren = [
      { name: `${tf.protein} (${sp.abbr} ${tf.serotype} — focus)`, sub: tf.reactions.map((r) => r.product_label).join("; ").slice(0, 62), highlight: true }
    ];
    if (orthList.length > 1) {
      const others = orthList.filter((s) => s !== tf.serotype);
      orthChildren.push({ name: `${sp.abbr} ${tf.protein} orthologs (${others.length} types)`, sub: `${others.slice(0, 10).join(", ")}${others.length > 10 ? "…" : ""}` });
    }

    const crossChildren = (tf.cross_species_homologs || []).map((c) => ({
      name: `[Cross-species] ${SP_INFO[c.species].abbr} ${c.gene[0].toUpperCase() + c.gene.slice(1)} (${c.serotype})`,
      sub: `Same bond: ${c.reaction}`,
      cross: true
    }));

    const sisterChildren = (tf.cazy_sisters || []).map((s) => ({
      name: `${SP_INFO[s.species].abbr} ${s.gene[0].toUpperCase() + s.gene.slice(1)} (${s.serotype})`,
      sub: s.reaction
    }));

    const branches = [{ name: `${sp.abbr} ${tf.gene} family`, children: orthChildren }];
    if (crossChildren.length) branches.push({ name: "Cross-species functional homologs", children: crossChildren });
    if (sisterChildren.length) branches.push({ name: `Same-CAZy (${tf.cazy}) relatives`, children: sisterChildren });

    const root = { name: `${tf.cazy} · ${tf.fold}`, children: branches };
    const leaves = [];
    function countLeaves(n, depth) {
      n._depth = depth;
      if (!n.children || !n.children.length) { n._y = leaves.length; leaves.push(n); }
      else { n.children.forEach((c) => countLeaves(c, depth + 1)); n._y = (n.children[0]._y + n.children[n.children.length - 1]._y) / 2; }
    }
    countLeaves(root, 0);

    const rowH = 34, h = Math.max(130, leaves.length * rowH + 28), w = 880, colX = [18, 195, 395];
    let svg = "";
    function draw(n) {
      const x = colX[Math.min(n._depth, 2)], y = 22 + n._y * rowH;
      if (n.children) {
        n.children.forEach((c) => {
          const cx = colX[Math.min(c._depth, 2)], cy = 22 + c._y * rowH;
          const lcol = c.highlight ? "#0f4c81" : (c.cross ? "#0d9488" : "#94a3b8");
          svg += `<path d="M ${x} ${y} L ${x} ${cy} L ${cx} ${cy}" fill="none" stroke="${lcol}" stroke-width="${(c.highlight || c.cross) ? 2.2 : 1.3}"/>`;
          draw(c);
        });
      }
      if (!n.children || !n.children.length) {
        const bg = n.highlight ? "#e0f2fe" : (n.cross ? "#f0fdfa" : "#fff");
        const bd = n.highlight ? "#0f4c81" : (n.cross ? "#0d9488" : "#e2e8f0");
        svg += `<rect x="${x + 6}" y="${y - 13}" width="470" height="26" rx="5" fill="${bg}" stroke="${bd}"/>`;
        svg += `<circle cx="${x}" cy="${y}" r="3.5" fill="${n.highlight ? '#0f4c81' : (n.cross ? '#0d9488' : '#64748b')}"/>`;
        svg += `<text x="${x + 12}" y="${y - 1}" font-size="10.8" font-weight="${(n.highlight || n.cross) ? 800 : 600}" fill="#0f172a">${n.name}</text>`;
        svg += `<text x="${x + 12}" y="${y + 9.5}" font-size="9.5" fill="#475569">${n.sub || ""}</text>`;
      } else {
        svg += `<circle cx="${x}" cy="${y}" r="3" fill="#475569"/><text x="${x + 6}" y="${y - 5}" font-size="10" font-weight="700" fill="#334155">${n.name}</text>`;
      }
    }
    draw(root);
    host.innerHTML = `<svg viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" xmlns="http://www.w3.org/2000/svg">${svg}</svg>`;
  }

  /* ================= TAB 3: ALL CPS FACTORS (STRICTLY CPS GENES) ================= */
  const FAC_CAT_PILLS = [
    { key: "All", label: "All" },
    { key: "regulatory", label: "Regulatory / Ligase" },
    { key: "wzx_wzy", label: "Wzx / Wzy" },
    { key: "precursor", label: "Precursor" },
    { key: "synthase", label: "Synthase" },
    { key: "transferases", label: "Transferases" },
    { key: "modifiers", label: "Modifiers" },
    { key: "pseudogenes", label: "Pseudogenes" },
  ];

  function openFactor(factorId, highlightSerotype = null) {
    const factors = DATA.all_cps_factors || [];
    const found = factors.find((f) => f.id === factorId);
    if (!found) return;
    activeFactorId = factorId;
    activeFactorHighlightSt = highlightSerotype;
    facFilter = { species: found.species, category: "All", status: "all", query: "" };
    $("#fac-species").value = found.species;
    $("#fac-status").value = "all";
    $("#fac-search").value = "";
    $$("#fac-cat-pills .step-pill").forEach((p) => p.classList.toggle("on", p.dataset.cat === "All"));
    switchTab("factors");
    renderFactorList();
    renderFactorSelection();
    const activeBtn = $("#factor-list .enzyme-item.on");
    if (activeBtn) activeBtn.scrollIntoView({ block: "nearest" });
  }

  function initFactorsTab() {
    const factors = DATA.all_cps_factors || [];
    if (!factors.length) return;
    if (!activeFactorId) activeFactorId = (factors.find((f) => f.id === "spn_wzy") || factors[0]).id;

    // Summary stat chips from SPN summary (if present)
    const statsHost = $("#factor-stats");
    const s = DATA.meta.spn_summary;
    if (s) {
      statsHost.innerHTML = `
        <span class="stat-chip"><strong>${factors.length}</strong> CPS Factor Families (3 spp.)</span>
        <span class="stat-chip"><strong>${s.cps_factors_total.toLocaleString()}</strong> SPN CPS Factors (<strong>${s.cps_factors_functional.toLocaleString()}</strong> functional &middot; <strong>${s.cps_factors_pseudo}</strong> pseudo)</span>
        <span class="stat-chip"><strong>${s.regulatory_cpsbcd + s.ligases_wzg}</strong> Reg/Ligase</span>
        <span class="stat-chip"><strong>${s.wzx_flippases}</strong> Wzx &middot; <strong>${s.wzy_polymerases}</strong> Wzy</span>
        <span class="stat-chip"><strong>${s.precursor_enzymes}</strong> Precursor</span>
        <span class="stat-chip"><strong>${s.gt_fold_total}</strong> GT-fold &middot; <strong>${s.pt_phosphodiester_total}</strong> PT/WchQ &middot; <strong>${s.acetyltransferases}</strong> O-Ac</span>`;
    } else {
      statsHost.innerHTML = `<span class="stat-chip"><strong>${factors.length}</strong> CPS Factor Families</span>`;
    }

    const spSel = $("#fac-species");
    spSel.innerHTML = `<option value="all">All 3 Species</option>` +
      DATA.meta.species.map((sp) => `<option value="${sp.code}">${sp.short} (${sp.abbr})</option>`).join("");
    spSel.addEventListener("change", () => {
      facFilter.species = spSel.value;
      renderFactorList();
    });

    const pillsHost = $("#fac-cat-pills");
    pillsHost.innerHTML = FAC_CAT_PILLS.map((c, i) =>
      `<button class="step-pill ${i === 0 ? 'on' : ''}" data-cat="${c.key}">${c.label}</button>`
    ).join("");
    pillsHost.querySelectorAll(".step-pill").forEach((b) => {
      b.addEventListener("click", () => {
        pillsHost.querySelectorAll(".step-pill").forEach((x) => x.classList.remove("on"));
        b.classList.add("on");
        facFilter.category = b.dataset.cat;
        renderFactorList();
      });
    });

    $("#fac-status").addEventListener("change", (e) => {
      facFilter.status = e.target.value;
      renderFactorList();
    });
    $("#fac-search").addEventListener("input", (e) => {
      facFilter.query = e.target.value.trim().toLowerCase();
      renderFactorList();
    });

    renderFactorList();
    renderFactorSelection();
  }

  function matchesFactorCategory(f, catKey) {
    if (catKey === "All") return true;
    if (catKey === "regulatory") return f.category === "regulatory";
    if (catKey === "wzx_wzy") return f.category === "flippase" || f.category === "polymerase";
    if (catKey === "precursor") return f.category === "precursor";
    if (catKey === "synthase") return f.category === "synthase";
    if (catKey === "transferases") return f.category === "igt" || f.category === "gt" || f.category === "pt";
    if (catKey === "modifiers") return f.category === "acetyltransferase" || f.category === "enhancer" || f.category === "modifier" || f.category === "other";
    if (catKey === "pseudogenes") return (f.pseudo_count || 0) > 0;
    return f.category === catKey;
  }

  function statusBadgeHTML(f) {
    if (f.status === "pseudogene") return `<span class="status-badge pseudogene">Pseudogene (${f.pseudo_count})</span>`;
    if (f.status === "mixed") return `<span class="status-badge mixed">${f.functional_count} func / ${f.pseudo_count} pseudo</span>`;
    return `<span class="status-badge functional">Functional (${f.functional_count})</span>`;
  }

  function renderFactorList() {
    const host = $("#factor-list");
    const factors = DATA.all_cps_factors || [];
    const q = facFilter.query;

    const list = factors.filter((f) => {
      if (facFilter.species !== "all" && f.species !== facFilter.species) return false;
      if (!matchesFactorCategory(f, facFilter.category)) return false;
      if (facFilter.status !== "all" && f.status !== facFilter.status) return false;
      if (q) {
        const rep = f.representative || {};
        const hay = `${f.species} ${SP_INFO[f.species]?.name || ""} ${f.gene} ${(f.aliases || []).join(" ")} ${f.protein} ${f.category} ${f.category_label} ${f.enzyme_class} ${f.fold} ${f.cazy} ${(f.pfam || []).join(" ")} ${(f.interpro || []).join(" ")} ${f.function || ""} ${f.pathway_role || ""} ${f.literature_notes || ""} ${(f.serotypes || []).join(" ")} ${rep.uniprot || ""} ${rep.protein_id || ""}`.toLowerCase();
        if (!hay.includes(q)) return false;
      }
      return true;
    });

    const totalInstances = list.reduce((acc, f) => acc + (f.total_count || 0), 0);
    $("#factors-count").textContent = `(${list.length} families · ${totalInstances.toLocaleString()} loci instances)`;

    const shown = list.slice(0, 250);
    host.innerHTML = shown.map((f) => `
      <button class="enzyme-item ${f.id === activeFactorId ? 'on' : ''}" data-fid="${f.id}">
        <div class="ei-top">
          <span class="cat-badge ${f.category || 'other'}">${f.category_label || f.category}</span>
          <span class="sp-badge ${f.species}">${SP_INFO[f.species]?.abbr || f.species}</span>
        </div>
        <div class="ei-name">${f.protein} <span style="font-weight:400;font-size:12px;color:#64748b">(<em>${f.gene}</em>)</span></div>
        <div class="ei-meta" style="display:flex;align-items:center;justify-content:space-between;gap:6px;margin-top:4px">
          <span>${f.serotypes ? f.serotypes.length : 0} serotype${(f.serotypes && f.serotypes.length === 1) ? "" : "s"}</span>
          ${statusBadgeHTML(f)}
        </div>
      </button>`).join("") + (list.length > 250 ? `<div style="padding:8px;font-size:11.5px;color:#64748b;text-align:center">Showing first 250 of ${list.length} — use search or category filter</div>` : "");

    host.querySelectorAll(".enzyme-item").forEach((btn) => {
      btn.addEventListener("click", () => {
        activeFactorId = btn.dataset.fid;
        activeFactorHighlightSt = null;
        renderFactorSelection();
      });
    });
  }

  function renderFactorSelection() {
    $$("#factor-list .enzyme-item").forEach((b) => b.classList.toggle("on", b.dataset.fid === activeFactorId));
    const factors = DATA.all_cps_factors || [];
    const f = factors.find((x) => x.id === activeFactorId) || factors[0];
    const detail = $("#factor-detail");
    if (!f) { detail.innerHTML = `<div class="card"><p>No CPS factors available.</p></div>`; return; }

    const sp = SP_INFO[f.species] || { abbr: f.species.toUpperCase(), name: f.species, color: "#0f4c81" };
    // If opened from a specific serotype locus, prefer that instance for IDs if available
    const hlInst = activeFactorHighlightSt ? (f.instances || []).find((i) => i.serotype === activeFactorHighlightSt) : null;
    const rep = f.representative || {};
    const dispSerotype = hlInst ? hlInst.serotype : (rep.serotype || (f.serotypes && f.serotypes[0]) || "—");
    const dispAcc = (hlInst && hlInst.locus_accession) || rep.locus_accession || "—";
    const dispTag = (hlInst && hlInst.locus_tag) || rep.locus_tag || "—";
    const dispProt = (hlInst && hlInst.protein_id) || rep.protein_id || "";
    const dispUniprot = (hlInst && hlInst.uniprot) || rep.uniprot || "";
    const afdbUniprot = dispUniprot || rep.uniprot || "";
    const afdbUrl = afdbUniprot ? `https://alphafold.ebi.ac.uk/entry/${afdbUniprot}` : (rep.afdb_url || "");
    const bz = f.boltz2_complex || null;

    const firstTfId = (hlInst && hlInst.transferase_id) || (f.transferase_ids && f.transferase_ids[0]) || null;

    const bannerHTML = hlInst ? `
      <div class="locus-banner">
        <span>Showing instance from <strong>${sp.abbr} Serotype ${hlInst.serotype}</strong> (${hlInst.functional ? "Functional" : "Pseudogene"}${hlInst.note ? ` · ${hlInst.note}` : ""})</span>
        <button class="btn" id="btn-fac-clear-hl" type="button" style="padding:3px 8px;font-size:11px">Show Representative</button>
      </div>` : "";

    const fsHTML = (f.foldseek_hits && f.foldseek_hits.length) ? `
      <div class="audit-box" style="margin-top:10px">
        <div style="font-weight:700;font-size:12px;margin-bottom:4px;color:#0f4c81">Foldseek Structural Homologs (PDB100 / AFDB50)</div>
        <ul style="margin:0;padding-left:16px;font-size:11.5px;line-height:1.45;color:#334155">
          ${f.foldseek_hits.map((h) => `<li><strong>${(h.db || "PDB").toUpperCase()}</strong>: <code>${h.target}</code> (prob=${h.prob}, id=${h.seqId}%, E=${h.eval}${h.taxName ? `, <em>${h.taxName}</em>` : ""})</li>`).join("")}
        </ul>
      </div>` : "";

    const litHTML = f.literature_notes ? `
      <div class="audit-box" style="margin-top:10px">
        <strong style="color:#0f4c81">Literature &amp; Structural Notes:</strong> ${f.literature_notes}
      </div>` : "";

    const funcStSet = new Set(f.functional_serotypes || []);
    const pseudoStSet = new Set(f.pseudo_serotypes || []);
    const allSts = f.serotypes || [];
    const chipsHTML = allSts.map((st) => {
      const isPseudoOnly = pseudoStSet.has(st) && !funcStSet.has(st);
      const isHl = activeFactorHighlightSt === st;
      return `<button class="serotype-chip ${isPseudoOnly ? 'pseudo' : ''} ${isHl ? 'highlight' : ''}" data-fac-st="${st}" title="${isPseudoOnly ? 'Pseudogene in serotype ' + st : 'View serotype ' + st + ' locus'}">${st}${isPseudoOnly ? " (ψ)" : ""}</button>`;
    }).join("");

    const instRows = (f.instances || []).slice(0, 120).map((inst) => `
      <tr class="${inst.serotype === activeFactorHighlightSt ? 'is-tf' : ''}">
        <td><button class="link-btn" data-inst-st="${inst.serotype}">${sp.abbr} ${inst.serotype}</button></td>
        <td><span class="status-badge ${inst.functional ? 'functional' : 'pseudogene'}">${inst.functional ? 'Functional' : 'Pseudogene'}</span></td>
        <td style="font-family:var(--font-mono)">${inst.locus_tag || "—"}</td>
        <td style="font-family:var(--font-mono)">${inst.protein_id ? `<a href="https://www.ncbi.nlm.nih.gov/protein/${inst.protein_id}" target="_blank" rel="noopener">${inst.protein_id} &nearr;</a>` : "—"}</td>
        <td style="font-family:var(--font-mono)">${inst.uniprot ? `<a href="https://www.uniprot.org/uniprotkb/${inst.uniprot}" target="_blank" rel="noopener">${inst.uniprot} &nearr;</a>` : "—"}</td>
        <td>${inst.transferase_id ? `<button class="link-btn" data-inst-tf="${inst.transferase_id}">Open Transferase &rarr;</button>` : (inst.note || "—")}</td>
      </tr>`).join("");

    detail.innerHTML = `
      <div class="card">
        ${bannerHTML}
        <div class="detail-head">
          <div class="detail-title">
            <span class="sp-badge ${f.species}" style="font-size:11.5px;padding:3px 8px">${sp.abbr}</span>
            <span class="cat-badge ${f.category || 'other'}" style="font-size:11.5px;padding:3px 8px">${f.category_label || f.category}</span>
            ${statusBadgeHTML(f)}
            <h1>${f.protein} <span style="font-weight:400;color:#475569">(<em>${f.gene}</em> &middot; ${sp.name})</span></h1>
          </div>
          <div class="toolbar">
            ${firstTfId ? `<button class="btn primary" id="btn-fac-to-tf" type="button">Open in Transferase Catalog</button>` : ""}
            ${dispSerotype !== "—" ? `<button class="btn" id="btn-fac-to-locus" type="button">View ${sp.abbr} ${dispSerotype} Locus &rarr;</button>` : ""}
          </div>
        </div>
        <div class="badge-row">
          <span class="badge">${f.enzyme_class || f.category_label}</span>
          ${(f.aliases && f.aliases.length) ? `<span class="badge mono">Aliases: ${f.aliases.join(", ")}</span>` : ""}
          ${f.fold ? `<span class="badge mono">Fold: ${f.fold}</span>` : ""}
          ${f.cazy && f.cazy !== "Non-CAZy" ? `<span class="badge mono">CAZy: ${f.cazy}</span>` : ""}
          ${(f.pfam && f.pfam.length) ? `<span class="badge mono">Pfam: ${f.pfam.slice(0, 3).join(", ")}</span>` : ""}
          ${rep.length_aa ? `<span class="badge mono">${rep.length_aa} aa</span>` : ""}
          ${rep.afdb_plddt ? `<span class="badge mono">AFDB pLDDT ${rep.afdb_plddt}</span>` : ""}
          ${bz ? `<span class="boltz-pill" style="padding:3px 9px;font-size:11.5px">Boltz-2 ipTM ${bz.iptm}</span>` : ""}
        </div>
        <div class="id-grid">
          <div class="id-cell"><span>${hlInst ? "Selected Serotype" : "Representative"}</span><strong>${sp.abbr} ${dispSerotype} (${dispAcc})</strong></div>
          <div class="id-cell"><span>Locus Tag</span><strong>${dispTag}</strong></div>
          <div class="id-cell"><span>NCBI Protein</span>${dispProt ? `<a href="https://www.ncbi.nlm.nih.gov/protein/${dispProt}" target="_blank" rel="noopener">${dispProt} &nearr;</a>` : "<strong>—</strong>"}</div>
          <div class="id-cell"><span>UniProt</span>${dispUniprot ? `<a href="https://www.uniprot.org/uniprotkb/${dispUniprot}" target="_blank" rel="noopener">${dispUniprot} &nearr;</a>` : "<strong>—</strong>"}</div>
          <div class="id-cell"><span>InterPro</span><strong>${(f.interpro || []).slice(0, 3).join(", ") || "—"}</strong></div>
        </div>
      </div>

      <div class="detail-grid-2">
        <div class="card">
          <h2>Biochemical Function &amp; Pathway Role</h2>
          <div class="factor-section-label">Function</div>
          <p class="factor-desc">${f.function || "Capsular polysaccharide biosynthesis factor."}</p>
          <div class="factor-section-label">Pathway Role</div>
          <p class="factor-desc">${f.pathway_role || f.category_label || "—"}</p>
          ${litHTML}
          ${fsHTML}
        </div>

        <div class="card">
          <div class="detail-head" style="margin-bottom:6px">
            <h2 style="margin:0" id="fac-viewer-title">${bz ? `3D Structure — ${bz.label}` : "3D Structure (AlphaFold DB)"}</h2>
            <div style="display:flex;gap:6px;align-items:center">
              ${bz ? `<button class="btn primary" id="btn-fac-mode-boltz" type="button" style="padding:4px 9px;font-size:11.5px">Boltz-2</button><button class="btn" id="btn-fac-mode-afdb" type="button" style="padding:4px 9px;font-size:11.5px">AFDB</button>` : ""}
              ${afdbUrl ? `<a class="btn" href="${afdbUrl}" target="_blank" rel="noopener">AlphaFold DB &nearr;</a>` : ""}
            </div>
          </div>
          <div class="viewer-wrap">
            <div class="viewer-canvas" id="fac-af-viewer"></div>
            <div class="viewer-status" id="fac-af-status">${bz ? `Loading Boltz-2 complex (${bz.label})…` : (afdbUniprot ? `Loading AlphaFold model for ${f.protein} (${afdbUniprot})…` : "No UniProt / AlphaFold DB accession available for this factor.")}</div>
          </div>
          <div class="viewer-controls">
            <label>Surface <input id="fac-af-opac" type="range" min="0" max="100" value="${bz ? 0 : 30}"></label>
            <label><input id="fac-af-cartoon" type="checkbox" checked> Cartoon</label>
            <label><input id="fac-af-spin" type="checkbox"> Spin</label>
            <span id="fac-af-plddt-note" style="margin-left:auto;font-family:var(--font-mono)"></span>
          </div>
          ${bz ? `<div class="boltz-meta" id="fac-boltz-meta"><strong>Chains:</strong> ${Object.entries(bz.chains).map(([k, v]) => `<span class="chain-tag chain-${k}">${k}: ${v}</span>`).join(" ")}<div style="margin-top:4px">${bz.summary}</div></div>` : ""}
        </div>
      </div>

      <div class="card">
        <h2>Serotype Distribution (${allSts.length} Serotype${allSts.length === 1 ? "" : "s"} &middot; ${f.functional_count} Functional, ${f.pseudo_count} Pseudogene)</h2>
        <div class="serotype-chips">${chipsHTML || "<span style='color:#64748b'>None</span>"}</div>
        <div class="instance-wrap">
          <table class="data-table">
            <thead>
              <tr>
                <th>Serotype</th>
                <th>Status</th>
                <th>Locus Tag</th>
                <th>NCBI Protein</th>
                <th>UniProt</th>
                <th>Link / Notes</th>
              </tr>
            </thead>
            <tbody>${instRows}</tbody>
          </table>
        </div>
      </div>`;

    if ($("#btn-fac-clear-hl")) {
      $("#btn-fac-clear-hl").onclick = () => { activeFactorHighlightSt = null; renderFactorSelection(); };
    }
    if ($("#btn-fac-to-tf") && firstTfId) {
      $("#btn-fac-to-tf").onclick = () => openEnzyme(firstTfId);
    }
    if ($("#btn-fac-to-locus") && dispSerotype !== "—") {
      $("#btn-fac-to-locus").onclick = () => openLocus(f.species, dispSerotype);
    }
    detail.querySelectorAll("[data-fac-st]").forEach((b) => {
      b.addEventListener("click", () => openLocus(f.species, b.dataset.facSt));
    });
    detail.querySelectorAll("[data-inst-st]").forEach((b) => {
      b.addEventListener("click", () => openLocus(f.species, b.dataset.instSt));
    });
    detail.querySelectorAll("[data-inst-tf]").forEach((b) => {
      b.addEventListener("click", () => openEnzyme(b.dataset.instTf));
    });

    const facViewerIds = {
      status: "#fac-af-status", host: "#fac-af-viewer", plddt: "#fac-af-plddt-note",
      cartoon: "#fac-af-cartoon", opac: "#fac-af-opac", spin: "#fac-af-spin",
      setViewer: (v) => { factorViewer = v; }
    };

    if (bz) {
      loadBoltz2Into(bz, facViewerIds);
      $("#btn-fac-mode-boltz").onclick = () => {
        $("#btn-fac-mode-boltz").classList.add("primary");
        $("#btn-fac-mode-afdb").classList.remove("primary");
        $("#fac-viewer-title").textContent = `3D Structure — ${bz.label}`;
        $("#fac-boltz-meta").style.display = "block";
        loadBoltz2Into(bz, facViewerIds);
      };
      $("#btn-fac-mode-afdb").onclick = () => {
        $("#btn-fac-mode-afdb").classList.add("primary");
        $("#btn-fac-mode-boltz").classList.remove("primary");
        $("#fac-viewer-title").textContent = "3D Structure (AlphaFold DB)";
        $("#fac-boltz-meta").style.display = "none";
        if (afdbUniprot) loadAlphaFoldInto({ uniprot: afdbUniprot, gene: f.gene, protein: f.protein }, facViewerIds);
      };
    } else if (afdbUniprot) {
      loadAlphaFoldInto({ uniprot: afdbUniprot, gene: f.gene, protein: f.protein }, facViewerIds);
    }
  }

  async function loadBoltz2Into(bz, ids) {
    const status = $(ids.status), host = $(ids.host), plddtNote = $(ids.plddt);
    if (typeof $3Dmol === "undefined") { status.textContent = "3Dmol.js unavailable."; return; }
    status.style.display = "flex";
    status.textContent = `Loading Boltz-2 complex (${bz.label})…`;
    let cifText = null;
    try {
      const res = await fetch(bz.cif_url);
      if (res.ok) cifText = await res.text();
    } catch (_) {}
    if (!cifText) { status.textContent = "Could not load local Boltz-2 mmCIF."; return; }

    plddtNote.textContent = `ipTM ${bz.iptm}${bz.lig_iptm ? ` · lig ${bz.lig_iptm}` : ""} · pLDDT ${(bz.plddt * 100).toFixed(1)}`;
    host.innerHTML = "";
    let viewer;
    try {
      viewer = $3Dmol.createViewer(host, { backgroundColor: "white" });
      ids.setViewer(viewer);
      viewer.addModel(cifText, "cif");
    } catch (_) {
      status.style.display = "grid";
      status.innerHTML = `Interactive 3D viewer requires WebGL.<br><span>Boltz-2 complex (${bz.label}, ipTM ${bz.iptm})</span>`;
      return;
    }
    const applyStyle = () => {
      const showCartoon = $(ids.cartoon).checked;
      const opac = Number($(ids.opac).value) / 100;
      viewer.setStyle({}, {});
      if (showCartoon) {
        viewer.setStyle({ chain: "A", hetflag: false }, { cartoon: { color: "#0f4c81" } });
        viewer.setStyle({ chain: "B", hetflag: false }, { cartoon: { color: "#0d9488" } });
      }
      viewer.setStyle({ hetflag: true, elem: "Mg" }, { sphere: { color: "#22c55e", radius: 1.0 } });
      viewer.setStyle({ hetflag: true, not: { elem: "Mg" } }, { stick: { colorscheme: "orangeCarbon", radius: 0.24 } });
      viewer.removeAllSurfaces();
      if (opac > 0.02) {
        viewer.addSurface($3Dmol.SurfaceType.VDW, { opacity: opac, color: "#93c5fd" }, { chain: "A", hetflag: false });
        viewer.addSurface($3Dmol.SurfaceType.VDW, { opacity: opac, color: "#99f6e4" }, { chain: "B", hetflag: false });
      }
      viewer.render();
    };
    applyStyle();
    viewer.zoomTo();
    viewer.render();
    status.style.display = "none";
    $(ids.cartoon).onchange = applyStyle;
    $(ids.opac).oninput = applyStyle;
    $(ids.spin).onchange = (e) => viewer.spin(e.target.checked ? "y" : false);
  }

  async function loadAlphaFoldInto(obj, ids) {
    const status = $(ids.status), host = $(ids.host), plddtNote = $(ids.plddt);
    if (typeof $3Dmol === "undefined") { status.textContent = "3Dmol.js unavailable."; return; }
    let pdbText = null, plddt = null;
    try {
      const metaRes = await fetch(`https://alphafold.ebi.ac.uk/api/prediction/${obj.uniprot}`);
      if (metaRes.ok) {
        const arr = await metaRes.json();
        if (arr && arr[0] && arr[0].pdbUrl) {
          const pdbRes = await fetch(arr[0].pdbUrl);
          if (pdbRes.ok) { pdbText = await pdbRes.text(); plddt = arr[0].globalMetricValue; }
        }
      }
    } catch (_) {}
    if (!pdbText) {
      status.innerHTML = `No precomputed AFDB entry for ${obj.uniprot}.<br><a href="https://alphafold.ebi.ac.uk/search/text/${obj.gene}%20Streptococcus" target="_blank" rel="noopener">Search ${obj.protein} on AlphaFold DB &nearr;</a>`;
      return;
    }
    if (plddt) plddtNote.textContent = `pLDDT: ${Number(plddt).toFixed(1)}`;
    host.innerHTML = "";
    let viewer;
    try {
      viewer = $3Dmol.createViewer(host, { backgroundColor: "white" });
      ids.setViewer(viewer);
      viewer.addModel(pdbText, "pdb");
    } catch (_) {
      status.style.display = "grid";
      status.innerHTML = `Interactive 3D viewer requires WebGL.<br><a href="https://alphafold.ebi.ac.uk/entry/${obj.uniprot}" target="_blank" rel="noopener">Open ${obj.protein} (${obj.uniprot}) on AlphaFold DB &nearr;</a>`;
      return;
    }
    const plddtColor = (atom) => atom.b >= 90 ? "#0053d6" : atom.b >= 70 ? "#65cbf3" : atom.b >= 50 ? "#ffdb13" : "#ff7d45";
    const applyStyle = () => {
      const showCartoon = $(ids.cartoon).checked;
      const opac = Number($(ids.opac).value) / 100;
      viewer.setStyle({}, showCartoon ? { cartoon: { colorfunc: plddtColor } } : {});
      viewer.removeAllSurfaces();
      if (opac > 0.02) viewer.addSurface($3Dmol.SurfaceType.VDW, { opacity: opac, colorfunc: plddtColor });
      viewer.render();
    };
    applyStyle();
    viewer.zoomTo();
    viewer.render();
    status.style.display = "none";
    $(ids.cartoon).onchange = applyStyle;
    $(ids.opac).oninput = applyStyle;
    $(ids.spin).onchange = (e) => viewer.spin(e.target.checked ? "y" : false);
  }

  /* ================= TAB 4: GENETIC ORGANIZATION (STREPTOCOCCUS LOCI) ================= */
  function initLocusTab() {
    const sel = $("#serotype-select");
    const bySp = { gbs: [], gas: [], spn: [] };
    DATA.serotypes.forEach((s) => { if (bySp[s.species]) bySp[s.species].push(s); });

    const opt = (s) => `<option value="${s.species}::${s.serotype}">${SP_INFO[s.species].abbr} ${s.serotype} (${s.locus_accession || "SeroBAnk"}, ${(s.locus_length_bp / 1000).toFixed(1)} kb)${s.solved ? "" : " [unsolved/mixed]"}</option>`;
    sel.innerHTML =
      `<optgroup label="S. agalactiae GBS (${bySp.gbs.length})">${bySp.gbs.map(opt).join("")}</optgroup>` +
      `<optgroup label="S. pyogenes GAS (${bySp.gas.length})">${bySp.gas.map(opt).join("")}</optgroup>` +
      `<optgroup label="S. pneumoniae (${bySp.spn.length})">${bySp.spn.map(opt).join("")}</optgroup>`;

    sel.value = "spn::2";
    sel.addEventListener("change", () => {
      const [sp, st] = sel.value.split("::");
      const obj = DATA.serotypes.find((x) => x.species === sp && x.serotype === st);
      if (obj) renderLocus(obj);
    });
    renderLocus(DATA.serotypes.find((x) => x.species === "spn" && x.serotype === "2") || DATA.serotypes[0]);
  }

  function renderLocus(st) {
    const sp = SP_INFO[st.species];
    const CAT = {
      flanking:   { label: "Flanking", color: "#cbd5e1", stroke: "#64748b" },
      regulatory: { label: "Regulatory", color: "#93c5fd", stroke: "#1d4ed8" },
      igt:        { label: "Initiating PGT (iGT)", color: "#0f4c81", stroke: "#082f49" },
      gt:         { label: "GTs / Synthase", color: "#059669", stroke: "#064e3b" },
      pt:         { label: "Phosphotransferases", color: "#7c3aed", stroke: "#4c1d95" },
      modifier:   { label: "Modifiers", color: "#ea580c", stroke: "#7c2d12" },
      polymerase: { label: "Polymerase", color: "#a855f7", stroke: "#581c87" },
      flippase:   { label: "Flippase", color: "#ec4899", stroke: "#831843" },
      precursor:  { label: "Precursor Pathways", color: "#f59e0b", stroke: "#78350f" },
      pseudo:     { label: "Pseudogene / MGE", color: "#e2e8f0", stroke: "#94a3b8" },
      other:      { label: "Accessory / Other", color: "#94a3b8", stroke: "#475569" },
    };

    const s8Box = st.s8_prediction ? `<div class="audit-box" style="flex-basis:100%;margin-top:6px"><strong style="color:#0f4c81">Unsolved Serotype Prediction (Tier ${st.s8_prediction.confidence_tier} · ${st.s8_prediction.predicted_residues} components):</strong> Anchor: ${st.s8_prediction.closest_anchor}${st.s8_prediction.anchor_mean_pid_pct ? ` (${st.s8_prediction.anchor_mean_pid_pct}% mean identity)` : ""}.<br><code>${st.s8_prediction.prediction}</code><div style="margin-top:3px;color:#475569">${st.s8_prediction.audit_notes}</div></div>` : "";
    const flagBox = st.audit_flag ? `<div class="audit-box" style="flex-basis:100%;margin-top:6px"><strong style="color:#b45309">Audit Note:</strong> ${st.audit_flag}</div>` : "";

    $("#locus-table-title").textContent = `Gene Inventory — ${sp.name} ${st.serotype} (${st.locus_accession || "SeroBAnk"})`;
    $("#locus-meta").innerHTML = `
      <span><span class="sp-badge ${st.species}">${sp.abbr}</span> <strong>${sp.name} ${st.serotype}</strong></span>
      <span><strong>Accession:</strong> ${st.has_genbank_coords ? `<a href="https://www.ncbi.nlm.nih.gov/nuccore/${st.locus_accession}" target="_blank" rel="noopener">${st.locus_accession} &nearr;</a>` : (st.locus_accession || "SeroBAnk")}</span>
      <span><strong>Length:</strong> ${(st.locus_length_bp / 1000).toFixed(2)} kb</span>
      <span><strong>Repeat unit:</strong> ${st.solved ? `${st.repeat_unit_residues} residues, ${st.intra_repeat_bonds} bonds, Wzy ${st.wzy_bond}` : "Unsolved or mixed-glycoform"}</span>
      ${flagBox}${s8Box}`;

    $("#locus-legend").innerHTML = Object.entries(CAT).map(([, v]) =>
      `<span><span class="locus-swatch" style="background:${v.color};border:1px solid ${v.stroke}"></span>${v.label}</span>`
    ).join("");

    const W = 1260, H = 172, padL = 32, padR = 32;
    const scale = (W - padL - padR) / Math.max(1000, st.locus_length_bp);
    const midY = 86, arrowH = 24;

    let svg = `<line x1="${padL}" y1="${midY}" x2="${W - padR}" y2="${midY}" stroke="#475569" stroke-width="1.4"/>`;
    const kbStep = st.locus_length_bp > 28000 ? 4 : (st.locus_length_bp < 6000 ? 1 : 2);
    for (let kb = 0; kb <= Math.floor(st.locus_length_bp / 1000); kb += kbStep) {
      const tx = padL + kb * 1000 * scale;
      svg += `<line x1="${tx}" y1="138" x2="${tx}" y2="145" stroke="#64748b" stroke-width="1.1"/>`;
      svg += `<text x="${tx}" y="158" text-anchor="middle" font-size="10" font-family="Helvetica, Arial, sans-serif" fill="#475569">${kb} kb</text>`;
    }
    svg += `<line x1="${padL}" y1="142" x2="${W - padR}" y2="142" stroke="#94a3b8" stroke-width="0.9"/>`;

    st.genes.forEach((g, idx) => {
      const x1 = padL + g.start * scale;
      const x2 = padL + g.end * scale;
      const gw = Math.max(7, x2 - x1);
      const head = Math.min(10, gw * 0.45);
      const c = CAT[g.category] || CAT.other;
      const isTf = !!g.transferase_id;
      const isCpsFactor = !isTf && !!g.is_cps && !!g.factor_id;
      const clickable = isTf || isCpsFactor;
      const pts = g.strand === "+"
        ? `${x1},${midY - arrowH/2} ${x1 + gw - head},${midY - arrowH/2} ${x1 + gw},${midY} ${x1 + gw - head},${midY + arrowH/2} ${x1},${midY + arrowH/2}`
        : `${x1 + head},${midY - arrowH/2} ${x1 + gw},${midY - arrowH/2} ${x1 + gw},${midY + arrowH/2} ${x1 + head},${midY + arrowH/2} ${x1},${midY}`;
      const cx = x1 + gw / 2;
      const labelY = idx % 2 === 0 ? (midY - 20) : (midY + 31);
      const stepTag = (g.step_role && gw > 28) ? `<text x="${cx}" y="${midY + 3.5}" text-anchor="middle" font-size="8.5" font-weight="800" fill="#ffffff">${g.step_role}</text>` : "";

      svg += `
        <g class="gene-arrow ${clickable ? 'clickable' : ''}" data-idx="${idx}" ${isTf ? `data-tf="${g.transferase_id}"` : (isCpsFactor ? `data-fid="${g.factor_id}"` : "")}>
          <polygon points="${pts}" fill="${c.color}" stroke="${c.stroke}" stroke-width="${clickable ? 1.5 : 0.9}" ${g.pseudo ? 'stroke-dasharray="3,2"' : ""}/>
          ${stepTag}
          <text x="${cx}" y="${labelY}" text-anchor="middle" font-size="10.2" font-style="italic" font-weight="${clickable ? 700 : 500}" fill="${clickable ? '#0f172a' : '#475569'}">${g.gene}</text>
        </g>`;
    });

    const wrap = $("#locus-svg-wrap");
    wrap.innerHTML = `<svg id="locus-svg" viewBox="0 0 ${W} ${H}" width="100%" style="min-width:920px;display:block" xmlns="http://www.w3.org/2000/svg">${svg}</svg>`;

    const tip = $("#locus-tooltip");
    wrap.querySelectorAll(".gene-arrow").forEach((el) => {
      const g = st.genes[Number(el.dataset.idx)];
      const isTf = !!g.transferase_id;
      const isCpsFactor = !isTf && !!g.is_cps && !!g.factor_id;
      const hint = isTf
        ? "<em>Click to open in Transferase Catalog</em>"
        : (isCpsFactor ? "<em>Click to open in All CPS Factors</em>" : "<span style='color:#94a3b8'>Flanking / non-CPS element</span>");
      el.addEventListener("mouseenter", () => {
        tip.hidden = false;
        tip.innerHTML = `<strong><em>${g.gene}</em> ${g.step_role ? `(${g.step_role})` : ""}${g.pseudo ? " [pseudogene]" : ""}</strong><br>${g.product || g.category}<br>${g.start.toLocaleString()}–${g.end.toLocaleString()} bp (${g.strand})<br>${hint}`;
      });
      el.addEventListener("mousemove", (e) => {
        const rect = $(".locus-card").getBoundingClientRect();
        tip.style.left = `${Math.min(rect.width - 285, e.clientX - rect.left + 12)}px`;
        tip.style.top = `${e.clientY - rect.top - 10}px`;
      });
      el.addEventListener("mouseleave", () => { tip.hidden = true; });
      if (isTf) el.addEventListener("click", () => openEnzyme(g.transferase_id));
      else if (isCpsFactor) el.addEventListener("click", () => openFactor(g.factor_id, st.serotype));
    });

    $("#btn-export-locus").onclick = () => downloadSVG($("#locus-svg"), `${sp.abbr}_${st.serotype}_cps_locus.svg`);

    const tbody = $("#locus-table tbody");
    tbody.innerHTML = st.genes.map((g) => {
      const isTf = !!g.transferase_id;
      const isCpsFactor = !isTf && !!g.is_cps && !!g.factor_id;
      const rowCls = isTf ? "is-tf" : (isCpsFactor ? "is-cps" : "");
      const geneCell = isTf
        ? `<button class="link-btn" data-tf="${g.transferase_id}"><em>${g.gene}</em></button>`
        : (isCpsFactor
          ? `<button class="link-btn factor-link" data-fid="${g.factor_id}"><em>${g.gene}</em></button>`
          : `<em>${g.gene}</em>`);
      const pseudoTag = g.pseudo ? ` <span class="status-badge pseudogene">pseudo</span>` : "";
      return `
      <tr class="${rowCls}">
        <td>${g.step_role ? `<span class="step-badge ${badgeClass(g.step_role)}">${g.step_role}</span>` : "—"}</td>
        <td>${geneCell}${pseudoTag}</td>
        <td style="font-family:var(--font-mono)">${g.locus_tag || "—"}</td>
        <td style="font-family:var(--font-mono)">${g.start.toLocaleString()}–${g.end.toLocaleString()} (${g.strand})</td>
        <td>${g.category}</td>
        <td style="font-family:var(--font-mono)">${g.protein_id || "—"} ${g.uniprot ? `/ ${g.uniprot}` : ""}</td>
        <td>${g.product}</td>
      </tr>`;
    }).join("");
    tbody.querySelectorAll("[data-tf]").forEach((b) => b.addEventListener("click", () => openEnzyme(b.dataset.tf)));
    tbody.querySelectorAll("[data-fid]").forEach((b) => b.addEventListener("click", () => openFactor(b.dataset.fid, st.serotype)));
  }

  function downloadSVG(svgEl, filename) {
    const str = new XMLSerializer().serializeToString(svgEl);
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
