/* Official SNFG (Symbol Nomenclature for Glycans) SVG Renderer */
window.SNFG = (() => {
  const STYLES = {
    "d-Glcp":     { shape: "circle",   fill: "#0072BC", label: "D-Glcp" },
    "β-d-Glcp":   { shape: "circle",   fill: "#0072BC", label: "β-D-Glcp" },
    "α-d-Glcp":   { shape: "circle",   fill: "#0072BC", label: "α-D-Glcp" },
    "d-Galp":     { shape: "circle",   fill: "#FFD400", label: "D-Galp" },
    "β-d-Galp":   { shape: "circle",   fill: "#FFD400", label: "β-D-Galp" },
    "α-d-Galp":   { shape: "circle",   fill: "#FFD400", label: "α-D-Galp" },
    "d-Galf":     { shape: "circle-f", fill: "#FFD400", label: "D-Galf" },
    "β-d-Galf":   { shape: "circle-f", fill: "#FFD400", label: "β-D-Galf" },
    "l-Rhap":     { shape: "triangle", fill: "#00A651", label: "L-Rhap" },
    "β-l-Rhap":   { shape: "triangle", fill: "#00A651", label: "β-L-Rhap" },
    "α-l-Rhap":   { shape: "triangle", fill: "#00A651", label: "α-L-Rhap" },
    "d-GlcpA":    { shape: "diamond-top", fill: "#0072BC", label: "D-GlcpA" },
    "d-GalpA":    { shape: "diamond-top", fill: "#FFD400", label: "D-GalpA" },
    "d-GlcpNAc":  { shape: "square",   fill: "#0072BC", label: "D-GlcpNAc" },
    "d-GalpNAc":  { shape: "square",   fill: "#FFD400", label: "D-GalpNAc" },
    "d-ManpNAc":  { shape: "square",   fill: "#00A651", label: "D-ManpNAc" },
    "l-FucpNAc":  { shape: "triangle", fill: "#ED1C24", label: "L-FucpNAc" },
    "Und-P":      { shape: "undp",     fill: "#e2e8f0", label: "Und-P" },
    "Und-PP":     { shape: "undpp",    fill: "#e2e8f0", label: "Und-PP" },
  };

  function getStyle(sugar) {
    return STYLES[sugar] || { shape: "circle", fill: "#94a3b8", label: sugar };
  }

  function symbolSVG(sugar, cx, cy, r = 10) {
    const st = getStyle(sugar);
    const stroke = "#1e293b";
    if (st.shape === "undp") {
      return `
        <g transform="translate(${cx},${cy})">
          <path d="M ${-r-14} 0 q 3 -4 6 0 t 6 0" fill="none" stroke="#334155" stroke-width="1.6"/>
          <circle cx="0" cy="0" r="${r-1}" fill="#f1f5f9" stroke="${stroke}" stroke-width="1.4"/>
          <text x="0" y="3.5" text-anchor="middle" font-size="10" font-weight="700" fill="#0f172a">P</text>
        </g>`;
    }
    if (st.shape === "undpp") {
      return `
        <g transform="translate(${cx},${cy})">
          <path d="M ${-r-20} 0 q 3 -4 6 0 t 6 0" fill="none" stroke="#334155" stroke-width="1.5"/>
          <circle cx="${-r+3}" cy="0" r="${r-3}" fill="#f1f5f9" stroke="${stroke}" stroke-width="1.2"/>
          <text x="${-r+3}" y="3" text-anchor="middle" font-size="8.5" font-weight="700" fill="#0f172a">P</text>
          <circle cx="${r-3}" cy="0" r="${r-3}" fill="#f1f5f9" stroke="${stroke}" stroke-width="1.2"/>
          <text x="${r-3}" y="3" text-anchor="middle" font-size="8.5" font-weight="700" fill="#0f172a">P</text>
        </g>`;
    }
    if (st.shape === "circle") {
      return `<circle cx="${cx}" cy="${cy}" r="${r}" fill="${st.fill}" stroke="${stroke}" stroke-width="1.4"/>`;
    }
    if (st.shape === "circle-f") {
      return `
        <g>
          <circle cx="${cx}" cy="${cy}" r="${r}" fill="${st.fill}" stroke="${stroke}" stroke-width="1.4"/>
          <text x="${cx}" y="${cy+3.5}" text-anchor="middle" font-size="10" font-weight="800" font-style="italic" fill="#0f172a">f</text>
        </g>`;
    }
    if (st.shape === "square") {
      return `<rect x="${cx-r}" y="${cy-r}" width="${2*r}" height="${2*r}" fill="${st.fill}" stroke="${stroke}" stroke-width="1.4"/>`;
    }
    if (st.shape === "triangle") {
      const h = r * 1.1;
      const pts = `${cx},${cy - h} ${cx - r},${cy + h * 0.85} ${cx + r},${cy + h * 0.85}`;
      return `<polygon points="${pts}" fill="${st.fill}" stroke="${stroke}" stroke-width="1.4"/>`;
    }
    if (st.shape === "diamond-top") {
      // Official SNFG HexA: divided diamond, top half colored, bottom half white
      const d = r * 1.2;
      const topPts = `${cx},${cy - d} ${cx + d},${cy} ${cx - d},${cy}`;
      const botPts = `${cx - d},${cy} ${cx + d},${cy} ${cx},${cy + d}`;
      return `
        <g>
          <polygon points="${topPts}" fill="${st.fill}" stroke="${stroke}" stroke-width="1.3"/>
          <polygon points="${botPts}" fill="#ffffff" stroke="${stroke}" stroke-width="1.3"/>
        </g>`;
    }
    return `<circle cx="${cx}" cy="${cy}" r="${r}" fill="${st.fill}" stroke="${stroke}" stroke-width="1.4"/>`;
  }

  /* Render a compact horizontal SNFG chain (with generous bond-label spacing so labels never touch symbols) */
  function renderChainSVG(chain, x0, y0, r = 8, stepX = 44) {
    let svg = "";
    chain.forEach((item, idx) => {
      const x = x0 + idx * stepX;
      if (idx > 0) {
        const px = x0 + (idx - 1) * stepX;
        const bondColor = item.is_new ? "#dc2626" : "#334155";
        const bondW = item.is_new ? 2.2 : 1.4;
        svg += `<line x1="${px + r + 1}" y1="${y0}" x2="${x - r - 1}" y2="${y0}" stroke="${bondColor}" stroke-width="${bondW}"/>`;
        if (item.bond) {
          svg += `<text x="${(px + x) / 2}" y="${y0 - 9}" text-anchor="middle" font-size="8.5" font-weight="700" fill="${bondColor}">${item.bond}</text>`;
        }
      }
      if (item.is_new) {
        svg += `<circle cx="${x}" cy="${y0}" r="${r + 4.5}" fill="rgba(220,38,38,0.14)" stroke="#dc2626" stroke-width="1.2" stroke-dasharray="2.5,2"/>`;
      }
      svg += symbolSVG(item.sugar, x, y0, r);
      if (item.branch && item.branch.length) {
        item.branch.forEach((b, bIdx) => {
          const bx = x;
          const by = y0 - (bIdx + 1) * 34;
          const pby = y0 - bIdx * 34;
          const bCol = b.is_new ? "#dc2626" : "#334155";
          const bW = b.is_new ? 2.2 : 1.4;
          svg += `<line x1="${bx}" y1="${pby - r - 1}" x2="${bx}" y2="${by + r + 1}" stroke="${bCol}" stroke-width="${bW}"/>`;
          if (b.bond) {
            svg += `<text x="${bx + 19}" y="${(pby + by) / 2 + 3}" text-anchor="middle" font-size="8.5" font-weight="700" fill="${bCol}">${b.bond}</text>`;
          }
          if (b.is_new) {
            svg += `<circle cx="${bx}" cy="${by}" r="${r + 4.5}" fill="rgba(220,38,38,0.14)" stroke="#dc2626" stroke-width="1.2" stroke-dasharray="2.5,2"/>`;
          }
          svg += symbolSVG(b.sugar, bx, by, r);
        });
      }
    });
    return svg;
  }

  /* Render Donor + FULL Acceptor Chain -> FULL Product Chain SNFG diagram for Tab 2 */
  function renderReactionSVG(rxn, donorNuc) {
    const acc = rxn.acceptor_chain || [{ sugar: rxn.acceptor }];
    const prod = rxn.product_chain || [{ sugar: rxn.acceptor }, { sugar: rxn.donor, bond: rxn.linkage, is_new: true }];
    const stepX = 44;
    const r = 8.5;
    const maxBranch = Math.max(
      ...acc.map((s) => (s.branch ? s.branch.length : 0)),
      ...prod.map((s) => (s.branch ? s.branch.length : 0)),
      0
    );
    const baseY = 38 + maxBranch * 34;
    const h = baseY + 38;

    const donorX = 40;
    const plusX = 94;
    const accX0 = 136;
    const accEndX = accX0 + Math.max(0, acc.length - 1) * stepX + 20;
    const arrowX1 = accEndX + 18;
    const arrowX2 = arrowX1 + 70;
    const prodX0 = arrowX2 + 38;
    const prodEndX = prodX0 + Math.max(0, prod.length - 1) * stepX + 42;
    const w = Math.max(580, prodEndX + 24);

    return `
      <svg viewBox="0 0 ${w} ${h}" width="100%" style="max-width:${w}px;display:block" xmlns="http://www.w3.org/2000/svg">
        <g>
          ${symbolSVG(rxn.donor, donorX, baseY, r + 1)}
          <text x="${donorX}" y="${baseY + 25}" text-anchor="middle" font-size="10" font-weight="700" fill="#334155">${donorNuc || rxn.donor}</text>

          <text x="${plusX}" y="${baseY + 5}" text-anchor="middle" font-size="16" font-weight="700" fill="#64748b">+</text>

          ${renderChainSVG(acc, accX0, baseY, r, stepX)}
          <text x="${(accX0 + accEndX - 20) / 2}" y="${baseY + 25}" text-anchor="middle" font-size="10" font-weight="600" fill="#475569">Full Acceptor</text>

          <line x1="${arrowX1}" y1="${baseY}" x2="${arrowX2 - 8}" y2="${baseY}" stroke="#0f4c81" stroke-width="2"/>
          <polygon points="${arrowX2 - 8},${baseY - 4.5} ${arrowX2},${baseY} ${arrowX2 - 8},${baseY + 4.5}" fill="#0f4c81"/>
          <text x="${(arrowX1 + arrowX2) / 2}" y="${baseY - 10}" text-anchor="middle" font-size="10.5" font-weight="800" fill="#0f4c81">${rxn.linkage}</text>

          ${renderChainSVG(prod, prodX0, baseY, r, stepX)}
          <text x="${(prodX0 + prodEndX - 42) / 2}" y="${baseY + 25}" text-anchor="middle" font-size="10" font-weight="700" fill="#0f4c81">Product (new brick highlighted)</text>
        </g>
      </svg>`;
  }

  function renderMiniLegend() {
    const items = [
      ["d-Glcp", "D-Glc"],
      ["l-Rhap", "L-Rha"],
      ["d-GlcpA", "D-GlcA"],
      ["d-Galf", "D-Galf"],
      ["d-Galp", "D-Gal"],
      ["d-ManpNAc", "D-ManNAc"],
    ];
    return items.map(([k, lbl]) => `
      <span class="leg-item">
        <svg width="18" height="18" viewBox="0 0 24 24">${symbolSVG(k, 12, 12, 8)}</svg>
        ${lbl}
      </span>`).join("");
  }

  return { symbolSVG, renderChainSVG, renderReactionSVG, renderMiniLegend };
})();
