/* Official SNFG (Symbol Nomenclature for Glycans) SVG Renderer — Full 23 Pneumococcal Constituents */
window.SNFG = (() => {
  function classify(raw) {
    const s = (raw || "").replace(/^[αβab]-/i, "").trim().toLowerCase();
    if (s === "und-p") return { shape: "undp", fill: "#e2e8f0" };
    if (s === "und-pp") return { shape: "undpp", fill: "#e2e8f0" };
    if (s.includes("neup5ac") || s.includes("neu5ac") || s.includes("neupnac")) return { shape: "diamond-solid", fill: "#A54399" };
    if (s.includes("glcpn") || s === "d-glcpnac") return { shape: "square", fill: "#0072BC" };
    if (s.includes("galpn") || s === "d-galpnac") return { shape: "square", fill: "#FFD400" };
    if (s.includes("manpnaca")) return { shape: "diamond-top", fill: "#00A651", tag: "N" };
    if (s.includes("manpnac")) return { shape: "square", fill: "#00A651" };
    if (s.includes("glcpa")) return { shape: "diamond-top", fill: "#0072BC" };
    if (s.includes("galpa")) return { shape: "diamond-top", fill: "#FFD400" };
    if (s.includes("galf")) return { shape: "circle-tag", fill: "#FFD400", tag: "f" };
    if (s.includes("ribf")) return { shape: "star", fill: "#F47920", tag: "f" };
    if (s.includes("glcp")) return { shape: "circle", fill: "#0072BC" };
    if (s.includes("galp")) return { shape: "circle", fill: "#FFD400" };
    if (s.includes("rhap")) return { shape: "triangle", fill: "#00A651" };
    if (s.includes("fucpn4n") || s.includes("aat")) return { shape: "triangle-div", fill: "#8C6239", tag: "A" };
    if (s.includes("fucpnac")) return { shape: "triangle", fill: "#ED1C24" };
    if (s.includes("pnepnac")) return { shape: "triangle", fill: "#F47920" };
    if (s.includes("sugp") || s.includes("quin")) return { shape: "triangle", fill: "#0072BC" };
    if (s.includes("rib-ol") || s.includes("ribitol")) return { shape: "star", fill: "#EC008C" };
    if (s.includes("ara-ol") || s.includes("arabinitol")) return { shape: "star", fill: "#00A651" };
    if (s.includes("man-ol") || s.includes("mannitol")) return { shape: "hexagon", fill: "#00A651", tag: "M" };
    if (s === "gro" || s.includes("glycerol")) return { shape: "pentagon", fill: "#ffffff", tag: "G" };
    if (s === "cho" || s.includes("choline")) return { shape: "pentagon", fill: "#1e293b", tag: "C", dark: true };
    if (s.includes("pyruv")) return { shape: "pentagon", fill: "#64748b", tag: "P", dark: true };
    if (s.includes("ser")) return { shape: "pill", fill: "#0ea5e9", tag: "Ser", dark: true };
    return { shape: "circle-tag", fill: "#94a3b8", tag: "?" };
  }

  function starPts(cx, cy, r) {
    const pts = [];
    for (let i = 0; i < 10; i++) {
      const ang = (Math.PI / 5) * i - Math.PI / 2;
      const rad = i % 2 === 0 ? r * 1.15 : r * 0.52;
      pts.push(`${(cx + Math.cos(ang) * rad).toFixed(1)},${(cy + Math.sin(ang) * rad).toFixed(1)}`);
    }
    return pts.join(" ");
  }

  function polyPts(cx, cy, r, sides) {
    const pts = [];
    for (let i = 0; i < sides; i++) {
      const ang = (2 * Math.PI / sides) * i - Math.PI / 2;
      pts.push(`${(cx + Math.cos(ang) * r * 1.08).toFixed(1)},${(cy + Math.sin(ang) * r * 1.08).toFixed(1)}`);
    }
    return pts.join(" ");
  }

  function symbolSVG(sugar, cx, cy, r = 9) {
    const st = classify(sugar);
    const stroke = "#1e293b";
    if (st.shape === "undp") {
      return `<g transform="translate(${cx},${cy})"><path d="M ${-r-13} 0 q 3 -4 6 0 t 6 0" fill="none" stroke="#334155" stroke-width="1.5"/><circle cx="0" cy="0" r="${r-1}" fill="#f1f5f9" stroke="${stroke}" stroke-width="1.3"/><text x="0" y="3.2" text-anchor="middle" font-size="9" font-weight="700" fill="#0f172a">P</text></g>`;
    }
    if (st.shape === "undpp") {
      return `<g transform="translate(${cx},${cy})"><path d="M ${-r-18} 0 q 3 -4 6 0 t 6 0" fill="none" stroke="#334155" stroke-width="1.4"/><circle cx="${-r+3}" cy="0" r="${r-2.5}" fill="#f1f5f9" stroke="${stroke}" stroke-width="1.1"/><text x="${-r+3}" y="2.8" text-anchor="middle" font-size="8" font-weight="700" fill="#0f172a">P</text><circle cx="${r-3}" cy="0" r="${r-2.5}" fill="#f1f5f9" stroke="${stroke}" stroke-width="1.1"/><text x="${r-3}" y="2.8" text-anchor="middle" font-size="8" font-weight="700" fill="#0f172a">P</text></g>`;
    }
    if (st.shape === "circle") return `<circle cx="${cx}" cy="${cy}" r="${r}" fill="${st.fill}" stroke="${stroke}" stroke-width="1.3"/>`;
    if (st.shape === "circle-tag") {
      return `<g><circle cx="${cx}" cy="${cy}" r="${r}" fill="${st.fill}" stroke="${stroke}" stroke-width="1.3"/><text x="${cx}" y="${cy+3.2}" text-anchor="middle" font-size="9.5" font-weight="800" font-style="italic" fill="#0f172a">${st.tag}</text></g>`;
    }
    if (st.shape === "square") return `<rect x="${cx-r}" y="${cy-r}" width="${2*r}" height="${2*r}" fill="${st.fill}" stroke="${stroke}" stroke-width="1.3"/>`;
    if (st.shape === "triangle" || st.shape === "triangle-div") {
      const h = r * 1.08;
      const pts = `${cx},${cy - h} ${cx - r},${cy + h * 0.82} ${cx + r},${cy + h * 0.82}`;
      const extra = st.tag ? `<text x="${cx}" y="${cy+5}" text-anchor="middle" font-size="8" font-weight="800" fill="#fff">${st.tag}</text>` : "";
      return `<g><polygon points="${pts}" fill="${st.fill}" stroke="${stroke}" stroke-width="1.3"/>${extra}</g>`;
    }
    if (st.shape === "diamond-solid") {
      // Official SNFG Neu5Ac (Sialic acid): solid purple diamond
      const d = r * 1.18;
      const pts = `${cx},${cy - d} ${cx + d},${cy} ${cx},${cy + d} ${cx - d},${cy}`;
      return `<polygon points="${pts}" fill="${st.fill}" stroke="${stroke}" stroke-width="1.2"/>`;
    }
    if (st.shape === "diamond-top") {
      const d = r * 1.15;
      const topPts = `${cx},${cy - d} ${cx + d},${cy} ${cx - d},${cy}`;
      const botPts = `${cx - d},${cy} ${cx + d},${cy} ${cx},${cy + d}`;
      return `<g><polygon points="${topPts}" fill="${st.fill}" stroke="${stroke}" stroke-width="1.2"/><polygon points="${botPts}" fill="#ffffff" stroke="${stroke}" stroke-width="1.2"/></g>`;
    }
    if (st.shape === "star") {
      const tag = st.tag ? `<text x="${cx}" y="${cy+3}" text-anchor="middle" font-size="8" font-weight="800" fill="#0f172a">${st.tag}</text>` : "";
      return `<g><polygon points="${starPts(cx, cy, r)}" fill="${st.fill}" stroke="${stroke}" stroke-width="1.1"/>${tag}</g>`;
    }
    if (st.shape === "pentagon" || st.shape === "hexagon") {
      const sides = st.shape === "pentagon" ? 5 : 6;
      return `<g><polygon points="${polyPts(cx, cy, r, sides)}" fill="${st.fill}" stroke="${stroke}" stroke-width="1.2"/><text x="${cx}" y="${cy+3.2}" text-anchor="middle" font-size="8.5" font-weight="800" fill="${st.dark ? '#fff' : '#0f172a'}">${st.tag || ''}</text></g>`;
    }
    if (st.shape === "pill") {
      return `<g><rect x="${cx-r-3}" y="${cy-r+1}" width="${2*r+6}" height="${2*r-2}" rx="5" fill="${st.fill}" stroke="${stroke}" stroke-width="1.2"/><text x="${cx}" y="${cy+3}" text-anchor="middle" font-size="8" font-weight="800" fill="#fff">${st.tag}</text></g>`;
    }
    return `<circle cx="${cx}" cy="${cy}" r="${r}" fill="${st.fill}" stroke="${stroke}" stroke-width="1.3"/>`;
  }

  function renderChainSVG(chain, x0, y0, r = 9, stepX = 46) {
    let svg = "";
    chain.forEach((item, idx) => {
      const x = x0 + idx * stepX;
      if (idx > 0) {
        const px = x0 + (idx - 1) * stepX;
        const bondColor = item.is_new ? "#dc2626" : "#334155";
        const bondW = item.is_new ? 2.2 : 1.5;
        svg += `<line x1="${px + r + 1.5}" y1="${y0}" x2="${x - r - 1.5}" y2="${y0}" stroke="${bondColor}" stroke-width="${bondW}"/>`;
        if (item.bond) {
          svg += `<text x="${(px + x) / 2}" y="${y0 - 11}" text-anchor="middle" font-size="9.5" font-weight="700" fill="${bondColor}">${item.bond}</text>`;
        }
      }
      if (item.is_new) {
        svg += `<circle cx="${x}" cy="${y0}" r="${r + 4.5}" fill="rgba(220,38,38,0.14)" stroke="#dc2626" stroke-width="1.2" stroke-dasharray="2.5,2"/>`;
      }
      svg += symbolSVG(item.sugar, x, y0, r);
      if (item.branch && item.branch.length) {
        item.branch.forEach((b, bIdx) => {
          const bx = x;
          const by = y0 - (bIdx + 1) * 38;
          const pby = y0 - bIdx * 38;
          const bCol = b.is_new ? "#dc2626" : "#334155";
          const bW = b.is_new ? 2.2 : 1.5;
          svg += `<line x1="${bx}" y1="${pby - r - 1.5}" x2="${bx}" y2="${by + r + 1.5}" stroke="${bCol}" stroke-width="${bW}"/>`;
          if (b.bond) {
            svg += `<text x="${bx + 6}" y="${(pby + by) / 2 + 2}" text-anchor="start" font-size="9.5" font-weight="700" fill="${bCol}">${b.bond}</text>`;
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

  function renderReactionSVG(rxn) {
    const acc = rxn.acceptor_chain || [{ sugar: rxn.acceptor }];
    const prod = rxn.product_chain || [{ sugar: rxn.acceptor }, { sugar: rxn.donor, bond: rxn.linkage, is_new: true }];
    const stepX = 42;
    const r = 8;
    const maxBranch = Math.max(
      ...acc.map((s) => (s.branch ? s.branch.length : 0)),
      ...prod.map((s) => (s.branch ? s.branch.length : 0)),
      0
    );
    const baseY = 36 + maxBranch * 38;
    const h = baseY + 34;

    const donorX = 36;
    const plusX = 82;
    const accX0 = 122;
    const accEndX = accX0 + Math.max(0, acc.length - 1) * stepX + 18;
    const arrowX1 = accEndX + 14;
    const arrowX2 = arrowX1 + 66;
    const prodX0 = arrowX2 + 36;
    const prodEndX = prodX0 + Math.max(0, prod.length - 1) * stepX + 44;
    const w = Math.max(540, prodEndX + 24);

    return `
      <svg viewBox="0 0 ${w} ${h}" width="100%" style="max-width:${w}px;display:block" xmlns="http://www.w3.org/2000/svg">
        <g>
          ${symbolSVG(rxn.donor, donorX, baseY, r + 1)}
          <text x="${donorX}" y="${baseY + 23}" text-anchor="middle" font-size="9.5" font-weight="700" fill="#334155">${rxn.donor}</text>

          <text x="${plusX}" y="${baseY + 5}" text-anchor="middle" font-size="15" font-weight="700" fill="#64748b">+</text>

          ${renderChainSVG(acc, accX0, baseY, r, stepX)}
          <text x="${(accX0 + accEndX - 18) / 2}" y="${baseY + 23}" text-anchor="middle" font-size="9.5" font-weight="600" fill="#475569">Full Acceptor</text>

          <line x1="${arrowX1}" y1="${baseY}" x2="${arrowX2 - 8}" y2="${baseY}" stroke="#0f4c81" stroke-width="2"/>
          <polygon points="${arrowX2 - 8},${baseY - 4.5} ${arrowX2},${baseY} ${arrowX2 - 8},${baseY + 4.5}" fill="#0f4c81"/>
          <text x="${(arrowX1 + arrowX2) / 2}" y="${baseY - 10}" text-anchor="middle" font-size="10" font-weight="800" fill="#0f4c81">${rxn.linkage}</text>

          ${renderChainSVG(prod, prodX0, baseY, r, stepX)}
          <text x="${(prodX0 + prodEndX - 38) / 2}" y="${baseY + 23}" text-anchor="middle" font-size="9.5" font-weight="700" fill="#0f4c81">Product (new brick highlighted)</text>
        </g>
      </svg>`;
  }

  function renderMiniLegend() {
    const items = [
      ["d-Glcp", "Glc"], ["d-Galp", "Gal"], ["d-Galf", "Galf"], ["l-Rhap", "Rha"],
      ["d-GlcpNAc", "GlcNAc"], ["d-ManpNAc", "ManNAc"], ["d-GlcpA", "GlcA"],
      ["d-Neup5Ac", "Neu5Ac"], ["d-Rib-ol", "Rib-ol"], ["Gro", "Gro"], ["Cho", "Cho"]
    ];
    return items.map(([k, lbl]) => `
      <span class="leg-item">
        <svg width="16" height="16" viewBox="0 0 24 24">${symbolSVG(k, 12, 12, 7.5)}</svg>
        ${lbl}
      </span>`).join("");
  }

  return { symbolSVG, renderChainSVG, renderReactionSVG, renderMiniLegend };
})();
