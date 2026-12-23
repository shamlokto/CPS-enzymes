#!/usr/bin/env python3
"""
Multi-species Streptococcus CPS-enzymes compiler (Wave 1: S. pneumoniae + S. agalactiae GBS + S. pyogenes GAS).
Writes modular per-species JSONs (data/spn.json, data/gbs.json, data/gas.json)
and compiles the unified cross-species data/cps_data.json with merged Und-P Lego tree.
"""
import csv, json, os, re, zipfile
import xml.etree.ElementTree as ET
from collections import defaultdict, Counter

NEON_DIR = "/Users/shamlokto/Library/CloudStorage/Dropbox-NUS/Lok To Sham/__writing/2027_GT"
NEON_V3_XLSX = "/Users/shamlokto/.gemini/antigravity/scratch/Neon_v3_audit/workbooks/CPS_Supplemental_Tables_Neon_v3.xlsx"
STEP_AB_DIR = "/Users/shamlokto/.gemini/antigravity/scratch/Neon_v3_audit/step_ab_structures"
SPN_FT_DIR = "/Users/shamlokto/.gemini/antigravity/scratch/CPS-enzymes/scripts/cache_ft"
STREP_FT_DIR = "/Users/shamlokto/.gemini/antigravity/scratch/CPS-enzymes/scripts/cache_ft_strep"
DATA_DIR = "/Users/shamlokto/.gemini/antigravity/scratch/CPS-enzymes/data"
OUT_JSON = os.path.join(DATA_DIR, "cps_data.json")

SPECIES_META = {
    "spn": {"code": "spn", "name": "Streptococcus pneumoniae", "short": "S. pneumoniae", "abbr": "SPN", "color": "#0f4c81"},
    "gbs": {"code": "gbs", "name": "Streptococcus agalactiae (GBS)", "short": "S. agalactiae", "abbr": "GBS", "color": "#0d9488"},
    "gas": {"code": "gas", "name": "Streptococcus pyogenes (GAS)", "short": "S. pyogenes", "abbr": "GAS", "color": "#be123c"},
}


def read_xlsx(path):
    with zipfile.ZipFile(path) as z:
        ss = []
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            for si in root.findall("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}si"):
                ss.append("".join(t.text for t in si.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t") if t.text))
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        rel_map = {r.attrib["Id"]: r.attrib["Target"] for r in rels}
        sheets = {}
        ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
        rns = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
        for sh in wb.findall(f".//{ns}sheet"):
            target = rel_map[sh.attrib[f"{rns}id"]].lstrip("/")
            if not target.startswith("xl/"):
                target = "xl/" + target
            sroot = ET.fromstring(z.read(target))
            rows = []
            for row in sroot.findall(f".//{ns}row"):
                rvals = []
                for c in row.findall(f"{ns}c"):
                    ref = c.attrib.get("r", "")
                    col_idx = 0
                    for ch in "".join(ch for ch in ref if ch.isalpha()):
                        col_idx = col_idx * 26 + (ord(ch.upper()) - ord("A") + 1)
                    col_idx -= 1
                    while len(rvals) < col_idx:
                        rvals.append("")
                    t = c.attrib.get("t", "")
                    v = c.find(f"{ns}v")
                    if v is None or v.text is None:
                        is_el = c.find(f"{ns}is")
                        val = "".join(x.text for x in is_el.iter(f"{ns}t") if x.text) if is_el is not None else ""
                    elif t == "s":
                        val = ss[int(v.text)]
                    else:
                        val = v.text
                    rvals.append(val)
                rows.append(rvals)
            sheets[sh.attrib["name"]] = rows
        return sheets


def to_dicts(rows):
    h = rows[0]
    return [{h[i]: (r[i] if i < len(r) else "") for i in range(len(h))} for r in rows[1:]]


def sort_serotype_key(st):
    roman = {"Ia": (1, "a"), "Ib": (1, "b"), "II": (2, ""), "III": (3, ""), "IV": (4, ""),
             "V": (5, ""), "VI": (6, ""), "VII": (7, ""), "VIII": (8, ""), "IX": (9, ""), "HA": (1, "")}
    if st in roman:
        return roman[st]
    m = re.match(r"^(\d+)(.*)$", str(st))
    return (int(m.group(1)), m.group(2)) if m else (999, str(st))


def norm_sugar(s):
    s = re.sub(r"\s*\(.*?\)", "", s).strip()
    for pref in ("α-", "β-", "a-", "b-"):
        if s.startswith(pref):
            return s[len(pref):].lower()
    return s.lower()


def clean_sugar_display(s):
    return re.sub(r"\s*\(PG-linked\)", "", s).strip()


def to_alpha_pgt_sugar(s):
    """Initiating PGTs strictly retain the α-anomer from α-NDP-sugar donors on Und-PP (Imperiali).
    Mature polymer β-anomers are formed later by inverting Type-B Wzy polymerases (Ganaie et al., 2025).
    """
    s = clean_sugar_display(s)
    if s.startswith("β-"):
        return "α-" + s[2:]
    if s.startswith("b-"):
        return "α-" + s[2:]
    if not s.startswith("α-"):
        return "α-" + s
    return s


PGT_ANOMER_NOTE = (
    "Initiating PGTs attack phosphorus without cleaving C1–O1, so the Und-PP-sugar intermediate strictly retains "
    "the α-anomer from the UDP-α-D-sugar donor (Imperiali). Any β-linkage at this reducing-end sugar in mature "
    "CPS NMR structures is generated later by an inverting Type-B Wzy polymerase (Ganaie et al., 2025)."
)


def parse_ft(ft_path):
    lines = open(ft_path).read().splitlines()
    genes, cur, gene_names, cur_g, max_coord = [], None, {}, None, 0
    for line in lines[1:]:
        if not line.startswith("\t"):
            parts = line.split("\t")
            if len(parts) >= 3:
                try:
                    s = int(re.sub(r"[<>]", "", parts[0]))
                    e = int(re.sub(r"[<>]", "", parts[1]))
                    max_coord = max(max_coord, s, e)
                except ValueError:
                    continue
                cur_g = (min(s, e), max(s, e)) if parts[2] == "gene" else None
        elif cur_g is not None:
            parts = line.strip().split("\t")
            if parts[0] == "gene": gene_names[cur_g] = parts[1]
            elif parts[0] == "locus_tag": gene_names[(cur_g, "lt")] = parts[1]

    for line in lines[1:]:
        if not line.startswith("\t"):
            parts = line.split("\t")
            if len(parts) >= 3 and parts[2] == "CDS":
                try:
                    s = int(re.sub(r"[<>]", "", parts[0]))
                    e = int(re.sub(r"[<>]", "", parts[1]))
                except ValueError:
                    cur = None; continue
                cur = {"start": min(s, e), "end": max(s, e), "strand": "+" if s < e else "-", "pseudo": False,
                       "interpro": [], "uniprot": "", "protein_id": "", "product": "", "gene": "", "locus_tag": ""}
                genes.append(cur)
            else:
                cur = None
        elif cur is not None:
            parts = line.strip().split("\t")
            k, v = parts[0], (parts[1] if len(parts) > 1 else "")
            if k == "gene": cur["gene"] = v
            elif k == "locus_tag": cur["locus_tag"] = v
            elif k == "product": cur["product"] = v
            elif k == "protein_id": cur["protein_id"] = re.sub(r"^(emb|gb|dbj|ref)\|", "", v).rstrip("|")
            elif k == "pseudo": cur["pseudo"] = True
            elif k == "db_xref":
                if v.startswith("UniProtKB"): cur["uniprot"] = v.split(":")[1]
                elif v.startswith("InterPro:"): cur["interpro"].append(v.split(":")[1])

    for g in genes:
        key = (g["start"], g["end"])
        if not g["gene"] and key in gene_names: g["gene"] = gene_names[key]
        if not g["locus_tag"] and (key, "lt") in gene_names: g["locus_tag"] = gene_names[(key, "lt")]
        if not g["gene"]: g["gene"] = "tnp" if "transposase" in g["product"].lower() else "orf"
    return genes, max_coord


def tree_to_snfg_chain(nodes, highlight_node_id=None):
    children = defaultdict(list)
    for n in nodes:
        if n["parent"] is not None:
            children[n["parent"]].append(n["id"])
    memo = {}
    def height(nid):
        if nid in memo: return memo[nid]
        ch = children[nid]
        memo[nid] = 1 if not ch else 1 + max(height(c) for c in ch)
        return memo[nid]

    backbone_ids, cur = [], 0
    while True:
        backbone_ids.append(cur)
        ch = children[cur]
        if not ch: break
        ch_sorted = sorted(ch, key=lambda c: (height(c), 1 if nodes[c]["bond"]["bond_type"] == "glycosidic" else 0), reverse=True)
        cur = ch_sorted[0]

    backbone_set = set(backbone_ids)
    chain = [{"sugar": "Und-PP"}]
    for bid in backbone_ids:
        n = nodes[bid]
        item = {"sugar": clean_sugar_display(n["sugar"])}
        if n["bond"]: item["bond"] = n["bond"]["linkage"]
        if bid == highlight_node_id: item["is_new"] = True
        side_kids = [c for c in children[bid] if c not in backbone_set]
        if side_kids:
            branch_list = []
            def walk_branch(cid):
                cn = nodes[cid]
                bitem = {"sugar": clean_sugar_display(cn["sugar"]), "bond": cn["bond"]["linkage"]}
                if cid == highlight_node_id: bitem["is_new"] = True
                branch_list.append(bitem)
                for gc in children[cid]: walk_branch(gc)
            for sk in side_kids: walk_branch(sk)
            item["branch"] = branch_list
        chain.append(item)
    return chain


def build_spanning_events(init_sugar, bonds):
    """Exact-anomer-first spanning tree reconstruction (verified 91/91 on SPN, 10/10 on GBS, 1/1 on GAS)."""
    nodes = [{"id": 0, "sugar": init_sugar, "base": norm_sugar(init_sugar), "parent": None, "bond": None}]
    remaining = list(bonds)
    ordered_events = []
    changed, last_enz = True, ""

    while remaining and changed:
        changed = False
        def prio(b):
            bt = b["bond_type"]
            t_rank = 0 if bt == "glycosidic" else (1 if bt == "phosphodiester" else 2)
            same_enz = 0 if (last_enz and b["assigned_enzymes"].strip().lower() == last_enz) else 1
            return (t_rank, same_enz)

        remaining.sort(key=prio)
        picked = None
        for exact_only in (True, False):
            for b in remaining:
                acc_full = b["acceptor"].strip().lower()
                acc_base = norm_sugar(acc_full)
                match = None
                for n in reversed(nodes):
                    if n["sugar"].lower() == acc_full:
                        match = n; break
                if match is None and not exact_only:
                    for n in reversed(nodes):
                        if n["base"] == acc_base:
                            match = n; break
                if match is not None:
                    picked = (b, match)
                    break
            if picked is not None:
                break

        if picked is not None:
            b, match = picked
            acc_chain = tree_to_snfg_chain(nodes)
            lnk = b["linkage"].strip()
            anomer = "α-" if lnk.startswith("α") else ("β-" if lnk.startswith("β") else "")
            donor_raw = b["donor"].strip()
            donor_full = (anomer + donor_raw) if (anomer and not donor_raw.startswith(("α-", "β-"))) else donor_raw
            new_id = len(nodes)
            nodes.append({"id": new_id, "sugar": donor_full, "base": norm_sugar(donor_raw), "parent": match["id"], "bond": b})
            prod_chain = tree_to_snfg_chain(nodes, highlight_node_id=new_id)
            ordered_events.append({
                "bond": b, "new_node_id": new_id, "acceptor_chain": acc_chain, "product_chain": prod_chain
            })
            last_enz = b["assigned_enzymes"].strip().lower()
            remaining.remove(b)
            changed = True

    assert not remaining, f"Unconnected bonds remaining: {remaining}"

    gt_num, pt_num = 0, 0
    for ev in ordered_events:
        bt = ev["bond"]["bond_type"]
        if bt == "glycosidic":
            gt_num += 1
            ev["step_label"] = f"{gt_num}GT"
        elif bt == "phosphodiester":
            pt_num += 1
            ev["step_label"] = f"{pt_num}PT" if pt_num > 1 else "PT"
        elif "pyruvate" in bt:
            ev["step_label"] = "Pyr"
        elif "serine" in bt or "amide" in bt:
            ev["step_label"] = "Ser"
        else:
            ev["step_label"] = "Mod"
    return ordered_events, nodes


# ==================== 1. CURATED GBS (S. agalactiae, 10 SEROTYPES) ====================
def build_gbs_species():
    # Authoritative CAZy/fold & UniProt annotations for GBS cps transferases (Cieslewicz 2005, Chaffin 2005, Berti 2014)
    gbs_gt_meta = {
        "cpse": ("Initiating PGT (iGT)", "WbaP-like polytopic PGT (PF02397)", "Non-CAZy (PGT)", "Q04664"),
        "cpsg": ("Glycosyltransferase (GT)", "GT-A", "GT2", "Q9F793"),
        "cpsi": ("Glycosyltransferase (GT)", "GT-A", "GT2", "Q9F791"),
        "cpsj": ("Glycosyltransferase (GT)", "GT-A", "GT2", "Q9F790"),
        "cpsk": ("Sialyltransferase (GT)", "GT-B", "GT52", "Q9F789"),
        "cpsm": ("Glycosyltransferase (GT)", "GT-B", "GT4", "Q8E0H6"),
        "cpsn": ("Glycosyltransferase (GT)", "GT-A", "GT2", "Q8E0H5"),
        "cpso": ("Glycosyltransferase (GT)", "GT-A", "GT2", "Q8E0H4"),
        "cpsp": ("Glycosyltransferase (GT)", "GT-B", "GT4", "Q6W9N5"),
        "cpsq": ("Glycosyltransferase (GT)", "GT-A", "GT2", "Q6W9N4"),
        "cpsr": ("Glycosyltransferase (GT)", "GT-B", "GT4", "Q6W9L9"),
    }

    # All 10 GBS serotypes: verified primary NMR structures & Cieslewicz 2005 / Berti 2014 / Kapatai 2017 accessions
    gbs_specs = [
        ("Ia", "LT671983", "6341358; 15845517", "β1-4", 5, [
            ("d-Galp", "β1-4", "β-d-Glcp", "cpsG", "experimentally confirmed"),
            ("d-GlcpNAc", "β1-3", "β-d-Galp", "cpsI", "experimentally confirmed"),
            ("d-Galp", "β1-4", "β-d-GlcpNAc", "cpsJ", "experimentally confirmed"),
            ("d-Neup5Ac", "α2-3", "β-d-Galp", "cpsK", "experimentally confirmed"),
        ]),
        ("Ib", "LT671984", "6341358; 15845517", "β1-4", 5, [
            ("d-Galp", "β1-4", "β-d-Glcp", "cpsG", "experimentally confirmed"),
            ("d-GlcpNAc", "β1-3", "β-d-Galp", "cpsI", "experimentally confirmed"),
            ("d-Galp", "β1-3", "β-d-GlcpNAc", "cpsJ", "experimentally confirmed"),
            ("d-Neup5Ac", "α2-3", "β-d-Galp", "cpsK", "experimentally confirmed"),
        ]),
        ("II", "LT671985", "6349741; 15845517", "β1-4", 7, [
            ("d-Galp", "β1-4", "β-d-Glcp", "cpsG", "tentatively assigned"),
            ("d-GlcpNAc", "β1-3", "β-d-Galp", "cpsI", "tentatively assigned"),
            ("d-Galp", "β1-3", "β-d-GlcpNAc", "cpsJ", "tentatively assigned"),
            ("d-Glcp", "β1-2", "β-d-Galp", "cpsP", "tentatively assigned"),
            ("d-Galp", "β1-6", "β-d-GlcpNAc", "cpsQ", "tentatively assigned"),
            ("d-Neup5Ac", "α2-3", "β-d-Galp", "cpsK", "tentatively assigned"),
        ]),
        ("III", "LT671986", "3301841; 15845517", "β1-6", 5, [
            ("d-Galp", "β1-4", "β-d-Glcp", "cpsG", "experimentally confirmed"),
            ("d-GlcpNAc", "β1-3", "β-d-Galp", "cpsI", "experimentally confirmed"),
            ("d-Galp", "β1-4", "β-d-GlcpNAc", "cpsJ", "experimentally confirmed"),
            ("d-Neup5Ac", "α2-3", "β-d-Galp", "cpsK", "experimentally confirmed"),
        ]),
        ("IV", "LT671987", "2788524; 15845517", "α1-4", 6, [
            ("d-Galp", "β1-4", "β-d-Glcp", "cpsG", "tentatively assigned"),
            ("d-Glcp", "α1-4", "β-d-Galp", "cpsM", "tentatively assigned"),
            ("d-GlcpNAc", "β1-6", "α-d-Glcp", "cpsN", "tentatively assigned"),
            ("d-Galp", "β1-4", "β-d-GlcpNAc", "cpsJ", "tentatively assigned"),
            ("d-Neup5Ac", "α2-3", "β-d-Galp", "cpsK", "tentatively assigned"),
        ]),
        ("V", "LT671988", "2016278; 15845517", "β1-4", 7, [
            ("d-Galp", "β1-4", "β-d-Glcp", "cpsG", "tentatively assigned"),
            ("d-Glcp", "β1-4", "β-d-Galp", "cpsM", "tentatively assigned"),
            ("d-GlcpNAc", "β1-6", "β-d-Glcp", "cpsN", "tentatively assigned"),
            ("d-Glcp", "β1-3", "β-d-Galp", "cpsO", "tentatively assigned"),
            ("d-Galp", "β1-4", "β-d-GlcpNAc", "cpsJ", "tentatively assigned"),
            ("d-Neup5Ac", "α2-3", "β-d-Galp", "cpsK", "tentatively assigned"),
        ]),
        ("VI", "LT671989", "8454330; 15845517", "β1-6", 5, [
            ("d-Galp", "β1-4", "β-d-Glcp", "cpsG", "tentatively assigned"),
            ("d-Glcp", "β1-3", "β-d-Galp", "cpsI", "tentatively assigned"),
            ("d-Galp", "β1-6", "β-d-Glcp", "cpsJ", "tentatively assigned"),
            ("d-Neup5Ac", "α2-3", "β-d-Galp", "cpsK", "tentatively assigned"),
        ]),
        ("VII", "LT671990", "7719964; 15845517", "β1-4", 6, [
            ("d-Galp", "β1-4", "β-d-Glcp", "cpsG", "tentatively assigned"),
            ("d-Glcp", "β1-4", "β-d-Galp", "cpsM", "tentatively assigned"),
            ("d-GlcpNAc", "β1-6", "β-d-Glcp", "cpsI", "tentatively assigned"),
            ("d-Galp", "β1-4", "β-d-GlcpNAc", "cpsJ", "tentatively assigned"),
            ("d-Neup5Ac", "α2-3", "β-d-Galp", "cpsK", "tentatively assigned"),
        ]),
        ("VIII", "LT671991", "8655297; 15845517", "β1-4", 4, [
            ("l-Rhap", "β1-4", "β-d-Glcp", "cpsR", "tentatively assigned"),
            ("d-Galp", "β1-4", "β-l-Rhap", "cpsJ", "tentatively assigned"),
            ("d-Neup5Ac", "α2-3", "β-d-Galp", "cpsK", "tentatively assigned"),
        ]),
        ("IX", "LT671992", "25122473", "β1-4", 6, [
            ("d-Galp", "β1-4", "β-d-Glcp", "cpsG", "tentatively assigned"),
            ("d-GlcpNAc", "β1-4", "β-d-Galp", "cpsM", "tentatively assigned"),
            ("d-GlcpNAc", "β1-6", "β-d-GlcpNAc", "cpsO", "tentatively assigned"),
            ("d-Galp", "β1-4", "β-d-GlcpNAc", "cpsJ", "tentatively assigned"),
            ("d-Neup5Ac", "α2-3", "β-d-Galp", "cpsK", "tentatively assigned"),
        ]),
    ]

    serotypes, transferases, solved_records = [], [], []
    role_cat = {
        "cpsa": "regulatory", "cpsb": "regulatory", "cpsc": "regulatory", "cpsd": "regulatory",
        "cpse": "igt", "cpsf": "other", "cpsh": "polymerase", "cpsl": "flippase",
        "neub": "precursor", "neuc": "precursor", "neud": "precursor", "neua": "precursor",
    }

    for st, acc, pmid, wzy, n_res, raw_bonds in gbs_specs:
        bonds = [{
            "donor": d, "linkage": lnk, "acceptor": a, "assigned_enzymes": enz,
            "bond_assignment": tier, "primary_pmid": pmid, "bond_type": "glycosidic"
        } for d, lnk, a, enz, tier in raw_bonds]
        events, _ = build_spanning_events("β-d-Glcp", bonds)

        ft_path = os.path.join(STREP_FT_DIR, f"GBS_{st}_{acc}.ft")
        ft_genes, max_c = parse_ft(ft_path)
        ft_by_g = {g["gene"].lower(): g for g in ft_genes}

        step_by_g = defaultdict(list)
        rxns_by_g = defaultdict(list)
        step_by_g["cpse"].append("iGT")
        rxns_by_g["cpse"].append({
            "step_label": "iGT", "donor": "α-d-Glcp", "linkage": "α1-P", "acceptor": "Und-P",
            "acceptor_chain": [{"sugar": "Und-P"}],
            "product_chain": [{"sugar": "Und-PP"}, {"sugar": "α-d-Glcp", "bond": "α1-P", "is_new": True}],
            "product_label": "α-D-Glcp-PP-Und", "tier": "experimentally confirmed", "pmid": "15845517", "bond_type": "initiating",
            "pgt_anomer_note": PGT_ANOMER_NOTE,
        })

        for ev in events:
            b = ev["bond"]
            gl = b["assigned_enzymes"].lower()
            step_by_g[gl].append(ev["step_label"])
            rxns_by_g[gl].append({
                "step_label": ev["step_label"], "donor": b["donor"], "linkage": b["linkage"], "acceptor": b["acceptor"],
                "acceptor_chain": ev["acceptor_chain"], "product_chain": ev["product_chain"],
                "product_label": f"{b['donor']} ({b['linkage']}) {b['acceptor']}",
                "tier": b["bond_assignment"], "pmid": pmid, "bond_type": "glycosidic"
            })

        tf_lookup = {}
        for gl, roles in step_by_g.items():
            fg = ft_by_g.get(gl, {})
            gdisp = fg.get("gene") or ("cps" + gl[3:].upper())
            pdisp = gdisp[0].upper() + gdisp[1:]
            clbl, fold, cazy, fallback_up = gbs_gt_meta.get(gl, ("Glycosyltransferase (GT)", "GT-A", "GT2", ""))
            tf_id = f"gbs_{st}_{gl}"
            tf_lookup[gl] = tf_id
            transferases.append({
                "id": tf_id, "species": "gbs", "gene": gdisp, "protein": pdisp,
                "step_role": " / ".join(dict.fromkeys(roles)), "primary_step": roles[0],
                "serotype": st, "locus_accession": acc, "locus_tag": fg.get("locus_tag", ""),
                "protein_id": fg.get("protein_id", ""), "uniprot": fg.get("uniprot") or fallback_up,
                "interpro": fg.get("interpro", []), "bentley_hg": "", "class_label": clbl,
                "fold": fold, "cazy": cazy,
                "length_aa": ((fg["end"] - fg["start"] + 1) // 3 - 1) if fg.get("end") else 0,
                "reactions": rxns_by_g[gl],
            })

        genes_out = []
        for fg in ft_genes:
            gl = fg["gene"].lower()
            cat = role_cat.get(gl, "gt" if gl in gbs_gt_meta else "other")
            roles = step_by_g.get(gl, [])
            genes_out.append({
                "gene": fg["gene"], "step_role": "/".join(dict.fromkeys(roles)),
                "locus_tag": fg["locus_tag"], "start": fg["start"], "end": fg["end"],
                "strand": fg["strand"], "pseudo": fg["pseudo"], "category": cat,
                "product": fg["product"], "protein_id": fg["protein_id"],
                "uniprot": fg["uniprot"] or (gbs_gt_meta[gl][3] if gl in gbs_gt_meta else ""),
                "transferase_id": tf_lookup.get(gl),
            })

        serotypes.append({
            "species": "gbs", "serotype": st, "display_id": f"GBS {st}", "solved": True,
            "repeat_unit_residues": n_res, "intra_repeat_bonds": len(bonds),
            "initiating_enzyme": "cpsE", "wzy_bond": wzy, "primary_pmid": pmid,
            "locus_accession": acc, "locus_length_bp": max_c, "has_genbank_coords": True,
            "genes": genes_out,
        })
        solved_records.append({
            "species": "gbs", "serotype": st, "init_enz": "CpsE", "init_sugar": "β-d-Glcp",
            "is_synth": False, "init_tf_id": tf_lookup["cpse"], "wzy_bond": wzy,
            "n_res": n_res, "events": events, "tf_lookup": tf_lookup,
        })

    return {"species": "gbs", "serotypes": serotypes, "transferases": transferases, "solved_records": solved_records}


# ==================== 2. CURATED GAS (S. pyogenes HasA) ====================
def build_gas_species():
    ft_path = os.path.join(STREP_FT_DIR, "GAS_HA_NC_002737.ft")
    ft_genes, max_c = parse_ft(ft_path)
    # Keep only hasA, hasB, hasC (the HA capsule operon) and normalize coords to 1-based operon coordinates
    ha_genes = [g for g in ft_genes if g["gene"].lower() in ("hasa", "hasb", "hasc")]
    min_c = min(g["start"] for g in ha_genes) - 200
    for g in ha_genes:
        g["start"] -= min_c
        g["end"] -= min_c
    max_c = max(g["end"] for g in ha_genes) + 200

    bonds = [{
        "donor": "d-GlcpNAc", "linkage": "β1-4", "acceptor": "β-d-GlcpA",
        "assigned_enzymes": "hasA", "bond_assignment": "experimentally confirmed",
        "primary_pmid": "8325870; 8276791", "bond_type": "glycosidic"
    }]
    events, _ = build_spanning_events("β-d-GlcpA", bonds)
    hasa_fg = next(g for g in ha_genes if g["gene"].lower() == "hasa")

    tf_id = "gas_HA_hasa"
    transferases = [{
        "id": tf_id, "species": "gas", "gene": "hasA", "protein": "HasA",
        "step_role": "Synth", "primary_step": "Synth", "serotype": "HA",
        "locus_accession": "NC_002737.2", "locus_tag": hasa_fg["locus_tag"] or "SPy_2200",
        "protein_id": hasa_fg["protein_id"] or "NP_270125.1", "uniprot": "P0C0H0",
        "interpro": ["IPR001173"], "bentley_hg": "", "class_label": "Processive Hyaluronan Synthase",
        "fold": "GT-A (processive membrane synthase)", "cazy": "GT2",
        "length_aa": ((hasa_fg["end"] - hasa_fg["start"] + 1) // 3 - 1) if hasa_fg.get("end") else 395,
        "reactions": [{
            "step_label": "Synth", "donor": "d-GlcpNAc", "linkage": "β1-4 / β1-3", "acceptor": "β-d-GlcpA",
            "acceptor_chain": events[0]["acceptor_chain"], "product_chain": events[0]["product_chain"],
            "product_label": "[→4)-β-D-GlcpA-(1→3)-β-D-GlcpNAc-(1→] (Hyaluronic acid)",
            "tier": "experimentally confirmed", "pmid": "8325870; 8276791", "bond_type": "glycosidic"
        }],
    }]

    genes_out = []
    for fg in ha_genes:
        gl = fg["gene"].lower()
        genes_out.append({
            "gene": fg["gene"], "step_role": "Synth" if gl == "hasa" else "",
            "locus_tag": fg["locus_tag"], "start": fg["start"], "end": fg["end"],
            "strand": fg["strand"], "pseudo": False,
            "category": "gt" if gl == "hasa" else "precursor",
            "product": fg["product"] or ("Hyaluronan synthase HasA" if gl == "hasa" else "UDP-sugar precursor enzyme"),
            "protein_id": fg["protein_id"], "uniprot": "P0C0H0" if gl == "hasa" else "",
            "transferase_id": tf_id if gl == "hasa" else None,
        })

    serotypes = [{
        "species": "gas", "serotype": "HA", "display_id": "GAS HA", "solved": True,
        "repeat_unit_residues": 2, "intra_repeat_bonds": 1, "initiating_enzyme": "hasA (synthase)",
        "wzy_bond": "β1-3 (processive)", "primary_pmid": "8325870; 8276791",
        "locus_accession": "NC_002737.2", "locus_length_bp": max_c, "has_genbank_coords": True,
        "genes": genes_out,
    }]
    solved_records = [{
        "species": "gas", "serotype": "HA", "init_enz": "HasA", "init_sugar": "β-d-GlcpA",
        "is_synth": True, "init_tf_id": tf_id, "wzy_bond": "β1-3 (processive)",
        "n_res": 2, "events": events, "tf_lookup": {"hasa": tf_id},
    }]
    return {"species": "gas", "serotypes": serotypes, "transferases": transferases, "solved_records": solved_records}


# ==================== 3. S. pneumoniae (107 LOCI / 91 SOLVED FROM NEON_V3 + STEP A/B) ====================
BOLTZ2_COMPLEXES = {
    ("8", "wciq"): {
        "cif_url": "structures/boltz2/01b_8_WciQ_WciR_UDPGlcA.cif",
        "apo_cif_url": "structures/boltz2/01_8_WciQ_WciR_apo.cif",
        "label": "WciQ + WciR + UDP-GlcA (Boltz-2)",
        "iptm": 0.933, "prot_iptm": 0.935, "lig_iptm": 0.979, "plddt": 0.954,
        "chains": {"A": "WciQ (GT enhancer, PF08660)", "B": "WciR (GT28)", "C": "UDP-GlcA (UGA)"},
        "summary": "Split-GT-B obligate heterodimer (39+28 interface residues). UDP-GlcA binds directly in the inter-subunit cleft, contacting both WciQ (Gly14–Gln19, Tyr41, Ser117, Ala119; min 2.51 Å) and WciR (Gly7–Gln9, Phe52–Ser55, His71–Gly73; min 2.39 Å)."
    },
    ("8", "wcir"): {
        "cif_url": "structures/boltz2/01b_8_WciQ_WciR_UDPGlcA.cif",
        "apo_cif_url": "structures/boltz2/01_8_WciQ_WciR_apo.cif",
        "label": "WciQ + WciR + UDP-GlcA (Boltz-2)",
        "iptm": 0.933, "prot_iptm": 0.935, "lig_iptm": 0.979, "plddt": 0.954,
        "chains": {"A": "WciQ (GT enhancer, PF08660)", "B": "WciR (GT28)", "C": "UDP-GlcA (UGA)"},
        "summary": "Split-GT-B obligate heterodimer (39+28 interface residues). UDP-GlcA binds directly in the inter-subunit cleft, contacting both WciQ (min 2.51 Å) and WciR (min 2.39 Å)."
    },
    ("14", "wchj"): {
        "cif_url": "structures/boltz2/02_14_WchJ_WchK_apo.cif",
        "label": "WchJ + WchK Heterodimer (Boltz-2)",
        "iptm": 0.948, "prot_iptm": 0.948, "lig_iptm": None, "plddt": 0.890,
        "chains": {"A": "WchJ (GT enhancer, PF08660)", "B": "WchK (GT28)"},
        "summary": "Canonical split-GT-B obligate heterodimer (39+30 interface residues; ipTM 0.948), structurally homologous to Alg14/MurG N-term + GT28 C-term."
    },
    ("14", "wchk"): {
        "cif_url": "structures/boltz2/02_14_WchJ_WchK_apo.cif",
        "label": "WchJ + WchK Heterodimer (Boltz-2)",
        "iptm": 0.948, "prot_iptm": 0.948, "lig_iptm": None, "plddt": 0.890,
        "chains": {"A": "WchJ (GT enhancer, PF08660)", "B": "WchK (GT28)"},
        "summary": "Canonical split-GT-B obligate heterodimer (39+30 interface residues; ipTM 0.948), structurally homologous to Alg14/MurG N-term + GT28 C-term."
    },
    ("11A", "wchj"): {
        "cif_url": "structures/boltz2/02b_11A_WchJ_WchK_apo.cif",
        "label": "11A WchJ + WchK Heterodimer (Boltz-2)",
        "iptm": 0.937, "prot_iptm": 0.937, "lig_iptm": None, "plddt": 0.930,
        "chains": {"A": "WchJ (GT enhancer, PF08660)", "B": "WchK (GT28)"},
        "summary": "Cross-serotype replication of the split-GT-B obligate heterodimer (39+33 interface residues; ipTM 0.937)."
    },
    ("11A", "wchk"): {
        "cif_url": "structures/boltz2/02b_11A_WchJ_WchK_apo.cif",
        "label": "11A WchJ + WchK Heterodimer (Boltz-2)",
        "iptm": 0.937, "prot_iptm": 0.937, "lig_iptm": None, "plddt": 0.930,
        "chains": {"A": "WchJ (GT enhancer, PF08660)", "B": "WchK (GT28)"},
        "summary": "Cross-serotype replication of the split-GT-B obligate heterodimer (39+33 interface residues; ipTM 0.937)."
    },
    ("32F", "wchq"): {
        "cif_url": "structures/boltz2/04b_32F_WchQ_WcyI_dTDPRha_ATP.cif",
        "apo_cif_url": "structures/boltz2/04_32F_WchQ_WcyI_apo.cif",
        "label": "WchQ + WcyI + dTDP-β-L-Rha + ATP (Boltz-2)",
        "iptm": 0.756, "prot_iptm": 0.744, "lig_iptm": 0.826, "plddt": 0.922,
        "chains": {"A": "WchQ (GT2 inverting PT)", "B": "WcyI (P-loop NTPase)", "C": "dTDP-β-L-Rha", "D": "ATP", "E": "Mg2+", "F": "Mg2+"},
        "summary": "Substrate-stabilized complex (prot_ipTM 0.551 apo → 0.744 holo). WchQ binds dTDP-β-L-Rha (ipTM 0.870) at Asn92–Asp94 (MNND) & His198–Ser200; WcyI binds ATP (ipTM 0.808) in its 12-LPGSGKT-18 Walker A P-loop; interface 10+12 residues (min 2.36 Å)."
    },
    ("32F", "wcyi"): {
        "cif_url": "structures/boltz2/04b_32F_WchQ_WcyI_dTDPRha_ATP.cif",
        "apo_cif_url": "structures/boltz2/04_32F_WchQ_WcyI_apo.cif",
        "label": "WchQ + WcyI + dTDP-β-L-Rha + ATP (Boltz-2)",
        "iptm": 0.756, "prot_iptm": 0.744, "lig_iptm": 0.826, "plddt": 0.922,
        "chains": {"A": "WchQ (GT2 inverting PT)", "B": "WcyI (P-loop NTPase)", "C": "dTDP-β-L-Rha", "D": "ATP", "E": "Mg2+", "F": "Mg2+"},
        "summary": "Thymidylate-kinase-like P-loop NTPase (Foldseek 1w2g/1n5l) binding ATP in 12-LPGSGKT-18 (ipTM 0.808) and docking onto WchQ Phe159–Asn174 (prot_ipTM 0.744)."
    },
    ("7B", "rbsf"): {
        "cif_url": "structures/boltz2/05_7B_RbsF_PRPP_Mg.cif",
        "label": "RbsF (COG5610) + PRPP + 2×Mg2+ (Boltz-2)",
        "iptm": 0.853, "prot_iptm": None, "lig_iptm": 0.853, "plddt": 0.895,
        "chains": {"A": "RbsF (N-HAD + C-gPRT, 650 aa)", "B": "PRPP (PRP)", "C": "Mg2+ (gPRT site)", "D": "Mg2+ (HAD site)"},
        "summary": "Dual-domain COG5610 fusion (pTM 0.905, Foldseek 7shg E=1.1e-35). PRPP + Mg2+ #1 bind the C-terminal gPRT pocket (Asp421–Gly423, Arg284, Arg314; min 2.13 Å) while Mg2+ #2 binds the N-terminal PF13419 HAD active site (Asp18, Phe20, Asp203; min 1.85 Å)."
    },
    ("19B", "rbsf"): {
        "cif_url": "structures/boltz2/06_19B_RbsF_PRPP_Mg.cif",
        "label": "19B RbsF (COG5610) + PRPP + 2×Mg2+ (Boltz-2)",
        "iptm": 0.896, "prot_iptm": None, "lig_iptm": 0.896, "plddt": 0.892,
        "chains": {"A": "RbsF (N-HAD + C-gPRT, 644 aa)", "B": "PRPP (PRP)", "C": "Mg2+ (gPRT site)", "D": "Mg2+ (HAD site)"},
        "summary": "Cross-serotype replication (pTM 0.931, lig_ipTM 0.896). PRPP + Mg2+ #1 occupy the C-terminal gPRT pocket (Asp414–Gly416, Arg277, Arg309; min 2.47 Å) and Mg2+ #2 occupies the N-terminal HAD site (Asp17, Phe19, Asp196; min 2.05 Å)."
    },
}


def load_step_ab_enrichment():
    """Load Step A UniProt/AFDB mappings and Foldseek Web structural hits."""
    uniprot_by_sg, uniprot_by_pid, plddt_by_sg = {}, {}, {}
    tsv_path = os.path.join(STEP_AB_DIR, "step_a_rest_results.tsv")
    if os.path.isfile(tsv_path):
        with open(tsv_path) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                sg = (r["serotype"], r["gene"].lower())
                if r.get("uniprot_acc"):
                    uniprot_by_sg[sg] = r["uniprot_acc"]
                    if r.get("protein_id"):
                        uniprot_by_pid[r["protein_id"]] = r["uniprot_acc"]
                if r.get("afdb_plddt"):
                    plddt_by_sg[sg] = float(r["afdb_plddt"])
    fs_by_sg = {}
    fs_path = os.path.join(STEP_AB_DIR, "step_a_foldseek_summary.json")
    if os.path.isfile(fs_path):
        raw_fs = json.loads(open(fs_path).read())
        for tag, hits in raw_fs.items():
            if "_" in tag:
                st, g = tag.split("_", 1)
                pdb_h = [h for h in hits if h.get("db") == "pdb100"][:2]
                af_h = [h for h in hits if h.get("db") == "afdb50"][:2]
                fs_by_sg[(st, g.lower())] = [
                    {
                        "db": h["db"],
                        "target": h["target"][:72],
                        "prob": h.get("prob"),
                        "seqId": h.get("seqId"),
                        "eval": h.get("eval"),
                        "taxName": h.get("taxName", ""),
                    }
                    for h in (pdb_h + af_h)
                ]
    return uniprot_by_sg, uniprot_by_pid, plddt_by_sg, fs_by_sg


def build_spn_species():
    sup = read_xlsx(NEON_V3_XLSX)
    s1 = to_dicts(sup["S1_Linkages_417"])
    s1b = to_dicts(sup["S1b_Primary_Structures_91"])
    s2 = to_dicts(sup["S2_Protein_Inventory_1749"])
    s3 = to_dicts(sup["S3_GT_Fold_421"])
    s4 = to_dicts(sup["S4_Phosphotransferases_93"])
    s5 = to_dicts(sup["S5_Acetyltransferases_92"])
    s8 = to_dicts(sup["S8_Unsolved_9_Predictions"])
    s9 = to_dicts(sup["S9_PGT_Domain_Folds"])

    uniprot_by_sg, uniprot_by_pid, plddt_by_sg, fs_by_sg = load_step_ab_enrichment()

    s1b_by_st = {r["serotype"]: r for r in s1b}
    bonds_by_st = defaultdict(list)
    for r in s1: bonds_by_st[r["serotype"]].append(r)
    s2_by_st = defaultdict(list)
    for r in s2: s2_by_st[r["serotype"]].append(r)
    s3_by_key = {(r["serotype"], r["gene"].lower()): r for r in s3}
    s4_by_key = {(r["serotype"], r["gene"].lower()): r for r in s4}
    s5_by_key = {(r["serotype"], r["gene"].lower()): r for r in s5}
    s8_by_st = {r["serotype"]: r for r in s8}
    s9_by_gene = {r["gene"].lower(): r for r in s9}

    ft_cache = {f[:-3]: parse_ft(os.path.join(SPN_FT_DIR, f)) for f in os.listdir(SPN_FT_DIR) if f.endswith(".ft")}

    st_steps, st_step_roles = {}, defaultdict(lambda: defaultdict(list))
    for st in sorted(s1b_by_st.keys(), key=sort_serotype_key):
        meta = s1b_by_st[st]
        init_sugar = clean_sugar_display(meta["initiating_sugar"])
        init_enz = meta["initiating_enzyme"].split()[0].strip()
        events, _ = build_spanning_events(init_sugar, bonds_by_st[st])
        for ev in events:
            for g in [x.strip().lower() for x in re.split(r"[,+]", ev["bond"]["assigned_enzymes"]) if x.strip()]:
                st_step_roles[st][g].append(ev["step_label"])
        st_step_roles[st][init_enz.lower()].append("iGT" if "synthase" not in meta["initiating_enzyme"] else "Synth")
        st_steps[st] = events

    # Add key cooperative heterodimer partners / Boltz-2 targets so their 3D complexes are directly browsable & clickable from locus maps
    for st_p, g_p, lbl_p in [
        ("8", "wciq", "Enh"),
        ("14", "wchj", "Enh"),
        ("11A", "wchj", "Enh"),
        ("32F", "wcyi", "Mod"),
        ("19B", "rbsf", "Mod"),
    ]:
        if g_p not in st_step_roles[st_p]:
            st_step_roles[st_p][g_p].append(lbl_p)

    transferases, tf_lookup, solved_records = [], {}, []
    for st in sorted(s1b_by_st.keys(), key=sort_serotype_key):
        meta = s1b_by_st[st]
        rows_st = s2_by_st[st]
        acc = ""
        for r in rows_st:
            a = r["locus_accession"].strip().split()[0].split(";")[0].split(",")[0]
            if a in ft_cache: acc = a; break
        ft_by_g, ft_by_pid = {}, {}
        if acc:
            for fg in ft_cache[acc][0]:
                if fg["gene"]: ft_by_g[fg["gene"].lower()] = fg
                if fg["protein_id"]: ft_by_pid[fg["protein_id"]] = fg

        rxns_by_g = defaultdict(list)
        for ev in st_steps[st]:
            b = ev["bond"]
            for g in [x.strip().lower() for x in re.split(r"[,+]", b["assigned_enzymes"]) if x.strip()]:
                rxns_by_g[g].append({
                    "step_label": ev["step_label"], "donor": b["donor"], "linkage": b["linkage"], "acceptor": b["acceptor"],
                    "acceptor_chain": ev["acceptor_chain"], "product_chain": ev["product_chain"],
                    "product_label": f"{b['donor']} ({b['linkage']}) {b['acceptor']}",
                    "tier": b["bond_assignment"], "pmid": b["primary_pmid"], "bond_type": b["bond_type"]
                })

        init_enz_raw = meta["initiating_enzyme"].split()[0].strip()
        init_enz = init_enz_raw.lower()
        init_enz_disp = init_enz_raw[0].upper() + init_enz_raw[1:]
        init_sugar = clean_sugar_display(meta["initiating_sugar"])
        is_synth = "synthase" in meta["initiating_enzyme"]
        if not is_synth:
            pgt_sugar = to_alpha_pgt_sugar(init_sugar)
            rxns_by_g[init_enz].insert(0, {
                "step_label": "iGT", "donor": pgt_sugar, "linkage": "α1-P", "acceptor": "Und-P",
                "acceptor_chain": [{"sugar": "Und-P"}],
                "product_chain": [{"sugar": "Und-PP"}, {"sugar": pgt_sugar, "bond": "α1-P", "is_new": True}],
                "product_label": f"{pgt_sugar}-PP-Und",
                "tier": "experimentally confirmed" if (init_enz == "wcha" and st == "2") else "tentatively assigned",
                "pmid": meta["primary_pmid"], "bond_type": "initiating",
                "pgt_anomer_note": PGT_ANOMER_NOTE,
            })

        def role_sort(item):
            g_low, roles = item
            r0 = roles[0]
            if r0 in ("iGT", "Synth"): return (0, 0, g_low)
            m = re.match(r"^(\d+)GT$", r0)
            if m: return (1, int(m.group(1)), g_low)
            if "PT" in r0: return (2, 0, g_low)
            return (3, 0, g_low)

        st_tf_map = {}
        for g_low, roles in sorted(st_step_roles[st].items(), key=role_sort):
            s2_row = next((r for r in rows_st if r["gene"].lower() == g_low), {})
            s3_row = s3_by_key.get((st, g_low), {})
            s4_row = s4_by_key.get((st, g_low), {})
            s5_row = s5_by_key.get((st, g_low), {})
            pid = s2_row.get("protein_id", "")
            fg = ft_by_pid.get(pid) or ft_by_g.get(g_low) or {}
            gene_disp = s2_row.get("gene") or fg.get("gene") or g_low
            prot_disp = gene_disp[0].upper() + gene_disp[1:] if gene_disp else g_low
            tf_id = f"spn_{st}_{g_low}"
            tf_lookup[(st, g_low)] = tf_id
            st_tf_map[g_low] = tf_id

            eclass = s2_row.get("enzyme_class", "")
            if roles[0] == "iGT":
                clbl = "Initiating PGT (iGT)"
                fold = s9_by_gene.get(g_low, {}).get("pgt_architecture", "PF02397 PGT")
                cazy = "Non-CAZy (PGT)"
            elif eclass == "GT enhancer" or roles[0] == "Enh":
                clbl = "GT Enhancer (Split GT-B Partner)"
                fold = "PF08660 / Alg14-like GT-B N-term"
                cazy = "Non-CAZy (GT28 partner)"
            elif g_low == "wcyi":
                clbl = "P-loop NTPase (WchQ Partner)"
                fold = "Thymidylate-kinase-like P-loop NTPase (IPR027417)"
                cazy = "Non-CAZy (Walker A: 11-GLPGSGKT-18)"
            elif eclass == "PT":
                clbl = "Phosphotransferase (PT)"
                fold = s4_row.get("fold_or_family") or s2_row.get("fold") or "LicD PT (PF04991)"
                cazy = s2_row.get("cazy_family") or "Non-CAZy (PT)"
            elif eclass == "sugar-1-phosphate transferase":
                clbl, fold, cazy = "Sugar-1-P Transferase (GT2)", s3_row.get("fold") or "GT-A", s3_row.get("cazy_family") or "GT2"
            elif eclass == "pyruvyltransferase":
                clbl, fold, cazy = "Pyruvyltransferase", "PF04230 Pyruvyltransferase", "Non-CAZy"
            elif eclass == "serine transferase":
                clbl, fold, cazy = "Serine Transferase (Amide Ligase)", "ATP-grasp (D-Ala-D-Ala ligase-like)", "Non-CAZy"
            elif eclass == "synthase":
                clbl, fold, cazy = "Processive Synthase", "GT-A (processive)", "GT2"
            elif g_low == "rbsf":
                clbl = "Ribofuranosyltransferase (COG5610)"
                fold = "Dual-domain N-HAD (PF13419) + C-gPRT (7shg-like)"
                cazy = "Non-CAZy (PRPP-dependent)"
            else:
                clbl = "Bifunctional GT" if len(roles) > 1 else "Glycosyltransferase (GT)"
                fold = s3_row.get("fold") or s2_row.get("fold") or "Unresolved"
                cazy = s3_row.get("cazy_family") or s2_row.get("cazy_family") or "—"

            uniprot_val = fg.get("uniprot", "") or uniprot_by_sg.get((st, g_low), "") or uniprot_by_pid.get(pid or fg.get("protein_id", ""), "")
            audit_note = s4_row.get("audit_notes") or s3_row.get("audit_notes") or s5_row.get("audit_notes") or ""
            if (st, g_low) == ("16A", "wcxt"):
                audit_note = "Step A Foldseek Web (prob=1.0): hits human FKRP (6l7u, E=3.6e-6) & LicD-family PTs (34.7–37.1% id, E=3.3e-27); strong LicD-family PT candidate."
            elif (st, g_low) == ("17F", "wcrt"):
                audit_note = "Step A Foldseek Web (prob=1.0): hits B. thetaiotaomicron GH99 (4acz, E=3.0e-11), confirming (α/β)8 TIM-barrel fold."
            elif g_low == "wciq" and st == "8":
                audit_note = "Reclassified in Neon_v3 from orphan GT to GT enhancer (PF08660 / Alg14-like); Boltz-2 confirms obligate split-GT-B heterodimer with WciR (ipTM 0.933, UDP-GlcA lig_ipTM 0.979)."
            elif g_low == "wchq" and st == "19F":
                audit_note = "Inverting GT2 rhamnosyl-1-P transferase (β→α from dTDP-β-L-Rha; Boltz-2 lig_ipTM 0.827). Partner WchP adopts an independent PF04991 LicD/FKRP fold (Foldseek 6l7u; WchQ–WchP PPI ipTM <= 0.4 excluded)."

            tf_entry = {
                "id": tf_id, "species": "spn", "gene": gene_disp, "protein": prot_disp,
                "step_role": " / ".join(dict.fromkeys(roles)), "primary_step": roles[0],
                "serotype": st, "locus_accession": acc or s2_row.get("locus_accession", ""),
                "locus_tag": s2_row.get("locus_tag") or fg.get("locus_tag", ""),
                "protein_id": pid or fg.get("protein_id", ""), "uniprot": uniprot_val,
                "interpro": fg.get("interpro", []), "bentley_hg": s2_row.get("Bentley_HG", ""),
                "class_label": clbl, "fold": fold, "cazy": cazy,
                "length_aa": ((fg["end"] - fg["start"] + 1) // 3 - 1) if fg.get("end") else 0,
                "reactions": rxns_by_g[g_low],
            }
            if (st, g_low) in plddt_by_sg:
                tf_entry["afdb_plddt"] = plddt_by_sg[(st, g_low)]
            if (st, g_low) in fs_by_sg:
                tf_entry["foldseek_hits"] = fs_by_sg[(st, g_low)]
            if (st, g_low) in BOLTZ2_COMPLEXES:
                tf_entry["boltz2_complex"] = BOLTZ2_COMPLEXES[(st, g_low)]
            if audit_note:
                tf_entry["audit_note"] = audit_note
            transferases.append(tf_entry)

        solved_records.append({
            "species": "spn", "serotype": st, "init_enz": init_enz_disp,
            "init_sugar": init_sugar, "is_synth": is_synth,
            "init_tf_id": st_tf_map.get(init_enz), "wzy_bond": meta["wzy_polymerase_bond"],
            "n_res": int(float(meta["repeat_unit_residues"])), "events": st_steps[st], "tf_lookup": st_tf_map,
        })

    role_map = {"dexb": "flanking", "alia": "flanking", "alib": "pseudo", "tnp": "pseudo",
                "wzg": "regulatory", "wzh": "regulatory", "wzd": "regulatory", "wze": "regulatory",
                "wzy": "polymerase", "wzx": "flippase"}
    serotypes_out = []
    for st in sorted(s2_by_st.keys(), key=sort_serotype_key):
        rows_st = s2_by_st[st]
        meta = s1b_by_st.get(st, {})
        acc = ""
        for r in rows_st:
            a = r["locus_accession"].strip().split()[0].split(";")[0].split(",")[0]
            if a in ft_cache: acc = a; break
        s2_by_g = {r["gene"].lower(): r for r in rows_st if r["gene"]}
        genes_out, locus_len = [], 0
        if acc:
            ft_genes, locus_len = ft_cache[acc]
            for fg in ft_genes:
                gl = fg["gene"].lower()
                s2r = s2_by_g.get(gl, {})
                ec = s2r.get("enzyme_class", "")
                cat = "pseudo" if (fg["pseudo"] or s2r.get("functional") == "0") else (
                    role_map.get(gl) or ("igt" if ec == "IT" else "gt" if ec in ("GT", "sugar-1-phosphate transferase", "synthase")
                    else "pt" if ec == "PT" else "modifier" if ec in ("acetyltransferase", "pyruvyltransferase", "serine transferase")
                    else "precursor" if ec == "precursor pathway" else "other")
                )
                roles = st_step_roles[st].get(gl, [])
                genes_out.append({
                    "gene": fg["gene"], "step_role": "/".join(dict.fromkeys(roles)),
                    "locus_tag": fg["locus_tag"], "start": fg["start"], "end": fg["end"],
                    "strand": fg["strand"], "pseudo": fg["pseudo"] or (s2r.get("functional") == "0"), "category": cat,
                    "product": fg["product"] or s2r.get("pathway_role", ""),
                    "protein_id": fg["protein_id"] or s2r.get("protein_id", ""),
                    "uniprot": fg["uniprot"] or uniprot_by_sg.get((st, gl), "") or uniprot_by_pid.get(fg["protein_id"] or s2r.get("protein_id", ""), ""),
                    "transferase_id": tf_lookup.get((st, gl)),
                })
        s8_row = s8_by_st.get(st)
        st_obj = {
            "species": "spn", "serotype": st, "display_id": f"SPN {st}", "solved": st in s1b_by_st,
            "repeat_unit_residues": int(float(meta["repeat_unit_residues"])) if meta.get("repeat_unit_residues") else None,
            "intra_repeat_bonds": int(float(meta["intra_repeat_bonds"])) if meta.get("intra_repeat_bonds") else None,
            "initiating_enzyme": meta.get("initiating_enzyme", ""), "wzy_bond": meta.get("wzy_polymerase_bond", ""),
            "primary_pmid": meta.get("primary_pmid", ""), "locus_accession": acc,
            "locus_length_bp": locus_len, "has_genbank_coords": bool(acc), "genes": genes_out,
        }
        if st == "15D":
            st_obj["audit_flag"] = "Biosynthetic prediction (Li et al. 2021, PMID 34403973; DAVBRO010000001.1; gtp1/gtp2 added in Neon_v3), not NMR-solved."
        elif st in ("22A", "22F"):
            st_obj["audit_flag"] = "Anomer conflict flagged against Meng et al. 2026 (PMID 41831961 abstract: β-D-Galf / β-D-Glcp vs α-D-Galf / α-D-Glcp) pending full 2D NMR verification."
        if s8_row:
            st_obj["s8_prediction"] = {
                "confidence_tier": s8_row.get("confidence_tier", ""),
                "predicted_residues": s8_row.get("predicted_sugar_residues", ""),
                "closest_anchor": s8_row.get("closest_solved_anchor", ""),
                "prediction": s8_row.get("structural_prediction", ""),
                "audit_notes": s8_row.get("audit_notes", ""),
            }
        serotypes_out.append(st_obj)

    return {"species": "spn", "serotypes": serotypes_out, "transferases": transferases, "solved_records": solved_records}


# ==================== 4. MERGE INTO UNIFIED CROSS-SPECIES LEGO TREE ====================
def main():
    os.makedirs(DATA_DIR, exist_ok=True)
    spn = build_spn_species()
    gbs = build_gbs_species()
    gas = build_gas_species()

    # Save modular per-species JSON files!
    for sp_obj in (spn, gbs, gas):
        out_sp = os.path.join(DATA_DIR, f"{sp_obj['species']}.json")
        clean_sp = {k: v for k, v in sp_obj.items() if k != "solved_records"}
        with open(out_sp, "w", encoding="utf-8") as f:
            json.dump(clean_sp, f, separators=(",", ":"), ensure_ascii=False)

    all_serotypes = spn["serotypes"] + gbs["serotypes"] + gas["serotypes"]
    all_transferases = spn["transferases"] + gbs["transferases"] + gas["transferases"]
    all_solved = spn["solved_records"] + gbs["solved_records"] + gas["solved_records"]

    # Enrich cross-species phylogeny / ortholog summaries across ALL species!
    by_rxn_key = defaultdict(list)
    by_gene_sp = defaultdict(list)
    by_cazy = defaultdict(list)
    for t in all_transferases:
        by_gene_sp[(t["species"], t["gene"].lower())].append(t)
        if t["cazy"] and t["cazy"] not in ("—", "Non-CAZy", "Non-CAZy (PGT)", "Non-CAZy (LicD)"):
            by_cazy[t["cazy"]].append(t)
        for r in t["reactions"]:
            rk = (norm_sugar(r["donor"]), r["linkage"].lower(), norm_sugar(r["acceptor"]))
            by_rxn_key[rk].append(t)

    for t in all_transferases:
        orths = by_gene_sp[(t["species"], t["gene"].lower())]
        t["ortholog_serotypes"] = [o["serotype"] for o in orths]
        # Cross-species functional homologs (same reaction chemistry in a DIFFERENT species!)
        cross = []
        seen_c = set()
        for r in t["reactions"]:
            rk = (norm_sugar(r["donor"]), r["linkage"].lower(), norm_sugar(r["acceptor"]))
            for other in by_rxn_key[rk]:
                if other["species"] != t["species"]:
                    ck = (other["species"], other["gene"])
                    if ck not in seen_c:
                        seen_c.add(ck)
                        cross.append({"species": other["species"], "gene": other["gene"], "serotype": other["serotype"], "reaction": r["product_label"]})
        t["cross_species_homologs"] = cross[:6]

        sisters = []
        seen_s = {(t["species"], t["gene"].lower())}
        for sr in by_cazy.get(t["cazy"], []):
            sk = (sr["species"], sr["gene"].lower())
            if sk not in seen_s and sr["reactions"]:
                seen_s.add(sk)
                sisters.append({"species": sr["species"], "gene": sr["gene"], "serotype": sr["serotype"], "reaction": sr["reactions"][0]["product_label"][:54]})
            if len(sisters) >= 5: break
        t["cazy_sisters"] = sisters

    # Build Unified Cross-Species Biosynthetic Lego Tree!
    # Key insight: merge shared chemical prefixes (donor, linkage, acceptor) ACROSS SPECIES
    # so SPN WchA + GBS CpsE merge onto β-D-Glcp-PP-Und, and SPN WchK + GBS CpsG merge onto β-D-Galp-(1→4)-β-D-Glcp!
    node_counter = [0]
    def new_nid(pref="n"):
        node_counter[0] += 1
        return f"{pref}_{node_counter[0]}"

    root = {
        "id": "undp", "label": "Und-P", "subtitle": f"{len(all_solved)} solved serotypes (3 species)",
        "snfg_chain": [{"sugar": "Und-P"}], "children": [], "_child_map": {}, "_entries": [], "_species": set()
    }
    serotype_paths = {}

    for rec in all_solved:
        sp = rec["species"]
        st = rec["serotype"]
        disp_key = f"{SPECIES_META[sp]['abbr']} {st}"
        path_ids = ["undp"]
        cur = root
        cur["_entries"].append(disp_key)
        cur["_species"].add(sp)

        # Level 1: Merge by initiating sugar chemistry (or Synthase branch!)
        if rec["is_synth"]:
            key1 = ("SYNTH", "synthase")
        else:
            key1 = ("PGT", norm_sugar(rec["init_sugar"]))

        if key1 not in cur["_child_map"]:
            nid = new_nid("igt")
            child = {
                "id": nid,
                "edge_enzymes": [rec["init_enz"]],
                "edge_step": "Synth" if rec["is_synth"] else "iGT",
                "edge_linkage": "processive" if rec["is_synth"] else "α1-P",
                "edge_tier": "experimentally confirmed" if (rec["is_synth"] or rec["init_enz"] in ("WchA", "CpsE")) else "tentatively assigned",
                "transferase_id": rec["init_tf_id"],
                "label": "Synthase-dependent" if rec["is_synth"] else f"{to_alpha_pgt_sugar(rec['init_sugar'])}-PP-Und",
                "snfg_chain": [{"sugar": "Und-P"}] if rec["is_synth"] else [{"sugar": "Und-PP"}, {"sugar": to_alpha_pgt_sugar(rec["init_sugar"])}],
                "children": [], "_child_map": {}, "_entries": [], "_species": set()
            }
            cur["_child_map"][key1] = child
            cur["children"].append(child)
        else:
            ch = cur["_child_map"][key1]
            if rec["init_enz"] not in ch["edge_enzymes"]:
                ch["edge_enzymes"].append(rec["init_enz"])
        cur = cur["_child_map"][key1]
        cur["_entries"].append(disp_key)
        cur["_species"].add(sp)
        path_ids.append(cur["id"])

        # Levels 2..N: Merge shared intermediate chemical steps across species!
        events = rec["events"]
        for idx, ev in enumerate(events):
            b = ev["bond"]
            enz_disp = ", ".join(x.strip()[0].upper() + x.strip()[1:] for x in b["assigned_enzymes"].split(",") if x.strip())
            first_g = b["assigned_enzymes"].split(",")[0].strip().lower()
            is_last = (idx == len(events) - 1)
            # Merge intermediate chemical bricks across species; keep final serotype leaves distinct!
            step_key = (norm_sugar(b["donor"]), b["linkage"].lower(), norm_sugar(b["acceptor"]), f"LEAF_{sp}_{st}" if is_last else "INT")
            if step_key not in cur["_child_map"]:
                nid = f"leaf_{sp}_{st}" if is_last else new_nid("step")
                child = {
                    "id": nid, "is_leaf": is_last, "species": sp if is_last else None, "serotype": st if is_last else None,
                    "edge_enzymes": [enz_disp], "edge_step": ev["step_label"], "edge_linkage": b["linkage"],
                    "edge_tier": b["bond_assignment"], "transferase_id": rec["tf_lookup"].get(first_g),
                    "label": f"{SPECIES_META[sp]['abbr']} {st}" if is_last else f"+ {b['donor']} ({b['linkage']})",
                    "subtitle": f"Wzy {rec['wzy_bond']} · {rec['n_res']} res" if is_last else "",
                    "snfg_chain": ev["product_chain"],
                    "children": [], "_child_map": {}, "_entries": [], "_species": set()
                }
                cur["_child_map"][step_key] = child
                cur["children"].append(child)
            else:
                ch = cur["_child_map"][step_key]
                if enz_disp not in ch["edge_enzymes"]:
                    ch["edge_enzymes"].append(enz_disp)
            cur = cur["_child_map"][step_key]
            cur["_entries"].append(disp_key)
            cur["_species"].add(sp)
            path_ids.append(cur["id"])

        serotype_paths[disp_key] = path_ids

    def finalize(n):
        entries = n.pop("_entries", [])
        sp_list = sorted(n.pop("_species", set()))
        n.pop("_child_map", None)
        n["species_list"] = sp_list
        n["serotype_count"] = len(entries)
        if "edge_enzymes" in n:
            n["edge_enzyme"] = " / ".join(n.pop("edge_enzymes")[:3])
        if not n.get("is_leaf") and n["id"] != "undp":
            sp_tag = f" ({len(sp_list)} spp.)" if len(sp_list) > 1 else ""
            prev = ", ".join(entries[:3]) + ("…" if len(entries) > 3 else "")
            n["subtitle"] = f"{len(entries)} types{sp_tag}: {prev}"
        n["children"].sort(key=lambda c: (-len(c.get("_entries", [])), c.get("label", "")))
        for c in n["children"]: finalize(c)
        if not n["children"]: del n["children"]

    finalize(root)

    payload = {
        "meta": {
            "version": "2.0-streptococcus-wave1",
            "species": list(SPECIES_META.values()),
            "total_serotypes": len(all_serotypes),
            "solved_total": len(all_solved),
            "total_transferases": len(all_transferases),
        },
        "serotypes": all_serotypes,
        "transferases": all_transferases,
        "network": {"root": root, "serotype_paths": serotype_paths},
    }

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(payload, f, separators=(",", ":"), ensure_ascii=False)

    print(f"Wrote {OUT_JSON} ({os.path.getsize(OUT_JSON)/1024:.1f} KB)")
    print(f"  Species: SPN ({len(spn['serotypes'])}), GBS ({len(gbs['serotypes'])}), GAS ({len(gas['serotypes'])}) -> {len(all_serotypes)} loci total")
    print(f"  Solved paths in unified tree: {len(serotype_paths)} ({node_counter[0]+1} merged nodes)")
    print(f"  Total transferases: {len(all_transferases)}")
    # Print cross-species merged hubs!
    def show_shared(n, d=0):
        if len(n.get("species_list", [])) > 1 and n["id"] != "undp":
            print(f"  CROSS-SPECIES MERGE (depth {d}): {n.get('edge_step')} {n.get('edge_enzyme')} -> {n['label']} | {n['serotype_count']} types across {n['species_list']}")
        for c in n.get("children", []): show_shared(c, d+1)
    show_shared(root)


if __name__ == "__main__":
    main()
