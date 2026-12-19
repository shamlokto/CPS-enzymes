#!/usr/bin/env python3
"""
Compile the complete 107-serotype CPS-enzymes dataset from Neon_v2 workbooks
and cached GenBank feature tables into data/cps_data.json.
"""
import json, os, re, zipfile
import xml.etree.ElementTree as ET
from collections import defaultdict, Counter

NEON_DIR = "/Users/shamlokto/Library/CloudStorage/Dropbox-NUS/Lok To Sham/__writing/2027_GT"
CACHE_DIR = "/Users/shamlokto/.gemini/antigravity/scratch/CPS-enzymes/scripts/cache_ft"
OUT_JSON = "/Users/shamlokto/.gemini/antigravity/scratch/CPS-enzymes/data/cps_data.json"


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


def parse_ft(ft_path):
    lines = open(ft_path).read().splitlines()
    genes = []
    cur = None
    gene_names = {}
    cur_g = None
    max_coord = 0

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
                if parts[2] == "gene":
                    cur_g = (min(s, e), max(s, e))
                else:
                    cur_g = None
        elif cur_g is not None:
            parts = line.strip().split("\t")
            if parts[0] == "gene":
                gene_names[cur_g] = parts[1]
            elif parts[0] == "locus_tag":
                gene_names[(cur_g, "lt")] = parts[1]

    for line in lines[1:]:
        if not line.startswith("\t"):
            parts = line.split("\t")
            if len(parts) >= 3 and parts[2] == "CDS":
                try:
                    s = int(re.sub(r"[<>]", "", parts[0]))
                    e = int(re.sub(r"[<>]", "", parts[1]))
                except ValueError:
                    cur = None
                    continue
                strand = "+" if s < e else "-"
                cur = {
                    "start": min(s, e),
                    "end": max(s, e),
                    "strand": strand,
                    "pseudo": False,
                    "interpro": [],
                    "uniprot": "",
                    "protein_id": "",
                    "product": "",
                    "gene": "",
                    "locus_tag": "",
                }
                genes.append(cur)
            else:
                cur = None
        elif cur is not None:
            parts = line.strip().split("\t")
            k = parts[0]
            v = parts[1] if len(parts) > 1 else ""
            if k == "gene":
                cur["gene"] = v
            elif k == "locus_tag":
                cur["locus_tag"] = v
            elif k == "product":
                cur["product"] = v
            elif k == "protein_id":
                cur["protein_id"] = re.sub(r"^(emb|gb|dbj|ref)\|", "", v).rstrip("|")
            elif k == "pseudo":
                cur["pseudo"] = True
            elif k == "db_xref":
                if v.startswith("UniProtKB"):
                    cur["uniprot"] = v.split(":")[1]
                elif v.startswith("InterPro:"):
                    cur["interpro"].append(v.split(":")[1])

    for g in genes:
        key = (g["start"], g["end"])
        if not g["gene"] and key in gene_names:
            g["gene"] = gene_names[key]
        if not g["locus_tag"] and (key, "lt") in gene_names:
            g["locus_tag"] = gene_names[(key, "lt")]
        if not g["gene"]:
            g["gene"] = "tnp" if "transposase" in g["product"].lower() else "orf"
    return genes, max_coord


def tree_to_snfg_chain(nodes, highlight_node_id=None):
    """
    Convert a serotype's spanning tree (list of nodes with parent pointers)
    into a backbone-first SNFG chain array for snfg.js.
    Backbone = longest path from root (id=0); side branches attach upward on their parent.
    """
    children = defaultdict(list)
    for n in nodes:
        if n["parent"] is not None:
            children[n["parent"]].append(n["id"])

    # Compute subtree heights to pick longest backbone
    memo = {}
    def height(nid):
        if nid in memo:
            return memo[nid]
        ch = children[nid]
        if not ch:
            memo[nid] = 1
        else:
            memo[nid] = 1 + max(height(c) for c in ch)
        return memo[nid]

    backbone_ids = []
    cur = 0
    while True:
        backbone_ids.append(cur)
        ch = children[cur]
        if not ch:
            break
        # Prefer glycosidic/longest branch as main backbone
        ch_sorted = sorted(ch, key=lambda c: (height(c), 1 if nodes[c]["bond"]["bond_type"] == "glycosidic" else 0), reverse=True)
        cur = ch_sorted[0]

    backbone_set = set(backbone_ids)
    # Build chain starting with Und-PP (or PG for serotype 3)
    chain = [{"sugar": "Und-PP"}]
    for bid in backbone_ids:
        n = nodes[bid]
        item = {"sugar": clean_sugar_display(n["sugar"])}
        if n["bond"]:
            item["bond"] = n["bond"]["linkage"]
        if bid == highlight_node_id:
            item["is_new"] = True

        # Collect side branches rooted at this backbone node
        side_kids = [c for c in children[bid] if c not in backbone_set]
        if side_kids:
            branch_list = []
            # Walk each side branch linearly (DFS)
            def walk_branch(cid):
                cn = nodes[cid]
                bitem = {"sugar": clean_sugar_display(cn["sugar"]), "bond": cn["bond"]["linkage"]}
                if cid == highlight_node_id:
                    bitem["is_new"] = True
                branch_list.append(bitem)
                for gc in children[cid]:
                    walk_branch(gc)
            for sk in side_kids:
                walk_branch(sk)
            item["branch"] = branch_list
        chain.append(item)
    return chain


def main():
    sup = read_xlsx(os.path.join(NEON_DIR, "CPS_Supplemental_Tables_Neon_v2.xlsx"))
    s1 = to_dicts(sup["S1_Linkages_417"])
    s1b = to_dicts(sup["S1b_Primary_Structures_91"])
    s2 = to_dicts(sup["S2_Protein_Inventory_1749"])
    s3 = to_dicts(sup["S3_GT_Fold_421"])
    s9 = to_dicts(sup["S9_PGT_Domain_Folds"])

    s1b_by_st = {r["serotype"]: r for r in s1b}
    bonds_by_st = defaultdict(list)
    for r in s1:
        bonds_by_st[r["serotype"]].append(r)

    s2_by_st = defaultdict(list)
    for r in s2:
        s2_by_st[r["serotype"]].append(r)

    s3_by_key = {(r["serotype"], r["gene"].lower()): r for r in s3}
    s9_by_gene = {r["gene"].lower(): r for r in s9}

    # Index all parsed GenBank feature tables
    ft_cache = {}
    for fname in os.listdir(CACHE_DIR):
        if fname.endswith(".ft"):
            acc = fname[:-3]
            ft_cache[acc] = parse_ft(os.path.join(CACHE_DIR, fname))

    # Build lookup of all functional enzymes by gene name and by CAZy family for dynamic phylogeny trees
    by_gene_all = defaultdict(list)
    by_cazy_all = defaultdict(list)
    for r in s2:
        if r["functional"] == "1" and r["gene"]:
            by_gene_all[r["gene"].lower()].append(r)
        if r["functional"] == "1" and r["cazy_family"] and r["cazy_family"] not in ("-", ""):
            by_cazy_all[r["cazy_family"]].append(r)

    # 1. Reconstruct directed spanning trees & ordered assembly steps for all 91 solved serotypes
    st_steps = {}
    st_trees = {}
    st_step_roles = defaultdict(lambda: defaultdict(list))  # st -> gene_lower -> ["1GT", "2GT", ...]

    for st in sorted(s1b_by_st.keys(), key=sort_serotype_key):
        meta = s1b_by_st[st]
        init_sugar = clean_sugar_display(meta["initiating_sugar"])
        init_enz = meta["initiating_enzyme"].split()[0].strip()

        bonds = list(bonds_by_st[st])
        nodes = [{"id": 0, "sugar": init_sugar, "base": norm_sugar(init_sugar), "parent": None, "bond": None}]
        remaining = list(bonds)
        ordered_events = []

        changed = True
        last_enz = ""
        while remaining and changed:
            changed = False
            def prio(b):
                bt = b["bond_type"]
                t_rank = 0 if bt == "glycosidic" else (1 if bt == "phosphodiester" else 2)
                # Prefer continuing the same enzyme (bifunctional GTs like WchG, WcrV, WchO)
                same_enz = 0 if (last_enz and b["assigned_enzymes"].strip().lower() == last_enz) else 1
                return (t_rank, same_enz)

            remaining.sort(key=prio)
            # Pass 1: EXACT anomer+sugar match across all remaining bonds; Pass 2: base sugar fallback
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
                    "bond": b,
                    "new_node_id": new_id,
                    "acceptor_chain": acc_chain,
                    "product_chain": prod_chain,
                })
                last_enz = b["assigned_enzymes"].strip().lower()
                remaining.remove(b)
                changed = True

        # Assign step labels: 1GT, 2GT, ... for glycosidic; PT for phosphodiester; Pyr/Ser for modifiers
        gt_num = 0
        pt_num = 0
        for ev in ordered_events:
            bt = ev["bond"]["bond_type"]
            if bt == "glycosidic":
                gt_num += 1
                step_lbl = f"{gt_num}GT"
            elif bt == "phosphodiester":
                pt_num += 1
                step_lbl = f"{pt_num}PT" if pt_num > 1 else "PT"
            elif "pyruvate" in bt:
                step_lbl = "Pyr"
            elif "serine" in bt or "amide" in bt:
                step_lbl = "Ser"
            else:
                step_lbl = "Mod"
            ev["step_label"] = step_lbl
            enz_raw = ev["bond"]["assigned_enzymes"].strip()
            for g in [x.strip() for x in enz_raw.split(",") if x.strip()]:
                st_step_roles[st][g.lower()].append(step_lbl)

        st_step_roles[st][init_enz.lower()].append("iGT" if "synthase" not in meta["initiating_enzyme"] else "Synth")
        st_steps[st] = ordered_events
        st_trees[st] = nodes

    # 2. Build Transferase Catalog (all transferases in 91 solved serotypes, cleanly indexed)
    transferases = []
    tf_lookup = {}  # (st, gene_lower) -> tf_id

    for st in sorted(s1b_by_st.keys(), key=sort_serotype_key):
        meta = s1b_by_st[st]
        rows_st = s2_by_st[st]
        # Find GenBank feature table if available
        acc = ""
        for r in rows_st:
            a = r["locus_accession"].strip().split()[0].split(";")[0].split(",")[0]
            if a in ft_cache:
                acc = a; break
        ft_by_gene = {}
        ft_by_pid = {}
        if acc:
            for fg in ft_cache[acc][0]:
                if fg["gene"]: ft_by_gene[fg["gene"].lower()] = fg
                if fg["protein_id"]: ft_by_pid[fg["protein_id"]] = fg

        # Map reactions per gene in this serotype
        rxns_by_gene = defaultdict(list)
        for ev in st_steps[st]:
            b = ev["bond"]
            for g in [x.strip().lower() for x in b["assigned_enzymes"].split(",") if x.strip()]:
                rxns_by_gene[g].append({
                    "step_label": ev["step_label"],
                    "donor": b["donor"],
                    "linkage": b["linkage"],
                    "acceptor": b["acceptor"],
                    "acceptor_chain": ev["acceptor_chain"],
                    "product_chain": ev["product_chain"],
                    "product_label": f"{b['donor']} ({b['linkage']}) {b['acceptor']}",
                    "tier": b["bond_assignment"],
                    "pmid": b["primary_pmid"],
                    "bond_type": b["bond_type"],
                })

        # Add initiating PGT reaction
        init_enz = meta["initiating_enzyme"].split()[0].strip().lower()
        init_sugar = clean_sugar_display(meta["initiating_sugar"])
        if "synthase" not in meta["initiating_enzyme"]:
            rxns_by_gene[init_enz].insert(0, {
                "step_label": "iGT",
                "donor": init_sugar,
                "linkage": "α1-P",
                "acceptor": "Und-P",
                "acceptor_chain": [{"sugar": "Und-P"}],
                "product_chain": [{"sugar": "Und-PP"}, {"sugar": init_sugar, "bond": "α1-P", "is_new": True}],
                "product_label": f"{init_sugar}-PP-Und",
                "tier": "experimentally confirmed" if init_enz == "wcha" and st == "2" else "tentatively assigned",
                "pmid": meta["primary_pmid"],
                "bond_type": "initiating",
            })

        # Emit transferase cards for every enzyme participating in this serotype's repeat unit
        seen_genes = set()
        # Sort by step order: iGT first, then 1GT, 2GT, ..., PT, Pyr, Ser
        def role_sort(item):
            g_low, roles = item
            r0 = roles[0]
            if r0 in ("iGT", "Synth"): return (0, 0, g_low)
            m = re.match(r"^(\d+)GT$", r0)
            if m: return (1, int(m.group(1)), g_low)
            if "PT" in r0: return (2, 0, g_low)
            return (3, 0, g_low)

        for g_low, roles in sorted(st_step_roles[st].items(), key=role_sort):
            if g_low in seen_genes:
                continue
            seen_genes.add(g_low)
            s2_row = next((r for r in rows_st if r["gene"].lower() == g_low), {})
            s3_row = s3_by_key.get((st, g_low), {})
            pid = s2_row.get("protein_id", "")
            fg = ft_by_pid.get(pid) or ft_by_gene.get(g_low) or {}

            gene_disp = s2_row.get("gene") or fg.get("gene") or g_low
            prot_disp = gene_disp[0].upper() + gene_disp[1:] if gene_disp else g_low
            step_role = " / ".join(dict.fromkeys(roles))
            tf_id = f"st{st}_{g_low}"
            tf_lookup[(st, g_low)] = tf_id

            eclass = s2_row.get("enzyme_class", "")
            if roles[0] == "iGT":
                pgt_info = s9_by_gene.get(g_low, {})
                class_label = "Initiating PGT (iGT)"
                fold = pgt_info.get("pgt_architecture", "PF02397 PGT")
                cazy = "Non-CAZy (PGT)"
            elif eclass == "PT":
                class_label = "Phosphotransferase (PT)"
                fold = s2_row.get("fold") or "LicD / CDP-alcohol PT"
                cazy = s2_row.get("cazy_family") or "Non-CAZy (LicD)"
            elif eclass == "sugar-1-phosphate transferase":
                class_label = "Sugar-1-P Transferase (GT2)"
                fold = s3_row.get("fold") or "GT-A"
                cazy = s3_row.get("cazy_family") or "GT2"
            elif eclass == "pyruvyltransferase":
                class_label = "Pyruvyltransferase"
                fold = "PF04230 Pyruvyltransferase"
                cazy = "Non-CAZy"
            elif eclass == "serine transferase":
                class_label = "Serine Transferase (Amide Ligase)"
                fold = "ATP-grasp (D-Ala-D-Ala ligase-like)"
                cazy = "Non-CAZy"
            elif eclass == "synthase":
                class_label = "Processive Synthase"
                fold = "GT-A (processive)"
                cazy = "GT2"
            else:
                class_label = "Bifunctional GT" if len(roles) > 1 else "Glycosyltransferase (GT)"
                fold = s3_row.get("fold") or s2_row.get("fold") or "Unresolved"
                cazy = s3_row.get("cazy_family") or s2_row.get("cazy_family") or "—"

            uniprot = fg.get("uniprot", "")
            length_aa = ((fg["end"] - fg["start"] + 1) // 3 - 1) if fg.get("end") else 0

            # Compact related-enzymes summary (computed cleanly from Neon_v2!)
            orthologs = sorted(set(r["serotype"] for r in by_gene_all.get(g_low, [])), key=sort_serotype_key)
            orth_rxns = Counter(r["reactions_combined"] for r in by_gene_all.get(g_low, []) if r["reactions_combined"])
            sisters = []
            if cazy and cazy not in ("—", "Non-CAZy", "Non-CAZy (PGT)", "Non-CAZy (LicD)"):
                seen_sg = {g_low}
                for sr in by_cazy_all.get(cazy, []):
                    sg = sr["gene"].lower()
                    if sg not in seen_sg and sr["reactions_combined"]:
                        seen_sg.add(sg)
                        sisters.append({"gene": sr["gene"], "serotype": sr["serotype"], "reaction": sr["reactions_combined"][:58]})
                    if len(sisters) >= 5:
                        break

            transferases.append({
                "id": tf_id,
                "gene": gene_disp,
                "protein": prot_disp,
                "step_role": step_role,
                "primary_step": roles[0],
                "serotype": st,
                "locus_accession": acc or s2_row.get("locus_accession", ""),
                "locus_tag": s2_row.get("locus_tag") or fg.get("locus_tag", ""),
                "protein_id": pid or fg.get("protein_id", ""),
                "uniprot": uniprot,
                "interpro": fg.get("interpro", []),
                "bentley_hg": s2_row.get("Bentley_HG", ""),
                "class_label": class_label,
                "fold": fold,
                "cazy": cazy,
                "length_aa": length_aa,
                "reactions": rxns_by_gene[g_low],
                "ortholog_serotypes": orthologs,
                "ortholog_reactions": [{"rxn": k, "count": v} for k, v in orth_rxns.most_common(4)],
                "cazy_sisters": sisters,
            })

    # 3. Build Unified 91-Serotype Biosynthetic Lego Tree (Prefix Trie!)
    node_counter = [0]
    def new_nid(prefix="n"):
        node_counter[0] += 1
        return f"{prefix}_{node_counter[0]}"

    root = {
        "id": "undp",
        "label": "Und-P",
        "subtitle": "91 solved serotypes",
        "snfg_chain": [{"sugar": "Und-P"}],
        "children": [],
        "_child_map": {},
        "_serotypes": [],
    }
    serotype_paths = {}

    for st in sorted(s1b_by_st.keys(), key=sort_serotype_key):
        meta = s1b_by_st[st]
        init_enz = meta["initiating_enzyme"].split()[0].strip()
        init_disp = init_enz[0].upper() + init_enz[1:]
        init_sugar = clean_sugar_display(meta["initiating_sugar"])
        is_synth = "synthase" in meta["initiating_enzyme"]

        path_ids = ["undp"]
        cur = root
        cur["_serotypes"].append(st)

        # Level 1: Initiating PGT or Synthase
        key1 = (init_disp, init_sugar)
        if key1 not in cur["_child_map"]:
            nid = new_nid("igt")
            child = {
                "id": nid,
                "edge_enzyme": init_disp,
                "edge_step": "Synth" if is_synth else "iGT",
                "edge_linkage": "processive" if is_synth else "α1-P",
                "edge_tier": "experimentally confirmed" if (is_synth or (init_enz.lower() == "wcha" and st == "2")) else "tentatively assigned",
                "transferase_id": tf_lookup.get((st, init_enz.lower())),
                "label": f"{init_sugar}-PP-Und" if not is_synth else f"{init_sugar} (Synthase)",
                "snfg_chain": [{"sugar": "Und-PP"}, {"sugar": init_sugar}],
                "children": [],
                "_child_map": {},
                "_serotypes": [],
            }
            cur["_child_map"][key1] = child
            cur["children"].append(child)
        cur = cur["_child_map"][key1]
        cur["_serotypes"].append(st)
        path_ids.append(cur["id"])

        # Levels 2..N: Ordered repeat-unit assembly steps
        events = st_steps[st]
        for idx, ev in enumerate(events):
            b = ev["bond"]
            enz_disp = ", ".join(x.strip()[0].upper() + x.strip()[1:] for x in b["assigned_enzymes"].split(",") if x.strip())
            first_g = b["assigned_enzymes"].split(",")[0].strip().lower()
            is_last = (idx == len(events) - 1)
            # Merge shared intermediate prefixes! Keep leaf distinct if final serotype
            step_key = (enz_disp, b["donor"], b["linkage"], b["acceptor"], f"LEAF_{st}" if is_last else "INT")
            if step_key not in cur["_child_map"]:
                nid = f"leaf_{st}" if is_last else new_nid("step")
                child = {
                    "id": nid,
                    "is_leaf": is_last,
                    "serotype": st if is_last else None,
                    "edge_enzyme": enz_disp,
                    "edge_step": ev["step_label"],
                    "edge_linkage": b["linkage"],
                    "edge_tier": b["bond_assignment"],
                    "transferase_id": tf_lookup.get((st, first_g)),
                    "label": f"Serotype {st}" if is_last else f"+ {b['donor']} ({b['linkage']})",
                    "subtitle": f"Wzy {meta['wzy_polymerase_bond']} · {meta['repeat_unit_residues']} res" if is_last else "",
                    "snfg_chain": ev["product_chain"],
                    "children": [],
                    "_child_map": {},
                    "_serotypes": [],
                }
                cur["_child_map"][step_key] = child
                cur["children"].append(child)
            cur = cur["_child_map"][step_key]
            cur["_serotypes"].append(st)
            path_ids.append(cur["id"])

        serotype_paths[st] = path_ids

    # Finalize subtitles & sort children by serotype count descending, strip helper dicts
    def finalize_tree(n):
        sts = n.pop("_serotypes", [])
        n.pop("_child_map", None)
        n["serotype_count"] = len(sts)
        if not n.get("is_leaf") and n["id"] != "undp":
            preview = ", ".join(sts[:4]) + ("…" if len(sts) > 4 else "")
            n["subtitle"] = f"{len(sts)} serotype{'s' if len(sts) != 1 else ''} ({preview})"
        # Remove is_new highlight from intermediate network cards so cards stay crisp
        n["children"].sort(key=lambda c: (-len(c.get("_serotypes", [])), c.get("label", "")))
        for c in n["children"]:
            finalize_tree(c)
        if not n["children"]:
            del n["children"]

    finalize_tree(root)

    # 4. Build Genetic Organization for ALL 107 serotypes!
    role_map = {
        "dexb": "flanking", "alia": "flanking", "alib": "pseudo", "tnp": "pseudo",
        "wzg": "regulatory", "wzh": "regulatory", "wzd": "regulatory", "wze": "regulatory",
        "wzy": "polymerase", "wzx": "flippase",
    }
    all_serotypes_list = sorted(s2_by_st.keys(), key=sort_serotype_key)
    serotypes_out = []

    for st in all_serotypes_list:
        rows_st = s2_by_st[st]
        meta = s1b_by_st.get(st, {})
        acc = ""
        for r in rows_st:
            a = r["locus_accession"].strip().split()[0].split(";")[0].split(",")[0]
            if a in ft_cache:
                acc = a; break

        s2_by_g = {r["gene"].lower(): r for r in rows_st if r["gene"]}
        genes_out = []
        locus_len = 0

        if acc:
            ft_genes, max_c = ft_cache[acc]
            locus_len = max_c
            for fg in ft_genes:
                gl = fg["gene"].lower()
                s2r = s2_by_g.get(gl, {})
                ec = s2r.get("enzyme_class", "")
                if fg["pseudo"] or s2r.get("functional") == "0":
                    cat = "pseudo"
                elif gl in role_map:
                    cat = role_map[gl]
                elif ec == "IT":
                    cat = "igt"
                elif ec in ("GT", "sugar-1-phosphate transferase", "synthase"):
                    cat = "gt"
                elif ec == "PT":
                    cat = "pt"
                elif ec in ("acetyltransferase", "pyruvyltransferase", "serine transferase"):
                    cat = "modifier"
                elif ec == "precursor pathway":
                    cat = "precursor"
                else:
                    cat = "other"

                roles = st_step_roles[st].get(gl, [])
                step_r = "/".join(dict.fromkeys(roles)) if roles else ""
                genes_out.append({
                    "gene": fg["gene"],
                    "step_role": step_r,
                    "locus_tag": fg["locus_tag"],
                    "start": fg["start"],
                    "end": fg["end"],
                    "strand": fg["strand"],
                    "pseudo": fg["pseudo"],
                    "category": cat,
                    "product": fg["product"] or s2r.get("pathway_role", ""),
                    "protein_id": fg["protein_id"] or s2r.get("protein_id", ""),
                    "uniprot": fg["uniprot"],
                    "transferase_id": tf_lookup.get((st, gl)),
                })
        else:
            # Schematic locus from S2 for the few post-2007 SeroBAnk loci without GenBank .ft
            pos = 500
            for r in rows_st:
                gn = r["gene"] or r["locus_tag"] or "orf"
                gl = gn.lower()
                ec = r["enzyme_class"]
                cat = "pseudo" if r["functional"] == "0" else (
                    role_map.get(gl) or ("igt" if ec == "IT" else "gt" if ec in ("GT", "sugar-1-phosphate transferase", "synthase") else "pt" if ec == "PT" else "modifier" if ec in ("acetyltransferase", "pyruvyltransferase", "serine transferase") else "precursor" if ec == "precursor pathway" else "other")
                )
                roles = st_step_roles[st].get(gl, [])
                step_r = "/".join(dict.fromkeys(roles)) if roles else ""
                genes_out.append({
                    "gene": gn,
                    "step_role": step_r,
                    "locus_tag": r["locus_tag"],
                    "start": pos,
                    "end": pos + 950,
                    "strand": "+",
                    "pseudo": r["functional"] == "0",
                    "category": cat,
                    "product": r["pathway_role"] or ec,
                    "protein_id": r["protein_id"],
                    "uniprot": "",
                    "transferase_id": tf_lookup.get((st, gl)),
                })
                pos += 1050
            locus_len = pos + 400

        serotypes_out.append({
            "serotype": st,
            "solved": st in s1b_by_st,
            "repeat_unit_residues": int(float(meta["repeat_unit_residues"])) if meta.get("repeat_unit_residues") else None,
            "intra_repeat_bonds": int(float(meta["intra_repeat_bonds"])) if meta.get("intra_repeat_bonds") else None,
            "initiating_enzyme": meta.get("initiating_enzyme", ""),
            "wzy_bond": meta.get("wzy_polymerase_bond", ""),
            "primary_pmid": meta.get("primary_pmid", ""),
            "locus_accession": acc or (rows_st[0]["locus_accession"] if rows_st else ""),
            "locus_length_bp": locus_len,
            "has_genbank_coords": bool(acc),
            "genes": genes_out,
        })

    payload = {
        "meta": {
            "version": "1.0-all-107",
            "total_serotypes": len(serotypes_out),
            "solved_single_glycoform": len(s1b_by_st),
            "total_transferases": len(transferases),
            "genbank_loci_mapped": sum(1 for s in serotypes_out if s["has_genbank_coords"]),
        },
        "serotypes": serotypes_out,
        "transferases": transferases,
        "network": {
            "root": root,
            "serotype_paths": serotype_paths,
        },
    }

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(payload, f, separators=(",", ":"), ensure_ascii=False)
    sz_kb = os.path.getsize(OUT_JSON) / 1024
    print(f"Wrote {OUT_JSON} ({sz_kb:.1f} KB)")
    print(f"  Serotypes: {len(serotypes_out)} ({sum(1 for s in serotypes_out if s['has_genbank_coords'])} with GenBank coords)")
    print(f"  Transferases: {len(transferases)} ({sum(1 for t in transferases if t['uniprot'])} with UniProt IDs)")
    print(f"  Network tree nodes: {node_counter[0] + 1}, serotype paths: {len(serotype_paths)}")


if __name__ == "__main__":
    main()
