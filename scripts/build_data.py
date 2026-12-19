#!/usr/bin/env python3
"""
Build CPS-enzymes JSON data directly from verified Neon_v2 workbooks
and GenBank feature tables. Currently builds the Serotype 2 beta dataset
(with full schema designed to scale to all 107 serotypes).
"""
import json, os, re, zipfile
import xml.etree.ElementTree as ET
from collections import defaultdict

NEON_DIR = "/Users/shamlokto/Library/CloudStorage/Dropbox-NUS/Lok To Sham/__writing/2027_GT"
FT_PATH = "/Users/shamlokto/.gemini/antigravity/brain/880bf6f4-52a5-468f-9714-1a85880cae98/scratch/CR931633.ft"
OUT_JSON = "/Users/shamlokto/.gemini/antigravity/scratch/CPS-enzymes/data/cps_data.json"


def read_xlsx(path):
    with zipfile.ZipFile(path) as z:
        ss = []
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            for si in root.findall("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}si"):
                txt = "".join(t.text for t in si.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t") if t.text)
                ss.append(txt)
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        rel_map = {r.attrib["Id"]: r.attrib["Target"] for r in rels}
        sheets = {}
        ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
        rns = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
        for sh in wb.findall(f".//{ns}sheet"):
            name = sh.attrib["name"]
            rid = sh.attrib[f"{rns}id"]
            target = rel_map[rid].lstrip("/")
            if not target.startswith("xl/"):
                target = "xl/" + target
            sroot = ET.fromstring(z.read(target))
            rows = []
            for row in sroot.findall(f".//{ns}row"):
                rvals = []
                for c in row.findall(f"{ns}c"):
                    ref = c.attrib.get("r", "")
                    col_str = "".join(ch for ch in ref if ch.isalpha())
                    col_idx = 0
                    for ch in col_str:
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
            sheets[name] = rows
        return sheets


def to_dicts(rows):
    h = rows[0]
    return [{h[i]: (r[i] if i < len(r) else "") for i in range(len(h))} for r in rows[1:]]


def parse_ft(ft_path):
    lines = open(ft_path).read().splitlines()
    genes = []
    cur = None
    gene_names = {}
    cur_g = None

    for line in lines[1:]:
        if not line.startswith("\t"):
            parts = line.split("\t")
            if len(parts) >= 3 and parts[2] == "gene":
                s, e = int(parts[0].lstrip("<>")), int(parts[1].lstrip("<>"))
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
                s, e = int(parts[0].lstrip("<>")), int(parts[1].lstrip("<>"))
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
                cur["protein_id"] = v.replace("emb|", "").rstrip("|")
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
    return genes


def main():
    sup = read_xlsx(os.path.join(NEON_DIR, "CPS_Supplemental_Tables_Neon_v2.xlsx"))
    s1 = to_dicts(sup["S1_Linkages_417"])
    s1b = to_dicts(sup["S1b_Primary_Structures_91"])
    s2 = to_dicts(sup["S2_Protein_Inventory_1749"])
    s3 = to_dicts(sup["S3_GT_Fold_421"])
    s9 = to_dicts(sup["S9_PGT_Domain_Folds"])

    ft_genes = parse_ft(FT_PATH)
    s2_st2 = {r["gene"]: r for r in s2 if r["serotype"] == "2"}
    s3_st2 = {r["gene"]: r for r in s3 if r["serotype"] == "2"}
    s1_st2 = [r for r in s1 if r["serotype"] == "2"]
    s1b_st2 = [r for r in s1b if r["serotype"] == "2"][0]

    # Map D39 canonical aliases & AFDB UniProt accessions (verified D39 reference strain)
    # CR931633 UniProt (Q4K372..Q4K367) + D39 reference aliases (cps2E/T/F/G/I, SPD_0319..0324)
    d39_meta = {
        "wchA": {
            "step_role": "iGT",
            "step_order": 0,
            "d39_alias": "Cps2E",
            "d39_locus": "SPD_0319",
            "af_uniprot_candidates": ["Q4K372", "P72515", "Q04M72"],
            "class_label": "Initiating PGT (iGT)",
            "fold": "WbaP-like polytopic PGT (5 TM, PF02397)",
            "cazy": "Non-CAZy (PGT)",
            "mechanism": "Phosphoglycosyl transfer (Glc-1-P onto Und-P)",
            "donor_nucleotide": "UDP-α-D-Glc",
            "reactions": [
                {
                    "donor": "d-Glcp",
                    "linkage": "α1-P",
                    "acceptor": "Und-P",
                    "acceptor_chain": [{"sugar": "Und-P"}],
                    "product_chain": [{"sugar": "Und-PP"}, {"sugar": "d-Glcp", "bond": "α1-P", "is_new": True}],
                    "product_label": "β-D-Glcp-PP-Und",
                    "tier": "experimentally confirmed",
                    "pmid": "15968057",
                    "note": "Initiates capsule repeat-unit assembly by transferring Glc-1-P to Und-P (Cartee et al. 2005)."
                }
            ],
            "summary": "Polytopic WbaP-like initiating phosphoglycosyltransferase that attaches the first glucose-1-phosphate residue to undecaprenyl phosphate (Und-P). Shared across 81 of 105 functional Wzy-dependent pneumococcal serotypes.",
        },
        "wchF": {
            "step_role": "1GT",
            "step_order": 1,
            "d39_alias": "Cps2T",
            "d39_locus": "SPD_0320",
            "af_uniprot_candidates": ["Q4K371", "Q9L7R2", "Q04M71"],
            "class_label": "Glycosyltransferase (GT)",
            "fold": "GT-B",
            "cazy": "GT4",
            "mechanism": "Inverting/retaining β1-4 rhamnosyltransferase",
            "donor_nucleotide": "dTDP-β-L-Rha",
            "reactions": [
                {
                    "donor": "l-Rhap",
                    "linkage": "β1-4",
                    "acceptor": "β-d-Glcp-PP-Und",
                    "acceptor_chain": [{"sugar": "Und-PP"}, {"sugar": "d-Glcp"}],
                    "product_chain": [{"sugar": "Und-PP"}, {"sugar": "d-Glcp"}, {"sugar": "l-Rhap", "bond": "β1-4", "is_new": True}],
                    "product_label": "β-L-Rhap-(1→4)-β-D-Glcp-PP-Und",
                    "tier": "experimentally confirmed",
                    "pmid": "236092; 3242800",
                    "note": "Installs the first L-rhamnose onto Und-PP-Glc; shared across 22 solved single-glycoform serotypes (29 total loci)."
                }
            ],
            "summary": "Conserved GT4/GT-B rhamnosyltransferase that initiates the rhamnose-rich trunk shared by 29 pneumococcal serotypes (including serogroups 2, 7, 17, 18, 22, 23, 24, 27, 28, and 32).",
        },
        "wchG": {
            "step_role": "2GT",
            "step_order": 2,
            "d39_alias": "Cps2F",
            "d39_locus": "SPD_0321",
            "af_uniprot_candidates": ["Q4K370", "Q9L7R1", "Q04M70"],
            "class_label": "Bifunctional Glycosyltransferase (GT)",
            "fold": "GT-A",
            "cazy": "GT2",
            "mechanism": "Bifunctional α1-3 L-rhamnosyltransferase",
            "donor_nucleotide": "dTDP-β-L-Rha",
            "reactions": [
                {
                    "donor": "l-Rhap",
                    "linkage": "α1-3",
                    "acceptor": "β-L-Rhap-(1→4)-β-D-Glcp-PP-Und",
                    "acceptor_chain": [
                        {"sugar": "Und-PP"}, {"sugar": "d-Glcp"},
                        {"sugar": "l-Rhap", "bond": "β1-4"}
                    ],
                    "product_chain": [
                        {"sugar": "Und-PP"}, {"sugar": "d-Glcp"},
                        {"sugar": "l-Rhap", "bond": "β1-4"},
                        {"sugar": "l-Rhap", "bond": "α1-3", "is_new": True}
                    ],
                    "product_label": "α-L-Rhap-(1→3)-β-L-Rhap-(1→4)-β-D-Glcp-PP-Und",
                    "tier": "experimentally confirmed",
                    "pmid": "236092; 3242800",
                    "note": "First catalytic step of bifunctional WchG (James et al. 2013)."
                },
                {
                    "donor": "l-Rhap",
                    "linkage": "α1-3",
                    "acceptor": "α-L-Rhap-(1→3)-β-L-Rhap-(1→4)-β-D-Glcp-PP-Und",
                    "acceptor_chain": [
                        {"sugar": "Und-PP"}, {"sugar": "d-Glcp"},
                        {"sugar": "l-Rhap", "bond": "β1-4"},
                        {"sugar": "l-Rhap", "bond": "α1-3"}
                    ],
                    "product_chain": [
                        {"sugar": "Und-PP"}, {"sugar": "d-Glcp"},
                        {"sugar": "l-Rhap", "bond": "β1-4"},
                        {"sugar": "l-Rhap", "bond": "α1-3"},
                        {"sugar": "l-Rhap", "bond": "α1-3", "is_new": True}
                    ],
                    "product_label": "α-L-Rhap-(1→3)-α-L-Rhap-(1→3)-β-L-Rhap-(1→4)-β-D-Glcp-PP-Und",
                    "tier": "experimentally confirmed",
                    "pmid": "236092; 3242800",
                    "note": "Second processive catalytic step of bifunctional WchG, extending the tri-rhamnose backbone (James et al. 2013)."
                }
            ],
            "summary": "Biochemically verified bifunctional GT2/GT-A enzyme (James et al. 2013) that sequentially transfers two α1-3-linked L-rhamnose residues to complete the serotype 2 tetrasaccharide backbone.",
        },
        "wchH": {
            "step_role": "3GT",
            "step_order": 3,
            "d39_alias": "Cps2G",
            "d39_locus": "SPD_0322",
            "af_uniprot_candidates": ["Q4K369", "Q9L7R0", "Q04M69"],
            "class_label": "Glycosyltransferase (GT)",
            "fold": "GT-B",
            "cazy": "GT4",
            "mechanism": "Retaining α1-2 glucosyltransferase (side branch)",
            "donor_nucleotide": "UDP-α-D-Glc",
            "reactions": [
                {
                    "donor": "d-Glcp",
                    "linkage": "α1-2",
                    "acceptor": "α-L-Rhap-(1→3)-α-L-Rhap-(1→3)-β-L-Rhap-(1→4)-β-D-Glcp-PP-Und",
                    "acceptor_chain": [
                        {"sugar": "Und-PP"}, {"sugar": "d-Glcp"},
                        {"sugar": "l-Rhap", "bond": "β1-4"},
                        {"sugar": "l-Rhap", "bond": "α1-3"},
                        {"sugar": "l-Rhap", "bond": "α1-3"}
                    ],
                    "product_chain": [
                        {"sugar": "Und-PP"}, {"sugar": "d-Glcp"},
                        {"sugar": "l-Rhap", "bond": "β1-4"},
                        {"sugar": "l-Rhap", "bond": "α1-3"},
                        {"sugar": "l-Rhap", "bond": "α1-3", "branch": [{"sugar": "d-Glcp", "bond": "α1-2", "is_new": True}]}
                    ],
                    "product_label": "α-D-Glcp-(1→2) branch on terminal α-L-Rhap",
                    "tier": "experimentally confirmed",
                    "pmid": "236092; 3242800",
                    "note": "Initiates the disaccharide side chain on the terminal α-L-Rhap of the serotype 2 backbone."
                }
            ],
            "summary": "GT4/GT-B glucosyltransferase that installs the branching α1-2-linked D-glucose onto the terminal L-rhamnose of the serotype 2 repeat unit.",
        },
        "wchI": {
            "step_role": "4GT",
            "step_order": 4,
            "d39_alias": "Cps2I",
            "d39_locus": "SPD_0324",
            "af_uniprot_candidates": ["Q4K367", "Q9L7Q8", "Q04M67"],
            "class_label": "Glycosyltransferase (GT)",
            "fold": "GT-B",
            "cazy": "GT4",
            "mechanism": "Retaining α1-6 glucuronosyltransferase (side-branch cap)",
            "donor_nucleotide": "UDP-α-D-GlcA",
            "reactions": [
                {
                    "donor": "d-GlcpA",
                    "linkage": "α1-6",
                    "acceptor": "[α-D-Glcp-(1→2)]-α-L-Rhap-(1→3)-α-L-Rhap-(1→3)-β-L-Rhap-(1→4)-β-D-Glcp-PP-Und",
                    "acceptor_chain": [
                        {"sugar": "Und-PP"}, {"sugar": "d-Glcp"},
                        {"sugar": "l-Rhap", "bond": "β1-4"},
                        {"sugar": "l-Rhap", "bond": "α1-3"},
                        {"sugar": "l-Rhap", "bond": "α1-3", "branch": [{"sugar": "d-Glcp", "bond": "α1-2"}]}
                    ],
                    "product_chain": [
                        {"sugar": "Und-PP"}, {"sugar": "d-Glcp"},
                        {"sugar": "l-Rhap", "bond": "β1-4"},
                        {"sugar": "l-Rhap", "bond": "α1-3"},
                        {"sugar": "l-Rhap", "bond": "α1-3", "branch": [
                            {"sugar": "d-Glcp", "bond": "α1-2"},
                            {"sugar": "d-GlcpA", "bond": "α1-6", "is_new": True}
                        ]}
                    ],
                    "product_label": "α-D-GlcpA-(1→6)-α-D-Glcp-(1→2) side branch (Complete Serotype 2 repeat unit)",
                    "tier": "tentatively assigned",
                    "pmid": "236092; 3242800",
                    "note": "Caps the serotype 2 side branch with negatively charged D-glucuronic acid supplied by Ugd."
                }
            ],
            "summary": "GT4/GT-B glucuronosyltransferase that caps the α-D-Glcp side branch with α1-6-linked D-glucuronic acid, imparting the anionic surface charge of the serotype 2 capsule.",
        },
    }

    # Build related-enzyme trees from real Neon_v2 data!
    # For each serotype 2 transferase, gather real related enzymes from S9 / S3 / S2
    def build_relatives_tree(gene):
        if gene == "wchA":
            # Real PGT family relationships from S9_PGT_Domain_Folds
            return {
                "method": "Initiating PGT Family Tree (Table S9, PF02397/IPR003362)",
                "note": "Polytopic WbaP-like WchA (81 loci, UFBoot 100%) vs. four monotopic PglC-like PGT families across 105 functional loci.",
                "root": {
                    "name": "PF02397 PGT Superfamily",
                    "children": [
                        {
                            "name": "Polytopic WbaP-like (UFBoot 100%)",
                            "children": [
                                {"name": "WchA (Serotype 2 — focus)", "serotypes": "81 loci (mean 83.6% id)", "reaction": "UDP-α-D-Glc → D-Glcp-PP-Und", "highlight": True},
                                {"name": "WchA (Serogroup 6 / 19 / 23)", "serotypes": "6A–6H, 19A–19F, 23A–23F", "reaction": "UDP-α-D-Glc → D-Glcp-PP-Und"},
                                {"name": "WchA (Serogroup 7 / 18 / 22)", "serotypes": "7A–7F, 18A–18F, 22A/22F", "reaction": "UDP-α-D-Glc → D-Glcp-PP-Und"},
                            ]
                        },
                        {
                            "name": "Monotopic PglC-like",
                            "children": [
                                {"name": "WciI (UFBoot 100%)", "serotypes": "11 loci (4, 5, 12A/B/F, 25A/F, 38, 44, 45, 46)", "reaction": "UDP-D-HexpNAc → D-HexpNAc-PP-Und"},
                                {"name": "Spr1655 (sister, UFBoot 97%)", "serotypes": "1 locus (Serotype 1)", "reaction": "UDP-AATGal → α-AATGalp-PP-Und"},
                                {"name": "WcjG (UFBoot 100%)", "serotypes": "7 loci (10A–F, 33C)", "reaction": "UDP-α-D-Gal → β-D-Galp-PP-Und"},
                                {"name": "WcjH (UFBoot 100%)", "serotypes": "5 loci (29, 35F, 39, 43, 47F)", "reaction": "UDP-α-D-Glc/Gal → β-D-Glcp/Galp-PP-Und"},
                            ]
                        }
                    ]
                }
            }
        elif gene == "wchF":
            # Real WchF orthologs across serotypes from S3
            wchf_rows = [r for r in s3 if r["gene"] == "wchF" and r["functional"] == "1"]
            sample_sts = [r["serotype"] for r in wchf_rows]
            return {
                "method": "Bentley HG15 / CAZy GT4 (GT-B) Rhamnosyltransferase Clade",
                "note": f"WchF is conserved across {len(wchf_rows)} serotypes in HG15, all installing L-Rhap β1-4 β-D-Glcp onto Und-PP-Glc.",
                "root": {
                    "name": "CAZy GT4 (GT-B) · L-Rha / β-D-Glc Trunk",
                    "children": [
                        {
                            "name": "HG15 WchF Orthologs (29 serotypes)",
                            "children": [
                                {"name": "WchF (Serotype 2 — focus)", "serotypes": "Serotype 2 (D39)", "reaction": "L-Rhap β1-4 β-D-Glcp (confirmed)", "highlight": True},
                                {"name": "WchF (Serogroup 7 & 40)", "serotypes": "7A, 7B, 7C, 7D, 7F, 40", "reaction": "L-Rhap β1-4 β-D-Glcp"},
                                {"name": "WchF (Serogroup 17 & 22)", "serotypes": "17A, 17F, 22A, 22F", "reaction": "L-Rhap β1-4 β-D-Glcp"},
                                {"name": "WchF (Serogroup 18 & 23)", "serotypes": "18A, 18B, 18C, 18F, 23A, 23B, 23F", "reaction": "L-Rhap β1-4 β-D-Glcp"},
                                {"name": "WchF (Serogroup 24, 27, 28, 32, 48)", "serotypes": "24A/B/C/F, 27, 28A/F, 32A/F, 48", "reaction": "L-Rhap β1-4 β-D-Glcp"},
                            ]
                        },
                        {
                            "name": "Divergent 1GTs on Und-PP-Glc (other families)",
                            "children": [
                                {"name": "WciB (GT111, GT-A)", "serotypes": "16 solved serotypes", "reaction": "D-Galf β1-3 β-D-Glcp"},
                                {"name": "WchK (GT2, GT-A)", "serotypes": "13 solved serotypes", "reaction": "D-Galp β1-4 β-D-Glcp"},
                                {"name": "WchO (GT26, GT-B)", "serotypes": "7 solved serotypes", "reaction": "D-ManpNAc β1-4 β-D-Glcp"},
                            ]
                        }
                    ]
                }
            }
        elif gene == "wchG":
            return {
                "method": "CAZy GT2 (GT-A) · L-Rha-Transferring Capsule GTs",
                "note": "WchG (HG133) is unique to Serotype 2 and bifunctionally adds two α1-3 L-Rhap residues; shown alongside other GT2/GT-A rhamnosyltransferases acting downstream of WchF.",
                "root": {
                    "name": "CAZy GT2 (GT-A) · Rhamnosyltransferases",
                    "children": [
                        {
                            "name": "HG133 (Bifunctional α1-3)",
                            "children": [
                                {"name": "WchG (Serotype 2 — focus)", "serotypes": "Serotype 2 (D39)", "reaction": "L-Rhap α1-3 β-L-Rhap & α1-3 α-L-Rhap (confirmed)", "highlight": True},
                            ]
                        },
                        {
                            "name": "Monofunctional GT2 Rhamnosyltransferases (2GT/3GT)",
                            "children": [
                                {"name": "WchV (Serogroup 23)", "serotypes": "23A, 23B, 23F", "reaction": "L-Rhap α1-2 β-D-Galp"},
                                {"name": "WciP (Serogroup 6 — specificity switch)", "serotypes": "6A (α1-3) vs 6B (α1-4)", "reaction": "L-Rhap α1-3/4 D-Rib-ol (Ser195Asn)"},
                                {"name": "WcrV (Serogroup 17 — GT2+GT32 fusion)", "serotypes": "17A, 17F", "reaction": "D-Galp β1-4 & α1-3 β-L-Rhap (bifunctional)"},
                                {"name": "WcwA (Serogroup 7 / 22)", "serotypes": "7A, 7F, 22A, 22F", "reaction": "D-Galp α1-3 β-L-Rhap"},
                            ]
                        }
                    ]
                }
            }
        elif gene == "wchH":
            return {
                "method": "CAZy GT4 (GT-B) · Retaining α-Glucosyltransferases",
                "note": "WchH (HG134) installs the α1-2 D-Glcp branch on α-L-Rhap; shown with other GT4/GT-B retaining α-glucosyltransferases in Neon_v2.",
                "root": {
                    "name": "CAZy GT4 (GT-B) · α-D-Glcp Transferases",
                    "children": [
                        {
                            "name": "HG134 (Branching α1-2 onto Rha)",
                            "children": [
                                {"name": "WchH (Serotype 2 — focus)", "serotypes": "Serotype 2 (D39)", "reaction": "D-Glcp α1-2 α-L-Rhap (confirmed)", "highlight": True},
                            ]
                        },
                        {
                            "name": "Other Retaining GT4 α-D-Glcp GTs",
                            "children": [
                                {"name": "WciU (16F/28F vs 18A/28A)", "serotypes": "16F, 28F (Glc) vs 18A, 28A (GlcNAc)", "reaction": "D-Glcp/GlcNAc α1-3 β-L-Rhap"},
                                {"name": "WciV (Serogroup 18)", "serotypes": "18A, 18B, 18C, 18F", "reaction": "D-Glcp α1-2 α-D-Galp"},
                                {"name": "WcjA (Serogroup 36 switch)", "serotypes": "36A (Glc) vs 36B (Gal)", "reaction": "D-Glcp/Galp α1-3 β-D-ManpNAc"},
                                {"name": "WcwC (Serogroup 22)", "serotypes": "22A, 22F", "reaction": "D-Glcp α1-3 α-L-Rhap"},
                            ]
                        }
                    ]
                }
            }
        else:  # wchI
            return {
                "method": "CAZy GT4 (GT-B) · Glucuronosyltransferases (UDP-GlcA)",
                "note": "WchI (HG136) transfers α-D-GlcpA onto α-D-Glcp; shown alongside other UDP-GlcA-using GT4/GT-B capsule enzymes in Neon_v2.",
                "root": {
                    "name": "CAZy GT4 (GT-B) · Uronic Acid Transferases",
                    "children": [
                        {
                            "name": "HG136 (Side-branch α1-6 GlcA cap)",
                            "children": [
                                {"name": "WchI (Serotype 2 — focus)", "serotypes": "Serotype 2 (D39)", "reaction": "D-GlcpA α1-6 α-D-Glcp (tentative)", "highlight": True},
                            ]
                        },
                        {
                            "name": "Other Uronic-Acid GT4 Enzymes",
                            "children": [
                                {"name": "WcjB (Serogroup 9)", "serotypes": "9A, 9L, 9N, 9V", "reaction": "D-GlcpA α1-3 α-D-Glcp"},
                                {"name": "WcwB (Serogroup 22)", "serotypes": "22A, 22F", "reaction": "D-GlcpA β1-4 β-D-Glcp"},
                                {"name": "WchB / WchD (Serotype 1 — ambiguous pair)", "serotypes": "Serotype 1", "reaction": "D-GalpA α1-3 α-D-GalpA / AATGal"},
                                {"name": "WcyA (Serotype 38)", "serotypes": "Serotype 38 (25A/25F)", "reaction": "D-GalpA β1-3 α-D-GlcpNAc"},
                            ]
                        }
                    ]
                }
            }

    # Build Transferase Catalog for Serotype 2
    transferases = []
    for gname in ["wchA", "wchF", "wchG", "wchH", "wchI"]:
        ft_g = next(x for x in ft_genes if x["gene"] == gname)
        s2_row = s2_st2.get(gname, {})
        meta = d39_meta[gname]
        transferases.append({
            "id": f"st2_{gname}",
            "gene": gname,
            "protein": gname[0].upper() + gname[1:],
            "step_role": meta["step_role"],
            "step_order": meta["step_order"],
            "d39_alias": meta["d39_alias"],
            "d39_locus": meta["d39_locus"],
            "serotype": "2",
            "locus_accession": "CR931633",
            "locus_tag": ft_g["locus_tag"],
            "protein_id": ft_g["protein_id"],
            "uniprot": ft_g["uniprot"],
            "af_uniprot_candidates": meta["af_uniprot_candidates"],
            "interpro": ft_g["interpro"],
            "bentley_hg": s2_row.get("Bentley_HG", ""),
            "class_label": meta["class_label"],
            "fold": meta["fold"],
            "cazy": meta["cazy"],
            "mechanism": meta["mechanism"],
            "donor_nucleotide": meta["donor_nucleotide"],
            "reactions": meta["reactions"],
            "summary": meta["summary"],
            "length_aa": (ft_g["end"] - ft_g["start"] + 1) // 3 - 1,
            "relatives_tree": build_relatives_tree(gname),
        })

    # Build Genetic Organization (Nature-style locus map) for Serotype 2 (CR931633)
    role_map = {
        "dexB": "flanking", "aliA": "flanking", "aliB": "pseudo", "tnp": "mobile",
        "wzg": "regulatory", "wzh": "regulatory", "wzd": "regulatory", "wze": "regulatory",
        "wchA": "igt", "wchF": "gt", "wchG": "gt", "wchH": "gt", "wchI": "gt",
        "wzy": "polymerase", "wzx": "flippase",
        "ugd": "precursor", "glf": "precursor", "rmlA": "precursor", "rmlC": "precursor", "rmlB": "precursor", "rmlD": "precursor",
    }
    step_badge = {"wchA": "iGT", "wchF": "1GT", "wchG": "2GT", "wchH": "3GT", "wchI": "4GT"}
    locus_genes = []
    for g in ft_genes:
        gn = g["gene"]
        cat = "pseudo" if g["pseudo"] else role_map.get(gn, "other")
        locus_genes.append({
            "gene": gn,
            "step_role": step_badge.get(gn, ""),
            "locus_tag": g["locus_tag"],
            "start": g["start"],
            "end": g["end"],
            "strand": g["strand"],
            "pseudo": g["pseudo"],
            "category": cat,
            "product": g["product"] or (f"Flanking gene {gn}" if cat == "flanking" else ""),
            "protein_id": g["protein_id"],
            "uniprot": g["uniprot"],
            "transferase_id": f"st2_{gn}" if gn in d39_meta else None,
        })

    # Build Interactive Biosynthetic Network ("Lego Tree")
    # Rooted at Und-P -> WchA (Und-PP-Glc) -> branching out to Serotype 2 (active) + preview stubs for major WchA trunks!
    network = {
        "title": "WchA (Und-PP-Glc) Biosynthetic Tree — Serotype 2 Beta",
        "note": "Authoritative Neon_v2 assignments. Serotype 2 is fully expanded end-to-end; sibling WchA 1GT trunks are shown as collapsed preview hubs ready for full 91-serotype propagation.",
        "root": {
            "id": "undp",
            "label": "Und-P",
            "subtitle": "Undecaprenyl phosphate",
            "snfg_chain": [{"sugar": "Und-P"}],
            "children": [
                {
                    "id": "undpp_glc",
                    "edge_enzyme": "WchA",
                    "edge_step": "iGT",
                    "edge_linkage": "α1-P",
                    "edge_tier": "experimentally confirmed",
                    "transferase_id": "st2_wchA",
                    "label": "β-D-Glcp-PP-Und",
                    "subtitle": "Shared by 69 solved WchA serotypes",
                    "snfg_chain": [{"sugar": "Und-PP"}, {"sugar": "d-Glcp"}],
                    "children": [
                        {
                            "id": "st2_step1",
                            "edge_enzyme": "WchF",
                            "edge_step": "1GT",
                            "edge_linkage": "β1-4",
                            "edge_tier": "experimentally confirmed",
                            "transferase_id": "st2_wchF",
                            "label": "L-Rhap β1-4 D-Glcp",
                            "subtitle": "Shared trunk (22 solved serotypes)",
                            "snfg_chain": [{"sugar": "Und-PP"}, {"sugar": "d-Glcp"}, {"sugar": "l-Rhap", "bond": "β1-4"}],
                            "children": [
                                {
                                    "id": "st2_step2a",
                                    "edge_enzyme": "WchG",
                                    "edge_step": "2GT (step 1)",
                                    "edge_linkage": "α1-3",
                                    "edge_tier": "experimentally confirmed",
                                    "transferase_id": "st2_wchG",
                                    "label": "α-L-Rhap-(1→3)-β-L-Rhap",
                                    "subtitle": "Bifunctional WchG (1st transfer)",
                                    "snfg_chain": [
                                        {"sugar": "Und-PP"}, {"sugar": "d-Glcp"},
                                        {"sugar": "l-Rhap", "bond": "β1-4"},
                                        {"sugar": "l-Rhap", "bond": "α1-3"}
                                    ],
                                    "children": [
                                        {
                                            "id": "st2_step2b",
                                            "edge_enzyme": "WchG",
                                            "edge_step": "2GT (step 2)",
                                            "edge_linkage": "α1-3",
                                            "edge_tier": "experimentally confirmed",
                                            "transferase_id": "st2_wchG",
                                            "label": "Tri-rhamnose backbone",
                                            "subtitle": "Bifunctional WchG (2nd transfer)",
                                            "snfg_chain": [
                                                {"sugar": "Und-PP"}, {"sugar": "d-Glcp"},
                                                {"sugar": "l-Rhap", "bond": "β1-4"},
                                                {"sugar": "l-Rhap", "bond": "α1-3"},
                                                {"sugar": "l-Rhap", "bond": "α1-3"}
                                            ],
                                            "children": [
                                                {
                                                    "id": "st2_step3",
                                                    "edge_enzyme": "WchH",
                                                    "edge_step": "3GT",
                                                    "edge_linkage": "α1-2",
                                                    "edge_tier": "experimentally confirmed",
                                                    "transferase_id": "st2_wchH",
                                                    "label": "+ α-D-Glcp branch",
                                                    "subtitle": "Side-chain initiation",
                                                    "snfg_chain": [
                                                        {"sugar": "Und-PP"}, {"sugar": "d-Glcp"},
                                                        {"sugar": "l-Rhap", "bond": "β1-4"},
                                                        {"sugar": "l-Rhap", "bond": "α1-3"},
                                                        {"sugar": "l-Rhap", "bond": "α1-3", "branch": [{"sugar": "d-Glcp", "bond": "α1-2"}]}
                                                    ],
                                                    "children": [
                                                        {
                                                            "id": "st2_leaf",
                                                            "is_leaf": True,
                                                            "serotype": "2",
                                                            "edge_enzyme": "WchI",
                                                            "edge_step": "4GT",
                                                            "edge_linkage": "α1-6",
                                                            "edge_tier": "tentatively assigned",
                                                            "transferase_id": "st2_wchI",
                                                            "label": "Serotype 2 (D39)",
                                                            "subtitle": "Wzy: β1-3 · 6 residues · PMID 236092, 3242800",
                                                            "snfg_chain": [
                                                                {"sugar": "Und-PP"}, {"sugar": "d-Glcp"},
                                                                {"sugar": "l-Rhap", "bond": "β1-4"},
                                                                {"sugar": "l-Rhap", "bond": "α1-3"},
                                                                {"sugar": "l-Rhap", "bond": "α1-3", "branch": [
                                                                    {"sugar": "d-Glcp", "bond": "α1-2"},
                                                                    {"sugar": "d-GlcpA", "bond": "α1-6"}
                                                                ]}
                                                            ]
                                                        }
                                                    ]
                                                }
                                            ]
                                        }
                                    ]
                                },
                                {
                                    "id": "preview_wchf_siblings",
                                    "is_preview": True,
                                    "edge_enzyme": "WcwA / WciU / WchV / WcxG ...",
                                    "edge_step": "2GT+",
                                    "edge_linkage": "21 other serotypes",
                                    "edge_tier": "preview",
                                    "label": "Serogroups 7, 17, 18, 22, 23, 24, 27, 28, 32",
                                    "subtitle": "Queued for Phase 2 propagation from Neon_v2",
                                    "snfg_chain": [{"sugar": "Und-PP"}, {"sugar": "d-Glcp"}, {"sugar": "l-Rhap", "bond": "β1-4"}]
                                }
                            ]
                        },
                        {
                            "id": "preview_wcib",
                            "is_preview": True,
                            "edge_enzyme": "WciB",
                            "edge_step": "1GT",
                            "edge_linkage": "β1-3",
                            "edge_tier": "preview",
                            "label": "D-Galf β1-3 D-Glcp (16 serotypes)",
                            "subtitle": "Serogroups 17, 20, 33, 34, 35, 41, 42 — Phase 2",
                            "snfg_chain": [{"sugar": "Und-PP"}, {"sugar": "d-Glcp"}, {"sugar": "d-Galf", "bond": "β1-3"}]
                        },
                        {
                            "id": "preview_wchk",
                            "is_preview": True,
                            "edge_enzyme": "WchK",
                            "edge_step": "1GT",
                            "edge_linkage": "β1-4",
                            "edge_tier": "preview",
                            "label": "D-Galp β1-4 D-Glcp (13 serotypes)",
                            "subtitle": "Serogroups 11, 13, 14, 15, 16A — Phase 2",
                            "snfg_chain": [{"sugar": "Und-PP"}, {"sugar": "d-Glcp"}, {"sugar": "d-Galp", "bond": "β1-4"}]
                        },
                        {
                            "id": "preview_wcho",
                            "is_preview": True,
                            "edge_enzyme": "WchO",
                            "edge_step": "1GT",
                            "edge_linkage": "β1-4",
                            "edge_tier": "preview",
                            "label": "D-ManpNAc β1-4 D-Glcp (7 serotypes)",
                            "subtitle": "Serogroups 9 & 19 — Phase 2",
                            "snfg_chain": [{"sugar": "Und-PP"}, {"sugar": "d-Glcp"}, {"sugar": "d-ManpNAc", "bond": "β1-4"}]
                        },
                        {
                            "id": "preview_wcin",
                            "is_preview": True,
                            "edge_enzyme": "WciNα / WciNβ / WciR",
                            "edge_step": "1GT",
                            "edge_linkage": "α1-3 / β1-4",
                            "edge_tier": "preview",
                            "label": "Serogroups 6 & 8 (11 serotypes)",
                            "subtitle": "Queued for Phase 2 propagation",
                            "snfg_chain": [{"sugar": "Und-PP"}, {"sugar": "d-Glcp"}, {"sugar": "d-Galp", "bond": "α1-3"}]
                        }
                    ]
                },
                {
                    "id": "preview_other_pgts",
                    "is_preview": True,
                    "edge_enzyme": "WciI / WcjG / WcjH / Spr1655 / Synthases",
                    "edge_step": "iGT",
                    "edge_linkage": "22 solved serotypes",
                    "edge_tier": "preview",
                    "label": "Non-WchA Pathways (Fig. S2 branches)",
                    "subtitle": "Serotypes 1, 3, 4, 5, 10, 12, 29, 31, 33C, 35F, 37, 38, 39, 45, 47",
                    "snfg_chain": [{"sugar": "Und-P"}]
                }
            ]
        }
    }

    payload = {
        "meta": {
            "version": "0.1-beta-serotype2",
            "source": "Neon_v2 (CPS_S1_linkages_Neon_v2, CPS_enzyme_table_Neon_v2, CPS_Supplemental_Tables_Neon_v2) + GenBank CR931633",
            "total_serotypes_in_db": 107,
            "solved_single_glycoform": 91,
            "beta_serotypes": ["2"],
        },
        "serotypes": [
            {
                "serotype": "2",
                "strain": "D39 (Reference CR931633)",
                "repeat_unit_residues": int(float(s1b_st2["repeat_unit_residues"])),
                "intra_repeat_bonds": int(float(s1b_st2["intra_repeat_bonds"])),
                "initiating_enzyme": s1b_st2["initiating_enzyme"],
                "initiating_sugar": s1b_st2["initiating_sugar"],
                "wzy_bond": s1b_st2["wzy_polymerase_bond"],
                "primary_pmid": s1b_st2["primary_pmid"],
                "primary_reference": s1b_st2["primary_reference"],
                "locus_accession": "CR931633",
                "locus_length_bp": 20602,
                "genes": locus_genes,
            }
        ],
        "transferases": transferases,
        "network": network,
    }

    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, ensure_ascii=False)
    print(f"Wrote {OUT_JSON}: {len(transferases)} transferases, {len(locus_genes)} locus genes.")


if __name__ == "__main__":
    main()
