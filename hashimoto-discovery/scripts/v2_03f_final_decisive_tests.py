import os
import io
import gzip
import time
import struct
import socket
import requests
import numpy as np
import pandas as pd
import urllib3.util.connection as urllib3_cn

try:
    urllib3_cn.allowed_gai_family = lambda: socket.AF_INET
except Exception:
    pass

os.makedirs("results/v2_audit", exist_ok=True)
os.makedirs("data/snapshots", exist_ok=True)
SESS = requests.Session()

def reg2bins(beg, end):
    end = max(beg, end - 1)
    bins = [0]
    for shift, base in [(26, 1), (23, 9), (20, 73), (17, 585), (14, 4681)]:
        for k in range(base + (beg >> shift), base + 1 + (end >> shift)):
            bins.append(k)
    return bins

def parse_tbi(raw_tbi_gz):
    data = gzip.decompress(raw_tbi_gz)
    off = 4
    n_ref, fmt, col_seq, col_beg, col_end, meta, skip, l_nm = struct.unpack_from("<8i", data, off)
    off += 32
    names = [n.decode("utf-8") for n in data[off:off+l_nm].split(b"\x00") if n]
    off += l_nm
    refs = {}
    for i in range(n_ref):
        n_bin = struct.unpack_from("<i", data, off)[0]; off += 4
        bdict = {}
        for _ in range(n_bin):
            bid, n_cnk = struct.unpack_from("<Ii", data, off); off += 8
            cnks = []
            for _ in range(n_cnk):
                cb, ce = struct.unpack_from("<QQ", data, off); off += 16
                cnks.append((cb, ce))
            bdict[bid] = cnks
        n_intv = struct.unpack_from("<i", data, off)[0]; off += 4
        ioff = struct.unpack_from(f"<{n_intv}Q", data, off) if n_intv > 0 else ()
        off += 8 * n_intv
        refs[names[i]] = (bdict, ioff)
    return refs

def decode_bgzf_blocks(buf):
    out, pos, n = [], 0, len(buf)
    while pos + 18 <= n:
        if buf[pos:pos+4] != b"\x1f\x8b\x08\x04":
            break
        xlen = struct.unpack_from("<H", buf, pos + 10)[0]
        if pos + 12 + xlen > n:
            break
        bsize, sub, end_x = None, pos + 12, pos + 12 + xlen
        while sub + 4 <= end_x:
            si1, si2, slen = struct.unpack_from("<BBH", buf, sub)
            if si1 == 66 and si2 == 67 and slen == 2:
                bsize = struct.unpack_from("<H", buf, sub + 4)[0]
                break
            sub += 4 + slen
        if bsize is None or pos + bsize + 1 > n:
            break
        out.append(gzip.decompress(buf[pos:pos + bsize + 1]))
        pos += bsize + 1
    return b"".join(out)

def tabix_lookup_snps(gz_url, targets):
    """Fetch exact SNP rows from a remote BGZF+tabix GWAS via HTTPS byte-range."""
    rt = SESS.get(gz_url + ".tbi", timeout=60)
    rt.raise_for_status()
    refs = parse_tbi(rt.content)
    rh = SESS.get(gz_url, headers={"Range": "bytes=0-32767"}, timeout=45)
    rh.raise_for_status()
    hdr = decode_bgzf_blocks(rh.content).decode("utf-8", errors="ignore").splitlines()[0].lstrip("#").split("\t")

    found = {}
    for label, chrom, pos in targets:
        cname = chrom if chrom in refs else (f"chr{chrom}" if f"chr{chrom}" in refs else None)
        if not cname:
            continue
        bdict, ioff = refs[cname]
        idx_i = (pos - 1) >> 14
        min_voff = ioff[idx_i] if idx_i < len(ioff) else 0
        cnks = []
        for b in reg2bins(pos - 1, pos + 1):
            for cb, ce in bdict.get(b, []):
                if ce > min_voff:
                    cnks.append((cb >> 16, (ce >> 16) + 65536))
        if not cnks:
            continue
        cnks.sort()
        s, e = cnks[0][0], cnks[0][1]
        rr = SESS.get(gz_url, headers={"Range": f"bytes={s}-{e}"}, timeout=60)
        rr.raise_for_status()
        txt = decode_bgzf_blocks(rr.content).decode("utf-8", errors="ignore")
        pos_str = str(pos)
        for line in txt.splitlines():
            parts = line.split("\t")
            if len(parts) == len(hdr) and parts[1] == pos_str:
                found[label] = dict(zip(hdr, parts))
                break
    return found

# ==============================================================================
# TEST 1: FINNGEN R12 CROSS-DISEASE SPECIFICITY (GRAVES, HYPERTHY, AUTOIMMUNE, CV)
# ==============================================================================
print("=== TEST 1: FINNGEN R12 CROSS-DISEASE SPECIFICITY (GRAVES vs HT vs AUTOIMMUNE vs CV) ===", flush=True)
mf_txt = SESS.get("https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_manifest.tsv", timeout=45).text
df_mf = pd.read_csv(io.StringIO(mf_txt), sep="\t")
print("  Manifest columns:", df_mf.columns.tolist(), flush=True)
id_col   = next((c for c in df_mf.columns if "phenocode" in c.lower()), df_mf.columns[0])
name_col = next((c for c in df_mf.columns if any(k in c.lower() for k in ("name", "pheno")) and c != id_col), id_col)
case_col = next(c for c in df_mf.columns if "case" in c.lower())
ctrl_col = next(c for c in df_mf.columns if "control" in c.lower())
url_col  = next(c for c in df_mf.columns if "https" in c.lower() or "url" in c.lower())

WANT_CODES = [
    "E4_HYTHY_AI_STRICT", "E4_GRAVES_STRICT", "E4_THYROTOX", "E4_THYROIDIT",
    "T1D_STRICT", "M13_RHEUMA", "K11_UC_STRICT2", "K11_CD_STRICT2",
    "G6_MS", "M13_SLE", "L12_PSORIASIS", "I9_HYPTENS", "I9_HEARTFAIL"
]
SNPS = [
    ("NR3C2_rs28435578", "4", 148725386),
    ("S1PR4_rs61731111", "19", 3179519),
]

fg_x_rows = []
for code in WANT_CODES:
    sub_m = df_mf[df_mf[id_col] == code]
    if sub_m.empty:
        continue
    r = sub_m.iloc[0]
    url = str(r[url_col]).strip()
    try:
        hits = tabix_lookup_snps(url, SNPS)
        for lbl, _, _ in SNPS:
            h = hits.get(lbl)
            if h:
                b = float(h["beta"])
                se = float(h["sebeta"])
                pv = float(h["pval"])
                fg_x_rows.append({
                    "variant": lbl, "phenocode": code,
                    "phenotype": str(r[name_col])[:42],
                    "n_cases": int(r[case_col]), "n_ctrls": int(r[ctrl_col]),
                    "ref_alt": f"{h['ref']}/{h['alt']}",
                    "beta": round(b, 4), "se": round(se, 4),
                    "OR": round(float(np.exp(b)), 3),
                    "CI_95": f"[{np.exp(b - 1.96*se):.3f}-{np.exp(b + 1.96*se):.3f}]",
                    "pval": f"{pv:.2e}",
                })
        print(f"  Fetched {code:20s} (cases={int(r[case_col]):>7,d})", flush=True)
    except Exception as e:
        print(f"  [Skip {code}: {e}]", flush=True)

df_fg_x = pd.DataFrame(fg_x_rows)
df_fg_x.to_csv("results/v2_audit/finngen_r12_cross_disease_specificity.csv", index=False)
for lbl in ["NR3C2_rs28435578", "S1PR4_rs61731111"]:
    print(f"\n--- FinnGen R12 Cross-Disease Profile: {lbl} ---", flush=True)
    sub = df_fg_x[df_fg_x["variant"] == lbl].copy()
    print(sub.drop(columns=["variant"]).to_string(index=False), flush=True)

# ==============================================================================
# TEST 2: ALL 49 GTEx v8 TISSUES FOR NR3C2 (rs28435578) + ALL 4q31.23 CIS-GENES
# ==============================================================================
print("\n=== TEST 2A: ALL 49 GTEx v8 TISSUES FOR NR3C2 (rs28435578) ===", flush=True)
tis_resp = SESS.get("https://gtexportal.org/api/v2/dataset/tissueSiteDetail", params={"datasetId": "gtex_v8", "itemsPerPage": 100}, timeout=30).json()
all_tissues = [x["tissueSiteDetailId"] for x in tis_resp.get("data", []) if x.get("eqtlSampleSummary", {}).get("totalCount", 0) >= 70]
print(f"  Querying {len(all_tissues)} GTEx v8 eQTL tissues for NR3C2 (rs28435578)...", flush=True)

t49_rows = []
for tis in sorted(all_tissues):
    try:
        r = SESS.get(
            "https://gtexportal.org/api/v2/association/dyneqtl",
            params={"gencodeId": "ENSG00000151623.14", "variantId": "chr4_148725386_T_C_b38", "tissueSiteDetailId": tis, "datasetId": "gtex_v8"},
            timeout=25,
        )
        if r.status_code == 200:
            d = r.json()
            t49_rows.append({
                "tissue": tis,
                "nes": round(float(d.get("nes", np.nan)), 4),
                "t_stat": round(float(d.get("tStatistic", np.nan)), 3),
                "p_val": float(d.get("pValue", np.nan)),
            })
        time.sleep(0.08)
    except Exception:
        pass

df_t49 = pd.DataFrame(t49_rows).sort_values("p_val")
df_t49["bonf_sig_49"] = df_t49["p_val"] < (0.05 / max(len(df_t49), 1))
df_t49["p_str"] = df_t49["p_val"].map(lambda x: f"{x:.2e}")
df_t49.to_csv("results/v2_audit/gtex_v8_nr3c2_all49_tissues.csv", index=False)
print(f"  Completed {len(df_t49)} tissues | Bonferroni-significant (p < {0.05/max(len(df_t49),1):.4f}): {int(df_t49['bonf_sig_49'].sum())} / {len(df_t49)}", flush=True)
print("  Top 10 tissues by p-value:", flush=True)
print(df_t49.head(10)[["tissue", "nes", "t_stat", "p_str", "bonf_sig_49"]].to_string(index=False), flush=True)

print("\n=== TEST 2B: ALL CIS-GENES (±1 Mb of chr4:148,725,386) IN GTEx v8 THYROID ===", flush=True)
ens_genes = SESS.get(
    "https://rest.ensembl.org/overlap/region/human/4:147725386-149725386",
    params={"feature": "gene"}, headers={"Accept": "application/json"}, timeout=30
).json()
cis_rows = []
for g in ens_genes:
    bt = g.get("biotype", "")
    if bt not in ("protein_coding", "lncRNA", "antisense"):
        continue
    sym = g.get("external_name") or g.get("id")
    ensg = g.get("id")
    dist = 0 if g["start"] <= 148725386 <= g["end"] else min(abs(148725386 - g["start"]), abs(148725386 - g["end"]))
    # Resolve GTEx v8 gencodeId
    gr = SESS.get("https://gtexportal.org/api/v2/reference/gene", params={"geneId": ensg, "genomeBuild": "GRCh38/hg38"}, timeout=20).json()
    hits = gr.get("data", [])
    if not hits:
        cis_rows.append({"gene": sym, "ensg": ensg, "biotype": bt, "dist_bp": dist, "gtex_v8_status": "not_in_gtex_v8", "nes": np.nan, "p_val": np.nan})
        continue
    gid = hits[0]["gencodeId"]
    dr = SESS.get(
        "https://gtexportal.org/api/v2/association/dyneqtl",
        params={"gencodeId": gid, "variantId": "chr4_148725386_T_C_b38", "tissueSiteDetailId": "Thyroid", "datasetId": "gtex_v8"},
        timeout=20,
    )
    if dr.status_code == 200:
        dd = dr.json()
        cis_rows.append({"gene": sym, "ensg": gid, "biotype": bt, "dist_bp": dist, "gtex_v8_status": "tested", "nes": round(float(dd["nes"]), 4), "p_val": float(dd["pValue"])})
    else:
        cis_rows.append({"gene": sym, "ensg": gid, "biotype": bt, "dist_bp": dist, "gtex_v8_status": f"not_expressed_or_{dr.status_code}", "nes": np.nan, "p_val": np.nan})
    time.sleep(0.08)

df_cis_g = pd.DataFrame(cis_rows).sort_values(["p_val", "dist_bp"], na_position="last")
df_cis_g.to_csv("results/v2_audit/gtex_v8_4q31_all_cis_genes_thyroid.csv", index=False)
print(df_cis_g.to_string(index=False), flush=True)

# ==============================================================================
# TEST 3: WHITE ET AL. (NAT GENET 2026) LYMPHOCYTIC THYROIDITIS (GCST90627771)
# ==============================================================================
print("\n=== TEST 3: WHITE ET AL. (NAT GENET FEB 2026) HASHIMOTO'S GWAS (GCST90627771) CHECK ===", flush=True)
local_g2 = "data/raw/GCST90627771.h.tsv.gz"
if os.path.exists(local_g2) and os.path.getsize(local_g2) > 100_000_000:
    print(f"  Found local {local_g2} ({os.path.getsize(local_g2)/(1024*1024):.1f} MB); scanning exact target positions...", flush=True)
    with gzip.open(local_g2, "rt") as f:
        hdr = f.readline().strip().split("\t")
        c_ch = next(i for i, c in enumerate(hdr) if c in ("chromosome", "hm_chrom"))
        c_ps = next(i for i, c in enumerate(hdr) if c in ("base_pair_location", "hm_pos"))
        for line in f:
            parts = line.split("\t")
            ch = parts[c_ch].replace("chr", "")
            ps = parts[c_ps]
            if (ch == "4" and ps == "148725386") or (ch == "19" and ps == "3179519"):
                d = dict(zip(hdr, [x.strip() for x in parts]))
                print(f"  HIT chr{ch}:{ps} -> rsid={d.get('rsid', d.get('hm_rsid'))} | EA/OA={d.get('effect_allele')}/{d.get('other_allele')} | beta={d.get('beta')} | se={d.get('standard_error')} | p={d.get('p_value')}", flush=True)
else:
    print("  Checking Open Targets v4 for GCST90627771 (White et al. 2026 Lymphocytic Thyroiditis)...", flush=True)
    ot_q = """
    query CheckWhite($vid: String!) {
      variant(variantId: $vid) {
        credibleSets(page: {index: 0, size: 100}) {
          rows {
            study { id traitFromSource nCases nSamples }
            beta standardError pValueMantissa pValueExponent
          }
        }
      }
    }
    """
    for lbl, vid in [("NR3C2_rs28435578", "4_148725386_T_C"), ("S1PR4_rs61731111", "19_3179519_C_T")]:
        res = SESS.post("https://api.platform.opentargets.org/api/v4/graphql", json={"query": ot_q, "variables": {"vid": vid}}, timeout=40).json()
        for row in (res.get("data", {}).get("variant") or {}).get("credibleSets", {}).get("rows", []):
            st = row.get("study") or {}
            sid = str(st.get("id", ""))
            if any(k in sid for k in ["GCST906277", "GCST908373"]) or any(k in str(st.get("traitFromSource", "")).lower() for k in ["graves", "hyperthy", "hashimoto", "lymphocytic", "thyroiditis", "type 1", "rheumatoid", "ulcerative", "sclerosis"]):
                print(f"  [OT {lbl}] {sid} | nCases={st.get('nCases')} | beta={row.get('beta')} | se={row.get('standardError')} | p={row.get('pValueMantissa')}e{row.get('pValueExponent')} | {st.get('traitFromSource')}", flush=True)
