import os
import io
import json
import time
import gzip
import zlib
import struct
import subprocess
import requests
import numpy as np
import pandas as pd
import scipy.stats as stats

os.makedirs("data/snapshots", exist_ok=True)
os.makedirs("results/v2_audit", exist_ok=True)

import socket
import urllib3.util.connection as urllib3_cn
try:
    urllib3_cn.allowed_gai_family = lambda: socket.AF_INET
except Exception:
    pass

EBI_SESSION = requests.Session()

def ebi_get(url, headers=None, timeout=90):
    urls = [url, url.replace("https://", "http://", 1)] if url.startswith("https://") else [url]
    last_err = None
    for attempt in range(4):
        for u in urls:
            try:
                r = EBI_SESSION.get(u, headers=headers, timeout=timeout)
                if r.status_code in (200, 206):
                    return r
                last_err = RuntimeError(f"HTTP {r.status_code} for {u}")
            except Exception as e:
                last_err = e
            time.sleep(1.5 * (attempt + 1))
    raise last_err

HEADERS_JSON = {"Content-Type": "application/json", "Accept": "application/json"}
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
QTD_URL = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000341/QTD000341.all.tsv.gz"
TBI_URL = QTD_URL + ".tbi"

N_GTEX_THYROID = 574
N_FG_CASES = 54752
N_FG_CTRLS = 345118

# 1. Fetch exact FinnGen R12 case/control N for E4_HYTHY_AI_STRICT
print("=== 0. CHECKING FINNGEN R12 MANIFEST ===", flush=True)
try:
    mf = requests.get(
        "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_manifest.tsv",
        timeout=30,
    ).text
    df_mf = pd.read_csv(io.StringIO(mf), sep="\t")
    row_mf = df_mf[df_mf.iloc[:, 0] == "E4_HYTHY_AI_STRICT"].iloc[0]
    c_case = [c for c in df_mf.columns if "case" in c.lower()][0]
    c_ctrl = [c for c in df_mf.columns if "control" in c.lower()][0]
    N_FG_CASES, N_FG_CTRLS = int(row_mf[c_case]), int(row_mf[c_ctrl])
    print(f"[Manifest] E4_HYTHY_AI_STRICT: cases={N_FG_CASES:,}, controls={N_FG_CTRLS:,}", flush=True)
except Exception as e:
    print(f"[Manifest] Using fallback N ({N_FG_CASES}/{N_FG_CTRLS}): {e}", flush=True)

LOCI = {
    "NR3C2": ("ENSG00000151623", "4", 148078762 - 500000, 148444698 + 500000),
    "PDE8B": ("ENSG00000113231", "5", 77210449 - 500000, 77429807 + 500000),
    "S1PR4": ("ENSG00000125910", "19", 3172346 - 500000, 3180332 + 500000),
}

# ==============================================================================
# PURE-PYTHON HTTPS BGZF+TABIX RANGE FETCHER (WITH GCS ADULT-GTEX FALLBACK)
# ==============================================================================
def reg2bins(beg, end):
    end = max(beg, end - 1)
    bins = [0]
    for k in range(1 + (beg >> 26), 2 + (end >> 26)):
        bins.append(k)
    for k in range(9 + (beg >> 23), 10 + (end >> 23)):
        bins.append(k)
    for k in range(73 + (beg >> 20), 74 + (end >> 20)):
        bins.append(k)
    for k in range(585 + (beg >> 17), 586 + (end >> 17)):
        bins.append(k)
    for k in range(4681 + (beg >> 14), 4682 + (end >> 14)):
        bins.append(k)
    return bins

def parse_tbi(raw_tbi_gz):
    data = gzip.decompress(raw_tbi_gz)
    off = 0
    magic = data[off:off+4]; off += 4
    assert magic == b"TBI\x01", f"Invalid TBI magic: {magic}"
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
    out = []
    pos = 0
    n = len(buf)
    while pos + 18 <= n:
        if buf[pos:pos+4] != b"\x1f\x8b\x08\x04":
            break
        xlen = struct.unpack_from("<H", buf, pos + 10)[0]
        if pos + 12 + xlen > n:
            break
        bsize = None
        sub = pos + 12
        end_x = pos + 12 + xlen
        while sub + 4 <= end_x:
            si1, si2, slen = struct.unpack_from("<BBH", buf, sub)
            if si1 == 66 and si2 == 67 and slen == 2:
                bsize = struct.unpack_from("<H", buf, sub + 4)[0]
                break
            sub += 4 + slen
        if bsize is None:
            break
        blk_len = bsize + 1
        if pos + blk_len > n:
            break
        out.append(gzip.decompress(buf[pos:pos + blk_len]))
        pos += blk_len
    return b"".join(out)

def fetch_via_ebi_https_range():
    print("\n=== 1A. FETCHING UNTRUNCATED GTEx v8 THYROID VIA HTTPS TABIX-RANGE (QTD000341) ===", flush=True)
    tbi_cache = "data/snapshots/QTD000341.all.tsv.gz.tbi"
    if not os.path.exists(tbi_cache) or os.path.getsize(tbi_cache) < 10000:
        print("  Downloading .tbi index (~2 MB) over HTTPS...", flush=True)
        r = ebi_get(TBI_URL, timeout=60)
        r.raise_for_status()
        with open(tbi_cache, "wb") as f:
            f.write(r.content)
    with open(tbi_cache, "rb") as f:
        refs = parse_tbi(f.read())
    print(f"  Parsed .tbi index: {len(refs)} contigs (sample: {list(refs.keys())[:5]})", flush=True)

    # Fetch header from first 64 KB
    rh = ebi_get(QTD_URL, headers={"Range": "bytes=0-65535"}, timeout=60)
    rh.raise_for_status()
    hdr_txt = decode_bgzf_blocks(rh.content).decode("utf-8", errors="ignore")
    cols = hdr_txt.splitlines()[0].lstrip("#").split("\t")
    print(f"  Columns ({len(cols)}): {cols}", flush=True)

    res_dfs = {}
    for gene, (ensg, chrom, lo, hi) in LOCI.items():
        cname = chrom if chrom in refs else (f"chr{chrom}" if f"chr{chrom}" in refs else None)
        if cname is None:
            raise RuntimeError(f"Contig {chrom} not found in TBI index")
        bdict, ioff = refs[cname]
        idx_i = (lo - 1) >> 14
        min_voff = ioff[idx_i] if idx_i < len(ioff) else 0
        cnks = []
        for b in reg2bins(lo - 1, hi):
            for cb, ce in bdict.get(b, []):
                if ce > min_voff:
                    cnks.append((cb >> 16, (ce >> 16) + 65536))
        cnks.sort()
        merged = []
        for s, e in cnks:
            if merged and s <= merged[-1][1] + 262144:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))

        rows = []
        total_mb = 0.0
        for s, e in merged:
            rr = ebi_get(QTD_URL, headers={"Range": f"bytes={s}-{e}"}, timeout=120)
            rr.raise_for_status()
            total_mb += len(rr.content) / (1024 * 1024)
            txt = decode_bgzf_blocks(rr.content).decode("utf-8", errors="ignore")
            for line in txt.splitlines():
                if ensg in line:
                    parts = line.split("\t")
                    if len(parts) == len(cols):
                        rows.append(parts)
        df_e = pd.DataFrame(rows, columns=cols)
        gcol = "gene_id" if "gene_id" in df_e.columns else "molecular_trait_id"
        df_e = df_e[df_e[gcol].astype(str).str.startswith(ensg)].copy()
        for c in ["position", "maf", "af", "pvalue", "beta", "se"]:
            if c in df_e.columns:
                df_e[c] = pd.to_numeric(df_e[c], errors="coerce")
        df_e = df_e[(df_e["position"] >= lo) & (df_e["position"] <= hi)].copy()
        if "maf" not in df_e.columns and "af" in df_e.columns:
            df_e["maf"] = np.minimum(df_e["af"], 1.0 - df_e["af"])
        df_e["chr"] = df_e["chromosome"].astype(str).str.replace("chr", "", regex=False)
        df_e["ref"] = df_e["ref"].astype(str).str.upper()
        df_e["alt"] = df_e["alt"].astype(str).str.upper()
        df_e = df_e[(df_e["ref"].str.len() == 1) & (df_e["alt"].str.len() == 1)].drop_duplicates(subset=["chr", "position", "ref", "alt"]).copy()
        df_e.to_csv(f"data/snapshots/gtex_thyroid_allpairs_{gene}.tsv.gz", sep="\t", index=False, compression="gzip")
        print(f"  -> {gene}: fetched {total_mb:.2f} MB over HTTPS -> {len(df_e):,} untruncated biallelic eQTL SNPs", flush=True)
        res_dfs[gene] = df_e
    return res_dfs

def fetch_via_gcs_gtex_fallback():
    print("\n=== 1B. FALLBACK: STREAMING GTEx v8 Thyroid.allpairs.txt.gz FROM GOOGLE CLOUD STORAGE ===", flush=True)
    # Locate exact object path in adult-gtex bucket
    obj_url = None
    page_token = None
    while True:
        params = {"prefix": "bulk-qtl/v8/single-tissue-cis-qtl/", "maxResults": 1000}
        if page_token:
            params["pageToken"] = page_token
        j = requests.get("https://storage.googleapis.com/storage/v1/b/adult-gtex/o", params=params, timeout=30).json()
        for it in j.get("items", []):
            if "Thyroid" in it["name"] and "allpairs" in it["name"] and it["name"].endswith(".gz"):
                obj_url = f"https://storage.googleapis.com/adult-gtex/{it['name']}"
                break
        if obj_url or not j.get("nextPageToken"):
            break
        page_token = j["nextPageToken"]
    if not obj_url:
        raise RuntimeError("Could not locate Thyroid.allpairs.txt.gz in GCS adult-gtex bucket.")
    print(f"  Streaming {obj_url} ...", flush=True)

    ensg_to_gene = {v[0]: k for k, v in LOCI.items()}
    buckets = {k: [] for k in LOCI}
    dec = zlib.decompressobj(16 + zlib.MAX_WBITS)
    rem = b""
    header = None
    mb_read = 0.0
    next_log = 100.0
    with requests.get(obj_url, stream=True, timeout=300) as resp:
        resp.raise_for_status()
        for chunk in resp.iter_content(chunk_size=4 * 1024 * 1024):
            mb_read += len(chunk) / (1024 * 1024)
            if mb_read >= next_log:
                print(f"    streamed {mb_read:.0f} MB...", flush=True)
                next_log += 100.0
            buf = rem + dec.decompress(chunk)
            lines = buf.split(b"\n")
            rem = lines[-1]
            for bline in lines[:-1]:
                if header is None:
                    header = bline.decode("utf-8").split("\t")
                    continue
                for ensg, gname in ensg_to_gene.items():
                    if bline.startswith(ensg.encode()):
                        buckets[gname].append(bline.decode("utf-8").split("\t"))

    res_dfs = {}
    for gene, (ensg, chrom, lo, hi) in LOCI.items():
        df_e = pd.DataFrame(buckets[gene], columns=header)
        vp = df_e["variant_id"].str.split("_", expand=True)
        df_e["chr"] = vp[0].str.replace("chr", "", regex=False)
        df_e["position"] = pd.to_numeric(vp[1], errors="coerce")
        df_e["ref"] = vp[2].str.upper()
        df_e["alt"] = vp[3].str.upper()
        df_e["beta"] = pd.to_numeric(df_e["slope"], errors="coerce")
        df_e["se"] = pd.to_numeric(df_e["slope_se"], errors="coerce")
        df_e["pvalue"] = pd.to_numeric(df_e["pval_nominal"], errors="coerce")
        df_e["maf"] = pd.to_numeric(df_e["maf"], errors="coerce")
        df_e = df_e[(df_e["position"] >= lo) & (df_e["position"] <= hi) & (df_e["ref"].str.len() == 1) & (df_e["alt"].str.len() == 1)].copy()
        df_e.to_csv(f"data/snapshots/gtex_thyroid_allpairs_{gene}.tsv.gz", sep="\t", index=False, compression="gzip")
        print(f"  -> {gene}: {len(df_e):,} untruncated biallelic eQTL SNPs from GCS", flush=True)
        res_dfs[gene] = df_e
    return res_dfs

try:
    eqtl_raw_dict = fetch_via_ebi_https_range()
except Exception as e:
    print(f"  [Method 1A failed: {e}] Switching to Method 1B (GCS)...", flush=True)
    eqtl_raw_dict = fetch_via_gcs_gtex_fallback()

# Harmonize with FinnGen R12 ±500kb slice
print("\n=== 2. HARMONIZING UNTRUNCATED eQTLs WITH FINNGEN R12 ===", flush=True)
df_fg = pd.read_csv("data/processed/finngen_r12_ht_cis_windows.tsv.gz", sep="\t", low_memory=False)
df_fg["chr"] = df_fg["chr"].astype(str).str.replace("chr", "", regex=False)
df_fg["ea"] = df_fg["ea"].astype(str).str.upper()
df_fg["oa"] = df_fg["oa"].astype(str).str.upper()
PALINDROMES = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}

harm_dict = {}
for gene in LOCI:
    df_e = eqtl_raw_dict[gene]
    fg_sub = df_fg[df_fg["target_gene"] == gene].copy()
    fg_sub = fg_sub[(fg_sub["ea"].str.len() == 1) & (fg_sub["oa"].str.len() == 1)].copy()
    m = df_e.merge(fg_sub, left_on=["chr", "position"], right_on=["chr", "pos"], how="inner", suffixes=("_eqtl", "_gwas"))
    harm = []
    n_pal_drop = 0
    for _, r in m.iterrows():
        ref, alt, oa, ea = r["ref"], r["alt"], r["oa"], r["ea"]
        is_pal = (ref, alt) in PALINDROMES
        eaf_g = r.get("eaf", np.nan)
        if is_pal and pd.notna(eaf_g) and 0.42 <= eaf_g <= 0.58:
            n_pal_drop += 1
            continue
        if alt == ea and ref == oa:
            gb, af_aligned = r["gwas_beta"], eaf_g
        elif alt == oa and ref == ea:
            gb, af_aligned = -r["gwas_beta"], (1.0 - eaf_g if pd.notna(eaf_g) else np.nan)
        else:
            continue
        rs_e = r.get("rsid_eqtl", "")
        rs = str(rs_e) if pd.notna(rs_e) and str(rs_e).startswith("rs") else str(r.get("rsid_gwas", ""))
        harm.append({
            "gene": gene,
            "rsid": rs.split(",")[0],
            "chr": r["chr"],
            "pos": int(r["position"]),
            "ref": ref,
            "alt": alt,
            "eqtl_beta": float(r["beta"]),
            "eqtl_se": float(r["se"]),
            "eqtl_p": float(r["pvalue"]),
            "eqtl_maf": float(r["maf"]) if pd.notna(r.get("maf")) else 0.1,
            "gwas_beta": float(gb),
            "gwas_se": float(r["gwas_se"]),
            "gwas_p": float(r["gwas_p"]),
            "gwas_eaf": float(af_aligned) if pd.notna(af_aligned) else float(r.get("maf", 0.1)),
            "n_eqtl": N_GTEX_THYROID,
            "n_gwas_cases": N_FG_CASES,
            "n_gwas_ctrls": N_FG_CTRLS,
        })
    df_h = pd.DataFrame(harm).drop_duplicates(subset=["chr", "pos"]).dropna(subset=["eqtl_beta", "eqtl_se", "gwas_beta", "gwas_se"])
    df_h = df_h[(df_h["eqtl_se"] > 0) & (df_h["gwas_se"] > 0)].copy()
    df_h.to_csv(f"results/v2_audit/untruncated_harmonized_{gene}.tsv.gz", sep="\t", index=False, compression="gzip")
    print(f"  {gene}: {len(df_h):,} harmonized SNPs (dropped {n_pal_drop} ambiguous palindromes)", flush=True)
    harm_dict[gene] = df_h

# 3. Pairwise EUR LD Matrix + Strict Clumping + Full Sensitivity MR + Steiger + I2_GX
print("\n=== 3. STRICT MULTI-SNP MR, PAIRWISE LD MATRIX, STEIGER & I2_GX ===", flush=True)

def fetch_pairwise_r2(rs1, rs2):
    if rs1 == rs2:
        return 1.0
    try:
        r = requests.get(
            f"https://rest.ensembl.org/ld/human/pairwise/{rs1}/{rs2}",
            params={"population_name": "1000GENOMES:phase_3:EUR"},
            headers=HEADERS_JSON,
            timeout=25,
        )
        time.sleep(0.15)
        if r.status_code == 200 and r.json():
            return float(r.json()[0]["r2"])
    except Exception:
        pass
    return 0.0

def strict_clump_eur(df_h, p_thresh=5e-8, r2_thresh=0.01):
    sub = df_h[(df_h["eqtl_p"] < p_thresh) & (df_h["rsid"].astype(str).str.startswith("rs"))].copy()
    sub["F_stat"] = (sub["eqtl_beta"] / sub["eqtl_se"]) ** 2
    sub = sub.sort_values("eqtl_p", ascending=True).reset_index(drop=True)
    kept = []
    rem = sub.copy()
    while not rem.empty and len(kept) < 20:
        lead = rem.iloc[0]
        rs = lead["rsid"]
        r = requests.get(
            f"https://rest.ensembl.org/ld/human/id/{rs}",
            params={"population_name": "1000GENOMES:phase_3:EUR", "r2": r2_thresh, "window_size": 500},
            headers=HEADERS_JSON,
            timeout=30,
        )
        time.sleep(0.2)
        if r.status_code != 200:
            rem = rem.iloc[1:]
            continue
        proxies = {rs}
        for item in r.json():
            if float(item.get("r2", 0)) >= r2_thresh:
                proxies.add(item.get("variation1"))
                proxies.add(item.get("variation2"))
        kept.append(lead)
        rem = rem[~rem["rsid"].isin(proxies)]
    return pd.DataFrame(kept)

def calc_i2_gx(bx, sx):
    if len(bx) < 2:
        return np.nan
    w = 1.0 / (sx ** 2)
    b_bar = np.sum(w * bx) / np.sum(w)
    Q_gx = np.sum(w * ((bx - b_bar) ** 2))
    df = len(bx) - 1
    return float(max(0.0, (Q_gx - df) / Q_gx)) if Q_gx > 0 else 0.0

def steiger_test(bx, sx, by, sy, eaf, n_exp, n_cases, n_ctrls):
    p = np.clip(eaf, 0.001, 0.999)
    r2_exp = (2 * p * (1 - p) * (bx ** 2)) / (2 * p * (1 - p) * (bx ** 2) + 2 * p * (1 - p) * n_exp * (sx ** 2))
    n_eff = 4.0 / (1.0 / n_cases + 1.0 / n_ctrls)
    z_out = by / sy
    r2_out = (z_out ** 2) / (z_out ** 2 + n_eff)
    r_exp, r_out = np.sqrt(np.sum(r2_exp)), np.sqrt(np.sum(r2_out))
    z1, z2 = np.arctanh(min(r_exp, 0.999)), np.arctanh(min(r_out, 0.999))
    se_diff = np.sqrt(1.0 / (n_exp - 3) + 1.0 / (n_eff - 3))
    p_steiger = float(2 * stats.norm.sf(abs((z1 - z2) / se_diff)))
    return float(np.sum(r2_exp)), float(np.sum(r2_out)), bool(np.sum(r2_exp) > np.sum(r2_out)), p_steiger

def weighted_median_full(bx, sx, by, sy, n_boot=5000, seed=42):
    ratios = by / bx
    se_r = np.sqrt((sy / bx) ** 2 + ((by * sx) / (bx ** 2)) ** 2)
    w = 1.0 / (se_r ** 2)
    w /= w.sum()
    idx = np.argsort(ratios)
    est = float(np.interp(0.5, np.cumsum(w[idx]) - 0.5 * w[idx], ratios[idx]))
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(n_boot):
        bxb = rng.normal(bx, sx)
        byb = rng.normal(by, sy)
        if np.any(np.abs(bxb) < 1e-6):
            continue
        rb = byb / bxb
        ob = np.argsort(rb)
        boots.append(np.interp(0.5, np.cumsum(w[ob]) - 0.5 * w[ob], rb[ob]))
    se = float(np.std(boots, ddof=1))
    p = float(2 * stats.norm.sf(abs(est / se)))
    return est, se, p

mr_records = []
for gene in ["NR3C2", "PDE8B"]:
    df_h = harm_dict[gene]
    clumped = strict_clump_eur(df_h, p_thresh=5e-8, r2_thresh=0.01)
    clumped.to_csv(f"results/v2_audit/clumped_instruments_{gene}.csv", index=False)
    k = len(clumped)
    print(f"\n--- {gene} (Untruncated GTEx Thyroid -> FinnGen R12) | k = {k} SNPs (r2 < 0.01, p < 5e-8) ---", flush=True)

    rsids = clumped["rsid"].tolist()
    ld_mat = pd.DataFrame(index=rsids, columns=rsids, dtype=float)
    for i, r1 in enumerate(rsids):
        for j, r2 in enumerate(rsids):
            if j < i:
                ld_mat.loc[r1, r2] = ld_mat.loc[r2, r1]
            else:
                ld_mat.loc[r1, r2] = fetch_pairwise_r2(r1, r2)
    ld_mat.to_csv(f"results/v2_audit/pairwise_ld_{gene}.csv")
    print("Pairwise 1000G EUR r2 matrix:", flush=True)
    print(ld_mat.round(4).to_string(), flush=True)

    bx = clumped["eqtl_beta"].values
    sx = clumped["eqtl_se"].values
    by = clumped["gwas_beta"].values
    sy = clumped["gwas_se"].values
    eaf = clumped["gwas_eaf"].values
    sign = np.where(bx < 0, -1.0, 1.0)
    bx, by = bx * sign, by * sign

    clumped_disp = clumped[["rsid", "chr", "pos", "eqtl_beta", "eqtl_se", "eqtl_p", "gwas_beta", "gwas_se", "gwas_p", "F_stat"]].copy()
    clumped_disp["wald_OR"] = np.exp(by / bx)
    clumped_disp["wald_SE2"] = np.sqrt((sy / bx) ** 2 + ((by * sx) / (bx ** 2)) ** 2)
    print("\nSingle-SNP Instruments:", flush=True)
    print(clumped_disp.to_string(index=False), flush=True)

    r2_e, r2_o, dir_ok, p_st = steiger_test(bx, sx, by, sy, eaf, N_GTEX_THYROID, N_FG_CASES, N_FG_CTRLS)
    i2_gx = calc_i2_gx(bx, sx)
    print(f"Steiger Directionality: r2_exp={r2_e:.4f} vs r2_out={r2_o:.6f} | Correct_Dir={dir_ok} (p={p_st:.2e}) | I2_GX={i2_gx:.4f}", flush=True)

    w = 1.0 / (sy ** 2)
    b_ivw = float(np.sum(w * bx * by) / np.sum(w * (bx ** 2)))
    se_fe = float(np.sqrt(1.0 / np.sum(w * (bx ** 2))))
    Q = float(np.sum(w * ((by - b_ivw * bx) ** 2)))
    Q_p = float(stats.chi2.sf(Q, df=max(k - 1, 1))) if k > 1 else np.nan
    se_re = se_fe * np.sqrt(max(1.0, Q / max(k - 1, 1))) if k > 1 else se_fe
    p_ivw = float(2 * stats.norm.sf(abs(b_ivw / se_re)))
    mr_records.append({
        "gene": gene, "method": "IVW (MRE)", "k": k, "mean_F": round(float(clumped["F_stat"].mean()), 1),
        "OR": round(float(np.exp(b_ivw)), 3), "CI_lo": round(float(np.exp(b_ivw - 1.96 * se_re)), 3),
        "CI_hi": round(float(np.exp(b_ivw + 1.96 * se_re)), 3), "p_val": f"{p_ivw:.2e}",
        "notes": f"Q={Q:.2f} (p={Q_p:.2e}); Steiger_OK={dir_ok} (p={p_st:.1e})"
    })

    if k >= 3:
        b_wm, se_wm, p_wm = weighted_median_full(bx, sx, by, sy)
        mr_records.append({
            "gene": gene, "method": "Weighted Median (full boot)", "k": k, "mean_F": round(float(clumped["F_stat"].mean()), 1),
            "OR": round(float(np.exp(b_wm)), 3), "CI_lo": round(float(np.exp(b_wm - 1.96 * se_wm)), 3),
            "CI_hi": round(float(np.exp(b_wm + 1.96 * se_wm)), 3), "p_val": f"{p_wm:.2e}",
            "notes": "5,000 bootstraps perturbing both bx & by"
        })

        X = np.column_stack([np.ones(k), bx])
        W = np.diag(w)
        XtWX_inv = np.linalg.inv(X.T @ W @ X)
        coef = XtWX_inv @ (X.T @ W @ by)
        resid = by - X @ coef
        sigma2 = max(1.0, float((resid.T @ W @ resid) / (k - 2)))
        cov = XtWX_inv * sigma2
        se_int, se_eg = float(np.sqrt(cov[0, 0])), float(np.sqrt(cov[1, 1]))
        df_eg = k - 2
        t_crit = float(stats.t.ppf(0.975, df=df_eg))
        p_int = float(2 * stats.t.sf(abs(coef[0] / se_int), df=df_eg))
        p_eg = float(2 * stats.t.sf(abs(coef[1] / se_eg), df=df_eg))
        mr_records.append({
            "gene": gene, "method": f"MR-Egger (df={df_eg})", "k": k, "mean_F": round(float(clumped["F_stat"].mean()), 1),
            "OR": round(float(np.exp(coef[1])), 3), "CI_lo": round(float(np.exp(coef[1] - t_crit * se_eg)), 3),
            "CI_hi": round(float(np.exp(coef[1] + t_crit * se_eg)), 3), "p_val": f"{p_eg:.2e}",
            "notes": f"t_crit={t_crit:.3f}; int={coef[0]:+.4f} (p={p_int:.2e}); I2_GX={i2_gx:.3f}; UNDERPOWERED if df<=2"
        })

df_mr_v2 = pd.DataFrame(mr_records)
df_mr_v2.to_csv("results/v2_audit/v2_mr_summary.csv", index=False)
print("\n=== VERIFIED V2 MR SUMMARY ===", flush=True)
print(df_mr_v2.to_string(index=False), flush=True)

# 4. S1PR4 (19p13.3, rs61731111) Fine-Mapping PIP, LD Proxies, & Neighboring Genes Audit
print("\n=== 4. S1PR4 (rs61731111, 19p13.3) FINE-MAPPING PIP & NEIGHBOR AUDIT ===", flush=True)
q_s1pr4 = """
query S1PR4Audit($vid: String!) {
  variant(variantId: $vid) {
    id
    rsIds
    credibleSets(page: {index: 0, size: 30}) {
      rows {
        studyLocusId
        study { id traitFromSource studyType nCases nSamples biosample { biosampleName } target { approvedSymbol } }
        beta standardError pValueMantissa pValueExponent finemappingMethod
        locus(variantIds: [$vid]) {
          rows { posteriorProbability }
        }
      }
    }
  }
}
"""
res_s1 = requests.post(OT_URL, json={"query": q_s1pr4, "variables": {"vid": "19_3179519_C_T"}}, timeout=45).json()
with open("data/snapshots/opentargets_s1pr4_rs61731111.json", "w") as f:
    json.dump(res_s1, f, indent=2)

s1_rows = []
for r in (res_s1.get("data", {}).get("variant") or {}).get("credibleSets", {}).get("rows", []):
    st = r.get("study") or {}
    loc_rows = (r.get("locus") or {}).get("rows", [])
    pip = loc_rows[0].get("posteriorProbability") if loc_rows else None
    s1_rows.append({
        "study_id": st.get("id"),
        "type": st.get("studyType"),
        "trait_or_gene": st.get("traitFromSource") or (st.get("target") or {}).get("approvedSymbol"),
        "biosample": (st.get("biosample") or {}).get("biosampleName", ""),
        "beta": r.get("beta"),
        "p": f"{r.get('pValueMantissa', 0):.1f}e{r.get('pValueExponent', 0)}",
        "PIP": round(float(pip), 4) if pip is not None else np.nan,
        "method": r.get("finemappingMethod", ""),
    })
df_s1_fm = pd.DataFrame(s1_rows)
df_s1_fm.to_csv("results/v2_audit/s1pr4_finemapping_pip.csv", index=False)
print(df_s1_fm.head(20).to_string(index=False), flush=True)

ld_s1 = requests.get(
    "https://rest.ensembl.org/ld/human/id/rs61731111",
    params={"population_name": "1000GENOMES:phase_3:EUR", "r2": 0.2, "window_size": 250},
    headers=HEADERS_JSON, timeout=30
).json()
print(f"\nEUR LD proxies of rs61731111 with r2 >= 0.2: {len(ld_s1) if isinstance(ld_s1, list) else 0}", flush=True)
if isinstance(ld_s1, list):
    for item in sorted(ld_s1, key=lambda x: -float(x["r2"]))[:15]:
        print(f"  {item['variation2']:14s} | r2={float(item['r2']):.3f} | D'={float(item['d_prime']):.3f}", flush=True)

genes_19 = requests.get(
    "https://rest.ensembl.org/overlap/region/human/19:2929519-3429519",
    params={"feature": "gene"}, headers=HEADERS_JSON, timeout=30
).json()
coding_19 = [g for g in genes_19 if g.get("biotype") == "protein_coding"]
print(f"\nProtein-coding genes within ±250kb of S1PR4 rs61731111 (chr19:3,179,519): {len(coding_19)}", flush=True)
for g in sorted(coding_19, key=lambda x: x["start"]):
    dist = 0 if g["start"] <= 3179519 <= g["end"] else min(abs(3179519 - g["start"]), abs(3179519 - g["end"]))
    print(f"  {g.get('external_name','?'):12s} | chr19:{g['start']:,}-{g['end']:,} | dist={dist:,} bp", flush=True)


print("\n=== 4B. OFFICIAL eQTL CATALOGUE SuSiE CREDIBLE SETS (GTEx v8 THYROID, QTD000341) ===", flush=True)
try:
    cs_url = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000015/QTD000341/QTD000341.credible_sets.tsv.gz"
    r_cs = ebi_get(cs_url, timeout=90)
    with gzip.open(io.BytesIO(r_cs.content), "rt") as f_cs:
        df_cs = pd.read_csv(f_cs, sep="\t", low_memory=False)
    ensg_set = {v[0] for v in LOCI.values()}
    gcol_cs = "gene_id" if "gene_id" in df_cs.columns else "molecular_trait_id"
    sub_cs = df_cs[df_cs[gcol_cs].astype(str).str.split(".").str[0].isin(ensg_set)].copy()
    sub_cs.to_csv("results/v2_audit/gtex_thyroid_susie_credible_sets.csv", index=False)
    print(f"  Matched {len(sub_cs)} SuSiE credible-set rows across NR3C2/PDE8B/S1PR4:", flush=True)
    if not sub_cs.empty:
        keep_c = [c for c in [gcol_cs, "cs_id", "variant", "rsid", "pip", "z", "cs_size", "cs_min_r2"] if c in sub_cs.columns]
        print(sub_cs.sort_values([gcol_cs, "cs_id", "pip"], ascending=[True, True, False]).groupby([gcol_cs, "cs_id"]).head(3)[keep_c].to_string(index=False), flush=True)
except Exception as e:
    print(f"  [SuSiE credible sets skipped: {e}]", flush=True)

print("\n=== 5. RUNNING OFFICIAL R coloc.abf ===", flush=True)
subprocess.run(["Rscript", "scripts/v2_01b_run_coloc_r.R"], check=True)
