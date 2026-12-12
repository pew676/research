#!/usr/bin/env python3
"""
Phase 5A (v1_10): Export the Open Audited Pan-Drug Atlas to a self-contained,
zero-server-cost interactive HTML/JS web portal ready for GitHub Pages (/docs/index.html).
"""

import json
from pathlib import Path
import duckdb

ROOT = Path("/workspaces/research/pan-drug-atlas")
REPO_ROOT = Path("/workspaces/research")
AUDIT_DIR = ROOT / "results" / "v1_audit"
DOCS_DIR = REPO_ROOT / "docs"
DOCS_DIR.mkdir(parents=True, exist_ok=True)


def main():
    con = duckdb.connect()
    t1_csv = str(AUDIT_DIR / "v1_06_tier1_clean_atlas.csv")
    m_uni = json.loads((AUDIT_DIR / "v1_01_universe_manifest.json").read_text())
    m_cis = json.loads((AUDIT_DIR / "v1_05_atlas_manifest.json").read_text())
    m_tri = json.loads((AUDIT_DIR / "v1_06_triage_manifest.json").read_text())

    rows = con.execute(f"""
        SELECT
            disease_name,
            disease_id,
            is_tier2,
            COALESCE(tier2_slot, '') AS tier2_slot,
            gene_symbol,
            predicted_clinical_role,
            specialty_novelty_tier,
            l2g_verdict,
            ROUND(max_target_l2g, 2) AS l2g,
            COALESCE(polarity_audit_flag, '') AS polarity_audit,
            replication_tier,
            ROUND(max_h4, 3) AS max_h4,
            ROUND(h4_pqtl, 2) AS h4_pqtl,
            ROUND(h4_eqtl, 2) AS h4_eqtl,
            ROUND(h4_sceqtl, 2) AS h4_sceqtl,
            n_fg,
            n_nonfg,
            max_gwas_cases,
            n_drugs,
            drugs,
            COALESCE(action_type, '') AS action_type
        FROM read_csv_auto('{t1_csv}')
        ORDER BY is_tier2 DESC, (CASE WHEN h4_pqtl >= 0.80 THEN 1 ELSE 0 END) DESC, max_target_l2g DESC, max_h4 DESC
    """).fetchall()

    cols = [
        "disease", "disease_id", "tier2", "slot", "gene", "role", "novelty",
        "l2g_verdict", "l2g", "polarity", "rep_tier", "h4", "h4_p", "h4_e",
        "h4_sc", "n_fg", "n_nonfg", "cases", "n_drugs", "drugs", "action"
    ]
    records = [dict(zip(cols, r)) for r in rows]

    meta = {
        "n_approved_drugs": m_uni["n_approved_drugs_with_human_target"],
        "n_human_targets": m_uni["n_unique_human_drug_targets"],
        "n_raw_coloc": m_cis["n_raw_coloc_rows"],
        "n_cis_coloc": m_cis["n_strict_cis_coloc_rows"],
        "n_tier1_clean": len(records),
        "n_tier2_gold": m_tri["n_tier2_gold_pairs"],
        "ot_release": m_uni["opentargets_release"],
    }

    (DOCS_DIR / "atlas_data.json").write_text(json.dumps({"meta": meta, "records": records}))

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8" />
<meta name="viewport" content="width=device-width, initial-scale=1.0" />
<title>Open Audited Pan-Drug Atlas (v1)</title>
<style>
  :root {{ --bg:#0f172a; --card:#1e293b; --text:#f1f5f9; --muted:#94a3b8; --accent:#38bdf8; --green:#22c55e; --red:#f43f5e; --amber:#f59e0b; --border:#334155; }}
  * {{ box-sizing:border-box; }}
  body {{ margin:0; font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif; background:var(--bg); color:var(--text); line-height:1.5; }}
  .wrap {{ max-width:1320px; margin:0 auto; padding:24px; }}
  h1 {{ margin:0 0 6px; font-size:1.75rem; }}
  .sub {{ color:var(--muted); margin:0 0 20px; font-size:0.95rem; }}
  .stats {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(175px,1fr)); gap:12px; margin-bottom:20px; }}
  .stat {{ background:var(--card); border:1px solid var(--border); border-radius:10px; padding:14px; }}
  .stat .num {{ font-size:1.4rem; font-weight:700; color:var(--accent); }}
  .stat .lbl {{ font-size:0.78rem; color:var(--muted); text-transform:uppercase; letter-spacing:.04em; }}
  .controls {{ display:flex; flex-wrap:wrap; gap:10px; margin-bottom:16px; background:var(--card); padding:14px; border-radius:10px; border:1px solid var(--border); }}
  input, select {{ background:#0f172a; color:var(--text); border:1px solid var(--border); border-radius:6px; padding:8px 10px; font-size:0.9rem; }}
  input {{ flex:1 1 260px; }}
  .count {{ align-self:center; color:var(--muted); font-size:0.88rem; margin-left:auto; }}
  .tbl-wrap {{ overflow-x:auto; background:var(--card); border:1px solid var(--border); border-radius:10px; }}
  table {{ width:100%; border-collapse:collapse; font-size:0.85rem; }}
  th, td {{ padding:10px 12px; text-align:left; border-bottom:1px solid var(--border); vertical-align:top; }}
  th {{ background:#0b1220; color:var(--muted); font-weight:600; position:sticky; top:0; }}
  tr:hover {{ background:#263449; }}
  .badge {{ display:inline-block; padding:2px 7px; border-radius:999px; font-size:0.72rem; font-weight:600; white-space:nowrap; }}
  .b-rep {{ background:rgba(34,197,94,.18); color:#86efac; }}
  .b-saf {{ background:rgba(244,63,94,.18); color:#fda4af; }}
  .b-t2 {{ background:rgba(56,189,248,.18); color:#7dd3fc; margin-left:4px; }}
  .b-warn {{ background:rgba(245,158,11,.18); color:#fcd34d; }}
  .drugs {{ max-width:260px; color:#cbd5e1; font-size:0.8rem; }}
  .footer {{ margin-top:18px; color:var(--muted); font-size:0.8rem; }}
</style>
</head>
<body>
<div class="wrap">
  <h1>Open Audited Pan-Drug Genetic &amp; Pharmacovigilance Atlas</h1>
  <p class="sub">Multi-modal strict-cis colocalization (pQTL + eQTL + sc-eQTL), Open Targets L2G dominance, and non-FinnGen cohort replication across {meta['n_approved_drugs']:,} approved drugs and {meta['n_human_targets']:,} human targets (Open Targets {meta['ot_release']}).</p>

  <div class="stats">
    <div class="stat"><div class="num">{meta['n_approved_drugs']:,}</div><div class="lbl">Approved Drugs Screened</div></div>
    <div class="stat"><div class="num">{meta['n_human_targets']:,}</div><div class="lbl">Human Drug Targets</div></div>
    <div class="stat"><div class="num">97.2%</div><div class="lbl">Trans-pQTL Hubs Purged</div></div>
    <div class="stat"><div class="num">{meta['n_tier2_gold']:,}</div><div class="lbl">Tier-2 Silent Killer Leads</div></div>
    <div class="stat"><div class="num">{meta['n_tier1_clean']:,}</div><div class="lbl">L2G-Verified Atlas Pairs</div></div>
  </div>

  <div class="controls">
    <input id="q" type="text" placeholder="Search drug (e.g. SACUBITRIL, EVOLOCUMAB), gene (ACE, GHR, PCSK9), or disease..." />
    <select id="tier">
      <option value="ALL">All Clinical Diseases (Tier 1 + 2)</option>
      <option value="T2">Tier 2 Only (16 Silent Killers)</option>
    </select>
    <select id="role">
      <option value="ALL">Repurposing + Safety Risks</option>
      <option value="REPURPOSING_CANDIDATE">Repurposing Candidates Only</option>
      <option value="ON_TARGET_SAFETY_RISK">On-Target Safety Risks Only</option>
    </select>
    <select id="mod">
      <option value="ALL">All QTL Modalities</option>
      <option value="PQTL">pQTL Supported (H4 &ge; 0.80)</option>
      <option value="CONCORDANT">Concordant pQTL + eQTL</option>
    </select>
    <span class="count" id="shown"></span>
  </div>

  <div class="tbl-wrap">
    <table>
      <thead>
        <tr>
          <th>Disease</th>
          <th>Gene</th>
          <th>Predicted Role</th>
          <th>L2G</th>
          <th>Coloc H4 (p / e / sc)</th>
          <th>Studies (FG / non-FG)</th>
          <th>Polarity Audit</th>
          <th>Approved Drugs (Novel)</th>
        </tr>
      </thead>
      <tbody id="tbody"></tbody>
    </table>
  </div>
  <p class="footer">Evidence note: All entries represent genetically anchored hypotheses passing strict &plusmn;500 kb cis-filtering, L2G causal dominance, and multi-cohort replication; clinical translation requires EHR target-trial emulation or randomized validation rather than spontaneous reporting alone. Author: Samer Althaqafi (College of Medicine, Taif University).</p>
</div>

<script>
let DATA = [];
const els = {{ q: document.getElementById('q'), tier: document.getElementById('tier'), role: document.getElementById('role'), mod: document.getElementById('mod'), tbody: document.getElementById('tbody'), shown: document.getElementById('shown') }};

function render() {{
  const q = els.q.value.trim().toLowerCase();
  const tier = els.tier.value, role = els.role.value, mod = els.mod.value;
  const filtered = DATA.filter(r => {{
    if (tier === 'T2' && !r.tier2) return false;
    if (role !== 'ALL' && r.role !== role) return false;
    if (mod === 'PQTL' && r.h4_p < 0.80) return false;
    if (mod === 'CONCORDANT' && r.polarity !== 'CONCORDANT_PQTL_AND_EQTL') return false;
    if (q && !(r.disease.toLowerCase().includes(q) || r.gene.toLowerCase().includes(q) || r.drugs.toLowerCase().includes(q) || r.slot.toLowerCase().includes(q))) return false;
    return true;
  }});
  els.shown.textContent = `Showing ${{Math.min(filtered.length, 250)}} of ${{filtered.length}} audited pairs`;
  els.tbody.innerHTML = filtered.slice(0, 250).map(r => `
    <tr>
      <td><strong>${{r.disease}}</strong>${{r.tier2 ? '<span class="badge b-t2">Tier-2</span>' : ''}}<br><span style="color:#94a3b8;font-size:.75rem">${{r.disease_id}} &middot; max ${{Number(r.cases||0).toLocaleString()}} cases</span></td>
      <td><strong>${{r.gene}}</strong><br><span style="color:#94a3b8;font-size:.75rem">${{r.action}}</span></td>
      <td><span class="badge ${{r.role==='REPURPOSING_CANDIDATE'?'b-rep':'b-saf'}}">${{r.role==='REPURPOSING_CANDIDATE'?'Repurposing':'Safety Risk'}}</span></td>
      <td><strong>${{r.l2g.toFixed(2)}}</strong></td>
      <td><strong>${{r.h4.toFixed(3)}}</strong><br><span style="color:#94a3b8;font-size:.75rem">p:${{r.h4_p.toFixed(2)}} e:${{r.h4_e.toFixed(2)}} sc:${{r.h4_sc.toFixed(2)}}</span></td>
      <td>FG: ${{r.n_fg}} / non-FG: ${{r.n_nonfg}}</td>
      <td>${{r.polarity==='PQTL_EQTL_SIGN_CONFLICT'?'<span class="badge b-warn">pQTL/eQTL Conflict</span>':r.polarity}}</td>
      <td class="drugs">${{r.drugs}}</td>
    </tr>`).join('');
}}

fetch('atlas_data.json').then(r => r.json()).then(d => {{ DATA = d.records; render(); }});
['input','change'].forEach(ev => {{ els.q.addEventListener(ev, render); els.tier.addEventListener(ev, render); els.role.addEventListener(ev, render); els.mod.addEventListener(ev, render); }});
</script>
</body>
</html>
"""
    (DOCS_DIR / "index.html").write_text(html)
    print(f"Exported Open Audited Atlas portal to {DOCS_DIR / 'index.html'} ({len(records)} audited pairs).")
    print("To publish free on GitHub Pages: push /docs to main -> GitHub Repo Settings -> Pages -> Source: main /docs.")


if __name__ == "__main__":
    main()
