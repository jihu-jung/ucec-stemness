"""99 — 재현성 검증: 재실행 결과(현재 폴더 results/) vs 기존 결과(--ref 폴더) 비교.
사용: python src/python/99_reproducibility_compare.py REF_TABLES_DIR [REF_TABLES_DIR2 ...]
출력: results/tables/repro_file_comparison.csv, results/tables/repro_key_numbers.csv
- 파일 비교: 바이트 동일 → 'identical'. 아니면 CSV는 같은 모양·같은 문자열 열·수치 열 최대 절대차, JSON은 재귀 비교 (수치 상대오차)
- 주요 수치: 요약 JSON·Cox 표·DE 개수 표에서 뽑아 기존 값과 나란히 비교"""
import sys, os, json, hashlib
import numpy as np, pandas as pd
NEW = "results/tables"; REFS = sys.argv[1:]
def md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()
def ref_path(f):
    for r in REFS:
        if os.path.exists(os.path.join(r, f)): return os.path.join(r, f)
def jcmp(a, b, path=""):
    out = []
    if isinstance(a, dict) and isinstance(b, dict):
        for k in set(a) | set(b):
            if k not in a or k not in b: out.append((path + "/" + k, "key missing", None))
            else: out += jcmp(a[k], b[k], path + "/" + k)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b): out.append((path, "length", None))
        else:
            for i, (x, y) in enumerate(zip(a, b)): out += jcmp(x, y, f"{path}[{i}]")
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        d = abs(a - b) / max(abs(b), 1e-300) if b != 0 else abs(a)
        if d > 0: out.append((path, "numeric", d))
    elif a != b: out.append((path, "value", None))
    return out
rows = []
for f in sorted(os.listdir(NEW)):
    if f.startswith("repro_"): continue
    n = os.path.join(NEW, f); r = ref_path(f)
    if r is None: rows.append(dict(file=f, status="no reference")); continue
    if md5(n) == md5(r): rows.append(dict(file=f, status="identical")); continue
    if f.endswith(".json"):
        diffs = jcmp(json.load(open(n)), json.load(open(r)))
        struct = [d for d in diffs if d[1] != "numeric"]; num = [d[2] for d in diffs if d[1] == "numeric"]
        rows.append(dict(file=f, status="json differs" if struct else "numeric only",
                         n_diff=len(diffs), max_rel_diff=max(num) if num else 0, detail="; ".join(f"{p}:{k}" for p, k, _ in struct[:5])))
    elif f.endswith(".csv"):
        a = pd.read_csv(n); b = pd.read_csv(r)
        if a.shape != b.shape or list(a.columns) != list(b.columns):
            rows.append(dict(file=f, status="shape/columns differ", detail=f"{a.shape} vs {b.shape}")); continue
        numc = [c for c in a.columns if pd.api.types.is_numeric_dtype(a[c]) and pd.api.types.is_numeric_dtype(b[c])]
        oth = [c for c in a.columns if c not in numc]
        txt_eq = all((a[c].astype(str) == b[c].astype(str)).all() for c in oth)
        md = max([float(np.nanmax(np.abs(a[c].values - b[c].values))) if len(a) else 0 for c in numc] + [0])
        rel = max([float(np.nanmax(np.abs(a[c].values - b[c].values) / np.maximum(np.abs(b[c].values), 1e-12))) if len(a) else 0 for c in numc] + [0])
        nan_eq = all((a[c].isna() == b[c].isna()).all() for c in numc)
        rows.append(dict(file=f, status="numeric only" if (txt_eq and nan_eq) else "text/NaN differs",
                         max_abs_diff=md, max_rel_diff=rel, detail="" if txt_eq else ",".join(c for c in oth if not (a[c].astype(str) == b[c].astype(str)).all())[:200]))
    else:
        rows.append(dict(file=f, status="binary differs"))
fc = pd.DataFrame(rows); fc.to_csv(f"{NEW}/repro_file_comparison.csv", index=False)

# 주요 수치
def J(f, d): return json.load(open(d + "/" + f))
def get(d, path):
    for k in path: d = d[k]
    return d
K = []
def add(name, f, path, d_new=NEW):
    r = ref_path(f); new = get(J(f, d_new), path); old = get(json.load(open(r)), path)
    K.append(dict(item=name, source=f + ":" + "/".join(map(str, path)), rerun=new, original=old, match=bool(np.isclose(new, old, rtol=1e-9, atol=0)) if isinstance(new, (int, float)) else new == old))
for k in ["main", "survival", "survival_multivariable_A", "purity_adjusted"]: add(f"n {k}", "cohort_summary.json", ["n", k])
for k in ["PFI_survival", "OS_survival", "PFI_multivariable_A", "OS_multivariable_A"]: add(f"events {k}", "cohort_summary.json", ["events", k])
add("mRNAsi median", "cohort_summary.json", ["stemness_median_main"])
for k in ["n", "omnibus_stat_H", "omnibus_p", "epsilon_squared"]: add(f"RQ1 KW {k}", "stage2_summary.json", ["rq1_main", k])
add("purity rho", "stage2_summary.json", ["purity_spearman_all", "rho"])
add("PFI interaction LRT p", "stage3_summary.json", ["interaction_mRNAsi_x_subtype_PFI", "p"])
cx_n = pd.read_csv(f"{NEW}/stage3_cox_results.csv"); cx_o = pd.read_csv(ref_path("stage3_cox_results.csv"))
for ep, mdl in [("PFI", "M0_binary"), ("PFI", "M1_univariable"), ("PFI", "M2_multivariable_A"), ("PFI", "Sa_strat_subtype"), ("PFI", "Sb2_purity_multivariable"),
                ("PFI", "Sc_prolif_multivariable"), ("OS", "M1_univariable"), ("OS", "M2_multivariable_A")]:
    a = cx_n[(cx_n.endpoint == ep) & (cx_n.model == mdl)].iloc[0]; b = cx_o[(cx_o.endpoint == ep) & (cx_o.model == mdl)].iloc[0]
    for c in ["n", "events", "HR", "CI_lo", "CI_hi", "p"]:
        K.append(dict(item=f"Cox {ep} {mdl} {c}", source="stage3_cox_results.csv", rerun=a[c], original=b[c], match=bool(np.isclose(a[c], b[c], rtol=1e-9, atol=0))))
de_n = pd.read_csv(f"{NEW}/stage4_de_counts.csv").set_index("model"); de_o = pd.read_csv(ref_path("stage4_de_counts.csv")).set_index("model")
for mdl in de_n.index:
    for c in ["FDR_lt_0.05", "sig_up", "sig_down"]:
        K.append(dict(item=f"DE {mdl} {c}", source="stage4_de_counts.csv", rerun=int(de_n.loc[mdl, c]), original=int(de_o.loc[mdl, c]), match=int(de_n.loc[mdl, c]) == int(de_o.loc[mdl, c])))
gs_n = pd.read_csv(f"{NEW}/stage4_gsea_hallmark.csv"); gs_o = pd.read_csv(ref_path("stage4_gsea_hallmark.csv"))
padj = [c for c in gs_n.columns if c.lower() in ("padj", "fdr")][0]
for c in gs_n.model.unique() if "model" in gs_n.columns else [None]:
    a = gs_n if c is None else gs_n[gs_n.model == c]; b = gs_o if c is None else gs_o[gs_o.model == c]
    K.append(dict(item=f"GSEA Hallmark padj<0.05 n {c or ''}", source="stage4_gsea_hallmark.csv", rerun=int((a[padj] < 0.05).sum()), original=int((b[padj] < 0.05).sum()), match=int((a[padj] < 0.05).sum()) == int((b[padj] < 0.05).sum())))
for k in ["FDR05", "up", "down"]: add(f"purity DE {k}", "stage5prep_summary.json", ["purity_vs_main", "purity", k])
add("up signature n_nonprolif", "stage5prep_summary.json", ["up_signature", "n_nonprolif"])
for k in ["n_cells_final", "n_genes_final"]: add(f"scRNA {k}", "stage5_qc_summary.json", [k])
for k in ["weighted_mean_patient_entropy", "n_clusters"]: add(f"Harmony post {k}", "stage5_integration_summary.json", ["batch", "post", k])
ct_n = pd.read_csv(f"{NEW}/stage5_celltype_composition_by_patient.csv", index_col=0); ct_o = pd.read_csv(ref_path("stage5_celltype_composition_by_patient.csv"), index_col=0)
K.append(dict(item="scRNA cell type totals", source="stage5_celltype_composition_by_patient.csv", rerun=ct_n.total.to_dict(), original=ct_o.total.to_dict(), match=ct_n.total.to_dict() == ct_o.total.to_dict()))
sm_n = pd.read_csv(f"{NEW}/stage5_scores_patient_celltype_mean.csv"); sm_o = pd.read_csv(ref_path("stage5_scores_patient_celltype_mean.csv"))
num = sm_n.select_dtypes("number").columns
mx = float(np.nanmax(np.abs(sm_n[num].values - sm_o[num].values)))
K.append(dict(item="scRNA patient x celltype score means (max abs diff)", source="stage5_scores_patient_celltype_mean.csv", rerun=mx, original=0.0, match=mx == 0))
kn = pd.DataFrame(K); kn.to_csv(f"{NEW}/repro_key_numbers.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 80)
print(fc.status.value_counts().to_string()); print(fc[fc.status != "identical"].to_string())
print(kn.match.value_counts().to_string()); print(kn[~kn.match].to_string())
