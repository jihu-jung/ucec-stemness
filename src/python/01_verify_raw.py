"""원본 데이터 구조 검증 (2026-12-02). 실행: 프로젝트 루트에서 python src/python/01_verify_raw.py
출력: results/tables/raw_verification.json
"""
import os, gzip, json
import numpy as np, pandas as pd
T = "data/raw/tcga/cbioportal_ucec_pancan"; S = "data/raw/scrna/GSE173682"
rep = {}
pat = pd.read_csv(f"{T}/data_clinical_patient.txt", sep="\t", comment="#", dtype=str)
smp = pd.read_csv(f"{T}/data_clinical_sample.txt", sep="\t", comment="#", dtype=str)
rep["n_patient_rows"] = len(pat); rep["n_sample_rows"] = len(smp)
rep["patient_id_unique"] = bool(pat.PATIENT_ID.is_unique)
rep["sample_id_unique"] = bool(smp.SAMPLE_ID.is_unique)
rep["samples_per_patient_max"] = int(smp.PATIENT_ID.value_counts().max())
rep["sample_id_pattern_ok"] = bool(smp.SAMPLE_ID.str.fullmatch(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-\d{2}").all())
rep["sample_id_prefix_matches_patient"] = bool((smp.SAMPLE_ID.str[:12] == smp.PATIENT_ID).all())
rep["barcode_sample_type_codes"] = smp.SAMPLE_ID.str[13:15].value_counts().to_dict()
rep["SAMPLE_TYPE_values"] = smp.SAMPLE_TYPE.value_counts(dropna=False).to_dict()
rep["patients_without_sample"] = int((~pat.PATIENT_ID.isin(smp.PATIENT_ID)).sum())
rep["samples_without_patient"] = int((~smp.PATIENT_ID.isin(pat.PATIENT_ID)).sum())
rep["patient_columns"] = list(pat.columns); rep["sample_columns"] = list(smp.columns)
ex = pd.read_csv(f"{T}/data_mrna_seq_v2_rsem.txt", sep="\t")
idcols = [c for c in ex.columns if not c.startswith("TCGA-")]
vals = ex.drop(columns=idcols); v = vals.to_numpy(dtype=float)
rep.update(expr_id_columns=idcols, expr_n_genes_rows=len(ex), expr_n_samples=vals.shape[1],
           expr_min=float(np.nanmin(v)), expr_max=float(np.nanmax(v)), expr_median=float(np.nanmedian(v)),
           expr_n_NaN=int(np.isnan(v).sum()), expr_n_negative=int((v < 0).sum()))
fin = v[np.isfinite(v)]
rep["expr_frac_noninteger"] = float(np.mean(np.abs(fin - np.round(fin)) > 1e-6))
rep["expr_dup_hugo"] = int(ex["Hugo_Symbol"].duplicated().sum()); rep["expr_missing_hugo"] = int(ex["Hugo_Symbol"].isna().sum())
es = pd.Index(vals.columns)
rep["expr_samples_in_clinical"] = int(es.isin(smp.SAMPLE_ID).sum())
rep["clinical_samples_without_expr"] = sorted(set(smp.SAMPLE_ID) - set(es))
rep["expr_sample_ids_unique"] = bool(es.is_unique)
sc = {}
for d in sorted(os.listdir(S)):
    p = f"{S}/{d}"
    if not os.path.isdir(p): continue
    fs = {k: [f for f in os.listdir(p) if k in f][0] for k in ["barcodes", "features", "matrix"]}
    with gzip.open(f"{p}/{fs['matrix']}", "rt") as fh:
        hdr = fh.readline().strip(); line = fh.readline()
        while line.startswith("%"): line = fh.readline()
        ng, nc, nnz = map(int, line.split())
        first = [float(fh.readline().split()[2]) for _ in range(20000)]
    nb = sum(1 for _ in gzip.open(f"{p}/{fs['barcodes']}", "rt"))
    feat = pd.read_csv(f"{p}/{fs['features']}", sep="\t", header=None)
    sc[d] = dict(mtx_header=hdr, genes=ng, cells=nc, nnz=nnz, barcodes_lines=nb, features_lines=len(feat),
                 feature_types=feat[2].value_counts().to_dict() if feat.shape[1] > 2 else None,
                 first20k_values_integer=bool(all(x.is_integer() for x in first)))
rep["scrna"] = sc
os.makedirs("results/tables", exist_ok=True)
json.dump(rep, open("results/tables/raw_verification.json", "w"), indent=1, default=str)
print(json.dumps({k: rep[k] for k in rep if not k.endswith("_columns")}, indent=1, default=str))
