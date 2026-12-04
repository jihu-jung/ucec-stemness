"""3단계 생존분석 불변 조건. 실행: 프로젝트 루트에서 pytest tests/test_stage3.py"""
import json, os
import numpy as np, pandas as pd
from lifelines import CoxPHFitter
ROOT = os.environ.get("UCEC_ROOT", "."); T = f"{ROOT}/results/tables"
res = pd.read_csv(f"{T}/stage3_cox_results.csv")
ds = pd.read_csv(f"{T}/analysis_dataset.csv")
cs = json.load(open(f"{T}/cohort_summary.json")); s3 = json.load(open(f"{T}/stage3_summary.json"))

def row(ep, m): return res[(res.endpoint == ep) & (res.model == m)].iloc[0]

def test_sd_recorded_and_consistent():
    main = ds[ds.in_main]
    assert np.isclose(s3["SD_mRNAsi_main"], main.RNAss.std(ddof=1)) and np.isclose(s3["SD_mRNAsi_main"], cs["stemness_sd_main"])

def test_main_model_sizes():
    assert (row("PFI", "M1_univariable").n, row("PFI", "M1_univariable").events) == (524, 119)
    assert (row("PFI", "M2_multivariable_A").n, row("PFI", "M2_multivariable_A").events) == (502, 113)
    assert (row("OS", "M2_multivariable_A").n, row("OS", "M2_multivariable_A").events) == (502, 82)
    assert row("PFI", "Se2_incl_neoadj_multivariable").n == 503

def test_univariable_hr_recomputes():
    d = ds[ds.in_survival].copy()
    d["x"] = (d.RNAss - cs["stemness_mean_main"]) / cs["stemness_sd_main"]
    c = CoxPHFitter().fit(d[["PFI_time_months", "PFI", "x"]], "PFI_time_months", "PFI")
    assert np.isclose(np.exp(c.params_["x"]), row("PFI", "M1_univariable").HR, rtol=1e-6)

def test_hr_per_sd_equals_raw_scale():
    d = ds[ds.in_survival]
    c = CoxPHFitter().fit(d[["PFI_time_months", "PFI", "RNAss"]], "PFI_time_months", "PFI")
    assert np.isclose(np.exp(c.params_["RNAss"] * cs["stemness_sd_main"]), row("PFI", "M1_univariable").HR, rtol=1e-4)

def test_pole_not_estimated():
    assert pd.isna(row("PFI", "X3_within_POLE").HR) and row("PFI", "X3_within_POLE").events < 10
