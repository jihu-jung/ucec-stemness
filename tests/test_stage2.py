"""2단계 집단·결과 불변 조건. 실행: 프로젝트 루트에서 pytest tests/test_stage2.py"""
import json, os
import numpy as np, pandas as pd
from scipy import stats
ROOT = os.environ.get("UCEC_ROOT", ".")
T = f"{ROOT}/results/tables"
ds = pd.read_csv(f"{T}/analysis_dataset.csv")
summ = json.load(open(f"{T}/cohort_summary.json"))
s2 = json.load(open(f"{T}/stage2_summary.json"))
main = ds[ds.in_main]

def test_cohort_sizes_fixed():
    n = summ["n"]
    assert (n["main"], n["survival"], n["survival_multivariable_A"], n["purity_adjusted"],
            n["purity_adjusted_survival"], n["sensitivity_incl_neoadjuvant"]) == (526, 524, 502, 513, 511, 527)

def test_main_exclusions():
    assert main.SAMPLE_ID.str[13:15].eq("01").all() and main.RNAss.notna().all()
    assert "TCGA-B5-A0JN-01" not in set(main.SAMPLE_ID)
    assert main.PATIENT_ID.is_unique

def test_survival_excludes_missing_and_zero_time():
    s = ds[ds.in_survival]
    assert (s.PFI_time_days > 0).all() and s.PFI.notna().all()
    assert not {"TCGA-AJ-A3BH-01", "TCGA-AX-A3FV-01"} & set(s.SAMPLE_ID)
    assert ds[ds.in_survival].SAMPLE_ID.isin(main.SAMPLE_ID).all()

def test_stemness_split_single_median():
    med = summ["stemness_median_main"]
    assert np.isclose(med, main.RNAss.median())
    assert ((main.RNAss > med) == (main.stemness_group == "High")).all()
    sub = ds[ds.in_survival]
    assert ((sub.RNAss > med) == (sub.stemness_group == "High")).all()

def test_multivariable_complete_case():
    mv = ds[ds.in_survival_multivariable_A]
    assert mv[["age", "figo_stage", "grade2", "subtype"]].notna().all().all()
    assert int(mv.PFI.sum()) == 113 and int(mv.OS.sum()) == 82

def test_rq1_recomputes():
    d = main[main.subtype.isin(["POLE", "MSI", "CN_LOW", "CN_HIGH"])]
    H = stats.kruskal(*[g.RNAss for _, g in d.groupby("subtype")])
    assert np.isclose(H.statistic, s2["rq1_main"]["omnibus_stat_H"]) and len(d) == s2["rq1_main"]["n"] == 506
