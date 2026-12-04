"""22 — 논문 Table 1: 고/저 stemness군 기저 특성 + 표준화 평균차(SMD). p-value 없음 (사용자 지시 2026-12-04)
- 대상: 주 분석 526명 (analysis_dataset.csv, in_main)
- 연속형 SMD = (평균_High − 평균_Low) / sqrt((SD_High² + SD_Low²) / 2), 결측 제외
- 범주형: 수준별 이진 SMD = (p_H − p_L) / sqrt((p_H(1−p_H) + p_L(1−p_L)) / 2), 결측 제외한 분모 (Austin 2009 Stat Med 식)
  변수 단위 요약은 수준별 |SMD|의 최댓값
- 결측은 n(%)로 따로 표시
출력: results/tables/table1_smd.csv
"""
import numpy as np, pandas as pd
ds = pd.read_csv("results/tables/analysis_dataset.csv")
d = ds[ds.in_main].copy()
H, L = d[d.stemness_group == "High"], d[d.stemness_group == "Low"]
rows = []
def fmt_med(x): x = x.dropna(); return f"{x.median():.3f} ({x.quantile(.25):.3f}–{x.quantile(.75):.3f})"
def fmt_med1(x): x = x.dropna(); return f"{x.median():.1f} ({x.quantile(.25):.1f}–{x.quantile(.75):.1f})"
def smd_cont(a, b):
    a, b = a.dropna(), b.dropna(); return (a.mean() - b.mean()) / np.sqrt((a.var(ddof=1) + b.var(ddof=1)) / 2)
def smd_bin(ph, pl):
    den = np.sqrt((ph * (1 - ph) + pl * (1 - pl)) / 2); return (ph - pl) / den if den > 0 else np.nan
rows.append(dict(variable="n", level="", Overall=len(d), Low=len(L), High=len(H), SMD=""))
d["age10"] = d.age
for var, lab, f in [("RNAss", "mRNAsi (RNAss)", fmt_med), ("age", "Age (years)", fmt_med1), ("purity", "ABSOLUTE purity", fmt_med)]:
    s = smd_cont(H[var], L[var])
    rows.append(dict(variable=lab, level="median (IQR)", Overall=f(d[var]), Low=f(L[var]), High=f(H[var]), SMD=f"{s:.2f}"))
    if d[var].isna().any():
        rows.append(dict(variable=lab, level="Missing, n", Overall=int(d[var].isna().sum()), Low=int(L[var].isna().sum()), High=int(H[var].isna().sum()), SMD=""))
CATS = [("subtype", "Molecular subtype", ["POLE", "MSI", "CN_LOW", "CN_HIGH"]),
        ("histology", "Histology", ["Endometrioid", "Serous", "Mixed"]),
        ("figo_stage", "FIGO stage", ["I", "II", "III", "IV"]),
        ("grade4", "Grade", ["G1", "G2", "G3", "High Grade"])]
for var, lab, levels in CATS:
    nH, nL, nA = H[var].notna().sum(), L[var].notna().sum(), d[var].notna().sum()
    smds = []
    for lv in levels:
        cH, cL, cA = (H[var] == lv).sum(), (L[var] == lv).sum(), (d[var] == lv).sum()
        s = smd_bin(cH / nH, cL / nL); smds.append(abs(s))
        rows.append(dict(variable=lab, level=lv, Overall=f"{cA} ({100*cA/nA:.1f}%)", Low=f"{cL} ({100*cL/nL:.1f}%)", High=f"{cH} ({100*cH/nH:.1f}%)", SMD=f"{s:.2f}"))
    rows.append(dict(variable=lab, level="max |SMD| over levels", Overall="", Low="", High="", SMD=f"{max(smds):.2f}"))
    m = d[var].isna().sum()
    if m:
        rows.append(dict(variable=lab, level="Missing, n", Overall=int(m), Low=int(L[var].isna().sum()), High=int(H[var].isna().sum()), SMD=""))
t = pd.DataFrame(rows); t.to_csv("results/tables/table1_smd.csv", index=False)
pd.set_option("display.width", 200); print(t.to_string(index=False))
