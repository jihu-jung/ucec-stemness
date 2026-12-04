"""수동 다운로드 파일 매칭 불변 조건. 실행: 프로젝트 루트에서 python tests/test_manual_downloads.py"""
import json
R = json.load(open("results/tables/manual_download_verification.json", encoding="utf-8"))
def test_cdr():
    c = R["cdr"]; assert c["ucec_barcode_unique"] and c["ucec_matched_to_cbioportal_patients"] == 529 and c["cbioportal_patients_not_in_cdr"] == []
def test_pfs_equals_cdr_pfi():
    p = R["pfs_comparison"]; assert p["cb_PFS_vs_cdr_PFI"]["status_agree"] == p["cb_PFS_vs_cdr_PFI"]["n_both_status"] == 529
    assert p["divisor_365_over_12"]["PFS_vs_PFI"]["max_absdiff_months"] < 0.01
def test_stemness_rna_and_match():
    s = R["stemness"]; assert s["score_rows"] == ["RNAss", "EREG.EXPss"]
    assert s["ucec_samples_by_cbioportal_sample_id"] == 527 and s["expr_samples_with_RNAss"] == 527 and s["ucec_RNAss_nonmissing"] == 527
    assert s["sample_id_unique"] and 0 <= s["all_RNAss_min"] and s["all_RNAss_max"] <= 1
def test_purity_match():
    p = R["purity"]; assert p["array_unique"] and p["ucec_rows_by_cbioportal_sample_id"] == 517 and p["expr_samples_with_purity"] == 515
if __name__ == "__main__":
    for f in [test_cdr, test_pfs_equals_cdr_pfi, test_stemness_rna_and_match, test_purity_match]: f(); print("PASS", f.__name__)
