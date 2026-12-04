"""원본 데이터 불변 조건 검사. 실행: 프로젝트 루트에서 python tests/test_raw_data.py (pytest도 가능)"""
import json
R = json.load(open("results/tables/raw_verification.json"))
def test_one_primary_sample_per_patient():
    assert R["patient_id_unique"] and R["sample_id_unique"]
    assert R["samples_per_patient_max"] == 1
    assert R["barcode_sample_type_codes"] == {"01": R["n_sample_rows"]}
    assert R["sample_id_prefix_matches_patient"] and R["sample_id_pattern_ok"]
    assert R["patients_without_sample"] == 0 and R["samples_without_patient"] == 0
def test_expression_is_normalized_not_counts():
    # 정규화값(비정수·음수 존재) → DESeq2 입력 불가 확인
    assert R["expr_frac_noninteger"] > 0.5
    assert R["expr_samples_in_clinical"] == R["expr_n_samples"]
def test_scrna_endometrial_only_and_counts():
    sc = R["scrna"]
    assert len(sc) == 5  # 자궁내막 종양 5명(5 샘플), 3명 이상 조건 충족
    for v in sc.values():
        assert "integer" in v["mtx_header"] and v["first20k_values_integer"]
        assert v["cells"] == v["barcodes_lines"] and v["genes"] == v["features_lines"]
if __name__ == "__main__":
    for f in [test_one_primary_sample_per_patient, test_expression_is_normalized_not_counts, test_scrna_endometrial_only_and_counts]:
        f(); print("PASS", f.__name__)
