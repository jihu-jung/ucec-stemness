"""26 — reports/manuscript.md + reports/supplementary.md(27 생성) → reports/manuscript_final.docx (그림 삽입). 실행: 프로젝트 루트
- pandoc 3.1 (md → docx) 후 python-docx로 서식: A4, 여백 2.5 cm, 본문 11 pt 맑은 고딕, 줄간격 1.5, 쪽 번호, 표 테두리
- 그림: '그림 설명' 절의 각 Fig 설명 앞에 해당 PNG 삽입 (폭 16 cm)
- '그림 설명', '표', Table 2, '자료 및 코드 가용성', '참고문헌', 부록, '보충 표'는 새 쪽에서 시작 (page_break_before)
- 부록: 참고문헌 뒤에 붙임, 보충 표는 8 pt"""
import re, subprocess, os
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
SRC, MD2, OUT = "reports/manuscript.md", "reports/.manuscript_docx_input.md", "reports/manuscript_final.docx"
SUPP = "reports/supplementary.md"
FIG = {"Fig. 1.": "results/figures/fig1_design_flow.png", "Fig. 2.": "results/figures/Fig2_mrnasi_by_subtype.png",
       "Fig. 3.": "results/figures/Fig3_survival.png", "Fig. 4.": "results/figures/Fig4_bulk_expression.png", "Fig. 5.": "results/figures/Fig5_single_cell.png"}
WIDTH = {"Fig. 2.": "9cm"}
t = open(SRC, encoding="utf-8").read()
for k, path in FIG.items():
    t = t.replace(f"\n**{k}", f"\n![]({path}){{width={WIDTH.get(k, '16cm')}}}\n\n**{k}", 1)
t = t.rstrip() + "\n\n" + open(SUPP, encoding="utf-8").read()
t = t.replace("\n---\n", "\n")
# 인용 번호 바로 뒤 괄호가 링크로 바뀌지 않게: [30](해상도 1.0) → \[30\](해상도 1.0)
t = re.sub(r"\[(\d+(?:[,–-]\d+)*)\]\(", r"\\[\1\\](", t)
open(MD2, "w", encoding="utf-8").write(t)
subprocess.run(["pandoc", "-f", "markdown+pipe_tables", "-t", "docx", MD2, "-o", OUT], check=True)
os.remove(MD2)

d = Document(OUT)
for s in d.sections:
    s.page_width, s.page_height = Cm(21.0), Cm(29.7)
    s.left_margin = s.right_margin = s.top_margin = s.bottom_margin = Cm(2.5)
    p = s.footer.paragraphs[0]; p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = p.add_run()
    for kind, txt in [("begin", None), (None, "PAGE"), ("end", None)]:
        if kind:
            e = OxmlElement("w:fldChar"); e.set(qn("w:fldCharType"), kind); r._r.append(e)
        else:
            e = OxmlElement("w:instrText"); e.set(qn("xml:space"), "preserve"); e.text = txt; r._r.append(e)
STY = {s.name: s for s in d.styles}
def font(style, size, bold=None, color=None):
    st = STY[style]; st.font.name = "Malgun Gothic"; st.font.size = Pt(size)
    rpr = st.element.get_or_add_rPr(); rf = rpr.find(qn("w:rFonts"))
    if rf is None: rf = OxmlElement("w:rFonts"); rpr.append(rf)
    for a in ("w:ascii", "w:hAnsi", "w:eastAsia", "w:cs"): rf.set(qn(a), "Malgun Gothic")
    for a in ("w:asciiTheme", "w:hAnsiTheme", "w:eastAsiaTheme", "w:cstheme"):
        if rf.get(qn(a)) is not None: del rf.attrib[qn(a)]
    if bold is not None: st.font.bold = bold
    st.font.color.rgb = RGBColor(0, 0, 0) if color is None else color
for name in ["Normal", "Body Text", "First Paragraph", "Compact", "Table"]:
    if name in STY: font(name, 11 if name != "Table" else 9)
for name, size in [("Title", 16), ("Heading 1", 14), ("Heading 2", 12.5), ("Heading 3", 11.5)]:
    if name in STY:
        font(name, size, bold=True); pf = STY[name].paragraph_format
        pf.space_before, pf.space_after, pf.keep_with_next = Pt(12), Pt(6), True
for name in ["Body Text", "First Paragraph"]:
    pf = STY[name].paragraph_format; pf.line_spacing = 1.5; pf.space_after = Pt(6); pf.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
# 표: 고정 열 폭, 테두리, 9 pt, 줄간격 1.0
WIDTHS = {6: [[2.5, 2.4, 3.3, 3.3, 3.3, 1.3], [4.0, 2.0, 2.1, 2.9, 2.1, 2.9]]}
def set_widths(tb, cm):
    tblPr = tb._tbl.tblPr
    for tag in ("w:tblW", "w:tblLayout"):
        for e in tblPr.findall(qn(tag)): tblPr.remove(e)
    w = OxmlElement("w:tblW"); w.set(qn("w:w"), str(int(sum(cm) * 567))); w.set(qn("w:type"), "dxa"); tblPr.append(w)
    lay = OxmlElement("w:tblLayout"); lay.set(qn("w:type"), "fixed"); tblPr.append(lay)
    mar = OxmlElement("w:tblCellMar")
    for side in ("left", "right"):
        e = OxmlElement(f"w:{side}"); e.set(qn("w:w"), "57"); e.set(qn("w:type"), "dxa"); mar.append(e)
    tblPr.append(mar)
    grid = tb._tbl.tblGrid
    for gc, c in zip(grid.findall(qn("w:gridCol")), cm): gc.set(qn("w:w"), str(int(c * 567)))
    for row in tb.rows:
        for cell, c in zip(row.cells, cm): cell.width = Cm(c)
for i, tb in enumerate(d.tables):
    if len(tb.columns) == 6 and i < 2: set_widths(tb, WIDTHS[6][i])
    if i >= 2:  # 보충 표: 내용 길이에 비례한 열 폭, 전체 16 cm
        def tw(s): return sum(2 if ord(ch) > 0x1100 else 1 for ch in s)
        L = [max(min(tw(c.text), 40) for c in col.cells) + 2 for col in tb.columns]
        cm = [max(1.3, 16.0 * x / sum(L)) for x in L]; cm = [c * 16.0 / sum(cm) for c in cm]
        set_widths(tb, cm)
    for row in tb.rows:  # 행이 쪽 사이에서 갈라지지 않게
        trPr = row._tr.get_or_add_trPr(); cs = OxmlElement("w:cantSplit"); trPr.append(cs)
for i, tb in enumerate(d.tables):
    small = i >= 2  # 보충 표
    tblPr = tb._tbl.tblPr; b = OxmlElement("w:tblBorders")
    for side in ("top", "bottom", "insideH"):
        e = OxmlElement(f"w:{side}"); e.set(qn("w:val"), "single"); e.set(qn("w:sz"), "6" if side != "insideH" else "2"); e.set(qn("w:color"), "808080"); b.append(e)
    tblPr.append(b)
    for row in tb.rows:
        for c in row.cells:
            for p in c.paragraphs:
                p.paragraph_format.line_spacing = 1.0; p.paragraph_format.space_after = Pt(0)
                for r in p.runs: r.font.size = Pt(8 if small else 9)
# 그림 설명 문단 10 pt, 그림 가운데
for p in d.paragraphs:
    if p._p.xpath(".//w:drawing"):
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER; p.paragraph_format.keep_with_next = True
    if p.text.startswith(("Fig. ", "Table ", "Supplementary ")) or (p.runs and p.runs[0].bold and p.text[:5] in ("Fig. ", "Table")):
        for r in p.runs: r.font.size = Pt(10)
# 표 설명은 표와 같은 쪽에; 30행 이하 표는 쪽에서 갈라지지 않게
for p in d.paragraphs:
    if p.text.startswith(("Supplementary Table", "Table ")): p.paragraph_format.keep_with_next = True
for tb in d.tables:
    if len(tb.rows) <= 30:
        for row in tb.rows[:-1]:
            for c in row.cells:
                for p in c.paragraphs: p.paragraph_format.keep_with_next = True
# 새 쪽에서 시작: 그림 설명, 표, Table 2, 참고문헌 (빈 쪽이 생기지 않게 page_break_before 사용)
for p in d.paragraphs:
    if p.text.strip() in ("그림 설명", "표", "참고문헌", "보충 표", "자료 및 코드 가용성") or p.text.startswith(("Table 2.", "부록: 보충 자료")):
        p.paragraph_format.page_break_before = True
# 긴 영문 토큰이 있는 문단과 참고문헌 목록은 왼쪽 정렬
refs = False
for p in d.paragraphs:
    if p.text.strip() == "참고문헌": refs = True
    if refs or any(len(w) > 28 for w in p.text.split()): p.alignment = WD_ALIGN_PARAGRAPH.LEFT
# 끝 절 제목이 모두 같은 제목 스타일인지 확인 (자료 및 코드 가용성 = 생성형 AI 활용 명시 = 참고문헌)
hs = {p.text.strip(): p.style.name for p in d.paragraphs if p.text.strip() in ("자료 및 코드 가용성", "생성형 AI 활용 명시", "참고문헌")}
assert len(hs) == 3 and len(set(hs.values())) == 1, hs
d.save(OUT)
print("saved", OUT)
