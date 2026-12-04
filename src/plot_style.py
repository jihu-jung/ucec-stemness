"""프로젝트 그림 스타일 (외부 도구 의존 없음). 모든 그림 스크립트가 `from plot_style import ...`로 불러씀.
- 2026-12-04: 에이전트 환경의 그림 헬퍼(Claude Science sci-core-figure-style)에 의존하던 것을 프로젝트 안으로 옮김
- rcParams 값은 그 헬퍼의 apply_figure_style 기본값과 같게 맞춤 → 기존 그림과 픽셀 동일하게 재현되는지 검증함 (docs/reproducibility_check.md)
- 필요 패키지: matplotlib만
사용: 프로젝트 루트에서 실행하는 스크립트 안에서
    import sys; sys.path.insert(0, "src")
    from plot_style import apply_figure_style, set_frame, panel_letter, render_check
"""
import matplotlib as mpl
import matplotlib.pyplot as plt

RC_BASE = {
    "font.family": "sans-serif",
    "axes.linewidth": 0.6,
    "xtick.direction": "out", "ytick.direction": "out",
    "xtick.major.size": 3, "ytick.major.size": 3,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "legend.frameon": False,
    "figure.dpi": 200,
    "savefig.dpi": 400,
    "savefig.bbox": "tight",
    "axes.titleweight": "normal",
    "axes.titlelocation": "left",
    "axes.labelweight": "normal",
    "lines.linewidth": 1.5,
    "patch.linewidth": 0.6,
    "pdf.fonttype": 42, "ps.fonttype": 42,
}


def apply_figure_style(*, frame="open", font=None, sizes=(9, 8, 7), grid=False):
    """rcParams 설정. sizes = (제목·축 이름, 범례·주석, 눈금). frame: 'open'(아래·왼쪽 축선) | 'boxed' | 'none'"""
    if frame not in ("open", "boxed", "none"):
        raise ValueError(f"frame must be 'open'|'boxed'|'none', got {frame!r}")
    base, secondary, tick = sizes
    boxed = frame == "boxed"
    rc = dict(RC_BASE)
    rc.update({
        "font.size": base, "axes.labelsize": base, "axes.titlesize": base,
        "legend.fontsize": secondary, "xtick.labelsize": tick, "ytick.labelsize": tick,
        "axes.spines.top": boxed, "axes.spines.right": boxed,
        "axes.spines.left": frame != "none", "axes.spines.bottom": frame != "none",
        "axes.grid": bool(grid),
    })
    if font:
        rc["font.sans-serif"] = [font, "DejaVu Sans"]
    mpl.rcParams.update(rc)


def set_frame(ax, style="open"):
    """기존 축의 축선 표시: 'open' | 'boxed' | 'none'"""
    show = {"open": (False, False, True, True), "boxed": (True, True, True, True),
            "none": (False, False, False, False)}[style]
    for side, vis in zip(("top", "right", "bottom", "left"), show):
        if side in ax.spines:
            ax.spines[side].set_visible(vis)
            if vis:
                ax.spines[side].set_linewidth(0.6)
    for axis in ("x", "y"):
        ax.tick_params(axis=axis, direction="out", width=0.6, length=0 if style == "none" else 3)


def panel_letter(ax, letter, dx=-0.18, dy=1.02, case="lower", fontsize=None):
    """축 왼쪽 위 바깥에 굵은 패널 문자"""
    if fontsize is None:
        fontsize = plt.rcParams.get("font.size", 8) + 1
    s = letter.lower() if case == "lower" else letter.upper()
    ax.text(dx, dy, s, transform=ax.transAxes, fontweight="bold", fontsize=fontsize, va="bottom", ha="left")


def render_check(fig, bbox_inches=None, final_width_in=None, min_pt=None):
    """간단한 배치 점검: 보이는 글자끼리 겹침, 그림 밖으로 나간 글자, min_pt 미만 글자 (최종 폭 기준 환산).
    반환 문자열: 'layout check: nothing found' 또는 'layout check: found {...}'"""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    texts = []
    for ax in fig.axes:  # 눈금 이름은 실제로 그려지는 눈금만 (축 범위 밖 눈금 제외)
        for axis in (ax.xaxis, ax.yaxis):
            if not ax.axison: break
            for tk in axis._update_ticks():
                texts += [tk.label1, tk.label2]
            texts += [axis.label, axis.get_offset_text()]
        texts += list(ax.texts) + [ax.title, ax._left_title, ax._right_title]
        lg = ax.get_legend()
        if lg: texts += list(lg.get_texts()) + [lg.get_title()]
    for lg in fig.legends:
        texts += list(lg.get_texts()) + [lg.get_title()]
    texts += list(fig.texts)
    texts = [t for t in texts if t.get_visible() and t.get_text().strip()]
    boxes = [(t, t.get_window_extent(r)) for t in texts]
    over = []
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            a, b = boxes[i][1], boxes[j][1]
            if a.width > 0 and b.width > 0 and a.overlaps(b):
                ix = min(a.x1, b.x1) - max(a.x0, b.x0); iy = min(a.y1, b.y1) - max(a.y0, b.y0)
                if ix > 1 and iy > 1:
                    over.append((boxes[i][0].get_text(), boxes[j][0].get_text()))
    small = []
    if min_pt:
        tb = fig.get_tightbbox(r) if (bbox_inches or mpl.rcParams.get("savefig.bbox")) == "tight" else fig.bbox_inches
        scale = (final_width_in / tb.width) if final_width_in else 1.0
        small = [(t.get_text(), round(t.get_fontsize() * scale, 1)) for t in texts if t.get_fontsize() * scale < min_pt - 0.05]
    found = {k: v for k, v in (("overlaps", over), ("small", small)) if v}
    return "layout check: " + ("nothing found" if not found else f"found {found}")
