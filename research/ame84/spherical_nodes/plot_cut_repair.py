"""Render the README figure from the exact cut scores and one-angle polynomials."""
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Circle, FancyArrowPatch, Polygon, Rectangle
import numpy as np


HERE = Path(__file__).resolve().parent
PAPER, INK, MUTED = "#fcfaf5", "#183b40", "#4a6264"
TEAL, ORANGE, PALE, LINE = "#077a73", "#a34226", "#d8e8e2", "#d0dcd7"


def read_scores():
    experiment = json.loads((HERE / "results.json").read_text())["chiral"]
    repair = experiment["best_exact_repair"]
    original = json.loads((HERE.parent / "oa1024/phase_recombination/direct-marginals.json").read_text())
    before = {
        "".join(map(str, r["cut"])): 256 * Fraction(r["purity_numerator"], r["purity_denominator"]) - 1
        for r in original if 1 in r["cut"]
    }
    after = {k: Fraction(v) for k, v in repair["scores"].items()}
    assert len(before) == 35 and before.keys() == after.keys()
    _, total, target = next(row for row in experiment["single_angle_polynomials"] if row[0] == repair["triple"])
    assert repair["triple"] == [1, 4, 8] and repair["cos_angle"] == -1
    # The stored polynomials encode 4096 * (35L - 3) and 4096 * score_1247.
    for y, direct in [(1, before), (-1, after)]:
        assert Fraction(int(np.polyval(total, y)), 4096) + 3 == sum(direct.values())
        assert Fraction(int(np.polyval(target, y)), 4096) == direct["1247"]
    return before, after, total, target


def tetrahedron(ax):
    vertices = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / np.sqrt(3)
    # Orthographic projection onto a camera plane, preserving the unit-sphere silhouette.
    sight = np.array([0.30, -0.90, 0.54])
    sight /= np.linalg.norm(sight)
    horizontal = np.cross([0, 0, 1], sight)
    horizontal /= np.linalg.norm(horizontal)
    vertical = np.cross(sight, horizontal)
    points = vertices @ np.stack([horizontal, vertical]).T
    ax.add_patch(Circle((0, 0), 1, facecolor="#f4f6ed", edgecolor="#95afaa", lw=1.1))
    angle = np.linspace(0, 2 * np.pi, 240)
    equator = np.column_stack([np.cos(angle), np.sin(angle), np.zeros_like(angle)])
    ax.plot(equator @ horizontal, equator @ vertical, color="#b6c8bf", lw=.8, ls=":")
    face = [0, 2, 3]
    ax.add_patch(Polygon(points[face], color=TEAL, alpha=.12))
    for i, j in combinations(range(4), 2):
        edge = points[[i, j]]
        ax.plot(*edge.T, color="#75918e", lw=1.1, ls="-" if i in face and j in face else ":")
    for i, (x, y) in enumerate(points):
        if i in face:
            ax.add_patch(FancyArrowPatch((0, 0), (x*.95, y*.95), arrowstyle="-|>",
                                         mutation_scale=13, lw=1.55, color=TEAL))
        ax.scatter(x, y, s=30, color=INK, zorder=4)
        ax.text(x*1.14, y*1.15 - (.08 if i == 2 else 0), str(i), ha="center", va="center", fontsize=12, fontweight="bold")
    ax.scatter(0, 0, s=18, color=ORANGE, zorder=4)
    ax.set(aspect="equal", xlim=(-1.20, 1.20), ylim=(-1.18, 1.18))
    ax.axis("off")


def draw():
    before, after, total_coeffs, target_coeffs = read_scores()
    fonts = ["NanumGothic", "Noto Sans CJK KR", "Noto Sans CJK JP"]
    available = {f.name for f in font_manager.fontManager.ttflist}
    plt.rcParams.update({"font.family": next((f for f in fonts if f in available), "sans-serif"),
                         "text.color": INK, "axes.unicode_minus": False})
    fig = plt.figure(figsize=(10, 8.25), facecolor=PAPER)

    def label(x, y, text, size=11, color=INK, bold=False):
        fig.text(x, y, text, fontsize=size, color=color, va="top",
                 weight="bold" if bold else "normal")

    label(.055, .961, "한 분할을 고치자 두 분할에 손실이 생겼다", 25, bold=True)
    label(.056, .900, "AME(8,4)  ·  입자 1·4·8의 위상을 바꾸며 35개 분할을 검사한 결과", 13, MUTED)
    label(.055, .808, "구 위의 네 준위", 16, bold=True)
    label(.490, .808, "위상각에 따른 손실", 16, bold=True)
    tetrahedron(fig.add_axes([.045, .552, .36, .220]))
    label(.056, .541, "숫자 0–3은 한 입자의 네 준위다.", 11)
    label(.056, .505, "선택한 세 입자가 가리키는 방향의 부호 있는\n부피 D에 따라 진폭에 exp(iθD)를 곱했다.", 10.7, MUTED)

    ax = fig.add_axes([.535, .535, .38, .205], facecolor=PAPER)
    theta = np.linspace(0, np.pi, 501)
    cosine = np.cos(theta)
    loss = (3 + np.polyval(total_coeffs, cosine)/4096)/35
    contribution = np.polyval(target_coeffs, cosine)/(4096*35)
    ax.plot(theta, loss, color=INK, lw=2.7, label="35개 전체 손실")
    ax.plot(theta, contribution, color=TEAL, lw=1.9, ls="--", label="1247의 기여분")
    for x, y, text, offset in [(0, loss[0], "3/35", (6, 8)), (np.pi, loss[-1], "6/35", (-27, 8))]:
        ax.scatter(x, y, s=28, color=INK, zorder=4)
        ax.annotate(text, (x, y), xytext=offset, textcoords="offset points", fontsize=10.5)
    ax.scatter(np.pi, 0, s=27, color=TEAL, zorder=4)
    ax.set(xlim=(-.06, np.pi+.06), ylim=(-.023, .65), yticks=[0, .2, .4, .6],
           xticks=[0, np.pi/2, np.pi], xticklabels=["0", "π/2", "π"])
    ax.grid(axis="y", color=LINE, lw=.7)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color(LINE)
    ax.tick_params(length=0, labelcolor=MUTED, labelsize=10, pad=4)
    ax.legend(loc="lower center", bbox_to_anchor=(.5, 1.00), frameon=False, ncol=2,
              fontsize=9.5, handlelength=1.6, columnspacing=1.3)
    label(.557, .485, "π에서 1247의 기여분은 정확히 0이다.", 10.7, MUTED)

    fig.add_artist(plt.Line2D([.055, .945], [.435, .435], transform=fig.transFigure, color=LINE))
    label(.055, .411, "35개 분할의 점수", 16, bold=True)
    label(.055, .364, "각 칸의 네 숫자는 분할의 한쪽 입자 번호다. 점수는 원래 값 → 위상각 π에서의 값이다.", 11, MUTED)
    grid = fig.add_axes([.052, .102, .896, .235])
    grid.set(xlim=(0, 7), ylim=(0, 5))
    grid.axis("off")
    for i, cut in enumerate(sorted(before)):
        col, row = i % 7, 4 - i // 7
        start, finish = before[cut], after[cut]
        changed = start != finish
        color = (TEAL if finish == 0 else ORANGE) if changed else MUTED
        shade = ("#d9eee7" if finish == 0 else "#f8e1d5") if changed else "#f0f2ec"
        grid.add_patch(Rectangle((col+.025, row+.065), .95, .87, fc=shade, ec="none"))
        grid.text(col+.5, row+.625, cut, ha="center", va="center", fontsize=11.5,
                  color=INK, weight="bold" if changed else "normal")
        grid.text(col+.5, row+.28, f"{start} → {finish}", ha="center", va="center",
                  fontsize=9.3, color=color, weight="bold" if changed else "normal")
    label(.056, .072, "완벽한 분할   34개 → 33개", 13, bold=True)
    label(.504, .072, "전체 손실   3/35 → 6/35", 13, bold=True)
    fig.savefig(HERE / "spherical-cut-repair.png", dpi=175, facecolor=PAPER)
    plt.close(fig)


if __name__ == "__main__":
    draw()
