import os
#!/usr/bin/env python3
"""3Blue1Brown-style 1080p 30fps narrated explainer video renderer for STDM in Curved Space.

Architecture:
  - Voiceover: Microsoft Neural Mandarin `zh-CN-XiaoxiaoNeural` (--rate=-4% --pitch=-2Hz) via edge-tts
  - Subtitles: 100% verbatim clause-synchronized Mandarin subtitles (zero phonetic-override leakage)
  - Visuals: Immediate-mode libcairo 1080p subpixel vector graphics + XeLaTeX Computer Modern color sprites
  - Data: Driven directly by verified Stage-I (`stdm_curved_2dcft`) & Stage-II (`stdm_circle_4pt`) outputs
  - Encoding: 8-worker parallel H.264 + continuous 44.1 kHz AAC exact frame-clock MP4 muxer

Usage:
  python render_explainer_video.py --prepare   # synthesize voiceovers + compile XeLaTeX math sprites
  python render_explainer_video.py --preview   # render & audit 16 beat keyframes (automated overlap gate)
  python render_explainer_video.py --render    # parallel render all 1080p frames -> standalone MP4 + SRT
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from ctypes import CDLL, POINTER, c_double, c_int, c_ubyte, c_void_p
from functools import lru_cache
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile
import time
import wave

import mpmath as mp
import numpy as np
from PIL import Image, ImageColor, ImageDraw, ImageFilter, ImageFont

# ---------------------------------------------------------------------------
# Paths & Toolchain
# ---------------------------------------------------------------------------
HERE = Path(__file__).resolve().parent
WORKSPACE_ROOT = HERE.parent if (HERE.parent / "data").is_dir() else HERE.parents[1]
DATA_DIR = WORKSPACE_ROOT / "data"
OUT_MP4 = WORKSPACE_ROOT / "figures/stdm_curved_space_explainer.mp4"
OUT_SRT = WORKSPACE_ROOT / "figures/stdm_curved_space_explainer.srt"

BUILD = Path(os.environ.get("STDM_VIDEO_BUILD", "/tmp/stdm_video_build"))
SPRITE_DIR = BUILD / "latex"
VOICE_DIR = BUILD / "voice"
BEAT_DIR = BUILD / "beats"
PREVIEW_DIR = BUILD / "previews"

TOOLS_VENV = Path(os.environ.get("STDM_TTS_VENV", str(Path.home() / ".venv")))
EDGE_TTS = str(TOOLS_VENV / "bin/edge-tts")
FFMPEG = str(TOOLS_VENV / "lib/python3.12/site-packages/imageio_ffmpeg/binaries/ffmpeg-macos-aarch64-v7.1")
GS = "/usr/local/bin/gs"
XELATEX = "/Library/TeX/texbin/xelatex"
FONT_PATH = "/System/Library/Fonts/STHeiti Medium.ttc"

WIDTH, HEIGHT = 1920, 1080
FPS, SR = 30, 44100
SPF = SR // FPS  # 1470 samples/frame

VOICE = "zh-CN-XiaoxiaoNeural"
RATE = "-4%"
PITCH = "-2Hz"
CHINESE_NUMS = "一二三四"

# 3Blue1Brown Semantic Color Palette
CY = "#58C4DD"    # Cyan: Covariant STDM, X^+, direct geodesic, spacelike boson
CO = "#FC6255"    # Coral: Thermal tsunami, X^-, imaginary phase, horizon wrap, crease
GO = "#F4D03F"    # Gold: Ricci scalar curvature R[g], Weyl anomaly plateau
EM = "#83C167"    # Emerald: Mutual information recovery, Dirac baseline
VI = "#C77DFF"    # Violet: Cross-ratio coupling, compact boson torus covariance
INK = "#F5F7FA"   # Crisp off-white
MUTED = "#8CA4B5"
GRID = "#162B3A"
DARK = "#080D15"
PANEL = "#0E1724"
TAU = 2.0 * math.pi

PREAMBLE = r"""\documentclass{article}
\usepackage{amsmath,amssymb,xcolor,xeCJK}
\setCJKmainfont{STHeiti}
\usepackage[active,tightpage,xetex]{preview}
\setlength\PreviewBorder{3bp}
\newenvironment{eqtile}{\leavevmode\hbox\bgroup}{\egroup}
\PreviewEnvironment{eqtile}
\definecolor{wcolor}{HTML}{58C4DD}
\definecolor{vcolor}{HTML}{FC6255}
\definecolor{gcolor}{HTML}{F4D03F}
\definecolor{ecolor}{HTML}{83C167}
\definecolor{pcolor}{HTML}{C77DFF}
\definecolor{mcolor}{HTML}{8CA4B5}
\definecolor{paperwhite}{HTML}{F5F7FA}
\newcommand{\Wc}[1]{{\color{wcolor}#1}}
\newcommand{\Vc}[1]{{\color{vcolor}#1}}
\newcommand{\Gc}[1]{{\color{gcolor}#1}}
\newcommand{\Ec}[1]{{\color{ecolor}#1}}
\newcommand{\Pc}[1]{{\color{pcolor}#1}}
\newcommand{\Mc}[1]{{\color{mcolor}#1}}
\begin{document}
"""

# Phonetic overrides sent ONLY to edge-tts (never shown in subtitles)
PHONETIC_OVERRIDES: tuple[tuple[str, str], ...] = (
    ("中心荷", "中心贺"),
    ("能动张量", "能动张亮"),
    ("观测量", "观测亮"),
    ("重整化", "崇整化"),
    ("玻色子", "波瑟子"),
    ("玻色", "波瑟"),
    ("粘合", "沾合"),
    ("模不变", "魔不变"),
    ("宇称", "宇趁"),
    ("奇偶", "基偶"),
)


def to_tts_text(display_text: str) -> str:
    out = display_text
    for src, dst in PHONETIC_OVERRIDES:
        out = out.replace(src, dst)
    return out


# ---------------------------------------------------------------------------
# 4-Act, 16-Beat Storyboard
# ---------------------------------------------------------------------------
SCENES = [
    {
        "scene": 1,
        "title": "高温热流困境与实时间时空密度矩阵",
        "beats": [
            {
                "setup_tag": "quench_line",
                "regime": "high_temp",
                "formula": r"ds^2 = e^{2\rho(t,x)}\bigl(dx + \Wc{v(t,x)}\,dt\bigr)\bigl(dx - \Vc{\bar{v}(t,x)}\,dt\bigr)",
                "spoken_text": "在高温量子多体系统中，一次非均匀全局淬火会激发出海量的热准粒子流。单时刻纠缠熵被正比于温度的经典体积律彻底淹没，而一般含时弯曲时空又根本不存在全局欧氏解析延拓。",
            },
            {
                "setup_tag": "quench_line",
                "regime": "geometry",
                "formula": r"\Gc{R_{\rho=0}(t,x)} = \frac{2}{N_0}\bigl[-\partial_t Z + \partial_x(\beta^x Z) - \partial_x^2 N_0\bigr], \qquad \bigl(v=\bar{v}\;\Rightarrow\;\Gc{R}=-\frac{2v''}{v}\bigr)",
                "spoken_text": "我们在零时刻将平直高温热态淬火进一般的贝尔特拉米—外尔度规。值得注意的是，即便共形因子为零，纯粹空间非均匀的哈密顿量速度包络本身也会诱导出真实的内禀里奇标量曲率。",
            },
            {
                "setup_tag": "quench_line",
                "regime": "realtime",
                "formula": r"\operatorname{tr}\!\bigl[\Wc{T_{C_0 C_1}}(\mathcal{O}_0\otimes\mathcal{O}_1)\bigr] = \operatorname{Tr}\!\bigl[\rho(t_0)\mathcal{O}_0\,U(t_1,t_0)^\dagger\mathcal{O}_1 U(t_1,t_0)\bigr]",
                "spoken_text": "为了彻底摆脱欧氏延拓，我们在两条不等时柯西切片之间引入实时间施温格—凯尔迪什演化的时空密度矩阵。沿着零测地特征线回溯到淬火初面，即可精确求解协变时空雷尼熵。",
            },
            {
                "setup_tag": "quench_line",
                "regime": "high_temp",
                "formula": r"\Wc{S_{\mathrm{ST}}^{\mathrm{cov}}(p_0;p_1)} \simeq \frac{\pi c}{3\beta}\Delta t_{\mathrm{new}} - \Vc{i\frac{\pi c}{6}} \qquad (\Delta X^+ > 0,\;\Delta X^- < 0)",
                "spoken_text": "在高温极限下，当后切片端点扫过弯曲未来光锥时，时空纠缠熵的实部从类空流坐标体积律切换为类时流时间增长，同时虚部精确跳变为负六分之派乘以中心荷。",
            },
        ],
    },
    {
        "scene": 2,
        "title": "协变因果菱形滤波与 Weyl 反常曲率蒸馏",
        "beats": [
            {
                "setup_tag": "cauchy_filter",
                "regime": "exact_beta",
                "formula": r"\Wc{\Box_g^{(p_1)} S_n^{\mathrm{cov}}(p_0;p_1)} = 4e^{-2\sigma}\partial_{X^+}\partial_{X^-} S_n^{\mathrm{cov}} = -\frac{K_n}{2}\,\Gc{R[g](p_1)}",
                "spoken_text": "怎样从压倒性的高温背景里提纯出微弱的时空曲率？关键在于作用协变达朗贝尔算符：左右手征热对数项仅依赖单一特征坐标，在任意温度下都被精确湮灭，唯独量子外尔迹反常留下纯粹的标量曲率源。",
            },
            {
                "setup_tag": "cauchy_filter",
                "regime": "geometry",
                "formula": r"\Wc{S_n^{\mathrm{Cauchy,(1)}}} = \frac{S_n^{\mathrm{cov}}(q_-)+S_n^{\mathrm{cov}}(q_+)}{2} + \frac{1}{2}\int_{x_-}^{x_+}\!dy\,\frac{2\partial_t S_n^{\mathrm{cov}} + (\Vc{\bar{v}-v})\partial_y S_n^{\mathrm{cov}}}{v+\bar{v}}",
                "spoken_text": "从后切片端点沿弯曲零测地线向过去追踪，在初切片上围出弯曲因果菱形。通过斯托克斯定理积分，我们构造出包含局域移位矢量倾斜修正的协变柯西重构泛函；若漏掉移位项，平直非对称流速也会产生虚假残差。",
            },
            {
                "setup_tag": "cauchy_filter",
                "regime": "exact_beta",
                "formula": r"\Gc{\Delta S_n^{\mathrm{rec,(1)}}(p_0;p_1)} \equiv S_n^{\mathrm{cov}} - S_n^{\mathrm{Cauchy,(1)}} = \frac{c}{48}\!\left(1+\frac{1}{n}\right)\!\int_{\mathcal{D}_1}\Gc{R[g]}\,dA_g",
                "spoken_text": "将真实时空熵减去初面柯西重构值，所有高温热流、坐标雅可比伪影、紫外截断以及因果虚部相位全部精确对消。无论温度升高多少倍，重构残差都死死锁定在因果菱形内的积分里奇曲率平台上。",
            },
            {
                "setup_tag": "cauchy_filter",
                "regime": "local_limit",
                "formula": r"\lim_{\delta t\to 0^+}\frac{\Gc{\Delta S_{\mathrm{ST}}^{\mathrm{rec,(1)}}}}{\mathrm{Area}_g(\mathcal{D}_1)} = \frac{c}{24}\,\Gc{R[g](p_0)}",
                "spoken_text": "物理上，反厄米换位子通道在初面重合极点处发生左右局域速度精确约化，无重整化地复现因果相位；而全部外尔反常曲率都浓缩在对称通道中，等价于沿因果菱形边界的洛伦兹高斯—博内快度绕数。",
            },
        ],
    },
    {
        "scene": 3,
        "title": "空间圆周拓扑与全息相变折痕边界势",
        "beats": [
            {
                "setup_tag": "holo_circle",
                "regime": "high_temp",
                "formula": r"S_{\mathrm{holo}} = \min_{\mathrm{Re}}\bigl(\Wc{S_{\mathrm{dir}}},\;\Vc{S_{\mathrm{wrap}}}\bigr), \qquad S_{\mathrm{BH}} = \frac{\pi c L}{3\beta}",
                "spoken_text": "当理论置于有限周长的空间圆周并处于高温解禁闭相时，全息对偶为三维黑洞时空。大中心荷鞍点选择在直连测地线与缠绕黑洞视界的互补测地线之间展开竞争。",
            },
            {
                "setup_tag": "holo_circle",
                "regime": "crease_law",
                "formula": r"\Gc{\Delta S_{\mathrm{holo}}^{\mathrm{rec,(1)}}} = \frac{c}{24}\int_{\mathcal{D}_1} R[g]\,dA_g + \Vc{\left[\frac{f(u)-g(v)}{2}\right]_{P_{\mathrm{in}}}^{P_{\mathrm{out}}}}",
                "spoken_text": "一旦鞍点切换缝横穿因果菱形，手征可分性在相变缝上发生分布意义下的破缺。利用分片斯托克斯定理，我们证明相变折痕贡献精确积分为手征势在菱形边界入点与出点处的差值，完全独立于菱形内部的外尔形变。",
            },
            {
                "setup_tag": "holo_circle",
                "regime": "crease_law",
                "formula": r"t < t_*:\;\Vc{\mathrm{Im}\,S_4 = -\frac{\pi c}{3}}\;\;(14|23) \quad\longrightarrow\quad t > t_*:\;\Wc{\mathrm{Im}\,S_4 = 0}\;\;(12|34)",
                "spoken_text": "对于跨时间切片的双有限区间全息四点扭曲关联，跨越临界时刻会触发连通道与非连通道的交换：实部斜率出现正比于温度的剧烈折痕，而因果虚部则从负三分之派乘中心荷瞬间坍缩归零。",
            },
            {
                "setup_tag": "holo_circle",
                "regime": "finite_nc",
                "formula": r"e^{-N_c S_{\mathrm{I}}} + e^{-N_c S_{\mathrm{II}}} = 0 \quad\text{on}\quad D=0,\quad \Vc{N_c J \equiv \pi \pmod{2\pi}}",
                "spoken_text": "在有限中心荷平滑下，同相位鞍点形成双曲正割平方激波层；但若两鞍点携带不同因果虚部，未投影复副本求和会在相变缝上遭遇相消干涉零点。而在周期圆柱上，全局同调性还会给出外间隙绕数相消的第四类鞍点。",
            },
        ],
    },
    {
        "scene": 4,
        "title": "多区间 CFT 二分性与时空互信息几何恢复",
        "beats": [
            {
                "setup_tag": "multi_cft",
                "regime": "cross_ratio",
                "formula": r"\Delta S_n^{\mathrm{4pt,rec,(1)}} = \frac{K_n}{4}\int_{\mathcal{D}_4}\Gc{R[g]}\,dA_g - \frac{1}{n-1}\int_{\mathcal{D}_4}\!du\,dv\,\Pc{\partial_u\partial_v\operatorname{Log}\mathcal{G}_n(\eta^+,\eta^-)}",
                "spoken_text": "在无边界圆周或双有限区间构型中，多点外尔协变性将四点时空熵分解为单区间边缘熵减去外尔不变的时空互信息。柯西重构残差在曲率积分之外，还会额外拾取一项左右手征交比耦合源。",
            },
            {
                "setup_tag": "multi_cft",
                "regime": "cross_ratio",
                "formula": r"\Delta_\times^{(n),\mathrm{Dirac}} \equiv 0, \qquad \partial_{\eta^+}\partial_{\eta^-}\ln\mathcal{G}_2^{\mathrm{bos}} \propto \Pc{\operatorname{Cov}_{(q_+,q_-)}(p_L^2,p_R^2) > 0}",
                "spoken_text": "这项交比源揭示出鲜明的普适类二分性：自由无质量狄拉克费米子严格手征因子化，交比残差恒等于零；而紧致化自由玻色子因双副本环面上的动量—绕数耦合，对任意紧致化半径都产生严格非零的外尔不变信号。",
            },
            {
                "setup_tag": "multi_cft",
                "regime": "self_dual",
                "formula": r"\Pc{\mathcal{F}_2(\eta^+,\eta^-;1)} = \cos\!\left(\frac{\arcsin\sqrt{\eta^+}-\arcsin\sqrt{\eta^-}}{2}\right),\quad \partial_{\eta^+}\partial_{\eta^-}\ln\mathcal{F}_2\Big|_{\eta^+=\eta^-=x} = \Gc{\frac{1}{16x(1-x)}}",
                "spoken_text": "最精妙的现象发生在自对偶半径处：在任意单时刻等时切片上，左右交比相等，余弦因子恒为一，自对偶玻色子与自由费米子的二阶双区间雷尼熵完全不可区分；但跨不等时切片独立演化左右交比，立刻暴露出非零混合导数，一举打破等时简并！",
            },
            {
                "setup_tag": "all_summary",
                "regime": "exact_beta",
                "formula": r"\Ec{\Delta^{\mathrm{rec}}\!\bigl[S_n^{\mathrm{4pt,cov}}(A_0\cup A_1)+I_n(A_0:A_1)\bigr]} = \frac{c}{48}\!\left(1+\frac{1}{n}\right)\!\int_{\mathcal{D}}\Gc{R[g]}\,dA_g",
                "spoken_text": "最后，只需将四点时空熵与重构后的时空互信息相加，所有四点交比耦合与区间间相变折痕便同步抵消。全息理论、狄拉克费米子与紧致玻色子跨越五个数量级完美坍缩回同一条外尔反常曲率直线，实现了非平衡弯曲几何的普适蒸馏。",
            },
        ],
    },
]


def all_beats() -> list[dict]:
    rows = []
    n = 0
    for sc in SCENES:
        blist = sc["beats"]
        for bi, b in enumerate(blist, 1):
            n += 1
            rows.append(
                {
                    "number": f"{sc['scene']}.{bi}",
                    "global_idx": n,
                    "scene": sc["scene"],
                    "scene_title": sc["title"],
                    "scene_len": len(blist),
                    "beat": bi,
                    "setup_tag": b["setup_tag"],
                    "regime": b["regime"],
                    "formula": b["formula"],
                    "spoken_text": b["spoken_text"],
                    "tts_text": to_tts_text(b["spoken_text"]),
                }
            )
    return rows


# Extra inline math sprites used inside scene diagrams
SCENE_SPRITES = [
    r"\Vc{\mathcal{O}(\beta^{-1})}\;\text{热流}",
    r"\Gc{\mathcal{O}(\beta^{0})}\;\text{曲率}",
    r"\Wc{X^+(t,x)},\;\Vc{X^-(t,x)}",
    r"\Gc{\mathcal{D}_1 = \mathcal{D}(p_1;C_0)}",
    r"p_1=(t_1,x_1)",
    r"q_-=(t_0,x_-)",
    r"q_+=(t_0,x_+)",
    r"\Wc{\gamma_+}",
    r"\Wc{\gamma_-}",
    r"\Gc{\frac{c}{24}\int_{\mathcal{D}_1} R\,dA_g}",
    r"\Vc{\gamma_{\mathrm{PT}}:\; D(u,v)=0}",
    r"P_{\mathrm{in}}",
    r"P_{\mathrm{out}}",
    r"\Wc{S_{\mathrm{dir}}}",
    r"\Vc{S_{\mathrm{wrap}}}",
    r"\Pc{\eta^+ \neq \eta^-}",
    r"\Ec{\eta^+ = \eta^-:\;\mathcal{F}_2 = 1}",
    r"\Wc{\operatorname{Log}\sinh\!\frac{\pi(\Delta X^+ + i\epsilon)}{\beta}}",
    r"\Vc{\operatorname{Log}\sinh\!\frac{\pi(\Delta X^- - i\epsilon)}{\beta}}",
    r"\Gc{K_n\bigl[\sigma(p_0)+\sigma(p_1)-\ln(a_0 a_1)\bigr]}",
    r"\sqrt{\gamma_{C_0}}\,n^\mu\partial_\mu\Phi = \frac{2\partial_t\Phi + (\Vc{\bar{v}-v})\partial_y\Phi}{v+\bar{v}}",
    r"\Gc{\mathrm{Re}\,\mathcal{I}_{\mathrm{crease}}} = \Vc{\left[\frac{f(u)-g(v)}{2}\right]_{P_{\mathrm{in}}}^{P_{\mathrm{out}}}}",
]

# ---------------------------------------------------------------------------
# Cairo FFI Bindings
# ---------------------------------------------------------------------------
_LIB = CDLL("/opt/homebrew/lib/libcairo.2.dylib")
_P, _D, _I = c_void_p, c_double, c_int


def _bind(name, result, *args):
    fn = getattr(_LIB, "cairo_" + name)
    fn.argtypes = args
    fn.restype = result
    return fn


_surface_for = _bind("image_surface_create_for_data", _P, POINTER(c_ubyte), _I, _I, _I, _I)
_new_context = _bind("create", _P, _P)
_free_context = _bind("destroy", None, _P)
_free_surface = _bind("surface_destroy", None, _P)
_move = _bind("move_to", None, _P, _D, _D)
_line_to = _bind("line_to", None, _P, _D, _D)
_close_path = _bind("close_path", None, _P)
_width_set = _bind("set_line_width", None, _P, _D)
_stroke = _bind("stroke", None, _P)
_fill_path = _bind("fill", None, _P)
_arc = _bind("arc", None, _P, _D, _D, _D, _D, _D)
_rgba = _bind("set_source_rgba", None, _P, _D, _D, _D, _D)
_source_surface = _bind("set_source_surface", None, _P, _P, _D, _D)
_paint_alpha = _bind("paint_with_alpha", None, _P, _D)
_set_dash = _bind("set_dash", None, _P, POINTER(_D), _I, _D)
_antialias = _bind("set_antialias", None, _P, _I)
_linejoin = _bind("set_line_join", None, _P, _I)
_linecap = _bind("set_line_cap", None, _P, _I)
_flush = _bind("surface_flush", None, _P)


def clamp01(x: float) -> float:
    return 0.0 if x <= 0.0 else (1.0 if x >= 1.0 else x)


def smooth(x: float) -> float:
    t = clamp01(x)
    return t * t * (3.0 - 2.0 * t)


def span(u: float, a: float, b: float) -> float:
    if b <= a:
        return 1.0 if u >= a else 0.0
    return smooth((u - a) / (b - a))


def lerp(a: float, b: float, u: float) -> float:
    return a + (b - a) * u


@lru_cache(maxsize=2048)
def rgba_tuple(value: str):
    return tuple(ch / 255.0 for ch in ImageColor.getcolor(value, "RGBA"))


class Surface:
    def __init__(self, data: np.ndarray, fmt: int = 0):
        self.data = np.ascontiguousarray(data)
        h, w = data.shape[:2]
        self.ptr = _surface_for(self.data.ctypes.data_as(POINTER(c_ubyte)), fmt, w, h, 4 * w)

    def __del__(self):
        if getattr(self, "ptr", None):
            _free_surface(self.ptr)
            self.ptr = None


def tile(image: Image.Image) -> Surface:
    src = np.asarray(image.convert("RGBA"), dtype=np.uint16)
    pix = np.empty(src.shape, dtype=np.uint8)
    pix[:, :, :3] = (src[:, :, 2::-1] * src[:, :, 3, None] + 127) // 255
    pix[:, :, 3] = src[:, :, 3]
    return Surface(pix, 0)


@lru_cache(maxsize=128)
def get_font(size: int) -> ImageFont.FreeTypeFont:
    return ImageFont.truetype(FONT_PATH, size)


_GLYPH_CLEAN = str.maketrans({
    "₀": "0", "₁": "1", "₂": "2", "₃": "3", "₄": "4", "₅": "5", "₆": "6", "₇": "7", "₈": "8", "₉": "9",
    "⁰": "0", "¹": "1", "²": "2", "³": "3", "⁴": "4", "⁵": "5", "⁶": "6", "⁷": "7", "⁸": "8", "⁹": "9",
    "⁺": "+", "⁻": "-", "ˣ": "x", "≪": "<<", "≫": ">>", "⇒": "->", "⇔": "<->", "∀": "任意 ", "✓": "●",
})


def clean_glyphs(s: str) -> str:
    return s.translate(_GLYPH_CLEAN)


@lru_cache(maxsize=2048)
def lettering(s: str, ink: str, size: int, anchor: str = "mm", outline: bool = False):
    s = clean_glyphs(s)
    f = get_font(2 * size)
    stroke_px = 4 if outline else 0
    x0, y0, x1, y1 = f.getbbox(s, anchor=anchor, stroke_width=stroke_px)
    a = Image.new("RGBA", (max(2, x1 - x0 + 6), max(2, y1 - y0 + 6)))
    ImageDraw.Draw(a).text(
        (3 - x0, 3 - y0), s, font=f, anchor=anchor, fill=ink,
        stroke_width=stroke_px, stroke_fill="#000000",
    )
    a = a.resize((max(1, round(a.width / 2)), max(1, round(a.height / 2))), Image.Resampling.LANCZOS)
    return tile(a), (x0 - 3) / 2.0, (y0 - 3) / 2.0


@lru_cache(maxsize=128)
def glow_orb(ink: str, r: int) -> Surface:
    size = 12 * r + 8
    m = size // 2
    mask = Image.new("L", (size, size))
    d = ImageDraw.Draw(mask)
    d.ellipse((m - r * 2, m - r * 2, m + r * 2, m + r * 2), fill=236)
    halo = mask.filter(ImageFilter.GaussianBlur(radius=1.45 * r))
    img = Image.new("RGBA", mask.size, ink)
    img.putalpha(halo)
    d = ImageDraw.Draw(img)
    d.ellipse((m - r * 2, m - r * 2, m + r * 2, m + r * 2), fill=ink)
    d.ellipse((m - r * 0.92, m - r * 0.92, m + r * 0.92, m + r * 0.92), fill="#F5FFFF")
    return tile(img.resize((size // 2, size // 2), Image.Resampling.LANCZOS))


def sprite_path(tex: str) -> Path:
    return SPRITE_DIR / (hashlib.sha256(tex.encode("utf-8")).hexdigest()[:20] + ".png")


def compile_xelatex_sprites(expressions: list[str]) -> None:
    SPRITE_DIR.mkdir(parents=True, exist_ok=True)
    tag = SPRITE_DIR / "preamble.sha256"
    sig = hashlib.sha256(PREAMBLE.encode("utf-8")).hexdigest()
    unique = list(dict.fromkeys(e for e in expressions if e))
    stale = (not tag.exists()) or (tag.read_text() != sig)
    needed = unique if stale else [s for s in unique if not sprite_path(s).is_file()]
    if not needed:
        return
    with tempfile.TemporaryDirectory(dir=SPRITE_DIR) as tmp_s:
        tmp = Path(tmp_s)
        blocks = [
            r"\begin{eqtile}\color{paperwhite}\fontsize{25}{29}\selectfont$\displaystyle "
            + eq + r"$\end{eqtile}"
            for eq in needed
        ]
        (tmp / "math.tex").write_text(PREAMBLE + "\n".join(blocks) + "\n\\end{document}\n", encoding="utf-8")
        p = subprocess.run(
            [XELATEX, "-interaction=nonstopmode", "-halt-on-error", "math.tex"],
            cwd=tmp, capture_output=True, text=True,
        )
        if p.returncode != 0:
            raise RuntimeError("XeLaTeX failed:\n" + p.stdout[-2400:] + "\n" + p.stderr[-800:])
        subprocess.run(
            [GS, "-q", "-dBATCH", "-dNOPAUSE", "-sDEVICE=pngalpha", "-r360",
             "-dTextAlphaBits=4", "-dGraphicsAlphaBits=4", "-sOutputFile=eq-%03d.png", "math.pdf"],
            cwd=tmp, check=True,
        )
        for i, s in enumerate(needed, 1):
            with Image.open(tmp / f"eq-{i:03d}.png") as im:
                im = im.convert("RGBA")
                bounds = im.getchannel("A").getbbox()
                if not bounds:
                    raise ValueError(f"Empty rendered sprite for: {s}")
                im.crop(bounds).save(sprite_path(s))
    tag.write_text(sig)
    print(f"Compiled {len(needed)} transparent XeLaTeX sprites", flush=True)


@lru_cache(maxsize=512)
def math_sprite(tex: str, max_w: int, h: int) -> Surface:
    with Image.open(sprite_path(tex)) as src:
        ratio = h / src.height
        if max_w > 0:
            ratio = min(ratio, max_w / src.width)
        img = src.resize(
            (max(1, round(src.width * ratio)), max(1, round(src.height * ratio))),
            Image.Resampling.LANCZOS,
        )
    return tile(img)


@lru_cache(maxsize=256)
def footer_height(tex: str) -> int:
    with Image.open(sprite_path(tex)) as im:
        return max(40, min(88, round(im.height * 0.48)))


SETUP_STYLES = {
    "quench_line":   ("无限直线 TFD  Beltrami-Weyl 弯曲淬火", CY, (10, 30, 42, 225)),
    "cauchy_filter": ("因果菱形滤波  协变达朗贝尔算符与 Weyl 反常", GO, (40, 30, 10, 225)),
    "holo_circle":   ("周期空间圆周  BTZ 黑洞鞍点切换与折痕势", CO, (42, 18, 20, 225)),
    "multi_cft":     ("跨切片四点函数  狄拉克费米子 vs 紧致玻色子", VI, (30, 16, 44, 225)),
    "all_summary":   ("普适几何恢复  时空互信息对消交比与相变折痕", EM, (14, 34, 24, 225)),
}

REGIME_STYLES = {
    "high_temp":   ("高温区  β << |ΔX±|", CO, (40, 18, 20, 220)),
    "geometry":    ("内禀弯曲几何  R[g] ≠ 0", GO, (40, 32, 10, 220)),
    "realtime":    ("无欧氏延拓  Schwinger-Keldysh 实时间", CY, (10, 32, 44, 220)),
    "exact_beta":  ("任意温度精确成立  β > 0", EM, (14, 34, 24, 220)),
    "local_limit": ("局域曲率极限  δt -> 0+", GO, (40, 32, 10, 220)),
    "crease_law":  ("大 c 全息相变缝  D(u,v) = 0", CO, (40, 18, 20, 220)),
    "finite_nc":   ("有限 Nc 干涉与圆柱全局同调", VI, (28, 16, 44, 220)),
    "cross_ratio": ("手征交比独立演化  (η+, η-)", VI, (28, 16, 44, 220)),
    "self_dual":   ("自对偶点  η_Lut = 1  不等时破简并", GO, (40, 32, 10, 220)),
}


@lru_cache(maxsize=16)
def pill_badge(label: str, border_hex: str, fill_rgba: tuple[int, int, int, int]) -> Surface:
    label = clean_glyphs(label)
    f = get_font(20)
    x0, y0, x1, y1 = f.getbbox(label, anchor="mm")
    w = (x1 - x0) + 52
    h = 42
    img = Image.new("RGBA", (w, h), (0, 0, 0, 0))
    dr = ImageDraw.Draw(img)
    col = ImageColor.getcolor(border_hex, "RGB")
    dr.rounded_rectangle((1, 1, w - 2, h - 2), radius=20, fill=fill_rgba, outline=col + (220,), width=2)
    dr.ellipse((14, 15, 26, 27), fill=col + (255,))
    dr.text((w / 2 + 6, h / 2), label, font=f, anchor="mm", fill=INK)
    return tile(img)


def split_caption(line: str, fnt: ImageFont.FreeTypeFont, max_w: int = 1700) -> list[str]:
    if fnt.getlength(line) <= max_w:
        return [line]
    allowed = []
    for i in range(1, len(line)):
        if line[i] in "。，、；！？：”）" or line[i - 1] in "“（":
            continue
        a, b = fnt.getlength(line[:i]), fnt.getlength(line[i:])
        if max(a, b) <= max_w:
            penalty = 0 if line[i - 1] in "，。、；？！：" else 160
            allowed.append((abs(a - b) + penalty, i))
    if not allowed:
        mid = len(line) // 2
        return [line[:mid], line[mid:]]
    return [line[: min(allowed)[1]], line[min(allowed)[1] :]]


@lru_cache(maxsize=512)
def subtitle_tile(text: str) -> Surface:
    size = 35
    chunks = split_caption(text, get_font(size), 1700)
    if len(chunks) > 1:
        size = 31
        chunks = split_caption(text, get_font(size), 1720)
    f = get_font(size)
    w = math.ceil(max(f.getlength(s) for s in chunks)) + 72
    h = 56 if len(chunks) == 1 else 88
    img = Image.new("RGBA", (w, h), (0, 0, 0, 0))
    dr = ImageDraw.Draw(img)
    dr.rounded_rectangle((0, 0, w - 1, h - 1), radius=20, fill=(10, 15, 23, 205),
                         outline=(52, 76, 98, 130), width=1)
    for j, s in enumerate(chunks):
        yy = h / 2 if len(chunks) == 1 else 24 + j * 38
        dr.text((w / 2, yy), s, font=f, anchor="mm", fill=INK, stroke_width=2, stroke_fill="#000000")
    return tile(img)


@lru_cache(maxsize=1)
def background_surface() -> np.ndarray:
    """Subtle dark radial slate 3B1B background."""
    yy, xx = np.mgrid[0:HEIGHT, 0:WIDTH].astype(np.float32)
    nx = (xx - WIDTH * 0.5) / (WIDTH * 0.65)
    ny = (yy - HEIGHT * 0.45) / (HEIGHT * 0.65)
    r2 = np.clip(nx * nx + ny * ny, 0.0, 1.4) / 1.4
    # Cairo ARGB32 on little-endian is BGRA
    bg = np.empty((HEIGHT, WIDTH, 4), dtype=np.uint8)
    bg[:, :, 2] = np.round(13 * (1.0 - r2) + 6 * r2).astype(np.uint8)   # R
    bg[:, :, 1] = np.round(21 * (1.0 - r2) + 9 * r2).astype(np.uint8)   # G
    bg[:, :, 0] = np.round(35 * (1.0 - r2) + 16 * r2).astype(np.uint8)  # B
    bg[:, :, 3] = 255
    return bg


class Canvas:
    def __init__(self):
        self.surface = Surface(background_surface().copy(), 1)
        self.cr = _new_context(self.surface.ptr)
        _antialias(self.cr, 6)
        _linejoin(self.cr, 1)
        _linecap(self.cr, 1)
        self.math_boxes: list[tuple[int, int, int, int, str]] = []

    def __del__(self):
        if getattr(self, "cr", None):
            _free_context(self.cr)
            self.cr = None

    def paint(self, obj: Surface, x: float, y: float, alpha: float = 1.0):
        a = clamp01(alpha)
        if a <= 0.004:
            return
        _source_surface(self.cr, obj.ptr, round(x), round(y))
        _paint_alpha(self.cr, a)

    def path(self, points):
        it = iter(points)
        first = next(it, None)
        if first is None:
            return
        _move(self.cr, float(first[0]), float(first[1]))
        for x, y in it:
            _line_to(self.cr, float(x), float(y))

    def line(self, points, color_: str, width: float = 2.6, alpha: float = 1.0, glow: bool = False):
        if len(points) < 2 or alpha <= 0.01:
            return
        r, g, b, ca = rgba_tuple(color_)
        a = ca * clamp01(alpha)
        if glow:
            _rgba(self.cr, r, g, b, a * 0.22)
            _width_set(self.cr, max(1.0, width * 3.0))
            self.path(points)
            _stroke(self.cr)
        _rgba(self.cr, r, g, b, a)
        _width_set(self.cr, max(0.2, width))
        self.path(points)
        _stroke(self.cr)

    def dash(self, points, color_: str, width: float = 2.2, dash_len: float = 12.0, gap_len: float = 9.0, alpha: float = 1.0):
        if len(points) < 2 or alpha <= 0.01:
            return
        pat = (_D * 2)(dash_len, gap_len)
        _set_dash(self.cr, pat, 2, 0.0)
        self.line(points, color_, width, alpha=alpha, glow=False)
        _set_dash(self.cr, None, 0, 0.0)

    def poly(self, points, color_: str, alpha: float = 1.0):
        if len(points) < 3 or alpha <= 0.01:
            return
        r, g, b, ca = rgba_tuple(color_)
        self.path(points)
        _close_path(self.cr)
        _rgba(self.cr, r, g, b, ca * clamp01(alpha))
        _fill_path(self.cr)

    def rect(self, x0: float, y0: float, x1: float, y1: float, fill: str | None = None,
             stroke: str | None = None, width: float = 2.0, alpha: float = 1.0):
        pts = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
        if fill:
            self.poly(pts, fill, alpha=alpha)
        if stroke:
            self.line(pts + [pts[0]], stroke, width=width, alpha=alpha)

    def round_box(self, x0: float, y0: float, x1: float, y1: float, r: float = 18.0,
                  fill: str | None = None, stroke: str | None = None, width: float = 2.0,
                  fill_alpha: float = 0.85, stroke_alpha: float = 0.9):
        pts = []
        corners = [
            (x1 - r, y0 + r, -math.pi / 2, 0.0),
            (x1 - r, y1 - r, 0.0, math.pi / 2),
            (x0 + r, y1 - r, math.pi / 2, math.pi),
            (x0 + r, y0 + r, math.pi, 1.5 * math.pi),
        ]
        for cx, cy, a0, a1 in corners:
            for k in range(7):
                ang = a0 + (a1 - a0) * (k / 6.0)
                pts.append((cx + r * math.cos(ang), cy + r * math.sin(ang)))
        if fill:
            self.poly(pts, fill, alpha=fill_alpha)
        if stroke:
            self.line(pts + [pts[0]], stroke, width=width, alpha=stroke_alpha)

    def arrow(self, start, end, color_: str, width: float = 2.8, head: float = 13.0, alpha: float = 1.0, glow: bool = False):
        x, y = float(end[0]), float(end[1])
        dx, dy = x - float(start[0]), y - float(start[1])
        length = math.hypot(dx, dy)
        if length < 0.5 or alpha <= 0.01:
            return
        h = min(head, length * 0.65)
        ux, uy = dx / length, dy / length
        ax, ay = x - h * ux, y - h * uy
        self.line([start, (ax + ux, ay + uy)], color_, width=width, alpha=alpha, glow=glow)
        self.poly([(x, y), (ax - 0.44 * h * uy, ay + 0.44 * h * ux), (ax + 0.44 * h * uy, ay - 0.44 * h * ux)],
                  color_, alpha=alpha)

    def circle(self, center, r: float, color_: str | None = None, width: float = 2.4,
               fill: str | None = None, alpha: float = 1.0, glow: bool = False):
        if r <= 0.1 or alpha <= 0.01:
            return
        cx, cy = float(center[0]), float(center[1])
        if fill:
            fr, fg, fb, fa = rgba_tuple(fill)
            _arc(self.cr, cx, cy, r, 0.0, TAU)
            _rgba(self.cr, fr, fg, fb, fa * clamp01(alpha))
            _fill_path(self.cr)
        if color_ and width > 0:
            sr, sg, sb, sa = rgba_tuple(color_)
            if glow:
                _arc(self.cr, cx, cy, r, 0.0, TAU)
                _rgba(self.cr, sr, sg, sb, sa * clamp01(alpha) * 0.22)
                _width_set(self.cr, width * 3.0)
                _stroke(self.cr)
            _arc(self.cr, cx, cy, r, 0.0, TAU)
            _rgba(self.cr, sr, sg, sb, sa * clamp01(alpha))
            _width_set(self.cr, width)
            _stroke(self.cr)

    def dot(self, center, color_: str, r: int = 8, alpha: float = 1.0):
        obj = glow_orb(color_, max(1, round(r)))
        self.paint(obj, center[0] - obj.data.shape[1] / 2.0, center[1] - obj.data.shape[0] / 2.0, alpha=alpha)

    def text(self, x: float, y: float, string: str, color_: str = INK, size: int = 26,
             anchor: str = "mm", alpha: float = 1.0, outline: bool = False):
        if alpha <= 0.01 or not string:
            return
        obj, dx, dy = lettering(str(string), color_, round(size), anchor, outline=outline)
        self.paint(obj, x + dx, y + dy, alpha=alpha)

    def math(self, x: float, y: float, tex: str, width: int = 0, height: int = 44, alpha: float = 1.0, track_box: bool = True):
        if alpha <= 0.008 or not tex:
            return
        obj = math_sprite(tex, round(width), round(height))
        h, w = obj.data.shape[:2]
        l, t = round(x - w / 2.0), round(y - h / 2.0)
        if track_box:
            self.math_boxes.append((l, t, l + w, t + h, tex))
        self.paint(obj, l, t, alpha=alpha)

    def fade_black(self, opacity: float):
        a = clamp01(opacity)
        if a <= 0.005:
            return
        _rgba(self.cr, 0.0, 0.0, 0.0, 1.0)
        _paint_alpha(self.cr, a)

    def array(self) -> np.ndarray:
        _flush(self.surface.ptr)
        return self.surface.data


def draw_plot_axes(c: Canvas, x0: float, y0: float, w: float, h: float,
                   xticks, yticks, xlabel: str = "", ylabel: str = "",
                   title: str = "", title_col: str = INK, alpha: float = 1.0):
    c.round_box(x0 - 18, y0 - 18, x0 + w + 22, y0 + h + 22, r=14, fill=PANEL, stroke="#21384C", width=1.4,
                fill_alpha=0.65 * alpha, stroke_alpha=0.7 * alpha)
    for frac, _ in xticks:
        gx = x0 + frac * w
        c.line([(gx, y0), (gx, y0 + h)], GRID, 1.2, alpha=alpha)
    for frac, _ in yticks:
        gy = y0 + (1.0 - frac) * h
        c.line([(x0, gy), (x0 + w, gy)], GRID, 1.2, alpha=alpha)
    c.arrow((x0, y0 + h), (x0 + w + 14, y0 + h), MUTED, 2.2, 9.0, alpha=alpha)
    c.arrow((x0, y0 + h), (x0, y0 - 14), MUTED, 2.2, 9.0, alpha=alpha)
    for frac, lbl in xticks:
        c.text(x0 + frac * w, y0 + h + 24, lbl, MUTED, 18, "mm", alpha=alpha)
    for frac, lbl in yticks:
        c.text(x0 - 24, y0 + (1.0 - frac) * h, lbl, MUTED, 18, "rm", alpha=alpha)
    if xlabel:
        c.text(x0 + w / 2.0, y0 + h + 54, xlabel, INK, 21, "mm", alpha=alpha)
    if title:
        c.text(x0 + w / 2.0, y0 - 44, title, title_col, 24, "mm", alpha=alpha)
    if ylabel:
        c.text(x0 + 10, y0 + 16, ylabel, MUTED, 18, "lm", alpha=alpha)


# ---------------------------------------------------------------------------
# Verified Stage-I & Stage-II Physics Data Loader
# ---------------------------------------------------------------------------
def _fnum(val):
    if isinstance(val, dict):
        return complex(float(val["re"]), float(val["im"]))
    return float(val)


@lru_cache(maxsize=1)
def load_verified_data() -> dict:
    s1 = json.loads((DATA_DIR / "stdm_curved_2dcft/results.json").read_text(encoding="utf-8"))
    s2 = json.loads((DATA_DIR / "stdm_circle_4pt/results.json").read_text(encoding="utf-8"))
    pd = s1["plot_data"]

    # 1. Stage-I Protocol IIIb curved causal diamond
    diam = np.asarray(pd["diamonds"]["IIIb"], dtype=float)
    ts_ray = diam[:, 0].tolist()
    xm_ray = diam[:, 1].tolist()
    xp_ray = diam[:, 2].tolist()

    # 2. Stage-I light-cone crossover at beta = 0.05
    cone = np.asarray(pd["cone"], dtype=float)
    cone = cone[np.argsort(cone[:, 0])]
    xs_scan = cone[:, 0].tolist()
    re_scan = cone[:, 1].tolist()
    im_scan = cone[:, 2].tolist()
    cone_min, cone_max = map(float, pd["bounds"])

    # 3. Stage-I temperature scan
    temp_rows = np.asarray(pd["temperature"], dtype=float)
    temp_rows = temp_rows[np.argsort(1.0 / temp_rows[:, 0])]
    temps = (1.0 / temp_rows[:, 0]).tolist()
    s_thermal = temp_rows[:, 1].tolist()
    rec1_milli = (1e3 * temp_rows[:, 2]).tolist()
    rec2_milli = (1e3 * temp_rows[:, 3]).tolist()

    # 4. Stage-II circle BTZ diamond & seam trace
    main_btz = next(s for s in s2["A"]["samples"] if "trace" in s)
    btz_diam = [[float(r[0]), float(r[1]), float(r[2])] for r in main_btz["diamond"]]
    btz_seam = [[float(r[0]), float(r[1])] for r in main_btz["trace"]]

    # 5. Stage-II 4-point holographic transition (model 14 around t_* = 1.5725)
    scan14 = next(s for s in s2["B"]["scans"] if s["model"] == "14")
    rows_b = [r for r in sorted(scan14["samples"], key=lambda r: float(r["t"]))
              if 1.5672 <= float(r["t"]) <= 1.5810]
    h4 = {
        "t_star": float(scan14["t_star"]),
        "t1_values": [float(r["t"]) for r in rows_b],
        "s_channel_re_over_c": [_fnum(r["s"]).real for r in rows_b],
        "t_channel_re_over_c": [_fnum(r["cross"]).real for r in rows_b],
        "dominant_re_over_c": [_fnum(r["selected"]).real for r in rows_b],
        "dominant_im_over_pi_c": [_fnum(r["selected"]).imag / math.pi for r in rows_b],
    }

    # 6. Stage-II compact boson vs Dirac scan over eta_Lut (beta = 0.5)
    bos_05 = [b for b in s2["boson"] if abs(float(b["beta"]) - 0.5) < 1e-9]
    sub_sl = sorted([b for b in bos_05 if b["causal"] == "spacelike"], key=lambda x: float(x["lut"]))
    sub_tl = sorted([b for b in bos_05 if b["causal"] == "timelike"], key=lambda x: float(x["lut"]))
    etas_sl = [(float(b["lut"]), 1e6 * abs(_fnum(b["rows"][0]["delta"]))) for b in sub_sl]
    etas_tl = [(float(b["lut"]), 1e6 * abs(_fnum(b["rows"][0]["delta"]))) for b in sub_tl]
    etas_w = [(float(b["lut"]), 1e6 * abs(_fnum(b["rows"][2]["delta"]))) for b in sub_sl]

    # 7. Universal mutual-information collapse across all three CFT families
    collapse_pts = []
    for r in s2["Dirac"]["extrapolated"]:
        v1, v2 = abs(float(r["curvature"])), abs(_fnum(r["compens_rec"]))
        if v1 > 1e-8 and v2 > 1e-8:
            collapse_pts.append(("dirac", math.log10(v1), math.log10(v2)))
    for b in s2["boson"]:
        for q in b["rows"]:
            if float(q["rho"]) > 0:
                v1, v2 = abs(float(q["curvature"])), abs(_fnum(q["compensated"]))
                if v1 > 1e-8 and v2 > 1e-8:
                    collapse_pts.append(("boson", math.log10(v1), math.log10(v2)))
    for r in s2["B"]["samples"]:
        v1, v2 = abs(float(r["bulk"])), abs(_fnum(r["compensated"]))
        if v1 > 1e-8 and v2 > 1e-8:
            collapse_pts.append(("holo", math.log10(v1), math.log10(v2)))

    return {
        "ts_ray": ts_ray,
        "xp_ray": xp_ray,
        "xm_ray": xm_ray,
        "xs_scan": xs_scan,
        "re_scan": re_scan,
        "im_scan": im_scan,
        "cone_min": cone_min,
        "cone_max": cone_max,
        "temps": temps,
        "s_thermal": s_thermal,
        "rec1_milli": rec1_milli,
        "rec2_milli": rec2_milli,
        "btz_diam": btz_diam,
        "btz_seam": btz_seam,
        "h4": h4,
        "etas_sl": etas_sl,
        "etas_tl": etas_tl,
        "etas_w": etas_w,
        "collapse_pts": collapse_pts,
    }


# ---------------------------------------------------------------------------
# Scene Choreography (Strictly bounded inside y in [96, 804])
# ---------------------------------------------------------------------------
def draw_scene1(c: Canvas, b: int, u: float, d: dict):
    if b == 1:
        # Grand title banner + Thermal tsunami vs subtle curvature signal comparison
        a1 = span(u, 0.0, 0.22)
        c.text(960, 150, "从高温非平衡淬火中蒸馏时空曲率", INK, 46, "mm", alpha=a1)
        c.text(960, 206, "Distilling Spacetime Curvature from High-Temperature Quenches via Spacetime Density Matrices",
               CY, 22, "mm", alpha=a1)

        # Left card: O(beta^-1) thermal tsunami drowning O(beta^0) curvature
        a2 = span(u, 0.16, 0.45)
        c.round_box(110, 265, 920, 775, r=20, fill=PANEL, stroke="#29445A", width=2.0, fill_alpha=0.82 * a2, stroke_alpha=0.85 * a2)
        c.text(515, 312, "困境一：高温弹道热流淹没量子几何", CO, 26, "mm", alpha=a2)
        base_y = 675
        c.line([(165, base_y), (865, base_y)], MUTED, 2.0, alpha=a2)
        # Animated thermal tsunami wave (coral) vs tiny golden curvature ripple
        pts_th, pts_curv = [], []
        for i in range(121):
            frac = i / 120.0
            xx = 175 + frac * 680
            th_h = 265 * (0.62 + 0.25 * math.sin(5.0 * frac - 4.2 * u) + 0.12 * math.cos(11.0 * frac + 5.0 * u))
            cv_h = 24 * math.exp(-((frac - 0.5) / 0.22) ** 2) * (1.0 + 0.2 * math.sin(3.0 * u))
            pts_th.append((xx, base_y - th_h * span(u, 0.20, 0.58)))
            pts_curv.append((xx, base_y - cv_h))
        c.poly([(175, base_y)] + pts_th + [(855, base_y)], CO, alpha=0.20 * a2)
        c.line(pts_th, CO, 3.4, alpha=a2, glow=True)
        c.line(pts_curv, GO, 3.4, alpha=a2, glow=True)
        c.math(350, 392, r"\Vc{\mathcal{O}(\beta^{-1})}\;\text{热流}", height=36, alpha=a2)
        c.math(690, 622, r"\Gc{\mathcal{O}(\beta^{0})}\;\text{曲率}", height=34, alpha=a2)
        c.text(515, 726, "单时刻纠缠熵被热体积律主导，曲率修正深埋水下", MUTED, 20, "mm", alpha=a2)

        # Right card: No global Euclidean continuation on dynamical curved manifolds
        a3 = span(u, 0.38, 0.68)
        c.round_box(995, 265, 1810, 775, r=20, fill=PANEL, stroke="#29445A", width=2.0, fill_alpha=0.82 * a3, stroke_alpha=0.85 * a3)
        c.text(1402, 312, "困境二：含时弯曲流形缺乏全局欧氏延拓", CY, 26, "mm", alpha=a3)
        # Warped Lorentzian grid with forbidden Wick rotation arrow
        for k in range(-3, 4):
            gpts = []
            for j in range(41):
                s = j / 40.0
                gx = 1100 + s * 600
                gy = 520 + k * 36 + 22 * math.sin(3.6 * s + 0.7 * k + 2.0 * u) * math.exp(-((s - 0.5) / 0.35) ** 2)
                gpts.append((gx, gy))
            c.line(gpts, "#28506E", 1.8, alpha=a3)
        c.text(1245, 402, "一般非解析洛伦兹度规 g_μν(t, x)", INK, 21, "mm", alpha=a3)
        c.arrow((1250, 665), (1560, 665), CO, 3.2, 13, alpha=a3)
        c.text(1405, 635, "Wick 旋转  t → -iτ  失效", CO, 23, "mm", alpha=a3)
        # Red cross over Wick arrow
        c.line([(1385, 648), (1425, 682)], CO, 4.2, alpha=a3)
        c.line([(1385, 682), (1425, 648)], CO, 4.2, alpha=a3)
        c.text(1402, 726, "传统类时纠缠熵依赖欧氏关联函数解析延拓", MUTED, 20, "mm", alpha=a3)

    elif b == 2:
        # Beltrami-Weyl quench & velocity-induced intrinsic curvature R_{rho=0}
        a1 = span(u, 0.0, 0.25)
        draw_plot_axes(c, 150, 185, 720, 520, [(0.0, "-2"), (0.5, "0"), (1.0, "+2")],
                       [(0.0, "0.6"), (0.5, "1.0"), (1.0, "1.4")],
                       xlabel="空间坐标 x", title="非均匀哈密顿量速度包络 v(t,x), v̄(t,x)", title_col=CY, alpha=a1)
        xs = np.linspace(-2.2, 2.2, 140)
        pts_v, pts_vb = [], []
        t_anim = 0.8 * u
        for xv in xs:
            vv = 1.0 + 0.25 * math.cos(t_anim) / math.cosh(xv)
            vb = 1.0 - 0.18 * math.cos(0.7 * t_anim) / math.cosh(xv - 0.35)
            px = 150 + ((xv + 2.2) / 4.4) * 720
            pts_v.append((px, 185 + (1.0 - (vv - 0.6) / 0.8) * 520))
            pts_vb.append((px, 185 + (1.0 - (vb - 0.6) / 0.8) * 520))
        c.line(pts_v, CY, 3.6, alpha=a1, glow=True)
        c.line(pts_vb, CO, 3.2, alpha=a1, glow=True)
        c.text(720, 245, "右行速度 v(t,x)", CY, 21, "lm", alpha=a1)
        c.text(720, 285, "左行速度 v̄(t,x)", CO, 21, "lm", alpha=a1)
        # Tilted local micro-lightcones along bottom
        for xk in (-1.5, -0.75, 0.0, 0.75, 1.5):
            vv = 1.0 + 0.25 * math.cos(t_anim) / math.cosh(xk)
            vb = 1.0 - 0.18 * math.cos(0.7 * t_anim) / math.cosh(xk - 0.35)
            cx = 150 + ((xk + 2.2) / 4.4) * 720
            cy = 635
            c.poly([(cx, cy), (cx + 34 * vv, cy - 42), (cx - 34 * vb, cy - 42)], CY, alpha=0.18 * a1)
            c.line([(cx, cy), (cx + 34 * vv, cy - 42)], CY, 2.2, alpha=a1)
            c.line([(cx, cy), (cx - 34 * vb, cy - 42)], CO, 2.2, alpha=a1)
            c.dot((cx, cy), INK, 4, alpha=a1)

        a2 = span(u, 0.28, 0.60)
        draw_plot_axes(c, 1050, 185, 720, 520, [(0.0, "-2"), (0.5, "0"), (1.0, "+2")],
                       [(0.0, "-0.5"), (0.5, "0.0"), (1.0, "+0.5")],
                       xlabel="空间坐标 x", title="即使 ρ = 0 也涌现非零里奇曲率 R(x)", title_col=GO, alpha=a2)
        pts_r = []
        for xv in xs:
            # Static symmetric benchmark R = -2 v'' / v for v = 1 + 0.25 sech(x)
            ch = math.cosh(xv)
            vv = 1.0 + 0.25 / ch
            vpp = 0.25 * (1.0 - 2.0 / (ch * ch)) / ch  # d^2(sech x)/dx^2 = sech x - 2 sech^3 x (wait: (sech x)'' = sech x (tanh^2 x - sech^2 x) = sech x (1 - 2 sech^2 x))
            rr = -2.0 * vpp / vv
            px = 1050 + ((xv + 2.2) / 4.4) * 720
            py = 185 + (1.0 - (rr + 0.5) / 1.0) * 520
            pts_r.append((px, py))
        mid_y = 185 + 0.5 * 520
        c.poly([(1050, mid_y)] + pts_r + [(1770, mid_y)], GO, alpha=0.20 * a2)
        c.line(pts_r, GO, 3.8, alpha=a2, glow=True)
        c.text(1410, 246, "纯非均匀哈密顿量驱动 ⇔ 等效内禀弯曲时空", GO, 21, "mm", alpha=a2)

    elif b == 3:
        # Two Cauchy slices C_0, C_1 + Schwinger-Keldysh real-time STDM + null characteristics X^pm
        a1 = span(u, 0.0, 0.25)
        c.round_box(110, 140, 1120, 775, r=20, fill=PANEL, stroke="#29445A", width=2.0, fill_alpha=0.82 * a1, stroke_alpha=0.85 * a1)
        c.text(615, 188, "不等时柯西切片上的实时间时空密度矩阵 T_{A0 A1}", CY, 26, "mm", alpha=a1)
        # Quench slice t=0+, C_0 (t_0), C_1 (t_1)
        y_q, y_c0, y_c1 = 680, 520, 300
        c.dash([(180, y_q), (1050, y_q)], MUTED, 2.0, alpha=a1)
        c.text(225, y_q + 28, "t = 0+ 淬火面 (X± = x)", MUTED, 19, "lm", alpha=a1)
        c.line([(180, y_c0), (1050, y_c0)], "#4C7390", 2.6, alpha=a1)
        c.line([(180, y_c1), (1050, y_c1)], "#4C7390", 2.6, alpha=a1)
        # Half-line cuts A_0 = (-inf, x_0) on C_0 and A_1 = (x_1, +inf) on C_1
        x0_px, x1_px = 520, 670
        c.line([(180, y_c0), (x0_px, y_c0)], CY, 6.0, alpha=a1, glow=True)
        c.line([(x1_px, y_c1), (1050, y_c1)], CO, 6.0, alpha=a1, glow=True)
        c.dot((x0_px, y_c0), CY, 8, alpha=a1)
        c.dot((x1_px, y_c1), CO, 8, alpha=a1)
        c.text(350, y_c0 - 26, "子区域 A₀ ⊂ C₀ (t = t₀)", CY, 22, "mm", alpha=a1)
        c.text(860, y_c1 - 26, "子区域 A₁ ⊂ C₁ (t = t₁)", CO, 22, "mm", alpha=a1)

        # Animated null characteristics X^+ and X^- flowing down to t=0+
        a2 = span(u, 0.25, 0.65)
        for px_start, y_start, col_tag in ((x0_px, y_c0, CY), (x1_px, y_c1, CO)):
            n_seg = 36
            pts_plus, pts_minus = [], []
            for k in range(round(n_seg * a2) + 1):
                s = k / n_seg
                yy = lerp(y_start, y_q, s)
                dy = (yy - y_start)
                pts_plus.append((px_start - 0.72 * dy - 18 * math.sin(2.5 * s), yy))
                pts_minus.append((px_start + 0.68 * dy + 15 * math.sin(2.2 * s), yy))
            c.line(pts_plus, CY, 2.8, alpha=a2, glow=True)
            c.line(pts_minus, CO, 2.8, alpha=a2, glow=True)
        c.math(615, 730, r"\Wc{X^+(t,x)},\;\Vc{X^-(t,x)}", height=36, alpha=a2)

        # Right card: Key properties of T_{A0 A1}
        a3 = span(u, 0.42, 0.75)
        c.round_box(1170, 140, 1810, 775, r=20, fill=PANEL, stroke="#29445A", width=2.0, fill_alpha=0.85 * a3, stroke_alpha=0.85 * a3)
        c.text(1490, 195, "时空密度矩阵三大核心性质", GO, 26, "mm", alpha=a3)
        items = [
            ("1. 单位迹与边缘态还原", "tr T_{A0 A1} = 1，单切片取迹精确还原 ρ_{A0}, ρ_{A1}", CY),
            ("2. 类时接触下的非厄米性", "因果相连时 T ≠ T†，共轭反演 Wightman 算符次序", CO),
            ("3. 测地固有截断协变性", "结合特征线输运与固有紫外截断 a₀, a₁ 无需欧氏延拓", GO),
        ]
        for idx, (head, desc, col) in enumerate(items):
            yy = 295 + idx * 155
            c.round_box(1210, yy - 42, 1770, yy + 72, r=14, fill="#122031", stroke=col, width=1.6, fill_alpha=0.8 * a3, stroke_alpha=0.75 * a3)
            c.text(1235, yy - 8, head, col, 23, "lm", alpha=a3)
            c.text(1235, yy + 34, desc, INK, 19, "lm", alpha=a3)

    elif b == 4:
        # Real verified light-cone scan at beta = 0.05!
        a1 = span(u, 0.0, 0.25)
        xs = d["xs_scan"]
        re_v = d["re_scan"]
        im_v = d["im_scan"]
        xmin, xmax = xs[0], xs[-1]

        # Left plot: Re S_ST^cov
        x0, y0, w, h = 135, 190, 740, 510
        draw_plot_axes(c, x0, y0, w, h, [(0.0, "-1.7"), (0.486, "0.0"), (1.0, "+1.8")],
                       [(0.0, "18"), (0.5, "29"), (1.0, "40")],
                       xlabel="后切片端点位置 x₁", title="实部 Re S_ST^cov (高温 β = 0.05)", title_col=CY, alpha=a1)
        # Shaded causal cone
        cL = x0 + ((d["cone_min"] - xmin) / (xmax - xmin)) * w
        cR = x0 + ((d["cone_max"] - xmin) / (xmax - xmin)) * w
        c.rect(cL, y0, cR, y0 + h, fill=CY, alpha=0.10 * a1)
        c.dash([(cL, y0), (cL, y0 + h)], CY, 1.8, alpha=a1)
        c.dash([(cR, y0), (cR, y0 + h)], CY, 1.8, alpha=a1)
        c.text((cL + cR) / 2, y0 + 38, "弯曲未来光锥", CY, 20, "mm", alpha=a1)

        n_draw = max(2, round(len(xs) * span(u, 0.12, 0.78)))
        pts_re = [
            (x0 + ((xs[i] - xmin) / (xmax - xmin)) * w, y0 + (1.0 - clamp01((re_v[i] - 18.0) / 22.0)) * h)
            for i in range(n_draw)
        ]
        c.line(pts_re, CY, 3.8, alpha=a1, glow=True)
        c.dot(pts_re[-1], CY, 7, alpha=a1)

        # Right plot: Im S_ST^cov
        rx0 = 1045
        draw_plot_axes(c, rx0, y0, w, h, [(0.0, "-1.7"), (0.486, "0.0"), (1.0, "+1.8")],
                       [(0.0, "-π/6"), (0.5, "-π/12"), (1.0, "0")],
                       xlabel="后切片端点位置 x₁", title="虚部 Im S_ST^cov 因果相变台阶", title_col=CO, alpha=a1)
        cL2 = rx0 + ((d["cone_min"] - xmin) / (xmax - xmin)) * w
        cR2 = rx0 + ((d["cone_max"] - xmin) / (xmax - xmin)) * w
        c.rect(cL2, y0, cR2, y0 + h, fill=CO, alpha=0.10 * a1)
        pts_im = [
            (rx0 + ((xs[i] - xmin) / (xmax - xmin)) * w, y0 + (1.0 - clamp01((im_v[i] + 0.62) / 0.72)) * h)
            for i in range(n_draw)
        ]
        c.line(pts_im, CO, 3.8, alpha=a1, glow=True)
        c.dot(pts_im[-1], CO, 7, alpha=a1)


def draw_scene2(c: Canvas, b: int, u: float, d: dict):
    if b == 1:
        # Wave operator Box_g annihilates chiral thermal terms, keeps Weyl anomaly R[g]
        a1 = span(u, 0.0, 0.25)
        c.text(960, 148, "协变波动算符滤波：一举湮灭任意温度的手征热流", GO, 34, "mm", alpha=a1)
        cards = [
            ("右行热准粒子项", r"\Wc{\operatorname{Log}\sinh\!\frac{\pi(\Delta X^+ + i\epsilon)}{\beta}}", "仅依赖 X+  ->  对 X- 求导恒为零", CY, True),
            ("左行热准粒子项", r"\Vc{\operatorname{Log}\sinh\!\frac{\pi(\Delta X^- - i\epsilon)}{\beta}}", "仅依赖 X-  ->  对 X+ 求导恒为零", CO, True),
            ("外尔共形与截断项", r"\Gc{K_n\bigl[\sigma(p_0)+\sigma(p_1)-\ln(a_0 a_1)\bigr]}", "-2 □_g σ = R[g]  ->  纯几何曲率源!", GO, False),
        ]
        for idx, (title, expr_tex, res, col, killed) in enumerate(cards):
            ak = span(u, 0.12 + idx * 0.18, 0.36 + idx * 0.18)
            xL = 110 + idx * 580
            xR = xL + 540
            c.round_box(xL, 225, xR, 745, r=20, fill=PANEL, stroke=col, width=2.2, fill_alpha=0.84 * ak, stroke_alpha=0.85 * ak)
            c.text((xL + xR) / 2, 275, title, col, 27, "mm", alpha=ak)
            c.math((xL + xR) / 2, 370, expr_tex, width=480, height=58 if idx < 2 else 38, alpha=ak)
            c.arrow(((xL + xR) / 2, 435), ((xL + xR) / 2, 535), col, 3.2, 13, alpha=ak)
            c.text((xL + xR) / 2 + 78, 485, "作用 □_g", MUTED, 20, "lm", alpha=ak)
            if killed:
                c.round_box(xL + 45, 570, xR - 45, 695, r=14, fill="#1A1520", stroke=MUTED, width=1.6, fill_alpha=0.8 * ak, stroke_alpha=0.6 * ak)
                c.text((xL + xR) / 2, 615, "精确湮灭归零  0", CO, 28, "mm", alpha=ak)
                c.text((xL + xR) / 2, 662, res, MUTED, 19, "mm", alpha=ak)
            else:
                c.round_box(xL + 35, 565, xR - 35, 705, r=14, fill="#2A220C", stroke=GO, width=2.4, fill_alpha=0.88 * ak, stroke_alpha=0.95 * ak)
                c.text((xL + xR) / 2, 612, "唯一幸存项：-(K_n / 2) R[g]", GO, 25, "mm", alpha=ak)
                c.text((xL + xR) / 2, 662, res, INK, 19, "mm", alpha=ak)

    elif b == 2:
        # Real curved causal diamond D_1 vs flat rays + shift-vector normal flux
        a1 = span(u, 0.0, 0.25)
        x0, y0, w, h = 150, 185, 860, 520
        draw_plot_axes(c, x0, y0, w, h, [(0.0, "-1.2"), (0.4, "0.0"), (0.8, "+1.2"), (1.0, "+1.8")],
                       [(0.0, "0.0"), (0.5, "0.6"), (1.0, "1.2")],
                       xlabel="空间坐标 x", title="真实弯曲因果菱形 D₁ vs 平直光锥 (±1)", title_col=CY, alpha=a1)
        def to_px(xv, tv):
            return (x0 + ((xv + 1.2) / 3.0) * w, y0 + (1.0 - tv / 1.25) * h)

        ts = d["ts_ray"]
        xp = d["xp_ray"]  # t goes from 0 at index 0 to apex at index -1
        xm = d["xm_ray"]
        apex_x, apex_t = 0.5 * (xm[-1] + xp[-1]), ts[-1]
        p_apex = to_px(apex_x, apex_t)
        c.dash([p_apex, to_px(apex_x - apex_t, 0.0)], MUTED, 2.2, alpha=a1)
        c.dash([p_apex, to_px(apex_x + apex_t, 0.0)], MUTED, 2.2, alpha=a1)

        # Curved diamond polygon (trace from apex down to t=0)
        poly_pts = [to_px(xm[i], ts[i]) for i in range(len(ts))] + [to_px(xp[i], ts[i]) for i in reversed(range(len(ts)))]
        c.poly(poly_pts, CY, alpha=0.16 * a1)
        n_ray = max(2, round(len(ts) * span(u, 0.12, 0.55)))
        rev_idx = list(reversed(range(len(ts))))[:n_ray]
        c.line([to_px(xm[i], ts[i]) for i in rev_idx], CY, 3.8, alpha=a1, glow=True)
        c.line([to_px(xp[i], ts[i]) for i in rev_idx], CY, 3.8, alpha=a1, glow=True)
        q_minus = to_px(xm[0], ts[0])
        q_plus = to_px(xp[0], ts[0])
        c.line([q_minus, q_plus], GO, 4.0, alpha=span(u, 0.45, 0.70), glow=True)
        # Covariant normal flux arrows tilted by shift (vbar - v)
        a_flux = span(u, 0.50, 0.80)
        for k in range(7):
            fx = lerp(q_minus[0] + 35, q_plus[0] - 35, k / 6.0)
            fy = q_minus[1]
            c.arrow((fx, fy + 26), (fx - 12, fy - 28), CO, 2.6, 10, alpha=a_flux)
        c.dot(p_apex, GO, 8, alpha=a1)
        c.dot(q_minus, CY, 7, alpha=a_flux)
        c.dot(q_plus, CY, 7, alpha=a_flux)
        c.math(p_apex[0], p_apex[1] - 30, r"p_1=(t_1,x_1)", height=30, alpha=a1)
        c.math((q_minus[0] + q_plus[0]) / 2, y0 + 290, r"\Gc{\mathcal{D}_1 = \mathcal{D}(p_1;C_0)}", height=38, alpha=a1)

        # Right callout box explaining shift vector necessity
        a3 = span(u, 0.35, 0.70)
        c.round_box(1085, 185, 1805, 705, r=20, fill=PANEL, stroke=CO, width=2.0, fill_alpha=0.86 * a3, stroke_alpha=0.85 * a3)
        c.text(1445, 240, "为什么协变法向通量不可或缺？", CO, 27, "mm", alpha=a3)
        c.text(1445, 320, "当左右波速不对称 (v ≠ v̄) 时，度规含非零移位矢量", INK, 21, "mm", alpha=a3)
        c.text(1445, 365, "βˣ = (v - v̄)/2，柯西面单位法向发生洛伦兹倾斜：", INK, 21, "mm", alpha=a3)
        c.round_box(1130, 410, 1760, 530, r=14, fill="#19283A", stroke=CY, width=1.6, fill_alpha=0.85 * a3, stroke_alpha=0.8 * a3)
        c.math(1445, 470, r"\sqrt{\gamma_{C_0}}\,n^\mu\partial_\mu\Phi = \frac{2\partial_t\Phi + (\Vc{\bar{v}-v})\partial_y\Phi}{v+\bar{v}}", width=590, height=58, alpha=a3)
        c.text(1445, 595, "对照检验：在平直非对称背景 (v=1.25, v̄=0.9, R=0) 上", GO, 20, "mm", alpha=a3)
        c.text(1445, 640, "保留移位项残差 < 1e-50；漏掉则产生 O(1) 伪曲率！", CO, 21, "mm", alpha=a3)

    elif b == 3:
        # Verified Temperature Sweep: Thermal growth vs rock-steady Curvature Plateaus!
        a1 = span(u, 0.0, 0.22)
        x0, y0, w, h = 165, 185, 960, 520
        draw_plot_axes(c, x0, y0, w, h, [(0.0, "0"), (0.25, "5"), (0.5, "10"), (0.75, "15"), (1.0, "20")],
                       [(0.0, "0"), (0.5, "12"), (1.0, "24")],
                       xlabel="温度 T = β⁻¹  (跨越 40 倍温区扫描)", title="高温热增长 vs 柯西残差曲率平台 (实测数据)", title_col=GO, alpha=a1)
        temps = d["temps"]
        sth = d["s_thermal"]
        r1 = d["rec1_milli"]
        r2 = d["rec2_milli"]

        # Map T in [0, 21], left axis S in [0, 24], right axis 10^3 Delta S in [4.0, 7.2]
        pts_s, pts_r1, pts_r2 = [], [], []
        for tt, sv, v1, v2 in zip(temps, sth, r1, r2):
            px = x0 + (tt / 21.0) * w
            pts_s.append((px, y0 + (1.0 - sv / 24.0) * h))
            pts_r1.append((px, y0 + (1.0 - (v1 - 4.0) / 3.2) * h))
            pts_r2.append((px, y0 + (1.0 - (v2 - 4.0) / 3.2) * h))

        a_curve = span(u, 0.15, 0.72)
        # Plateau reference dashed lines
        c.dash([(x0, pts_r1[0][1]), (x0 + w, pts_r1[0][1])], EM, 2.4, alpha=a_curve)
        c.dash([(x0, pts_r2[0][1]), (x0 + w, pts_r2[0][1])], GO, 2.4, alpha=a_curve)
        c.line(pts_s, CO, 3.6, alpha=a_curve, glow=True)
        for p in pts_s:
            c.dot(p, CO, 7, alpha=a_curve)
        for p in pts_r1:
            c.dot(p, EM, 8, alpha=a_curve)
        for p in pts_r2:
            c.dot(p, GO, 8, alpha=a_curve)

        c.text(x0 + 575, y0 + 115, "原始时空熵 Re S_ST^cov ∝ T", CO, 22, "lm", alpha=a_curve)
        c.text(x0 + 530, pts_r2[0][1] - 28, "双菱形残差 ΔS^rec,(2) = 5.79e-3 (恒定!)", GO, 21, "lm", alpha=a_curve)
        c.text(x0 + 530, pts_r1[0][1] + 30, "单菱形残差 ΔS^rec,(1) = 4.65e-3 (恒定!)", EM, 21, "lm", alpha=a_curve)

        # Right summary checklist of annihilated noises
        a3 = span(u, 0.38, 0.75)
        c.round_box(1195, 185, 1805, 705, r=20, fill=PANEL, stroke=EM, width=2.0, fill_alpha=0.86 * a3, stroke_alpha=0.85 * a3)
        c.text(1500, 240, "精确对消的四类非几何背景", EM, 26, "mm", alpha=a3)
        checks = [
            ("✓  O(β⁻¹) 弹道热流体积律", CO),
            ("✓  平直坐标重参数化雅可比项", CY),
            ("✓  紫外固有测地截断 ln(a₀ a₁)", MUTED),
            ("✓  类时因果换位子虚部 -iπK_n", VI),
            ("★  唯一留存：(K_n/4) ∫_D R dA_g", GO),
        ]
        for idx, (txt, col) in enumerate(checks):
            c.text(1235, 325 + idx * 74, txt, col, 23, "lm", alpha=a3)

    elif b == 4:
        # Contact-pole speed cancellation + Lorentzian Gauss-Bonnet boost holonomy
        a1 = span(u, 0.0, 0.28)
        c.round_box(110, 165, 920, 745, r=20, fill=PANEL, stroke=CY, width=2.0, fill_alpha=0.85 * a1, stroke_alpha=0.85 * a1)
        c.text(515, 220, "反厄米换位子通道：接触极点速度精确约化", CY, 25, "mm", alpha=a1)
        c.text(515, 310, "在初切片重合点 y = x₀ + z 处展开协变法向导数：", INK, 21, "mm", alpha=a1)
        c.round_box(155, 360, 875, 470, r=14, fill="#132234", stroke=CY, width=1.6, fill_alpha=0.85 * a1, stroke_alpha=0.8 * a1)
        c.text(515, 415, "[±2 v_± J_± + (v̄ - v) J_±] / (v + v̄)  ≡  ± J_±", GO, 24, "mm", alpha=a1)
        c.text(515, 540, "局部波速 v(t₀,x₀) 与 v̄(t₀,x₀) 在积分前恒等约去！", EM, 22, "mm", alpha=a1)
        c.text(515, 595, "洛伦兹核积分跨越极点精确复现因果虚部 -iπK_n", INK, 20, "mm", alpha=a1)
        c.text(515, 650, "⇒ 曲率对换位子虚部零重整化 (Im ΔS^rec ≡ 0)", MUTED, 20, "mm", alpha=a1)

        a2 = span(u, 0.30, 0.65)
        c.round_box(995, 165, 1810, 745, r=20, fill=PANEL, stroke=GO, width=2.0, fill_alpha=0.85 * a2, stroke_alpha=0.85 * a2)
        c.text(1402, 220, "厄米对称通道：洛伦兹高斯—博内快度绕数", GO, 25, "mm", alpha=a2)
        # Shrinking diamond animation around p_0
        shrink = lerp(1.0, 0.42, 0.5 - 0.5 * math.cos(TAU * u))
        cx, cy = 1402, 495
        dw, dh = 230 * shrink, 165 * shrink
        pts_d = [(cx, cy - dh), (cx + dw, cy), (cx, cy + dh), (cx - dw, cy)]
        c.poly(pts_d, GO, alpha=0.20 * a2)
        c.line(pts_d + [pts_d[0]], GO, 3.6, alpha=a2, glow=True)
        c.dot((cx, cy), GO, 7, alpha=a2)
        c.arrow((cx - dw * 0.6, cy - dh * 0.4), (cx - 10, cy - dh - 8), CY, 2.8, 11, alpha=a2)
        c.arrow((cx + 10, cy - dh - 8), (cx + dw * 0.6, cy - dh * 0.4), CY, 2.8, 11, alpha=a2)
        c.text(1402, 292, "收缩菱形高度 δt → 0+ 即可逐点扫描局域曲率密度", INK, 20, "mm", alpha=a2)
        c.text(1402, 700, "外尔迹反常 ⟨T^μ_μ⟩ ∝ c R[g] 充当手征解耦的唯一几何阻碍", GO, 20, "mm", alpha=a2)


def draw_scene3(c: Canvas, b: int, u: float, d: dict):
    if b == 1:
        # Spatial circle S^1_L + BTZ black hole direct vs horizon-wrapping geodesics
        a1 = span(u, 0.0, 0.25)
        c.text(960, 148, "有限空间圆周 S¹_L (β < L)：三维 BTZ 黑洞中的双鞍点竞争", CO, 32, "mm", alpha=a1)
        cx, cy = 540, 480
        R_out, R_bh = 250, 92
        c.circle((cx, cy), R_out, "#4A708B", 3.0, fill="#0D1826", alpha=a1)
        c.circle((cx, cy), R_bh, CO, 3.2, fill="#1E0B0E", alpha=a1, glow=True)
        c.text(cx, cy - 12, "BTZ 视界", CO, 21, "mm", alpha=a1)
        c.text(cx, cy + 16, "S_BH", CO, 20, "mm", alpha=a1)
        # Boundary points p_0, p_1 on circle
        th0, th1 = -0.75, 0.75
        p0 = (cx + R_out * math.cos(th0), cy + R_out * math.sin(th0))
        p1 = (cx + R_out * math.cos(th1), cy + R_out * math.sin(th1))
        # Direct geodesic (cyan inward arc)
        dir_pts = []
        for k in range(41):
            s = k / 40.0
            ang = lerp(th0, th1, s)
            rad = R_out - 88 * math.sin(math.pi * s)
            dir_pts.append((cx + rad * math.cos(ang), cy + rad * math.sin(ang)))
        c.line(dir_pts, CY, 4.0, alpha=span(u, 0.15, 0.45), glow=True)
        # Horizon-wrapping geodesic (coral complementary arc + horizon)
        wrap_pts = []
        for k in range(51):
            s = k / 50.0
            ang = lerp(th1, th0 + TAU, s)
            rad = R_out - 115 * math.sin(math.pi * s)
            wrap_pts.append((cx + rad * math.cos(ang), cy + rad * math.sin(ang)))
        aw = span(u, 0.35, 0.68)
        c.line(wrap_pts, CO, 3.8, alpha=aw, glow=True)
        c.circle((cx, cy), R_bh + 12, CO, 3.2, alpha=aw, glow=True)
        c.dot(p0, INK, 8, alpha=a1)
        c.dot(p1, INK, 8, alpha=a1)
        c.math(cx + 200, cy, r"\Wc{S_{\mathrm{dir}}}", height=34, alpha=a1)
        c.math(cx - 195, cy - 15, r"\Vc{S_{\mathrm{wrap}}}", height=34, alpha=aw)

        # Right explanation card
        a3 = span(u, 0.30, 0.65)
        c.round_box(940, 215, 1805, 735, r=20, fill=PANEL, stroke="#29445A", width=2.0, fill_alpha=0.86 * a3, stroke_alpha=0.85 * a3)
        c.text(1372, 275, "两支全息鞍点的结构特征", GO, 27, "mm", alpha=a3)
        c.text(1000, 360, "• 直连分支 S_dir：沿升腾特征线 ΔX± 传播", CY, 23, "lm", alpha=a3)
        c.text(1000, 430, "• 缠绕分支 S_wrap：互补弦长 L - ΔX± 加上视界热熵 S_BH", CO, 23, "lm", alpha=a3)
        c.text(1000, 515, "• 关键观察：两鞍点共享完全相同的端点外尔因子 σ(p_i)", GO, 23, "lm", alpha=a3)
        c.text(1000, 585, "  ⇒ 鞍点差 δS = D(X⁺,X⁻) + i J 保持严格手征可分：", INK, 22, "lm", alpha=a3)
        c.text(1372, 660, "D(u, v) = f(u) + g(v)", GO, 28, "mm", alpha=a3)

    elif b == 2:
        # Seam-Endpoint Potential Theorem across real verified BTZ diamond
        a1 = span(u, 0.0, 0.25)
        x0, y0, w, h = 150, 190, 820, 515
        draw_plot_axes(c, x0, y0, w, h, [(0.0, "3.85"), (0.5, "3.90"), (1.0, "3.95")],
                       [(0.0, "0.00"), (0.5, "0.05"), (1.0, "0.10")],
                       xlabel="圆周空间坐标 x (L = 4, β = 0.9)", title="因果菱形内的真实相变缝 γ_PT 与边界入点/出点", title_col=CO, alpha=a1)
        def map_btz(xv, tv):
            return (x0 + ((xv - 3.845) / 0.106) * w, y0 + (1.0 - tv / 0.108) * h)

        bd = d["btz_diam"]
        bs = d["btz_seam"]
        diam_poly = [map_btz(r[1], r[0]) for r in bd] + [map_btz(r[2], r[0]) for r in reversed(bd)]
        c.poly(diam_poly, CY, alpha=0.16 * a1)
        # Shade right horizon-wrap sub-polygon
        wrap_poly = [map_btz(r[1], r[0]) for r in bs] + [map_btz(r[2], r[0]) for r in reversed(bd) if r[0] <= bs[-1][0]]
        if len(wrap_poly) >= 3:
            c.poly(wrap_poly, CO, alpha=0.20 * a1)
        c.line([map_btz(r[1], r[0]) for r in bd], CY, 3.2, alpha=a1)
        c.line([map_btz(r[2], r[0]) for r in bd], CY, 3.2, alpha=a1)
        c.line([map_btz(bd[0][1], 0.0), map_btz(bd[0][2], 0.0)], CY, 3.0, alpha=a1)

        a_seam = span(u, 0.20, 0.60)
        seam_pts = [map_btz(r[1], r[0]) for r in bs]
        n_sp = max(2, round(len(seam_pts) * a_seam))
        c.line(seam_pts[:n_sp], CO, 4.4, alpha=a_seam, glow=True)
        p_in = seam_pts[0]
        p_out = seam_pts[-1]
        c.dot(p_in, GO, 9, alpha=a_seam)
        c.dot(p_out, GO, 9, alpha=a_seam)
        c.math(p_in[0] - 28, p_in[1] - 32, r"P_{\mathrm{in}}", height=30, alpha=a_seam)
        c.math(p_out[0] - 52, p_out[1] - 18, r"P_{\mathrm{out}}", height=30, alpha=a_seam)
        c.text(x0 + 0.29 * w, y0 + 0.70 * h, "直连相", CY, 23, "mm", alpha=a1)
        c.text(x0 + 0.29 * w, y0 + 0.77 * h, "Direct", CY, 20, "mm", alpha=a1)
        c.text(x0 + 0.73 * w, y0 + 0.70 * h, "视界缠绕相", CO, 23, "mm", alpha=a1)
        c.text(x0 + 0.73 * w, y0 + 0.77 * h, "Wrap", CO, 20, "mm", alpha=a1)

        # Right theorem card
        a3 = span(u, 0.35, 0.72)
        c.round_box(1045, 190, 1805, 705, r=20, fill=PANEL, stroke=GO, width=2.2, fill_alpha=0.88 * a3, stroke_alpha=0.88 * a3)
        c.text(1425, 248, "分片 Stokes 折痕边界势定理", GO, 28, "mm", alpha=a3)
        c.text(1425, 326, "沿相变缝 γ_PT 恒有 d(f + g) = 0，法向斜率跳变", INK, 21, "mm", alpha=a3)
        c.text(1425, 368, "的线积分精确塌缩为手征势函数的端点差：", INK, 21, "mm", alpha=a3)
        c.round_box(1095, 412, 1755, 535, r=14, fill="#241914", stroke=CO, width=2.0, fill_alpha=0.88 * a3, stroke_alpha=0.9 * a3)
        c.math(1425, 474, r"\Gc{\mathrm{Re}\,\mathcal{I}_{\mathrm{crease}}} = \Vc{\left[\frac{f(u)-g(v)}{2}\right]_{P_{\mathrm{in}}}^{P_{\mathrm{out}}}}", width=610, height=64, alpha=a3)
        c.text(1425, 595, "★ 拓扑鲁棒性：在菱形内部任意扰动共形因子 ρ(t,x)", EM, 21, "mm", alpha=a3)
        c.text(1425, 642, "  折痕项纹丝不动（50 位数值验证残差 < 1e-55）", INK, 20, "mm", alpha=a3)

    elif b == 3:
        # Verified 4-point holographic transition at t_* = 1.5725 (Real crease + Imaginary collapse!)
        a1 = span(u, 0.0, 0.22)
        h4 = d["h4"]
        ts = h4["t1_values"]
        s_re = h4["s_channel_re_over_c"]
        t_re = h4["t_channel_re_over_c"]
        dom_re = h4["dominant_re_over_c"]
        dom_im = h4["dominant_im_over_pi_c"]

        # Filter zoomed window [1.567, 1.581]
        idx_zoom = [i for i, tv in enumerate(ts) if 1.567 <= tv <= 1.581]
        t_min, t_max = ts[idx_zoom[0]], ts[idx_zoom[-1]]

        # Top plot: Re S_4 / c
        x0, y0, w, h = 200, 155, 1520, 275
        draw_plot_axes(c, x0, y0, w, h, [(0.0, "1.568"), (0.39, "t* ≈ 1.5725"), (1.0, "1.581")],
                       [(0.0, "50.0"), (0.5, "50.5"), (1.0, "51.0")],
                       title="高温 (β = 0.05) 双区间全息四点相变：实部斜率折痕与虚部瞬间坍缩", title_col=CO, alpha=a1)
        tx_star = x0 + ((1.5725 - t_min) / (t_max - t_min)) * w
        c.dash([(tx_star, y0), (tx_star, y0 + h)], GO, 2.2, alpha=a1)

        def map_top(tv, yv):
            return (x0 + ((tv - t_min) / (t_max - t_min)) * w, y0 + (1.0 - clamp01((yv - 49.95) / 1.10)) * h)

        c.dash([map_top(ts[i], s_re[i]) for i in idx_zoom], CY, 2.4, alpha=a1)
        c.dash([map_top(ts[i], t_re[i]) for i in idx_zoom], CO, 2.4, alpha=a1)
        n_anim = max(2, round(len(idx_zoom) * span(u, 0.12, 0.75)))
        c.line([map_top(ts[idx_zoom[k]], dom_re[idx_zoom[k]]) for k in range(n_anim)], GO, 4.2, alpha=a1, glow=True)
        c.text(x0 + 260, y0 + 62, "连通 t 道 (14|23) 主导", CO, 21, "lm", alpha=a1)
        c.text(x0 + 1060, y0 + 190, "非连通 s 道 (12|34) 主导", CY, 21, "lm", alpha=a1)

        # Bottom plot: Im S / (pi c)
        by0, bh = 495, 225
        draw_plot_axes(c, x0, by0, w, bh, [(0.0, "1.568"), (0.39, "1.5725"), (1.0, "1.581")],
                       [(0.15, "-1/3"), (0.88, "0")],
                       xlabel="后切片演化时间 t₁", alpha=a1)
        c.dash([(tx_star, by0), (tx_star, by0 + bh)], GO, 2.2, alpha=a1)

        def map_bot(tv, yv):
            return (x0 + ((tv - t_min) / (t_max - t_min)) * w, by0 + (1.0 - (0.15 + ((yv + 1.0 / 3.0) / (1.0 / 3.0)) * 0.73)) * bh)

        c.dash([map_bot(ts[i], 0.0) for i in idx_zoom], EM, 2.8, alpha=a1)
        c.line([map_bot(ts[idx_zoom[k]], dom_im[idx_zoom[k]]) for k in range(n_anim)], CO, 4.2, alpha=a1, glow=True)
        c.text(x0 + 60, by0 + 145, "Im S4 / (πc) = -1/3  ->  过 t* 瞬间归零!", CO, 21, "lm", alpha=a1)
        c.text(x0 + 980, by0 + 58, "互信息补偿组合 Im(S4 + I) = 0 (全程实数)", EM, 21, "lm", alpha=a1)

    elif b == 4:
        # Finite-Nc sech^2 kernel vs destructive interference zeros + 4 BTZ homology classes
        a1 = span(u, 0.0, 0.25)
        x0, y0, w, h = 135, 195, 740, 505
        draw_plot_axes(c, x0, y0, w, h, [(0.0, "-1"), (0.5, "D = 0"), (1.0, "+1")],
                       [(0.0, "0"), (0.5, "2"), (1.0, "4")],
                       xlabel="鞍点实部差 D(u, v)", title="有限 Nc 平滑核 vs 异相位复副本相消零点", title_col=VI, alpha=a1)
        ds = np.linspace(-1.0, 1.0, 160)
        for nc_val, col, lbl_y in ((6.0, CY, 340), (14.0, GO, 245)):
            pts = []
            for dv in ds:
                kv = (nc_val / 4.0) / (math.cosh(0.5 * nc_val * dv) ** 2)
                pts.append((x0 + ((dv + 1.0) / 2.0) * w, y0 + (1.0 - clamp01(kv / 4.0)) * h))
            c.line(pts, col, 3.4, alpha=a1, glow=True)
        c.dot((x0 + 0.5 * w, y0 + h), CO, 10, alpha=span(u, 0.25, 0.55))
        c.text(x0 + 0.5 * w, y0 + h - 42, "J = -π/6, Nc ≡ 6 (mod 12)：相消干涉零点!", CO, 20, "mm", alpha=span(u, 0.25, 0.55))

        # Right card: 4 global circle homology classes (A, B, G, H)
        a2 = span(u, 0.30, 0.65)
        c.round_box(955, 195, 1805, 700, r=20, fill=PANEL, stroke="#29445A", width=2.0, fill_alpha=0.86 * a2, stroke_alpha=0.85 * a2)
        c.text(1380, 246, "BTZ 周期圆柱上的四类全局同调鞍点", CY, 26, "mm", alpha=a2)
        classes = [
            ("(A) 直连非连通相", "包络 ℓ₁ 与 ℓ₂，无视界项 (0 · S_BH)", CY),
            ("(B) 内间隙连通相", "包络 ℓ_in 与互补弧 L - ℓ_out (0 · S_BH)", EM),
            ("(G) 双间隙带视界相", "包络 ℓ_in 与 ℓ_out，携带视界熵 (+S_BH)", CO),
            ("(H) 外间隙绕数相消相", "包络 L - ℓ_in 与 ℓ_out，正反绕数抵消 (0 · S_BH)!", GO),
        ]
        for idx, (h_txt, d_txt, col) in enumerate(classes):
            yy = 328 + idx * 96
            c.round_box(995, yy - 32, 1765, yy + 48, r=12, fill="#132234", stroke=col, width=1.6, fill_alpha=0.85 * a2, stroke_alpha=0.8 * a2)
            c.text(1020, yy - 5, h_txt, col, 22, "lm", alpha=a2)
            c.text(1020, yy + 26, d_txt, INK, 18, "lm", alpha=a2)


def draw_scene4(c: Canvas, b: int, u: float, d: dict):
    if b == 1:
        # Two finite intervals A_0 = [p_1, p_2], A_1 = [p_3, p_4] & Weyl decomposition
        a1 = span(u, 0.0, 0.25)
        c.round_box(115, 165, 1020, 745, r=20, fill=PANEL, stroke="#29445A", width=2.0, fill_alpha=0.85 * a1, stroke_alpha=0.85 * a1)
        c.text(567, 218, "跨切片双有限区间四点扭曲关联与因果菱形 D₄", VI, 25, "mm", alpha=a1)
        y0_s, y1_s = 615, 345
        c.line([(175, y0_s), (960, y0_s)], "#4A708B", 2.4, alpha=a1)
        c.line([(175, y1_s), (960, y1_s)], "#4A708B", 2.4, alpha=a1)
        p1, p2 = (280, y0_s), (515, y0_s)
        p3, p4 = (575, y1_s), (775, y1_s)
        c.line([p1, p2], CY, 6.5, alpha=a1, glow=True)
        c.line([p3, p4], CO, 6.5, alpha=a1, glow=True)
        # Causal diamond D_4 from p_4 down to C_0
        q4L, q4R = (p4[0] - 155, y0_s), (p4[0] + 145, y0_s)
        c.poly([p4, q4L, q4R], GO, alpha=0.16 * span(u, 0.2, 0.5))
        c.line([p4, q4L], GO, 3.2, alpha=span(u, 0.2, 0.5), glow=True)
        c.line([p4, q4R], GO, 3.2, alpha=span(u, 0.2, 0.5), glow=True)
        # Cross-slice chords
        for pa, pb in ((p1, p3), (p2, p4), (p1, p4), (p2, p3)):
            c.dash([pa, pb], VI, 1.8, alpha=0.65 * span(u, 0.25, 0.6))
        for pt, lbl, col in ((p1, "p₁", CY), (p2, "p₂", CY), (p3, "p₃", CO), (p4, "p₄", GO)):
            c.dot(pt, col, 8, alpha=a1)
            c.text(pt[0], pt[1] + (32 if pt[1] == y0_s else -30), lbl, col, 22, "mm", alpha=a1)
        c.text(397, y0_s + 58, "初切片区间 A₀ ⊂ C₀", CY, 21, "mm", alpha=a1)
        c.text(675, y1_s - 58, "后切片区间 A₁ ⊂ C₁", CO, 21, "mm", alpha=a1)

        # Right decomposition box
        a2 = span(u, 0.32, 0.68)
        c.round_box(1075, 165, 1805, 745, r=20, fill=PANEL, stroke=VI, width=2.0, fill_alpha=0.86 * a2, stroke_alpha=0.85 * a2)
        c.text(1440, 222, "多点外尔协变分解", VI, 28, "mm", alpha=a2)
        c.round_box(1120, 280, 1760, 385, r=14, fill="#19162B", stroke=VI, width=1.8, fill_alpha=0.88 * a2, stroke_alpha=0.85 * a2)
        c.text(1440, 332, "S_n^4pt(A₀ ∪ A₁) = S_n(A₀) + S_n(A₁) - I_n(η⁺, η⁻)", INK, 22, "mm", alpha=a2)
        c.text(1440, 455, "• 单区间边缘熵 S_n(A₀), S_n(A₁)：携带全部外尔因子 σ(p_j)", CY, 20, "mm", alpha=a2)
        c.text(1440, 520, "• 时空互信息 I_n(η⁺, η⁻)：紫外有限、严格外尔不变!", EM, 21, "mm", alpha=a2)
        c.text(1440, 595, "• 面积因子 2e^{2σ} 与 □_g 中 4e^{-2σ} 精确相消：", GO, 21, "mm", alpha=a2)
        c.text(1440, 650, "  交比残差 Δ_×^(n) 完全独立于共形因子 ρ(t,x)", INK, 20, "mm", alpha=a2)

    elif b == 2:
        # Verified Compact Boson vs Dirac Fermion scan across eta_Lut
        a1 = span(u, 0.0, 0.25)
        x0, y0, w, h = 165, 185, 950, 520
        draw_plot_axes(c, x0, y0, w, h, [(0.0, "0.5"), (0.25, "1.0 (自对偶)"), (0.5, "1.5"), (0.75, "2.0"), (1.0, "2.5")],
                       [(0.0, "0"), (0.5, "30"), (1.0, "60")],
                       xlabel="紧致化参数 η_Lut  (T 对偶对称 η ↔ 1/η)", title="c = 1 普适类二分性：10⁶ |Δ_×^(2)| 实测曲线", title_col=VI, alpha=a1)

        def map_eta(eta, val):
            return (x0 + ((eta - 0.5) / 2.0) * w, y0 + (1.0 - clamp01(val / 60.0)) * h)

        # Self-dual vertical highlight
        sd_x = x0 + 0.25 * w
        c.dash([(sd_x, y0), (sd_x, y0 + h)], GO, 2.2, alpha=a1)
        # Dirac baseline = 0
        c.dash([(x0, y0 + h), (x0 + w, y0 + h)], EM, 3.4, alpha=a1)
        c.text(x0 + 680, y0 + h - 28, "自由狄拉克费米子：Δ_× ≡ 0", EM, 21, "mm", alpha=a1)

        ac = span(u, 0.18, 0.72)
        pts_sl = [map_eta(e, v) for e, v in d["etas_sl"]]
        pts_tl = [map_eta(e, v) for e, v in d["etas_tl"]]
        c.line(pts_sl, CY, 3.6, alpha=ac, glow=True)
        c.line(pts_tl, CO, 3.4, alpha=ac, glow=True)
        for p in pts_sl:
            c.dot(p, CY, 7, alpha=ac)
        for p in pts_tl:
            c.dot(p, CO, 7, alpha=ac)
        # Weyl-invariance 2.5x rho overlay markers
        for e, v in d["etas_w"]:
            px, py = map_eta(e, v)
            c.circle((px, py), 11, GO, 2.4, alpha=span(u, 0.5, 0.82))

        c.text(x0 + 520, y0 + 135, "紧致玻色子 (类空双区间)", CY, 21, "lm", alpha=ac)
        c.text(x0 + 520, y0 + 405, "紧致玻色子 (类时跨光锥)", CO, 21, "lm", alpha=ac)

        # Right explanation card
        a3 = span(u, 0.35, 0.72)
        c.round_box(1185, 185, 1805, 705, r=20, fill=PANEL, stroke=VI, width=2.0, fill_alpha=0.86 * a3, stroke_alpha=0.85 * a3)
        c.text(1495, 242, "物理根源：环面动量—绕数协方差", VI, 25, "mm", alpha=a3)
        c.text(1495, 330, "• 自由费米子：G_n = [(1-η⁺)(1-η⁻)]^{-2h_n}", EM, 20, "mm", alpha=a3)
        c.text(1495, 372, "  左右手征严格解耦 ⇒ ln G_n 混合导数恒为零", INK, 19, "mm", alpha=a3)
        c.text(1495, 455, "• 紧致玻色子：p_{L,R}² = ½(m/√η ± w√η)²", CY, 20, "mm", alpha=a3)
        c.text(1495, 498, "  动量 m 与绕数 w 把左右手征扇区锁在同一晶格求和", INK, 19, "mm", alpha=a3)
        c.text(1495, 585, "• 金色圆环 (2.5×ρ) 与实心点 (ρ=0) 完美重合", GO, 20, "mm", alpha=a3)
        c.text(1495, 628, "  证实 Δ_×^(2) 精确外尔不变（差值 < 10⁻⁵⁸）", INK, 19, "mm", alpha=a3)

    elif b == 3:
        # Self-dual point eta_Lut = 1: Equal-time F_2(x,x;1)=1 degeneracy vs Unequal-time resolution!
        a1 = span(u, 0.0, 0.25)
        x0, y0, s_box = 180, 180, 520
        draw_plot_axes(c, x0, y0, s_box, s_box, [(0.0, "0"), (0.5, "0.5"), (1.0, "1")],
                       [(0.0, "0"), (0.5, "0.5"), (1.0, "1")],
                       xlabel="右行手征交比 η⁺", title="自对偶点 η_Lut = 1 平面 (η⁺, η⁻)", title_col=GO, alpha=a1)
        # Render smooth contour bands of F_2(eta+, eta-; 1) = cos((arcsin sqrt(eta+) - arcsin sqrt(eta-))/2)
        n_grid = 18
        cell = s_box / n_grid
        for ix in range(n_grid):
            for iy in range(n_grid):
                ep = (ix + 0.5) / n_grid
                em = (iy + 0.5) / n_grid
                f2 = math.cos(0.5 * (math.asin(math.sqrt(ep)) - math.asin(math.sqrt(em))))
                # Off-diagonal deviation 1 - f2 in [0, 0.293]
                dev = clamp01((1.0 - f2) / 0.28)
                if dev > 0.015:
                    cx_p = x0 + ix * cell
                    cy_p = y0 + (n_grid - 1 - iy) * cell
                    c.rect(cx_p, cy_p, cx_p + cell, cy_p + cell, fill=VI, alpha=0.52 * dev * a1)

        # Diagonal equal-time line eta^+ = eta^-
        c.line([(x0, y0 + s_box), (x0 + s_box, y0)], EM, 4.2, alpha=a1, glow=True)
        c.math(x0 + 365, y0 + 110, r"\Ec{\eta^+ = \eta^-:\;\mathcal{F}_2 = 1}", height=30, alpha=a1)

        # Animated unequal-time off-diagonal trajectory
        a_off = span(u, 0.28, 0.72)
        off_pts = []
        for k in range(51):
            s = (k / 50.0) * a_off
            ep = 0.12 + 0.78 * s
            em = 0.12 + 0.78 * (s ** 2.3) * 0.55 + 0.35 * math.sin(math.pi * s) * 0.0
            em = clamp01(0.82 - 0.68 * s)
            off_pts.append((x0 + ep * s_box, y0 + (1.0 - em) * s_box))
        if len(off_pts) >= 2:
            c.line(off_pts, GO, 4.0, alpha=a_off, glow=True)
            c.dot(off_pts[-1], GO, 8, alpha=a_off)
        c.math(x0 + 165, y0 + 115, r"\Pc{\eta^+ \neq \eta^-}", height=34, alpha=a_off)

        # Right comparison card
        a3 = span(u, 0.32, 0.68)
        c.round_box(815, 180, 1805, 700, r=20, fill=PANEL, stroke=GO, width=2.2, fill_alpha=0.88 * a3, stroke_alpha=0.88 * a3)
        c.text(1310, 238, "不等时时空密度矩阵打破等时玻色—费米简并", GO, 27, "mm", alpha=a3)
        c.round_box(865, 295, 1755, 445, r=14, fill="#112620", stroke=EM, width=1.8, fill_alpha=0.85 * a3, stroke_alpha=0.85 * a3)
        c.text(1310, 342, "单时刻等时切片 (t₁ = t₀  ⇒  η⁺ = η⁻ = x)：", EM, 23, "mm", alpha=a3)
        c.text(1310, 396, "F₂(x, x; 1) ≡ cos(0) = 1  ⇒  与自由狄拉克费米子完全相同!", INK, 21, "mm", alpha=a3)

        c.round_box(865, 480, 1755, 650, r=14, fill="#281E10", stroke=GO, width=2.0, fill_alpha=0.88 * a3, stroke_alpha=0.9 * a3)
        c.text(1310, 528, "跨切片不等时演化 (t₁ > t₀  ⇒  η⁺ 与 η⁻ 独立扫过菱形)：", GO, 23, "mm", alpha=a3)
        c.text(1310, 582, "混合导数 [16 x (1 - x)]⁻¹ ≠ 0 激活非对角探针，", INK, 21, "mm", alpha=a3)
        c.text(1310, 622, "无需离开 n = 2 即可直接分辨 SU(2)₁ 自对偶玻色子与自由费米子！", CY, 20, "mm", alpha=a3)

    elif b == 4:
        # Master 5-decade collapse plot + 3-pillar Grand Synthesis
        a1 = span(u, 0.0, 0.25)
        x0, y0, w, h = 155, 185, 760, 520
        draw_plot_axes(c, x0, y0, w, h, [(0.0, "1e-6"), (0.4, "1e-4"), (0.8, "1e-2"), (1.0, "1e-1")],
                       [(0.0, "1e-6"), (0.4, "1e-4"), (0.8, "1e-2"), (1.0, "1e-1")],
                       xlabel="精确曲率积分 |(K_n / 4) ∫_D R dA_g|", title="互信息补偿后三类 CFT 跨越 5 个数量级坍缩", title_col=EM, alpha=a1)
        # Exact diagonal y = x
        c.dash([(x0, y0 + h), (x0 + w, y0)], GO, 3.0, alpha=a1)
        ac = span(u, 0.18, 0.65)
        col_map = {"boson": CY, "dirac": EM, "holo": CO}
        for kind, lx, ly in d["collapse_pts"]:
            fx = clamp01((lx + 6.2) / 5.2)
            fy = clamp01((ly + 6.2) / 5.2)
            c.dot((x0 + fx * w, y0 + (1.0 - fy) * h), col_map[kind], 7, alpha=ac)
        c.text(x0 + 210, y0 + 95, "● 紧致玻色子", CY, 21, "lm", alpha=ac)
        c.text(x0 + 210, y0 + 135, "● 自由狄拉克费米子", EM, 21, "lm", alpha=ac)
        c.text(x0 + 210, y0 + 175, "● 大 c 全息 CFT", CO, 21, "lm", alpha=ac)

        # Right 3-pillar summary
        a3 = span(u, 0.32, 0.72)
        c.round_box(995, 185, 1810, 705, r=20, fill=PANEL, stroke=GO, width=2.2, fill_alpha=0.88 * a3, stroke_alpha=0.88 * a3)
        c.text(1402, 240, "全景总结：时空密度矩阵的三重几何与场论探针", GO, 25, "mm", alpha=a3)
        pillars = [
            ("I. 协变柯西曲率蒸馏", "湮灭任意高温热流与坐标伪影，精准提纯外尔反常曲率 ∫ R dA_g", CY),
            ("II. 全息相变折痕边界势", "圆周 BTZ 与多区间鞍点切换折痕精确由边界入点/出点手征势决定", CO),
            ("III. 不等时多体谱分辨与恢复", "打破 η_Lut = 1 等时玻色—费米简并，叠加上互信息恢复纯几何", EM),
        ]
        for idx, (pt, pd, col) in enumerate(pillars):
            yy = 340 + idx * 130
            c.round_box(1035, yy - 38, 1770, yy + 62, r=14, fill="#132234", stroke=col, width=1.8, fill_alpha=0.86 * a3, stroke_alpha=0.85 * a3)
            c.text(1060, yy - 6, pt, col, 23, "lm", alpha=a3)
            c.text(1060, yy + 32, pd, INK, 18, "lm", alpha=a3)


# ---------------------------------------------------------------------------
# Voiceover Synthesis & Verbatim Clause Cue Builder
# ---------------------------------------------------------------------------
def srt_seconds(ts: str) -> float:
    hh, mm, ss, ms = map(int, re.split(r"[:,.]", ts.strip()))
    return hh * 3600 + mm * 60 + ss + ms / 1000.0


def fmt_srt_time(sec: float) -> str:
    ms = max(0, round(sec * 1000))
    return f"{ms // 3600000:02d}:{(ms // 60000) % 60:02d}:{(ms // 1000) % 60:02d},{ms % 1000:03d}"


def split_verbatim_clauses(text: str, max_chars: int = 32) -> list[str]:
    """Split display_text into readable clauses while preserving 100% verbatim concatenation."""
    parts = re.findall(r"[^，。；：？！]+[，。；：？！]?", text)
    cues: list[str] = []
    buf = ""
    for p in parts:
        if buf and len(buf) + len(p) > max_chars:
            cues.append(buf)
            buf = p
        else:
            buf += p
    if buf:
        cues.append(buf)
    assert "".join(cues) == text
    return cues


def synth_one_voice(row: dict) -> dict:
    display_text = row["spoken_text"]
    tts_text = row["tts_text"]
    key = hashlib.sha256(json.dumps([tts_text, VOICE, RATE, PITCH, "stdm-v1"], ensure_ascii=False).encode()).hexdigest()[:16]
    vdir = VOICE_DIR / f"v1-{key}"
    vdir.mkdir(parents=True, exist_ok=True)
    mp3 = vdir / "voice.mp3"
    srt = vdir / "voice.srt"

    if not (mp3.is_file() and mp3.stat().st_size > 2000):
        for attempt in range(4):
            try:
                subprocess.run(
                    [
                        EDGE_TTS, "--voice", VOICE, f"--rate={RATE}", f"--pitch={PITCH}",
                        "--text", tts_text, "--write-media", str(mp3),
                        "--write-subtitles", str(srt), "--no-progress",
                    ],
                    check=True, capture_output=True, timeout=120,
                )
                if mp3.stat().st_size < 2000:
                    raise ValueError("Empty TTS MP3 output")
                print(f"  [TTS] Synthesized beat {row['number']} ({len(display_text)} chars)", flush=True)
                break
            except Exception as exc:
                if attempt == 3:
                    raise RuntimeError(f"TTS failed on beat {row['number']}: {exc}") from exc
                time.sleep(1.5 * (attempt + 1))

    pcm = subprocess.check_output(
        [FFMPEG, "-v", "error", "-i", str(mp3), "-ar", str(SR), "-ac", "1", "-f", "s16le", "pipe:1"]
    )
    lead_s = 0.24
    tail_min_s = 0.36 if row["beat"] == row["scene_len"] else 0.24
    lead = round(lead_s * SR)
    samples = len(pcm) // 2
    frames = math.ceil((lead + samples + round(tail_min_s * SR)) / SPF)
    tail = frames * SPF - lead - samples

    bdir = BEAT_DIR / f"beat-{row['scene']:02d}-{row['beat']:02d}"
    bdir.mkdir(parents=True, exist_ok=True)
    wav_path = bdir / "audio.wav"
    with wave.open(str(wav_path), "wb") as w:
        w.setparams((1, 2, SR, 0, "NONE", "not compressed"))
        w.writeframes(b"\0" * (2 * lead) + pcm + b"\0" * (2 * tail))

    # Build monotonic frame-exact verbatim cues weighted by character length (+ punctuation pause weight)
    clauses = split_verbatim_clauses(display_text, max_chars=32)
    weights = [sum(2.6 if ch in "，。；：？！" else 1.0 for ch in cl) for cl in clauses]
    tot_w = sum(weights)
    speech_f_start = max(0, round(lead_s * FPS) - 2)
    speech_f_end = min(frames, round((lead + samples) / SPF) + 4)
    span_f = max(len(clauses), speech_f_end - speech_f_start)

    cues = []
    acc = 0.0
    prev_f = speech_f_start
    for idx, (cl, wt) in enumerate(zip(clauses, weights)):
        acc += wt
        next_f = speech_f_end if idx == len(clauses) - 1 else max(prev_f + 1, speech_f_start + round(span_f * acc / tot_w))
        cues.append({"text": cl, "start_frame": prev_f, "end_frame": next_f})
        prev_f = next_f

    assert "".join(c["text"] for c in cues) == display_text
    info = dict(row, frames=frames, duration_s=frames / FPS, cues=cues)
    (bdir / "timing.json").write_text(json.dumps(info, ensure_ascii=False, indent=2), encoding="utf-8")
    return info


def prepare_all():
    BUILD.mkdir(parents=True, exist_ok=True)
    rows = all_beats()
    print(f"Preparing {len(rows)} beats (Neural Mandarin TTS + XeLaTeX sprites)...", flush=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        infos = list(pool.map(synth_one_voice, rows))
    total_f = sum(i["frames"] for i in infos)
    print(f"All {len(infos)} voiceovers ready: {total_f / FPS:.2f}s ({total_f} frames @ {FPS}fps)", flush=True)

    exprs = [r["formula"] for r in rows] + SCENE_SPRITES
    compile_xelatex_sprites(exprs)
    (BUILD / "manifest.json").write_text(json.dumps(infos, ensure_ascii=False, indent=2), encoding="utf-8")


# ---------------------------------------------------------------------------
# Frame Composition, Visual Audit, and Parallel MP4 Encoding
# ---------------------------------------------------------------------------
def draw_scene(c: Canvas, sc: int, b: int, u: float, d: dict):
    if sc == 1:
        draw_scene1(c, b, u, d)
    elif sc == 2:
        draw_scene2(c, b, u, d)
    elif sc == 3:
        draw_scene3(c, b, u, d)
    elif sc == 4:
        draw_scene4(c, b, u, d)
    else:
        raise ValueError(sc)


def compose_frame(info: dict, frame: int, check: bool = False) -> Canvas:
    sc, b = info["scene"], info["beat"]
    count = info["frames"]
    u = frame / max(1, count - 1)
    d = load_verified_data()

    c = Canvas()
    # Top progress bar
    c.rect(0, 0, WIDTH, 4, fill="#111C28")
    prog = ((info["global_idx"] - 1 + u) / 16.0) * WIDTH
    c.rect(0, 0, prog, 4, fill=CY)

    # Top-left chapter header
    ch_label = f"第{CHINESE_NUMS[sc - 1]}幕  ·  {info['scene_title']}  ({b}/{info['scene_len']})"
    c.text(54, 48, ch_label, "#7E97AA", 21, "lm")

    # Top-right Regime & Setup Pill Badges
    rl, rc, rf = REGIME_STYLES[info["regime"]]
    rbadge = pill_badge(rl, rc, rf)
    rx = WIDTH - 48 - rbadge.data.shape[1]
    c.paint(rbadge, rx, 27)

    sl, sc_col, sf = SETUP_STYLES[info["setup_tag"]]
    sbadge = pill_badge(sl, sc_col, sf)
    c.paint(sbadge, rx - 16 - sbadge.data.shape[1], 27)

    # Main visual choreography
    draw_scene(c, sc, b, u, d)

    # Footer equation card + Computer Modern sprite
    a_eq = min(clamp01((frame - int(0.14 * count)) / 12.0), clamp01((count - frame) / 10.0))
    if a_eq > 0.01 and info["formula"]:
        eq = info["formula"]
        fh = footer_height(eq)
        c.round_box(120, 828, 1800, 944, r=16, fill="#0B131E", stroke="#22384D", width=1.4,
                    fill_alpha=0.82 * a_eq, stroke_alpha=0.75 * a_eq)
        c.math(960, 886, eq, width=1620, height=fh, alpha=a_eq)

    if check:
        for i, (l, t, r, bot, tex) in enumerate(c.math_boxes):
            if not (l >= 0 and r <= WIDTH and t >= 0 and bot <= 962):
                raise AssertionError(f"Beat {info['number']} frame {frame}: math out of bounds {(l, t, r, bot)} {tex}")
            for L, T, R, B, other in c.math_boxes[:i]:
                if min(R, r) > max(L, l) + 4 and min(bot, B) > max(t, T) + 4:
                    raise AssertionError(f"Beat {info['number']} frame {frame}: overlapping math {other} vs {tex}")

    # Scene-boundary gentle fade
    fade = 1.0
    if b == 1:
        fade = min(fade, (frame + 1) / 10.0)
    if b == info["scene_len"]:
        fade = min(fade, (count - frame) / 10.0)
    if fade < 0.999:
        s_f = fade * fade * (3.0 - 2.0 * fade)
        c.fade_black(1.0 - s_f)

    # Verbatim synchronized subtitles inside y in [972, 1080]
    for cue in info["cues"]:
        if cue["start_frame"] <= frame < cue["end_frame"]:
            st = subtitle_tile(cue["text"])
            sh, sw = st.data.shape[:2]
            c.paint(st, (WIDTH - sw) / 2.0, max(974, 1068 - sh))
            break

    return c


def canvas_to_pil(c: Canvas) -> Image.Image:
    return Image.fromarray(c.array()[:, :, 2::-1].copy(), mode="RGB")


def run_preview():
    PREVIEW_DIR.mkdir(parents=True, exist_ok=True)
    infos = json.loads((BUILD / "manifest.json").read_text(encoding="utf-8"))
    for info in infos:
        for frac in (0.15, 0.55, 0.85):
            compose_frame(info, round(frac * (info["frames"] - 1)), check=True)
        im = canvas_to_pil(compose_frame(info, round(0.75 * (info["frames"] - 1)), check=True))
        out = PREVIEW_DIR / f"s{info['scene']:02d}_b{info['beat']:02d}.png"
        im.save(out)
        print(f"  [AUDIT OK] {out.name} ({info['frames']} frames)", flush=True)


def render_one_beat(info: dict) -> tuple[str, int]:
    bdir = BEAT_DIR / f"beat-{info['scene']:02d}-{info['beat']:02d}"
    vid_path = bdir / "video.mp4"
    tmp_path = bdir / "part.mp4"
    n_frames = info["frames"]
    cmd = [
        FFMPEG, "-nostdin", "-y", "-v", "error",
        "-f", "rawvideo", "-pix_fmt", "bgr0", "-s", f"{WIDTH}x{HEIGHT}", "-r", str(FPS),
        "-i", "pipe:0", "-an",
        "-c:v", "libx264", "-preset", "veryfast", "-threads", "2",
        "-pix_fmt", "yuv420p", "-crf", "17", "-video_track_timescale", "30000",
        str(tmp_path),
    ]
    check_set = {0, n_frames // 2, max(0, n_frames - 2)}
    with subprocess.Popen(cmd, stdin=subprocess.PIPE, bufsize=0) as proc:
        assert proc.stdin is not None
        try:
            for fidx in range(n_frames):
                c = compose_frame(info, fidx, check=(fidx in check_set))
                buf = memoryview(c.array()).cast("B")
                while buf:
                    w = proc.stdin.write(buf)
                    if not w:
                        raise BrokenPipeError()
                    buf = buf[w:]
            proc.stdin.close()
        except BaseException:
            proc.stdin.close()
            proc.wait()
            raise
        ret = proc.wait()
        if ret != 0:
            raise RuntimeError(f"ffmpeg failed on beat {info['number']} (code {ret})")
    tmp_path.replace(vid_path)
    return info["number"], n_frames


def run_render(workers: int = 8):
    infos = json.loads((BUILD / "manifest.json").read_text(encoding="utf-8"))
    total_frames = sum(i["frames"] for i in infos)
    print(f"Rendering {len(infos)} beats ({total_frames} frames = {total_frames / FPS:.2f}s) with {workers} workers...", flush=True)
    t0 = time.time()
    done_frames = 0
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for num, nf in pool.map(render_one_beat, infos):
            done_frames += nf
            el = time.time() - t0
            print(f"  Rendered beat {num:4s} ({nf:4d}f) | {100 * done_frames / total_frames:5.1f}% | {done_frames / max(0.1, el):5.1f} f/s", flush=True)

    concat_path = BUILD / "video.ffconcat"
    master_wav = BUILD / "master_audio.wav"
    concat_lines = ["ffconcat version 1.0"]
    srt_blocks = []
    srt_idx = 0
    frame_cursor = 0

    with wave.open(str(master_wav), "wb") as w_out:
        w_out.setparams((1, 2, SR, 0, "NONE", "not compressed"))
        for info in infos:
            bdir = BEAT_DIR / f"beat-{info['scene']:02d}-{info['beat']:02d}"
            vid = (bdir / "video.mp4").resolve()
            wav = bdir / "audio.wav"
            nf = info["frames"]
            concat_lines.append(f"file '{vid}'")
            concat_lines.append(f"duration {nf / FPS:.9f}")
            with wave.open(str(wav), "rb") as w_in:
                assert w_in.getnframes() == nf * SPF
                w_out.writeframes(w_in.readframes(nf * SPF))
            for cue in info["cues"]:
                srt_idx += 1
                t_a = (frame_cursor + cue["start_frame"]) / FPS
                t_b = (frame_cursor + cue["end_frame"]) / FPS
                srt_blocks.append(f"{srt_idx}\n{fmt_srt_time(t_a)} --> {fmt_srt_time(t_b)}\n{cue['text']}\n")
            frame_cursor += nf

    concat_path.write_text("\n".join(concat_lines) + "\n", encoding="utf-8")
    OUT_MP4.parent.mkdir(parents=True, exist_ok=True)
    OUT_SRT.write_text("\n".join(srt_blocks), encoding="utf-8")

    subprocess.run(
        [
            FFMPEG, "-nostdin", "-y", "-v", "error",
            "-f", "concat", "-safe", "0", "-i", str(concat_path),
            "-i", str(master_wav),
            "-map", "0:v:0", "-map", "1:a:0",
            "-c:v", "copy", "-c:a", "aac", "-b:a", "192k", "-ar", str(SR),
            "-movie_timescale", str(SR), "-video_track_timescale", "30000",
            "-movflags", "+faststart", str(OUT_MP4),
        ],
        check=True,
    )
    print(f"DONE in {time.time() - t0:.1f}s -> {OUT_MP4} ({OUT_MP4.stat().st_size / 1e6:.2f} MB)", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--prepare", action="store_true")
    ap.add_argument("--preview", action="store_true")
    ap.add_argument("--render", action="store_true")
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    if args.prepare:
        prepare_all()
    if args.preview:
        run_preview()
    if args.render:
        run_render(workers=args.workers)
    if not (args.prepare or args.preview or args.render):
        ap.print_help()
