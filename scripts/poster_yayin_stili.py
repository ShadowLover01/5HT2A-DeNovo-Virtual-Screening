# -*- coding: utf-8 -*-
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
def despine(ax, left=False):
    for sp in ("top", "right") + (("left",) if left else ()): ax.spines[sp].set_visible(False)
from matplotlib.patches import FancyBboxPatch, Rectangle
from matplotlib.ticker import FuncFormatter, MultipleLocator

C_LEAD, C_TGT, C_SAFE = "#E64B35", "#3C5488", "#00A087"
C_REF, C_OUT, C_TXT, C_SUB = "#8491B4", "#CBD5E1", "#1E293B", "#64748B"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "mathtext.fontset": "dejavusans",
    "axes.edgecolor": C_TXT, "axes.linewidth": 0.8,
    "axes.labelcolor": C_TXT, "axes.unicode_minus": True,
    "xtick.color": C_TXT, "ytick.color": C_TXT,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "pdf.fonttype": 42, "savefig.dpi": 300,
})

HT2A   = r"5-HT$_{\mathrm{2A}}$";  D2R   = r"D$_{\mathrm{2}}$R";  HT2B   = r"5-HT$_{\mathrm{2B}}$"
HT2A_B = r"5-HT$_{\mathbf{2A}}$";  D2R_B = r"D$_{\mathbf{2}}$R";  HT2B_B = r"5-HT$_{\mathbf{2B}}$"

def vir(v, nd=2, isaret=False):
    s = f"{v:+.{nd}f}" if isaret else f"{v:.{nd}f}"
    return s.replace(".", ",").replace("-", "−")

LEAD = ("gen_s30_18", -9.01, -7.31, 1.703, -8.55, 0.456)
DENOVO = [
    ("gen_s25_1",  -10.47, -10.41,  0.062,  -9.79, 0.680),
    ("gen_s30_6",   -9.07,  -8.96,  0.110,  -8.61, 0.460),
    ("gen_s25_17",  -8.79,  -9.29, -0.499,  -8.36, 0.430),
    ("gen_s30_12",  -8.50,  -8.49,  0.010,  -8.39, 0.110),
    ("gen_s20_19",  -8.36,  -8.65, -0.290,  -7.76, 0.600),
    ("gen_s25_11",  -7.30,  -6.86,  0.440,  -6.42, 0.880),
    ("gen_s20_15",  -6.89,  -7.34, -0.450,  -6.77, 0.120),
]
REFS = [
    ("Mirtazapin",   -9.71,  -8.50,  1.212,  -7.82, 1.889),
    ("Risperidon",  -11.35, -11.25,  0.102,  -9.99, 1.363),
    ("Buspiron",     -9.70,  -9.62,  0.075,  -8.62, 1.080),
    ("Ketanserin",  -10.79, -11.06, -0.275,  -9.96, 0.827),
    ("Trazodon",     -9.63,  -9.95, -0.324,  -8.78, 0.846),
    ("Haloperidol", -10.23, -10.81, -0.582,  -8.78, 1.450),
]

OUT_DIRS = ["."]
if os.path.isdir("/mnt/c/Users/burah/Downloads"):
    OUT_DIRS.append("/mnt/c/Users/burah/Downloads")

def kaydet(fig, ad):
    for d in OUT_DIRS:
        fig.savefig(os.path.join(d, f"{ad}.png"), dpi=300, facecolor="white", bbox_inches="tight")
        fig.savefig(os.path.join(d, f"{ad}.pdf"), facecolor="white", bbox_inches="tight")
    plt.close(fig)
    print("Kaydedildi ->", ad)

# 1. FİGÜR 1: Gölgesiz, ince çizgili bilimsel eleme akış şeması
def figur1():
    fig, ax = plt.subplots(figsize=(6.8, 8.2))
    ax.set_xlim(0, 10); ax.set_ylim(0, 12.2)
    ax.axis("off")

    ax.text(0.4, 11.85, "A   Çok aşamalı sanal eleme iş akışı", fontsize=13.5, fontweight="bold", color=C_TXT)
    ax.text(0.4, 11.45, f"YuelDesign üretimi → 2B ML/KBB filtreleri → 3B AutoDock Vina ({HT2A} / {D2R})",
            fontsize=9.5, color=C_SUB)

    adimlar = [
        ("n = 60", "De novo molekül üretimi", f"YuelDesign (20 / 25 / 30 atom) · {HT2A} cebi (PDB: 6A93)", C_TGT, False),
        ("n = 55", "Yapısal doğrulama", "Open Babel ile geçerli SMILES ayrıştırma", C_TGT, False),
        ("n = 12", "Kimyasal kararlılık filtresi", "Halkasız ve kararsız ara yapıların elenmesi", C_TGT, False),
        ("n = 8",  "Çoklu filtreleme (2B QSAR + KBB)", "Random Forest (%96,5 CV) · MW < 450 Da · TPSA < 90 Å² · Bazik amin", C_SAFE, False),
        ("n = 1",  "Öncü aday: gen_s30_18", f"ΔΔG({D2R}) = +1,703 kcal/mol  |  ΔΔG({HT2B}) = +0,456 kcal/mol", C_LEAD, True),
    ]
    elenen = ["−5 geçersiz SMILES", "−43 kararsız / halkasız", "−4 eşik dışı", "−7 düşük seçicilik"]
    ys = [9.7, 7.75, 5.8, 3.85, 1.75]
    ws = [9.2, 8.5, 7.8, 7.1, 6.4]

    for i, ((n_txt, bas, alt, renk, lead), y, w) in enumerate(zip(adimlar, ys, ws)):
        x = (10 - w) / 2
        h = 1.25 if lead else 1.12
        box = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.08",
                             facecolor="#FFF5F3" if lead else "white",
                             edgecolor=renk, linewidth=1.5 if lead else 1.0)
        ax.add_patch(box)
        ax.plot([x + 1.55, x + 1.55], [y + 0.18, y + h - 0.18], color=C_OUT, lw=0.9)
        ax.text(x + 0.78, y + h / 2, n_txt, fontsize=12.5, fontweight="bold",
                color=renk, ha="center", va="center")
        ax.text(x + 1.80, y + h * 0.64, bas, fontsize=10.8, fontweight="bold",
                color=C_LEAD if lead else C_TXT, ha="left", va="center")
        ax.text(x + 1.80, y + h * 0.30, alt, fontsize=8.8,
                color=C_TXT if lead else C_SUB, ha="left", va="center")

        if i < 4:
            y_ust, y_alt = y, ys[i + 1] + (1.25 if i == 3 else 1.12)
            ax.annotate("", xy=(5.0, y_alt + 0.04), xytext=(5.0, y_ust - 0.04),
                        arrowprops=dict(arrowstyle="-|>", color=C_SUB, lw=1.1, mutation_scale=11))
            ax.text(5.22, (y_ust + y_alt) / 2, elenen[i], fontsize=8.8, color=C_SUB, va="center")

    ax.plot([0.4, 9.6], [1.15, 1.15], color=C_OUT, lw=0.8)
    ax.text(0.4, 0.85, f"Not: ΔΔG = E(yan hedef) − E({HT2A}); pozitif değer {HT2A} lehine bağlanma seçiciliğini gösterir.",
            fontsize=8.3, color=C_SUB)
    kaydet(fig, "figur1_eleme_hunisi_yayin")

# 2. FİGÜR 2: Çakışmasız, dergi oranlarında kadran grafiği
def figur2():
    X_ESIK, Y_ESIK = -8.0, 1.0
    XA, XB, YA, YB = -6.3, -12.0, -0.90, 2.20
    fig, ax = plt.subplots(figsize=(7.6, 6.4))
    ax.set_xlim(XA, XB); ax.set_ylim(YA, YB)
    ax.grid(True, linestyle=":", linewidth=0.6, color="#E2E8F0", zorder=0)

    ax.add_patch(Rectangle((X_ESIK, Y_ESIK), XB - X_ESIK, YB - Y_ESIK,
                           facecolor=C_SAFE, alpha=0.07, linewidth=0, zorder=0))
    ax.plot([X_ESIK, X_ESIK], [Y_ESIK, YB], color=C_SAFE, lw=1.0, ls="--", zorder=1)
    ax.plot([X_ESIK, XB], [Y_ESIK, Y_ESIK], color=C_SAFE, lw=1.0, ls="--", zorder=1)
    ax.axhline(0, color=C_SUB, lw=0.8, alpha=0.6, zorder=1)

    ax.text(XB + 0.12, YB - 0.08, f"Seçici yüksek afinite bölgesi\nΔΔG ≥ +1,0 ve E({HT2A}) ≤ −8,0 kcal/mol",
            color=C_SAFE, fontsize=8.8, fontweight="bold", ha="right", va="top")

    ofs = {
        "gen_s25_1": (0, 9, "center", "bottom"),   "gen_s30_6": (0, 9, "center", "bottom"),
        "gen_s25_17": (0, -10, "center", "top"),   "gen_s30_12": (0, 9, "center", "bottom"),
        "gen_s20_19": (-9, 0, "right", "center"),  "gen_s25_11": (0, 9, "center", "bottom"),
        "gen_s20_15": (0, -10, "center", "top"),   "Mirtazapin": (0, -11, "center", "top"),
        "Risperidon": (0, 9, "center", "bottom"),  "Buspiron": (0, 9, "center", "bottom"),
        "Ketanserin": (0, -10, "center", "top"),   "Trazodon": (0, -10, "center", "top"),
        "Haloperidol": (0, -10, "center", "top"),
    }
    for ad, a, _, dd, _, _ in DENOVO:
        ax.scatter(a, dd, s=62, facecolor="white", edgecolor=C_REF, linewidth=1.2, zorder=3, label="_nolegend_")
        dx, dy, ha, va = ofs[ad]
        ax.annotate(ad, (a, dd), textcoords="offset points", xytext=(dx, dy), ha=ha, va=va, fontsize=8.5, color=C_SUB)

    for ad, a, _, dd, _, _ in REFS:
        ax.scatter(a, dd, s=68, marker="D", facecolor=C_TGT, edgecolor="white", linewidth=0.8, zorder=4)
        dx, dy, ha, va = ofs[ad]
        ax.annotate(ad, (a, dd), textcoords="offset points", xytext=(dx, dy), ha=ha, va=va,
                    fontsize=9.0, fontweight="bold", color=C_TGT)

    ad, a, _, dd, _, _ = LEAD
    ax.scatter(a, dd, s=110, facecolor=C_LEAD, edgecolor="white", linewidth=1.2, zorder=5)
    # Etiket sağ tarafa (yeşil bölge içine) alınarak -8.0 çizgisiyle çakışma önlendi
    ax.annotate(f"{ad}\nΔΔG({D2R}) = +{vir(dd, 3)} kcal/mol", (a, dd),
                textcoords="offset points", xytext=(12, 2), ha="left", va="center",
                fontsize=9.8, fontweight="bold", color=C_LEAD, zorder=6)

    # Temiz sağ alt lejant
    h1 = ax.scatter([], [], s=100, facecolor=C_LEAD, edgecolor="white", label="Öncü aday (gen_s30_18)")
    h2 = ax.scatter([], [], s=65, marker="D", facecolor=C_TGT, edgecolor="white", label="Klinik referanslar (n = 6)")
    h3 = ax.scatter([], [], s=60, facecolor="white", edgecolor=C_REF, linewidth=1.2, label="Elenen de novo adaylar (n = 7)")
    ax.legend(handles=[h1, h2, h3], loc="lower left", frameon=True, facecolor="white", edgecolor=C_OUT, fontsize=8.5)

    ax.set_xlabel(f"{HT2A} bağlanma enerjisi (kcal/mol)  →  daha güçlü afinite", fontsize=10.5, labelpad=7)
    ax.set_ylabel(f"{D2R} seçicilik marjı, ΔΔG (kcal/mol)", fontsize=10.5, labelpad=7)
    ax.set_title(f"B   {HT2A_B} afinitesi ve {D2R_B} seçicilik dağılımı", loc="left", fontsize=12.5, fontweight="bold", pad=10)
    ax.xaxis.set_major_locator(MultipleLocator(1.0)); ax.yaxis.set_major_locator(MultipleLocator(0.5))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, p: vir(v, 0)))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, p: "0,0" if abs(v) < 1e-9 else vir(v, 1, True)))
    ax.tick_params(labelsize=9.5)
    despine(ax)
    kaydet(fig, "figur2_kadran_secicilik_yayin")

# 3. FİGÜR 3: Sade Cleveland dot/stem grafiği (pembe şerit yok)
def figur3():
    veri = sorted([LEAD] + REFS, key=lambda r: r[3], reverse=True)
    n = len(veri); ypos = list(range(n))[::-1]
    fig, axs = plt.subplots(1, 2, figsize=(7.6, 5.0), sharey=True,
                            gridspec_kw={"width_ratios": [1.35, 1.0], "wspace": 0.12})
    paneller = [
        (axs[0], 3, (-1.25, 2.55), f"ΔΔG({D2R_B}) — Nörolojik EPS marjı", C_TGT),
        (axs[1], 5, (-0.15, 2.55), f"ΔΔG({HT2B_B}) — Kardiyak marj", C_SAFE),
    ]
    for ax, k, xl, bas, renk in paneller:
        ax.set_xlim(*xl); ax.set_ylim(-0.65, n - 0.35)
        ax.grid(axis="x", linestyle=":", linewidth=0.6, color="#E2E8F0", zorder=0)
        ax.axvline(0, color=C_TXT, lw=0.8, zorder=1)
        for y, r in zip(ypos, veri):
            onc, v = r[0] == "gen_s30_18", r[k]
            c = C_LEAD if onc else C_REF
            ax.hlines(y, 0, v, color=c, lw=1.8, zorder=2)
            ax.scatter(v, y, s=85 if onc else 68, facecolor=c, edgecolor="white", linewidth=0.9, zorder=3)
            ax.annotate(vir(v, 3, True), (v, y), textcoords="offset points",
                        xytext=(8 if v >= 0 else -8, 0), ha="left" if v >= 0 else "right",
                        va="center", fontsize=8.8, fontweight="bold" if onc else "normal",
                        color=C_LEAD if onc else C_TXT)
        ax.set_title(bas, loc="left", fontsize=10.2, fontweight="bold", color=renk, pad=8)
        ax.set_xlabel("ΔΔG (kcal/mol)", fontsize=9.8)
        ax.xaxis.set_major_locator(MultipleLocator(1.0))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, p: "0" if abs(v) < 1e-9 else vir(v, 0, True)))
        ax.tick_params(axis="x", labelsize=9.2); ax.tick_params(axis="y", length=0)
        despine(ax, left=True)

    axs[0].set_yticks(ypos); axs[0].set_yticklabels([r[0] for r in veri], fontsize=9.8)
    for t in axs[0].get_yticklabels():
        if t.get_text() == "gen_s30_18":
            t.set_color(C_LEAD); t.set_fontweight("bold")
    fig.suptitle("C   Klinik referanslara kıyasla çift yan etki seçicilik marjları",
                 x=0.04, y=0.99, ha="left", fontsize=12.5, fontweight="bold", color=C_TXT)
    kaydet(fig, "figur3_lollipop_yan_etki_yayin")

# 4. FİGÜR 4: İlerleme çubuğu yerine zarif eşik-işaretçi grafiği
def figur4():
    fig, axs = plt.subplots(3, 1, figsize=(7.2, 4.4), gridspec_kw={"hspace": 0.95})
    satirlar = [
        ("Molekül ağırlığı (MW)", 500, 100, 429.6, 450, "Da", "KBB sınırı < 450 Da", 1, None),
        ("Topolojik polar yüzey alanı (TPSA)", 120, 20, 65.0, 90, "Å²", "KBB sınırı < 90 Å²", 1, None),
        ("Lipofilite (LogP)", 6.0, 1.0, 4.15, 5.0, "", "KBB sınırı ≤ 5,0", 2, 3.70),
    ]
    for ax, (ad, xmax, adim, deg, sinir, birim, setik, nd, hedef) in zip(axs, satirlar):
        ax.set_xlim(0, xmax); ax.set_ylim(0, 1)
        ax.axvspan(0, sinir, ymin=0.28, ymax=0.62, color=C_SAFE, alpha=0.10)
        ax.hlines(0.45, 0, xmax, color=C_OUT, lw=1.2, zorder=1)
        ax.plot([sinir, sinir], [0.22, 0.68], color=C_SAFE, lw=1.6, zorder=2)
        ax.scatter(deg, 0.45, s=95, facecolor=C_LEAD, edgecolor="white", linewidth=1.0, zorder=4)
        ax.text(deg, 0.74, f"{vir(deg, nd)} {birim}".strip(), color=C_LEAD, fontsize=9.2,
                fontweight="bold", ha="center", va="bottom")
        if hedef:
            ax.plot([hedef, hedef], [0.22, 0.68], color=C_TGT, lw=1.4, ls="--", zorder=2)
            ax.annotate("", xy=(hedef + 0.04, 0.45), xytext=(deg - 0.06, 0.45),
                        arrowprops=dict(arrowstyle="-|>", color=C_TGT, lw=1.3, mutation_scale=11))
            ax.text(hedef - 0.08, 0.74, "Hedef < 3,70", color=C_TGT, fontsize=8.8,
                    fontweight="bold", ha="right", va="bottom")
        ax.set_title(ad, loc="left", fontsize=10.0, fontweight="bold", color=C_TXT, pad=4)
        ax.text(xmax, 1.08, setik, fontsize=8.8, fontweight="bold", color=C_SAFE, ha="right", va="bottom")
        ax.xaxis.set_major_locator(MultipleLocator(adim))
        ax.set_yticks([]); ax.tick_params(axis="x", labelsize=8.8)
        despine(ax, left=True)

    fig.suptitle(f"D   gen_s30_18 fizikokimyasal KBB uyumluluğu ve LogP optimizasyon hedefi",
                 x=0.04, y=1.01, ha="left", fontsize=12.0, fontweight="bold", color=C_TXT)
    kaydet(fig, "figur4_kbb_bullet_yayin")

if __name__ == "__main__":
    figur1(); figur2(); figur3(); figur4()