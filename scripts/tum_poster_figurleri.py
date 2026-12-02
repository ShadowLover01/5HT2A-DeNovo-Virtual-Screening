# -*- coding: utf-8 -*-
import os, glob, subprocess
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyBboxPatch
from matplotlib.ticker import FuncFormatter, MultipleLocator
from rdkit import Chem
from rdkit.Chem import AllChem, Draw

# 1. ORTAK AKADEMİK TASARIM & NPG RENK PALETİ
C_LEAD = "#E64B35"   # Mercan kırmızısı (gen_s30_18 öncü aday)
C_TGT  = "#3C5488"   # Arduvaz laciverti (5-HT2A hedef & ana başlıklar)
C_SAFE = "#00A087"   # Petrol yeşili (5-HT2B kardiyak marj & KBB güvenli bölge)
C_REF  = "#8491B4"   # Yumuşak gri-mavi (elenen adaylar / negatif marj)
C_TXT  = "#1E293B"   # Koyu arduvaz (ana metin ve eksenler)
C_SUB  = "#64748B"   # Orta gri (alt başlık ve açıklamalar)
C_GRID = "#E2E8F0"   # Açık gri (ızgara ve kenarlıklar)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "mathtext.fontset": "dejavusans",
    "axes.edgecolor": C_TXT,
    "axes.linewidth": 0.85,
    "axes.labelcolor": C_TXT,
    "xtick.color": C_TXT,
    "ytick.color": C_TXT,
    "xtick.major.width": 0.85,
    "ytick.major.width": 0.85,
    "pdf.fonttype": 42,
    "savefig.dpi": 300,
})

HT2A   = r"5-HT$_{\mathrm{2A}}$"
D2R    = r"D$_{\mathrm{2}}$R"
HT2B   = r"5-HT$_{\mathrm{2B}}$"
HT2A_B = r"5-HT$_{\mathbf{2A}}$"
D2R_B  = r"D$_{\mathbf{2}}$R"
HT2B_B = r"5-HT$_{\mathbf{2B}}$"

def tr_num(val, nd=2, sign=False):
    s = f"{val:+.{nd}f}" if sign else f"{val:.{nd}f}"
    return s.replace(".", ",").replace("-", "−")

def despine(ax, left=False):
    for sp in ("top", "right") + (("left",) if left else ()):
        ax.spines[sp].set_visible(False)

# Masaüstündeki "Proje Gorselleri" klasörünü otomatik bul
def hedef_klasor_bul():
    aday_yollar = [
        "/mnt/c/Users/burah/Desktop/Proje Gorselleri",
        "/mnt/c/Users/burah/OneDrive/Desktop/Proje Gorselleri",
        "/mnt/c/Users/burah/OneDrive/Masaüstü/Proje Gorselleri",
    ]
    for p in aday_yollar:
        if os.path.isdir(p):
            return p
    for masaustu in ["/mnt/c/Users/burah/Desktop", "/mnt/c/Users/burah/OneDrive/Desktop"]:
        if os.path.isdir(masaustu):
            hedef = os.path.join(masaustu, "Proje Gorselleri")
            os.makedirs(hedef, exist_ok=True)
            return hedef
    os.makedirs("ek_analiz/Proje Gorselleri", exist_ok=True)
    return "ek_analiz/Proje Gorselleri"

OUT_DIR = hedef_klasor_bul()
print(f"Hedef kayıt klasörü: {OUT_DIR}\n" + "-" * 55)

def save_fig(fig, name):
    png_path = os.path.join(OUT_DIR, f"{name}.png")
    pdf_path = os.path.join(OUT_DIR, f"{name}.pdf")
    fig.savefig(png_path, dpi=300, facecolor="white", bbox_inches="tight", pad_inches=0.16)
    fig.savefig(pdf_path, facecolor="white", bbox_inches="tight", pad_inches=0.16)
    plt.close(fig)
    print(f"Kaydedildi -> {name}.png / .pdf")

# VERİ SETLERİ (AutoDock Vina: exhaustiveness=32, seed=42)
CANDIDATES = [
    ("gen_s30_18", -9.01, -7.31, +1.703, -8.55, +0.456),
    ("gen_s25_11", -7.30, -6.86, +0.440, -6.42, +0.880),
    ("gen_s30_6",  -9.07, -8.96, +0.110, -8.61, +0.460),
    ("gen_s25_1",  -10.47, -10.41, +0.062, -9.79, +0.680),
    ("gen_s30_12", -8.50, -8.49, +0.010, -8.39, +0.110),
    ("gen_s20_19", -8.36, -8.65, -0.290, -7.76, +0.600),
    ("gen_s20_15", -6.89, -7.34, -0.450, -6.77, +0.120),
    ("gen_s25_17", -8.79, -9.29, -0.499, -8.36, +0.430),
]

CLINICAL = [
    ("gen_s30_18",  -9.01,  -7.31, +1.703, -8.55, +0.456),
    ("Mirtazapin",  -9.71,  -8.50, +1.212, -7.82, +1.889),
    ("Risperidon", -11.35, -11.25, +0.102, -9.99, +1.363),
    ("Buspiron",    -9.70,  -9.62, +0.075, -8.62, +1.080),
    ("Ketanserin", -10.79, -11.06, -0.275, -9.96, +0.827),
    ("Trazodon",    -9.63,  -9.95, -0.324, -8.78, +0.846),
    ("Haloperidol",-10.23, -10.81, -0.582, -8.78, +1.450),
]

# FİGÜR 1: ÇOK AŞAMALI ELEME HUNİSİ
def plot_fig1_funnel():
    fig, ax = plt.subplots(figsize=(8.6, 5.2))
    ax.set_xlim(-5.8, 6.2)
    ax.set_ylim(-0.6, 4.85)
    ax.axis("off")

    stages = [
        ("0. De Novo Üretim", "YuelDesign (20 / 25 / 30 atom)", 60, 4.6, "#243B6B", ""),
        ("1. Geçerli SMILES", "Open Babel yapısal ayrıştırma", 55, 4.15, "#3C5488", "−5 geçersiz"),
        ("2. Kimyasal Kararlılık", "Kararsız bağlar ve halkasızlar elendi", 12, 1.55, "#4E6A9E", "−43 kararsız"),
        ("3. 2B ML + KBB + Amin", "RF (%96,5 CV), KBB ve bazik amin", 8, 1.05, "#00A087", "−4 KBB / Bor"),
        ("4. Çift Reseptör Seçicilik", f"AutoDock Vina: {HT2A} vs {D2R}", 1, 0.36, C_LEAD, "−7 seçici değil"),
    ]

    ys = [4.0, 3.05, 2.1, 1.15, 0.2]
    for (title, sub, count, w, color, elim), y in zip(stages, ys):
        box = FancyBboxPatch((-w / 2, y - 0.30), w, 0.60,
                             boxstyle="round,pad=0.02,rounding_size=0.07",
                             facecolor=color, edgecolor="none")
        ax.add_patch(box)
        ax.text(0, y, str(count), color="white", fontsize=13, fontweight="bold", ha="center", va="center")
        ax.text(-2.65, y + 0.08, title, color=C_TXT, fontsize=10.5, fontweight="bold", ha="right", va="center")
        ax.text(-2.65, y - 0.14, sub, color=C_SUB, fontsize=9.0, ha="right", va="center")
        if elim:
            ax.text(2.65, y, elim, color=C_LEAD if "seçici" in elim else C_SUB,
                    fontsize=9.8, fontweight="bold", ha="left", va="center")

    ax.set_title("Çok Aşamalı Sanal Eleme Hunisi (60 → 1 Öncü Aday)",
                 fontsize=13, fontweight="bold", color=C_TXT, pad=10)
    save_fig(fig, "figur1_eleme_hunisi")

# FİGÜR 2: 5-HT2A RANDOM FOREST HATA MATRİSİ
def plot_fig2_confusion_matrix():
    cm = np.array([[173, 14], [1, 241]])
    pct = cm / cm.sum(axis=1, keepdims=True) * 100.0

    cmap = LinearSegmentedColormap.from_list("npg_navy", ["#F8FAFC", "#CBD5E1", "#5C76A8", C_TGT])
    fig, ax = plt.subplots(figsize=(5.8, 4.9))
    im = ax.imshow(cm, cmap=cmap, vmin=0, vmax=250)

    labels = ["Agonist (0)", "Antagonist (1)"]
    ax.set_xticks([0, 1]); ax.set_yticks([0, 1])
    ax.set_xticklabels(labels, fontsize=10.5, fontweight="bold")
    ax.set_yticklabels(labels, fontsize=10.5, fontweight="bold")
    ax.set_xlabel("Tahmin Edilen Sınıf (Predicted)", fontsize=11, fontweight="bold", labelpad=8)
    ax.set_ylabel("Gerçek Sınıf (True)", fontsize=11, fontweight="bold", labelpad=8)

    for i in range(2):
        for j in range(2):
            val = cm[i, j]
            clr = "white" if val > 130 else C_TXT
            ax.text(j, i - 0.07, f"{val}", ha="center", va="center", fontsize=15, fontweight="bold", color=clr)
            ax.text(j, i + 0.16, f"(%{tr_num(pct[i, j], 1)})", ha="center", va="center", fontsize=9.8, color=clr)

    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.ax.tick_params(labelsize=9.5)
    cbar.outline.set_linewidth(0.7)

    ax.set_title(f"{HT2A_B} Random Forest Sınıflandırıcı (5-Fold CV)\nDoğruluk: %96,5  ·  Antagonist Duyarlılığı: %99,6",
                 fontsize=11.5, fontweight="bold", color=C_TXT, pad=12)
    save_fig(fig, "figur2_hata_matrisi")

# FİGÜR 3: ÜÇ RESEPTÖRLÜ BAĞLANMA PROFİLİ VE MARJLAR
def plot_fig3_three_receptor_profile():
    names = [r[0] for r in CANDIDATES]
    mat = np.array([[r[1], r[2], r[4]] for r in CANDIDATES])
    ddg_d2 = np.array([r[3] for r in CANDIDATES])
    ddg_2b = np.array([r[5] for r in CANDIDATES])

    cmap = LinearSegmentedColormap.from_list("npg_heat", [C_TGT, "#4A7BB7", "#7FB3D5", "#EBF3FA"])
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 5.2), sharey=True,
                                   gridspec_kw={"width_ratios": [1.1, 1.05], "wspace": 0.08})

    ax1.imshow(mat, cmap=cmap, aspect="auto", vmin=-10.6, vmax=-6.3)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = mat[i, j]
            clr = "white" if val <= -8.60 else C_TXT
            ax1.text(j, i, tr_num(val, 2), ha="center", va="center", fontsize=10, fontweight="bold", color=clr)

    ax1.set_xticks([0, 1, 2])
    ax1.set_xticklabels([f"{HT2A_B}\n(Hedef)", f"{D2R_B}\n(Yan Hedef)", f"{HT2B_B}\n(Kardiyak)"],
                        fontsize=10.5, fontweight="bold")
    y = np.arange(len(names))
    ax1.set_yticks(y)
    ax1.set_yticklabels(names, fontsize=10.5, fontweight="bold")
    ax1.get_yticklabels()[0].set_color(C_LEAD)
    ax1.set_title("Bağlanma Enerjileri (kcal/mol)", fontsize=12, fontweight="bold", color=C_TXT, pad=12)

    ax2.barh(y - 0.17, ddg_d2, height=0.32, color=C_LEAD, label=f"ΔΔG ({D2R} − {HT2A})")
    ax2.barh(y + 0.17, ddg_2b, height=0.32, color=C_SAFE, label=f"ΔΔG ({HT2B} − {HT2A})")
    ax2.axvline(0, color=C_TXT, linestyle="--", linewidth=1.0)

    for yi, (v1, v2) in enumerate(zip(ddg_d2, ddg_2b)):
        ax2.text(v1 + (0.04 if v1 >= 0 else -0.04), yi - 0.17, tr_num(v1, 2, True),
                 va="center", ha="left" if v1 >= 0 else "right", fontsize=8.3, fontweight="bold", color=C_LEAD)
        ax2.text(v2 + 0.04, yi + 0.17, tr_num(v2, 2, True),
                 va="center", ha="left", fontsize=8.3, color=C_SAFE)

    ax2.set_xlim(-0.85, 2.25)
    ax2.set_xlabel("Seçicilik Farkı ΔΔG (kcal/mol)", fontsize=10.5, fontweight="bold", labelpad=7)
    ax2.set_title("Hedef Dışı Seçicilik Marjları", fontsize=12, fontweight="bold", color=C_TXT, pad=12)
    ax2.grid(axis="x", linestyle=":", color=C_GRID)
    ax2.xaxis.set_major_formatter(FuncFormatter(lambda v, p: tr_num(v, 1)))
    despine(ax2)
    ax2.legend(loc="lower right", frameon=True, facecolor="white", edgecolor=C_GRID, fontsize=9.2)

    save_fig(fig, "figur3_3reseptor_profili")

# YARDIMCI: PROJEDEKİ MOLEKÜL DOSYASINI RDKIT İLE OKUMA
def load_rdkit_mol(mol_name):
    for ext in ("sdf", "mol", "smi"):
        hits = glob.glob(f"**/*{mol_name}*.{ext}", recursive=True)
        if hits:
            if ext == "smi":
                smi = open(hits[0]).read().split()[0]
                m = Chem.MolFromSmiles(smi)
            else:
                m = Chem.MolFromMolFile(hits[0], removeHs=True)
            if m:
                AllChem.Compute2DCoords(m)
                return m
    pdbqts = [f for f in glob.glob(f"**/*{mol_name}*.pdbqt", recursive=True) if "ref_" not in f]
    if pdbqts:
        block = []
        for line in open(pdbqts[0]):
            block.append(line)
            if line.startswith("ENDMDL"):
                break
        res = subprocess.run(["obabel", "-ipdbqt", "-osdf"], input="".join(block).encode(),
                             stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        m = Chem.MolFromMolBlock(res.stdout.decode(), removeHs=True)
        if m:
            AllChem.Compute2DCoords(m)
            return m
    return None

# FİGÜR 4 & 5: 2B MOLEKÜL KARŞILAŞTIRMASI VE LEAD YAPISI
def plot_fig4_and_5_structures():
    items = [
        ("gen_s25_1",  "gen_s25_1  |  2B: En İyi (QED 0,82 | RF %77,0)",
                       f"3B: ELENDİ  (ΔΔG({D2R}) = +0,062 — Seçici Değil)", C_REF),
        ("gen_s25_17", "gen_s25_17  |  2B: İkinci (QED 0,71 | RF %66,0)",
                       f"3B: ELENDİ  (ΔΔG({D2R}) = −0,499 — {D2R}-Yanlı)", C_REF),
        ("gen_s30_18", "gen_s30_18  |  2B: Sınırda (QED 0,57 | RF %41,7)",
                       f"3B: SEÇİLDİ  (ΔΔG({D2R}) = +1,703 | Trp336: 3,48 Å)", C_LEAD),
    ]

    fig, axs = plt.subplots(1, 3, figsize=(13.2, 4.4))
    for ax, (name, line1, line2, accent) in zip(axs, items):
        mol = load_rdkit_mol(name)
        if mol:
            ax.imshow(Draw.MolToImage(mol, size=(750, 560)))
            if name == "gen_s30_18":
                f_single, ax_s = plt.subplots(figsize=(5.2, 4.2))
                ax_s.imshow(Draw.MolToImage(mol, size=(900, 720)))
                ax_s.axis("off")
                ax_s.set_title("gen_s30_18 — Öncü Aday 2B Kimyasal Yapısı", fontsize=11.5, fontweight="bold", color=C_TGT, pad=6)
                save_fig(f_single, "figur5_gen_s30_18_2d")
        else:
            ax.text(0.5, 0.5, f"{name}\n(Yapı dosyası bulunamadı)", ha="center", va="center", color=C_SUB)
        ax.axis("off")
        ax.text(0.5, -0.04, line1, transform=ax.transAxes, ha="center", va="top", fontsize=9.6, color=C_TXT)
        ax.text(0.5, -0.13, line2, transform=ax.transAxes, ha="center", va="top", fontsize=9.8, fontweight="bold", color=accent)

    fig.suptitle("2B Makine Öğrenmesi Sıralaması ile 3B Yapısal Seçicilik Karşılaştırması",
                 fontsize=13, fontweight="bold", color=C_TXT, y=0.98)
    save_fig(fig, "figur4_2b_3b_karsilastirma")

# FİGÜR 6: SEKİZ ADAYIN ÇİFT RESEPTÖR DAĞILIMI
def plot_fig6_dual_scatter():
    fig, ax = plt.subplots(figsize=(7.2, 6.4))
    ax.set_xlim(-6.4, -11.0)
    ax.set_ylim(-6.4, -11.0)

    x_diag = np.linspace(-11.0, -6.4, 200)
    ax.fill_between(x_diag, -6.4, x_diag, color=C_SAFE, alpha=0.08, zorder=0)
    ax.plot(x_diag, x_diag, linestyle="--", color=C_TXT, linewidth=1.1, zorder=1)
    ax.text(-6.65, -10.55, f"{HT2A_B} Seçici Bölge\n(ΔΔG > 0)", fontsize=10.5, fontweight="bold", color=C_SAFE, ha="left", va="top")

    offsets = {
        "gen_s25_1":  (0, -13, "center", "top"),
        "gen_s30_6":  (8, -8, "left", "top"),
        "gen_s25_17": (0, 10, "center", "bottom"),
        "gen_s30_12": (8, 8, "left", "bottom"),
        "gen_s20_19": (-8, 8, "right", "bottom"),
        "gen_s25_11": (0, -12, "center", "top"),
        "gen_s20_15": (0, 10, "center", "bottom"),
    }

    for name, e2a, ed2, ddg, _, _ in CANDIDATES:
        if name == "gen_s30_18":
            ax.scatter(e2a, ed2, s=170, facecolor=C_LEAD, edgecolor=C_TXT, linewidth=1.3, zorder=5)
            ax.annotate("gen_s30_18\n(ΔΔG = +1,703)", (e2a, ed2), textcoords="offset points",
                        xytext=(0, -14), ha="center", va="top", fontsize=10.2, fontweight="bold", color=C_LEAD, zorder=6)
        else:
            ax.scatter(e2a, ed2, s=80, facecolor=C_TGT, edgecolor="white", linewidth=0.9, zorder=3)
            dx, dy, ha, va = offsets[name]
            ax.annotate(name, (e2a, ed2), textcoords="offset points", xytext=(dx, dy),
                        ha=ha, va=va, fontsize=9.3, color=C_TXT, zorder=4)

    ax.grid(True, linestyle=":", color=C_GRID, zorder=0)
    ax.xaxis.set_major_locator(MultipleLocator(1.0))
    ax.yaxis.set_major_locator(MultipleLocator(1.0))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, p: tr_num(v, 0)))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, p: tr_num(v, 0)))
    ax.set_xlabel(f"{HT2A_B} Bağlanma Enerjisi (kcal/mol)  [Daha Güçlü →]", fontsize=10.8, fontweight="bold", labelpad=8)
    ax.set_ylabel(f"{D2R_B} Bağlanma Enerjisi (kcal/mol)  [Daha Güçlü →]", fontsize=10.8, fontweight="bold", labelpad=8)
    ax.set_title("Sekiz Adayın Çift Reseptör Bağlanma Dağılımı", fontsize=12.5, fontweight="bold", color=C_TXT, pad=12)
    despine(ax)
    save_fig(fig, "figur6_cift_reseptor_dagilim")

# FİGÜR 7: KLİNİK İLAÇLARLA ÇİFT YAN ETKİ KARŞILAŞTIRMASI
def plot_fig7_clinical_selectivity():
    names = [r[0] for r in CLINICAL][::-1]
    ddg_d2 = [r[3] for r in CLINICAL][::-1]
    ddg_2b = [r[5] for r in CLINICAL][::-1]
    y = np.arange(len(names))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.8), sharey=True,
                                   gridspec_kw={"width_ratios": [1.3, 1.0], "wspace": 0.10})

    colors_d2 = [C_LEAD if n == "gen_s30_18" else (C_TGT if v >= 0 else C_REF) for n, v in zip(names, ddg_d2)]
    ax1.barh(y, ddg_d2, height=0.58, color=colors_d2)
    ax1.axvline(0, color=C_TXT, linestyle="--", linewidth=1.0)
    for yi, (n, v) in enumerate(zip(names, ddg_d2)):
        ax1.text(v + (0.05 if v >= 0 else -0.05), yi, tr_num(v, 3, True),
                 va="center", ha="left" if v >= 0 else "right", fontsize=9.5,
                 fontweight="bold" if n == "gen_s30_18" else "normal",
                 color=C_LEAD if n == "gen_s30_18" else C_TXT)

    ax1.set_xlim(-1.05, 2.35)
    ax1.set_yticks(y)
    ax1.set_yticklabels(names, fontsize=10.5, fontweight="bold")
    ax1.get_yticklabels()[-1].set_color(C_LEAD)
    ax1.set_xlabel(f"ΔΔG ({D2R} − {HT2A}) [kcal/mol]", fontsize=10.5, fontweight="bold", labelpad=7)
    ax1.set_title(f"Nörolojik ({D2R_B}) Seçicilik Marjı", fontsize=11.5, fontweight="bold", color=C_TGT, pad=10)
    ax1.grid(axis="x", linestyle=":", color=C_GRID)
    ax1.xaxis.set_major_formatter(FuncFormatter(lambda v, p: tr_num(v, 1)))
    despine(ax1)

    colors_2b = [C_LEAD if n == "gen_s30_18" else C_SAFE for n in names]
    ax2.barh(y, ddg_2b, height=0.58, color=colors_2b)
    ax2.axvline(0, color=C_TXT, linestyle="--", linewidth=1.0)
    for yi, (n, v) in enumerate(zip(names, ddg_2b)):
        ax2.text(v + 0.05, yi, tr_num(v, 3, True), va="center", ha="left", fontsize=9.5,
                 fontweight="bold" if n == "gen_s30_18" else "normal",
                 color=C_LEAD if n == "gen_s30_18" else C_TXT)

    ax2.set_xlim(0, 2.45)
    ax2.set_xlabel(f"ΔΔG ({HT2B} − {HT2A}) [kcal/mol]", fontsize=10.5, fontweight="bold", labelpad=7)
    ax2.set_title(f"Kardiyak ({HT2B_B}) Güvenlik Marjı", fontsize=11.5, fontweight="bold", color=C_SAFE, pad=10)
    ax2.grid(axis="x", linestyle=":", color=C_GRID)
    ax2.xaxis.set_major_formatter(FuncFormatter(lambda v, p: tr_num(v, 1)))
    despine(ax2)

    fig.suptitle(f"gen_s30_18 ile Klinik Referans İlaçların Çift Yan Etki Karşılaştırması (Pozitif = {HT2A_B} Seçici)",
                 fontsize=12.2, fontweight="bold", color=C_TXT, y=1.02)
    save_fig(fig, "figur7_klinik_secicilik")

# FİGÜR 8: KBB UYUMU VE OPTİMİZASYON HEDEFİ
def plot_fig8_bbb_optimization():
    rows = [
        ("QED İlaç Benzerliği\n(Hedef ≥ 0,50)", 57.0, "0,57", C_TGT),
        ("TPSA Polar Yüzey\n(KBB Sınırı < 90 Å²)", 72.2, "65,0 Å²", C_TGT),
        ("Molekül Ağırlığı\n(KBB Sınırı < 450 Da)", 95.5, "429,6 Da", C_TGT),
        ("LogP (KBB Aralığı)\n(Üst Sınır ≤ 5,0)", 83.0, "4,15", C_TGT),
        (f"LogP (hERG / {HT2B} Marjı)\n(Optimizasyon Hedefi < 3,70)", 112.2, "4,15 (Optimizasyon Hedefi)", C_LEAD),
    ]

    fig, ax = plt.subplots(figsize=(9.2, 4.7))
    y = np.arange(len(rows))
    ax.axvspan(0, 100, color=C_SAFE, alpha=0.08, label="Uygun / Güvenli Bölge (≤ %100 Eşik)")
    ax.axvline(100, color=C_SAFE, linestyle="--", linewidth=1.6, label="Eşik Sınırı (%100)")

    for yi, (lbl, pct, txt, clr) in enumerate(rows):
        ax.barh(yi, pct, height=0.52, color=clr, zorder=3)
        tx = 102.5 if (92 <= pct <= 100) else pct + 2.2
        ax.text(tx, yi, txt, va="center", ha="left", fontsize=9.8, fontweight="bold", color=clr, zorder=4)

    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], fontsize=10.0, fontweight="bold")
    ax.set_xlim(0, 158)
    ax.set_xticks([0, 50, 100])
    ax.set_xticklabels(["%0", "%50", "%100 (Eşik)"], fontsize=10.2, fontweight="bold")
    ax.set_title("gen_s30_18: Kan–Beyin Bariyeri Uyumu ve İleri Optimizasyon Hedefi",
                 fontsize=12.2, fontweight="bold", color=C_TXT, pad=12)
    despine(ax)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, frameon=True,
              facecolor="white", edgecolor=C_GRID, fontsize=9.5)
    save_fig(fig, "figur8_kbb_optimizasyon")

if __name__ == "__main__":
    plot_fig1_funnel()
    plot_fig2_confusion_matrix()
    plot_fig3_three_receptor_profile()
    plot_fig4_and_5_structures()
    plot_fig6_dual_scatter()
    plot_fig7_clinical_selectivity()
    plot_fig8_bbb_optimization()