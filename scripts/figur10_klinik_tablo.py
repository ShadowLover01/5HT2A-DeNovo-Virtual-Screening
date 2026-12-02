# -*- coding: utf-8 -*-
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

# 1. ORTAK AKADEMİK TASARIM & NPG RENK PALETİ
C_LEAD = "#E64B35"   # Mercan kırmızısı (gen_s30_18 öncü aday)
C_TGT  = "#3C5488"   # Arduvaz laciverti (ana başlık ve pozitif marjlar)
C_SAFE = "#00A087"   # Petrol yeşili (kardiyak 5-HT2B marjı)
C_TXT  = "#1E293B"   # Koyu arduvaz (tablo çizgileri ve ana metin)
C_SUB  = "#64748B"   # Orta gri (alt başlık, dipnot ve negatif marjlar)
C_GRID = "#CBD5E1"   # İnce ayırıcı çizgi

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "mathtext.fontset": "dejavusans",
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

def hedef_klasor_bul():
    for p in [
        "/mnt/c/Users/burah/Desktop/Proje Gorselleri",
        "/mnt/c/Users/burah/OneDrive/Desktop/Proje Gorselleri",
        "/mnt/c/Users/burah/OneDrive/Masaüstü/Proje Gorselleri",
    ]:
        if os.path.isdir(p):
            return p
    os.makedirs("ek_analiz/Proje Gorselleri", exist_ok=True)
    return "ek_analiz/Proje Gorselleri"

# VERİ SETİ (AutoDock Vina: exhaustiveness=32, seed=42)
ROWS = [
    ("gen_s30_18",  "De Novo Öncü Aday",         -9.01,  -7.31, +1.703, -8.55, +0.456),
    ("Mirtazapin",  r"5-HT$_{\mathrm{2A/2C}}$ Antagonisti",    -9.71,  -8.50, +1.212, -7.82, +1.889),
    ("Risperidon",  f"{D2R}/{HT2A} Antagonisti", -11.35, -11.25, +0.102, -9.99, +1.363),
    ("Buspiron",    r"5-HT$_{\mathrm{1A}}$ Parsiyel Agonisti", -9.70, -9.62, +0.075, -8.62, +1.080),
    ("Ketanserin",  f"{HT2A} Antagonisti",       -10.79, -11.06, -0.275, -9.96, +0.827),
    ("Trazodon",    r"5-HT$_{\mathrm{2A/2C}}$ Antagonisti",    -9.63,  -9.95, -0.324, -8.78, +0.846),
    ("Haloperidol", f"{D2R}-Özgül Antagonist",   -10.23, -10.81, -0.582, -8.78, +1.450),
]

def olustur_tablo():
    out_dir = hedef_klasor_bul()
    fig, ax = plt.subplots(figsize=(11.6, 4.9))
    ax.set_xlim(0, 100)
    ax.set_ylim(-0.3, 10.1)
    ax.axis("off")

    # Başlık ve Alt Başlık
    ax.text(0.5, 9.75, f"Öncü Aday ve Klinik Referans İlaçların Üç Reseptörlü Kenetlenme Skorları",
            fontsize=13.0, fontweight="bold", color=C_TXT, ha="left", va="top")
    ax.text(0.5, 9.15, f"AutoDock Vina (exhaustiveness = 32, seed = 42)  ·  PDB: 6A93 ({HT2A}), 6CM4 ({D2R}), 4IB4 ({HT2B})",
            fontsize=9.6, color=C_SUB, ha="left", va="top")

    # Üst Booktabs Çizgisi
    ax.plot([0.5, 99.5], [8.45, 8.45], color=C_TXT, linewidth=1.4)

    # Sütun Başlıkları (Çakışmasız yatay dağılım)
    headers = [
        (1.5,  "left",  "Bileşik"),
        (18.5, "left",  "Farmakolojik Sınıf"),
        (51.5, "right", f"{HT2A_B}\n(kcal/mol)"),
        (63.5, "right", f"{D2R_B}\n(kcal/mol)"),
        (75.5, "right", f"ΔΔG ({D2R_B})\n(kcal/mol)"),
        (87.0, "right", f"{HT2B_B}\n(kcal/mol)"),
        (99.0, "right", f"ΔΔG ({HT2B_B})\n(kcal/mol)"),
    ]
    for x, align, text in headers:
        ax.text(x, 7.72, text, fontsize=9.8, fontweight="bold", color=C_TXT,
                ha=align, va="center", linespacing=1.35)

    # Başlık Altı Çizgisi
    ax.plot([0.5, 99.5], [6.98, 6.98], color=C_TXT, linewidth=0.9)

    # Veri Satırları
    y_start = 6.35
    y_step = 0.86
    for i, (ad, sinif, e2a, ed2, dd2, e2b, dd2b) in enumerate(ROWS):
        y = y_start - i * y_step
        is_lead = (ad == "gen_s30_18")

        if is_lead:
            ax.add_patch(Rectangle((0.5, y - 0.41), 99.0, 0.82,
                                   facecolor="#FFF5F3", edgecolor="none", zorder=0))
            ax.plot([0.5, 99.5], [y - 0.43, y - 0.43], color=C_GRID, linewidth=0.8)
        elif i % 2 == 0:
            ax.add_patch(Rectangle((0.5, y - 0.41), 99.0, 0.82,
                                   facecolor="#F8FAFC", edgecolor="none", zorder=0))

        w_row = "bold" if is_lead else "normal"
        c_name = C_LEAD if is_lead else C_TXT
        c_dd2  = C_LEAD if is_lead else (C_TGT if dd2 >= 0 else C_SUB)
        c_dd2b = C_LEAD if is_lead else C_SAFE

        ax.text(1.5,  y, ad,    fontsize=10.2, fontweight="bold", color=c_name, ha="left", va="center")
        ax.text(18.5, y, sinif, fontsize=9.5,  fontweight=w_row,  color=C_SUB if not is_lead else C_TXT, ha="left", va="center")
        ax.text(51.5, y, tr_num(e2a, 2),       fontsize=10.0, fontweight=w_row, color=c_name, ha="right", va="center")
        ax.text(63.5, y, tr_num(ed2, 2),       fontsize=10.0, fontweight=w_row, color=c_name, ha="right", va="center")
        ax.text(75.5, y, tr_num(dd2, 3, True), fontsize=10.0, fontweight="bold", color=c_dd2, ha="right", va="center")
        ax.text(87.0, y, tr_num(e2b, 2),       fontsize=10.0, fontweight=w_row, color=c_name, ha="right", va="center")
        ax.text(99.0, y, tr_num(dd2b, 3, True),fontsize=10.0, fontweight="bold" if is_lead else "normal", color=c_dd2b, ha="right", va="center")

    # Alt Booktabs Çizgisi ve Dipnot
    y_bot = y_start - (len(ROWS) - 1) * y_step - 0.48
    ax.plot([0.5, 99.5], [y_bot, y_bot], color=C_TXT, linewidth=1.4)
    ax.text(0.5, y_bot - 0.22,
            f"Not: ΔΔG = E(yan hedef) − E({HT2A}); pozitif değerler bileşiğin {HT2A} hedefine yan hedeflerden daha güçlü bağlandığını gösterir.",
            fontsize=8.6, color=C_SUB, ha="left", va="top")

    png_out = os.path.join(out_dir, "figur10_klinik_docking_tablosu.png")
    pdf_out = os.path.join(out_dir, "figur10_klinik_docking_tablosu.pdf")
    fig.savefig(png_out, dpi=300, facecolor="white", bbox_inches="tight", pad_inches=0.16)
    fig.savefig(pdf_out, facecolor="white", bbox_inches="tight", pad_inches=0.16)
    plt.close(fig)
    print(f"Kaydedildi -> {png_out}")
    print(f"Kaydedildi -> {pdf_out}")

if __name__ == "__main__":
    olustur_tablo()