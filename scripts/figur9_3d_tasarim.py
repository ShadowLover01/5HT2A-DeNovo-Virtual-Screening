# -*- coding: utf-8 -*-
import os, glob
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# 1. ORTAK AKADEMİK TASARIM & NPG TİPOGRAFİ STANDARDI
C_TGT  = "#3C5488"   # Arduvaz laciverti (panel başlıkları)
C_TXT  = "#1E293B"   # Koyu arduvaz (ana başlık ve lejant metni)
C_SUB  = "#64748B"   # Orta gri (alt başlıklar)
C_GRID = "#E2E8F0"   # Açık gri (ayırıcı çizgi ve çerçeve)

# PyMOL renderlarındaki molekül renkleriyle birebir eşleşen lejant tonları
C_PYMOL_2A  = "#E68224"  # Turuncu (5-HT2A pozu)
C_PYMOL_D2  = "#00859E"  # Turkuaz-mavi (D2R pozu)
C_PYMOL_ASP = "#D926D9"  # Magenta (Korunmuş Asp3.32)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "mathtext.fontset": "dejavusans",
    "pdf.fonttype": 42,
    "savefig.dpi": 300,
})

HT2A   = r"5-HT$_{\mathrm{2A}}$"
D2R    = r"D$_{\mathrm{2}}$R"
HT2A_B = r"5-HT$_{\mathbf{2A}}$"
D2R_B  = r"D$_{\mathbf{2}}$R"
ASP332 = r"Asp$^{\mathrm{3.32}}$"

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

def raw_gorsel_bul(dosya_adi):
    dogrudan = os.path.join("ek_analiz", dosya_adi)
    if os.path.isfile(dogrudan):
        return dogrudan
    for kok in [".", "..", os.path.expanduser("~/ilac_ml")]:
        hits = glob.glob(os.path.join(kok, "**", dosya_adi), recursive=True)
        if hits:
            return hits[0]
    raise FileNotFoundError(f"Proje dosyalarında {dosya_adi} bulunamadı!")

def olustur_figur9():
    img_2a = plt.imread(raw_gorsel_bul("raw_5ht2a.png"))
    img_d2 = plt.imread(raw_gorsel_bul("raw_d2r.png"))
    out_dir = hedef_klasor_bul()

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 6.6))
    fig.subplots_adjust(left=0.03, right=0.97, top=0.81, bottom=0.13, wspace=0.05)

    # Sol Panel: 5-HT2A
    ax1.imshow(img_2a)
    ax1.axis("off")
    ax1.text(0.5, 1.075, f"{HT2A_B} (PDB: 6A93)", transform=ax1.transAxes,
             ha="center", va="bottom", fontsize=11.8, fontweight="bold", color=C_TGT)
    ax1.text(0.5, 1.02, "Bağlanma Enerjisi: −9,01 kcal/mol (Hedef)", transform=ax1.transAxes,
             ha="center", va="bottom", fontsize=9.8, color=C_SUB)

    # Sağ Panel: D2R (Aynı başlık rengi ile bütünlük sağlandı)
    ax2.imshow(img_d2)
    ax2.axis("off")
    ax2.text(0.5, 1.075, f"{D2R_B} (PDB: 6CM4)", transform=ax2.transAxes,
             ha="center", va="bottom", fontsize=11.8, fontweight="bold", color=C_TGT)
    ax2.text(0.5, 1.02, "Bağlanma Enerjisi: −7,31 kcal/mol  |  ΔΔG = +1,703 kcal/mol",
             transform=ax2.transAxes, ha="center", va="bottom", fontsize=9.8, color=C_SUB)

    # İki panel arasına ince akademik ayırıcı çizgi
    fig.add_artist(Line2D([0.5, 0.5], [0.13, 0.87], transform=fig.transFigure,
                          color=C_GRID, linewidth=1.2))

    # Ana Üst Başlık
    fig.suptitle(f"gen_s30_18: {HT2A_B} ve {D2R_B} Ortosterik Cep Yerleşimi (3B Docking)",
                 fontsize=13.2, fontweight="bold", color=C_TXT, y=0.965)

    # Alt Lejant (3B nesne renkleriyle eşleşen kutucuklar + tek renk koyu metin)
    handles = [
        Line2D([0], [0], marker="s", color="none", markerfacecolor=C_PYMOL_2A,
               markeredgecolor="none", markersize=9.5,
               label=f"gen_s30_18 ({HT2A} pozu)"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor=C_PYMOL_D2,
               markeredgecolor="none", markersize=9.5,
               label=f"gen_s30_18 ({D2R} pozu)"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor=C_PYMOL_ASP,
               markeredgecolor="none", markersize=9.5,
               label=f"Korunmuş {ASP332} (Asp155 / Asp114)"),
    ]
    fig.legend(
        handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.025),
        ncol=3, frameon=True, facecolor="white", edgecolor=C_GRID,
        fontsize=9.6, handletextpad=0.5, columnspacing=1.8
    )

    png_out = os.path.join(out_dir, "figur9_3d_cep_karsilastirma.png")
    pdf_out = os.path.join(out_dir, "figur9_3d_cep_karsilastirma.pdf")
    fig.savefig(png_out, dpi=300, facecolor="white", bbox_inches="tight", pad_inches=0.18)
    fig.savefig(pdf_out, facecolor="white", bbox_inches="tight", pad_inches=0.18)
    plt.close(fig)
    print(f"Kaydedildi -> {png_out}")
    print(f"Kaydedildi -> {pdf_out}")

if __name__ == "__main__":
    olustur_figur9()