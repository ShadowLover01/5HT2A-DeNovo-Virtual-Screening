import os, glob, csv
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from rdkit import Chem, RDLogger
from rdkit.Chem import Draw

RDLogger.DisableLog("rdApp.*")
plt.rcParams["font.sans-serif"] = "DejaVu Sans"
out_dir = "/mnt/c/Users/burah/Downloads"

# 1. COK ASAMALI ELEME HUNISI DIYAGRAMI (Sutun 1)
fig, ax = plt.subplots(figsize=(7.5, 4.6), dpi=300)
stages = [
    ("0. De Novo Üretim\n(YuelDesign, 20/25/30 atom)", 60, "#1B4F72", ""),
    ("1. Geçerli SMILES\n(Open Babel ayrıştırma)", 55, "#2874A6", "−5 geçersiz"),
    ("2. Kimyasal Kararlılık\n(Kararsız bağlar & halkasızlar elendi)", 12, "#2E86C1", "−43 kararsız"),
    ("3. 2B ML + KBB + Amin\n(RF %96,5 CV, KBB & bazik amin)", 8, "#5499C7", "−4 KBB / Bor"),
    ("4. Çift Reseptör Seçicilik\n(AutoDock Vina: 5-HT2A vs D2R)", 1, "#E67E22", "−7 seçici değil"),
]

y_pos = np.arange(len(stages))[::-1]
max_w = 60.0
for idx, (label, count, color, drop_txt) in enumerate(stages):
    y = y_pos[idx]
    w = max(count, 2.2)
    left = (max_w - w) / 2.0
    rect = patches.FancyBboxPatch((left, y - 0.32), w, 0.64,
                                  boxstyle="round,pad=0.02,rounding_size=0.12",
                                  facecolor=color, edgecolor="none")
    ax.add_patch(rect)
    ax.text(max_w / 2.0, y, f"{count}", va="center", ha="center",
            color="white", fontsize=12, fontweight="bold")
    ax.text(-1.5, y, label, va="center", ha="right", fontsize=9.2, fontweight="bold", color="#222222")
    if drop_txt:
        ax.text(max_w + 1.5, y, drop_txt, va="center", ha="left", fontsize=8.8, color="#922B21", fontweight="bold")

ax.set_xlim(-34, 74)
ax.set_ylim(-0.6, len(stages) - 0.4)
ax.axis("off")
ax.set_title("Çok Aşamalı Eleme Hunisi (60 → 1 Öncü Aday)", fontsize=12.5, fontweight="bold", pad=10)
plt.tight_layout()
plt.savefig(f"{out_dir}/ek_gorsel_1_eleme_hunisi.png", dpi=300)
plt.close()

# 2. UC RESEPTORLU ISI HARITASI VE SECICILIK MARJLARI (Sutun 2)
cands = ["gen_s30_18", "gen_s25_11", "gen_s30_6", "gen_s25_1",
         "gen_s30_12", "gen_s20_19", "gen_s20_15", "gen_s25_17"]
e_2a = np.array([-9.01, -7.30, -9.07, -10.47, -8.50, -8.36, -6.89, -8.79])
e_d2 = np.array([-7.31, -6.86, -8.96, -10.41, -8.49, -8.65, -7.34, -9.29])
e_2b = np.array([-8.55, -6.42, -8.61,  -9.79, -8.39, -7.76, -6.77, -8.36])

ddg_d2 = e_d2 - e_2a
ddg_2b = e_2b - e_2a
mat = np.column_stack([e_2a, e_d2, e_2b])

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 4.4), dpi=300, gridspec_kw={"width_ratios": [1.15, 1]})
im = ax1.imshow(mat, cmap="YlGnBu_r", aspect="auto", vmin=-10.6, vmax=-6.3)
ax1.set_xticks([0, 1, 2])
ax1.set_xticklabels(["5-HT2A\n(Hedef)", "D2R\n(Yan Hedef)", "5-HT2B\n(Kardiyak)"], fontsize=9.5, fontweight="bold")
ax1.set_yticks(np.arange(len(cands)))
ax1.set_yticklabels(cands, fontsize=9.5, fontweight="bold")
ax1.set_title("Bağlanma Enerjileri (kcal/mol)", fontsize=11, fontweight="bold", pad=8)

for i in range(len(cands)):
    for j in range(3):
        val = mat[i, j]
        txt_col = "white" if val < -8.8 else "#111111"
        ax1.text(j, i, f"{val:.2f}", ha="center", va="center", color=txt_col, fontsize=9, fontweight="bold")

y = np.arange(len(cands))
ax2.barh(y - 0.17, ddg_d2, height=0.32, color="#E67E22", label="ΔΔG (D2R − 5-HT2A)")
ax2.barh(y + 0.17, ddg_2b, height=0.32, color="#2E86C1", label="ΔΔG (5-HT2B − 5-HT2A)")
ax2.axvline(0, color="#333333", linewidth=1, linestyle="--")
ax2.set_yticks(y)
ax2.set_yticklabels([])
ax2.invert_yaxis()
ax2.set_xlim(-0.75, 2.05)
ax2.set_xlabel("Seçicilik Farkı ΔΔG (kcal/mol)", fontsize=9.5, fontweight="bold")
ax2.set_title("Hedef Dışı Seçicilik Marjları", fontsize=11, fontweight="bold", pad=8)
ax2.legend(loc="lower right", fontsize=8)
ax2.grid(axis="x", linestyle=":", alpha=0.5)
ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False)

plt.tight_layout()
plt.savefig(f"{out_dir}/ek_gorsel_2_3reseptor_profili.png", dpi=300)
plt.close()

# 3. KBB & ILERI OPTIMIZASYON ESIK GRAFIGI (Sutun 3)
fig, ax = plt.subplots(figsize=(7.2, 3.8), dpi=300)
metrics = [
    ("QED İlaç Benzerliği\n(Hedef ≥ 0,50)", 0.57 / 1.0, "0,57", "#2E86C1"),
    ("TPSA Polar Yüzey\n(KBB Sınırı < 90 Å²)", 65.0 / 90.0, "65,0 Å²", "#2E86C1"),
    ("Molekül Ağırlığı\n(KBB Sınırı < 450 Da)", 429.6 / 450.0, "429,6 Da", "#2E86C1"),
    ("LogP (KBB Aralığı)\n(Üst Sınır ≤ 5,0)", 4.15 / 5.0, "4,15", "#2E86C1"),
    ("LogP (hERG Güvenliği)\n(Risk Eşiği < 3,70)", 4.15 / 3.70, "4,15 (Optimizasyon Hedefi)", "#D35400"),
]

yp = np.arange(len(metrics))
ax.axvspan(0, 1.0, color="#EAFAF1", alpha=0.8, label="Uygun / Güvenli Bölge (≤ %100 Eşik)")
ax.axvline(1.0, color="#1E8449", linestyle="--", linewidth=1.3, label="Eşik Sınırı")

for i, (m_lbl, ratio, val_txt, col) in enumerate(metrics):
    ax.barh(i, ratio, height=0.52, color=col, edgecolor="none")
    ax.text(ratio + 0.02, i, val_txt, va="center", ha="left", fontsize=9, fontweight="bold", color=col)

ax.set_yticks(yp)
ax.set_yticklabels([m[0] for m in metrics], fontsize=9, fontweight="bold")
ax.set_xlim(0, 1.48)
ax.set_xticks([0, 0.5, 1.0])
ax.set_xticklabels(["0%", "50%", "100% (Eşik)"], fontsize=9)
ax.set_title("gen_s30_18: KBB Uyumu ve Optimizasyon Hedefi", fontsize=11.5, fontweight="bold", pad=8)
ax.legend(loc="lower right", fontsize=8)
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
plt.tight_layout()
plt.savefig(f"{out_dir}/ek_gorsel_3_kbb_optimizasyon.png", dpi=300)
plt.close()

# 4. 2B vs 3B KARSIT KARAR MOLEKUL PANELI (Sutun 3)
smap = {
    "gen_s25_1": "CC[C@@H]1N=C(OCC2=CN(c3ccccc3)CC=C2)O[C@H]2CCC[C@@H]12",
    "gen_s30_18": "CCC[C@@H]1C[C@@]2(C)c3c(c(C)cc(CNC[C@@H](O)CO)c31)SC1=CC[C@@]3(C)O[C@H]3[C@@H]12"
}
for cf in glob.glob("**/*.csv", recursive=True):
    try:
        with open(cf) as f:
            for row in csv.reader(f):
                cid = next((c.strip() for c in row if c.strip() == "gen_s25_17"), None)
                if cid:
                    for cell in row:
                        v = cell.strip()
                        if v != cid and len(v) > 5 and any(ch.isalpha() for ch in v) and Chem.MolFromSmiles(v):
                            smap[cid] = v; break
    except Exception:
        pass

items = [
    ("gen_s25_1",  "gen_s25_1 | 2B: En İyi (QED 0,82 | RF %77)\n3B: ELENDİ (ddG +0,062 — Seçici Değil)"),
    ("gen_s25_17", "gen_s25_17 | 2B: İkinci (QED 0,71 | RF %66)\n3B: ELENDİ (ddG −0,499 — D2R-Yanlı)"),
    ("gen_s30_18", "gen_s30_18 | 2B: Sınırda (QED 0,57 | RF %41,7)\n3B: SEÇİLDİ (ddG +1,703 | Trp336 3,48 Å)"),
]
mols, legends = [], []
for cid, leg in items:
    if cid in smap and Chem.MolFromSmiles(smap[cid]):
        mols.append(Chem.MolFromSmiles(smap[cid]))
        legends.append(leg)

if len(mols) >= 2:
    img = Draw.MolsToGridImage(mols, molsPerRow=len(mols), subImgSize=(420, 320), legends=legends)
    img.save(f"{out_dir}/ek_gorsel_4_2b_3b_karsilastirma.png")

print("Tamamlandi -> Windows Downloads klasorune 4 ek grafik kaydedildi!")
