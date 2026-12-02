import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = "DejaVu Sans"
plt.rcParams["mathtext.fontset"] = "dejavusans"

cands = ["gen_s30_18", "gen_s25_11", "gen_s30_6", "gen_s25_1",
         "gen_s30_12", "gen_s20_19", "gen_s20_15", "gen_s25_17"]

e = np.array([
    [-9.01, -7.31, -8.55],
    [-7.30, -6.86, -6.42],
    [-9.07, -8.96, -8.61],
    [-10.47, -10.41, -9.79],
    [-8.50, -8.49, -8.39],
    [-8.36, -8.65, -7.76],
    [-6.89, -7.34, -6.77],
    [-8.79, -9.29, -8.36],
])

ddg_d2 = np.array([1.703, 0.44, 0.11, 0.062, 0.01, -0.29, -0.45, -0.499])
ddg_2b = np.array([0.456, 0.88, 0.46, 0.68, 0.11, 0.60, 0.12, 0.43])

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 5.2), dpi=300, sharey=True,
                               gridspec_kw={"width_ratios": [1.15, 1.0], "wspace": 0.06})

im = ax1.imshow(e, cmap="YlGnBu_r", aspect="auto", vmin=-10.6, vmax=-6.2)
for i in range(e.shape[0]):
    for j in range(e.shape[1]):
        clr = "white" if e[i, j] <= -8.85 else "#1E293B"
        ax1.text(j, i, f"{e[i, j]:.2f}", ha="center", va="center",
                 color=clr, fontsize=10, fontweight="bold")

ax1.set_xticks([0, 1, 2])
ax1.set_xticklabels([
    r"5-HT$_{\mathbf{2A}}$" + "\n(Hedef)",
    r"D$_{\mathbf{2}}$R" + "\n(Yan Hedef)",
    r"5-HT$_{\mathbf{2B}}$" + "\n(Kardiyak)"
], fontsize=10.5, fontweight="bold", color="#1E293B")
ax1.set_yticks(np.arange(len(cands)))
ax1.set_yticklabels(cands, fontsize=10.5, fontweight="bold", color="#1E293B")
ax1.set_title("Bağlanma Enerjileri (kcal/mol)", fontsize=12, fontweight="bold", pad=12, color="#1E293B")

y = np.arange(len(cands))
ax2.barh(y - 0.17, ddg_d2, height=0.32, color="#E64B35",
         label=r"ΔΔG (D$_{\mathrm{2}}$R − 5-HT$_{\mathrm{2A}}$)")
ax2.barh(y + 0.17, ddg_2b, height=0.32, color="#00A087",
         label=r"ΔΔG (5-HT$_{\mathrm{2B}}$ − 5-HT$_{\mathrm{2A}}$)")
ax2.axvline(0, color="#334155", linestyle="--", linewidth=1.1)

ax2.set_xlim(-0.75, 2.05)
ax2.set_xlabel("Seçicilik Farkı ΔΔG (kcal/mol)", fontsize=10.5, fontweight="bold", color="#1E293B")
ax2.set_title("Hedef Dışı Seçicilik Marjları", fontsize=12, fontweight="bold", pad=12, color="#1E293B")
ax2.grid(axis="x", linestyle=":", alpha=0.55)
ax2.spines["top"].set_visible(False)
ax2.spines["right"].set_visible(False)
ax2.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=9.2)

plt.tight_layout()
out = "/mnt/c/Users/burah/Downloads/ek_gorsel_2_3reseptor_profili.png"
plt.savefig(out, dpi=300, bbox_inches="tight")
print("Guncellendi ->", out)
