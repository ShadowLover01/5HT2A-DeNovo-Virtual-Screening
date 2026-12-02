import os, subprocess
import pandas as pd

# 1) Bor iceren gen_s25_4 haric 7 bazik amin adayi + gen_s25_1 (toplam 8 aday)
df = pd.read_csv("uretilen/adaylar_puanli.csv")
id_sutun = df.columns[0]
secilenler = df[(df["bazik_amin"] == True) | (df[id_sutun] == "gen_s25_1")].copy()
secilenler = secilenler[secilenler[id_sutun] != "gen_s25_4"]

os.makedirs("docking/aday_cikti", exist_ok=True)
hedefler = {
    "5HT2A_skor": ("docking/6A93_rec.pdbqt", [13.75, -0.74, 60.46]),
    "D2R_skor":   ("docking/6CM4_rec.pdbqt", [9.93, 5.85, -9.58]),
}

def en_iyi_skor(pdbqt_yol):
    if not os.path.exists(pdbqt_yol):
        return None
    with open(pdbqt_yol) as f:
        for satir in f:
            if satir.startswith("REMARK VINA RESULT:"):
                return float(satir.split()[3])
    return None

kayitlar = []
for _, satir in secilenler.iterrows():
    aday = str(satir[id_sutun])
    lig_pdb = f"uretilen/{aday}_lig.pdb"
    lig_pdbqt = f"docking/aday_cikti/{aday}.pdbqt"
    subprocess.run(["obabel", lig_pdb, "-p", "7.4", "-O", lig_pdbqt], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    skor = {"Aday": aday, "Bazik": satir["bazik_amin"], "ML_Ant_%": satir["Antagonist_%"], "QED": satir["QED_hesap"]}
    for ad, (rec, m) in hedefler.items():
        out_pdbqt = f"docking/aday_cikti/{aday}_{ad}_out.pdbqt"
        subprocess.run([
            "vina", "--receptor", rec, "--ligand", lig_pdbqt,
            "--center_x", str(m[0]), "--center_y", str(m[1]), "--center_z", str(m[2]),
            "--size_x", "20", "--size_y", "20", "--size_z", "20",
            "--exhaustiveness", "32", "--seed", "42", "--out", out_pdbqt
        ], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        skor[ad] = en_iyi_skor(out_pdbqt)

    if skor["5HT2A_skor"] is None or skor["D2R_skor"] is None:
        print(f"{aday:12s} | ATLANDI (Vina uyumsuz atom)")
        continue

    skor["ddG_D2R_minus_5HT2A"] = round(skor["D2R_skor"] - skor["5HT2A_skor"], 3)
    kayitlar.append(skor)
    print(f"{aday:12s} | 5-HT2A: {skor['5HT2A_skor']:6.2f} | D2R: {skor['D2R_skor']:6.2f} | ddG: {skor['ddG_D2R_minus_5HT2A']:+6.3f}")

sonuc_df = pd.DataFrame(kayitlar).sort_values(by=["ddG_D2R_minus_5HT2A", "5HT2A_skor"], ascending=[False, True])
sonuc_df.to_csv("docking/aday_skorlar.csv", index=False)
print("\nTamamlandi -> docking/aday_skorlar.csv kaydedildi.")