import math
import pandas as pd

merkez = (13.75, -0.74, 60.46)  # 6A93 ortosterik cep merkezi
df = pd.read_csv("docking/aday_skorlar.csv")

def koordinatlar(pdb_yol):
    noktalar = []
    with open(pdb_yol) as f:
        for s in f:
            if s.startswith(("ATOM  ", "HETATM")) and s[76:78].strip() != "H":
                noktalar.append((float(s[30:38]), float(s[38:46]), float(s[46:54])))
    return noktalar

cep = koordinatlar("pocket/6A93_pocket.pdb")

for aday in df["Aday"]:
    lig = koordinatlar(f"uretilen/{aday}_lig.pdb")
    ort = [sum(p[i] for p in lig) / len(lig) for i in range(3)]
    merkez_uzaklik = math.dist(ort, merkez)
    min_temas = min(math.dist(a, b) for a in lig for b in cep)
    print(f"{aday:12s} | Cep merkezine uzaklik: {merkez_uzaklik:4.2f} A | En yakin cep atomu: {min_temas:4.2f} A")