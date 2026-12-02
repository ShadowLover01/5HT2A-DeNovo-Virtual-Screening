import joblib
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, QED, rdFingerprintGenerator

# 1) Bir üst klasördeki modeli ve temizlenen 12 adayı yükle
model = joblib.load("../rf_model.pkl")
df = pd.read_csv("uretilen/adaylar_temiz.csv")
smi_sutun = "smiles" if "smiles" in df.columns else "SMILES"
morgan = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

# 2) Eğitimdekiyle aynı 2052 özelliği hesapla ve Antagonist olasılığını ölç
sonuclar = []
for smi in df[smi_sutun]:
    mol = Chem.MolFromSmiles(smi)
    qed, mw = QED.qed(mol), Descriptors.MolWt(mol)
    tpsa, logp = Descriptors.TPSA(mol), Descriptors.MolLogP(mol)
    ozellik = np.concatenate([[qed, mw, tpsa, logp], morgan.GetFingerprintAsNumPy(mol)]).reshape(1, -1)
    ant_pct = round(model.predict_proba(ozellik)[0][1] * 100, 1)
    kbb = (mw < 450) and (tpsa < 90) and (1.0 <= logp <= 5.0)
    sonuclar.append((ant_pct, kbb, round(qed, 2), round(mw, 1), round(tpsa, 1), round(logp, 2)))

df[["Antagonist_%", "KBB_Uygun", "QED_hesap", "MW_hesap", "TPSA_hesap", "LogP_hesap"]] = sonuclar

# 3) Bazik amin ve Antagonist olasılığına göre sıralayıp kaydet
sirali = df.sort_values(by=["bazik_amin", "Antagonist_%", "QED_hesap"], ascending=[False, False, False])
sirali.to_csv("uretilen/adaylar_puanli.csv", index=False)

sutunlar = [sirali.columns[0], "bazik_amin", "Antagonist_%", "KBB_Uygun", "QED_hesap", "MW_hesap", "TPSA_hesap", "LogP_hesap"]
print(sirali[sutunlar].to_string(index=False))