# ml_egit.py — 5-HT2A agonist/antagonist sınıflandırıcısı
import numpy as np, pandas as pd, joblib
from rdkit import Chem
from rdkit.Chem import Descriptors, QED, rdFingerprintGenerator
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import train_test_split
from sklearn.metrics import accuracy_score

df = pd.read_csv("mevcut_ilaclar.csv")                     # 1) Tabloyu oku
morgan = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)  # kimyasal barkod üretici

def ozellik_cikar(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:                                        # Bozuk SMILES varsa atla
        return None
    fizik = [QED.qed(mol), Descriptors.MolWt(mol),         # QED + kan-beyin bariyeri sınırları:
             Descriptors.TPSA(mol), Descriptors.MolLogP(mol)]   # MW, TPSA, LogP
    return np.concatenate([fizik, morgan.GetFingerprintAsNumPy(mol)])

# 2) Her molekül için özellik vektörü: 4 sayı + 2048 bit barkod
satirlar = [(ozellik_cikar(s), e) for s, e in zip(df["SMILES"], df["Etiket"])]
satirlar = [(x, e) for x, e in satirlar if x is not None]  # Geçersiz olanları ele
X = np.array([x for x, _ in satirlar])
y = np.array([e for _, e in satirlar])
print("Özellik matrisi:", X.shape)                         # Beklenen: (429, 2052)

# 3) %80 eğitim / %20 test (sınıf oranları korunur)
X_egit, X_test, y_egit, y_test = train_test_split(
    X, y, test_size=0.2, stratify=y, random_state=42)

# 4) Modeli eğit, test doğruluğunu yazdır, kaydet
model = RandomForestClassifier(n_estimators=300, random_state=42, n_jobs=-1)
model.fit(X_egit, y_egit)
print(f"Test doğruluğu (accuracy): {accuracy_score(y_test, model.predict(X_test)):.3f}")
joblib.dump(model, "rf_model.pkl")
print("Model 'rf_model.pkl' olarak kaydedildi.")