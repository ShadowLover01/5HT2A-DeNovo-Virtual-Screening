import pandas as pd, numpy as np, matplotlib.pyplot as plt
from rdkit import Chem
from rdkit.Chem import Descriptors, QED, rdFingerprintGenerator
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.metrics import confusion_matrix, ConfusionMatrixDisplay, accuracy_score

df = pd.read_csv("../mevcut_ilaclar.csv")

# SMILES ve etiket sutunlarini otomatik bul
smi_col = next(c for c in df.columns if "smi" in c.lower())
etiket_col = next(
    (c for c in df.columns if c.lower() in ["etiket", "label", "sinif", "sınıf", "target", "class", "y", "aktivite"]),
    next(c for c in df.columns if c != smi_col and df[c].nunique() == 2)
)

morgan = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
X, y = [], []
for _, r in df.iterrows():
    m = Chem.MolFromSmiles(str(r[smi_col]))
    if m is not None:
        X.append(np.concatenate([[QED.qed(m), Descriptors.MolWt(m), Descriptors.TPSA(m), Descriptors.MolLogP(m)], morgan.GetFingerprintAsNumPy(m)]))
        val = r[etiket_col]
        y.append(int(val) if str(val).isdigit() else (1 if "ant" in str(val).lower() else 0))

X, y = np.array(X), np.array(y)
cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
tahmin = cross_val_predict(RandomForestClassifier(n_estimators=200, random_state=42), X, y, cv=cv)
print(f"5-Katli Capraz Dogrulama (5-Fold CV) Accuracy: %{accuracy_score(y, tahmin)*100:.2f}")

disp = ConfusionMatrixDisplay(confusion_matrix(y, tahmin), display_labels=["Agonist (0)", "Antagonist (1)"])
disp.plot(cmap="Blues", values_format="d")
plt.title("5-HT2A Random Forest Sınıflandırıcı (5-Fold CV)")
plt.tight_layout()
plt.savefig("hata_matrisi.png", dpi=300)
print("Grafik kaydedildi -> hata_matrisi.png")