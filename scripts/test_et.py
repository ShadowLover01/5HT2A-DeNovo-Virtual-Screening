import joblib
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, QED, rdFingerprintGenerator

model = joblib.load("rf_model.pkl")
egitim_smiles = set(pd.read_csv("mevcut_ilaclar.csv")["SMILES"])
morgan = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

test_ilaclari = [
    ("Mianserin (Antidepresan)", "CN1CCN2c3ccccc3Cc3ccccc3C2C1", "ANTAGONIST"),
    ("Trazodon (Antidepresan)", "O=C1N(CCCN2CCN(CC2)c2cccc(Cl)c2)N=C2C=CC=CN12", "ANTAGONIST"),
    ("Psilosin (5-HT2A Uyarıcısı)", "CN(C)CCc1c[nH]c2cccc(O)c12", "AGONIST"),
]

for isim, smiles, beklenen in test_ilaclari:
    mol = Chem.MolFromSmiles(smiles)
    kanonik = Chem.MolToSmiles(mol)
    durum = "Tabloda vardı" if kanonik in egitim_smiles else "Hiç görmediği yeni molekül"

    fizik = [QED.qed(mol), Descriptors.MolWt(mol), Descriptors.TPSA(mol), Descriptors.MolLogP(mol)]
    ozellik = np.concatenate([fizik, morgan.GetFingerprintAsNumPy(mol)]).reshape(1, -1)

    tahmin = "ANTAGONIST" if model.predict(ozellik)[0] == 1 else "AGONIST"
    olasilik = model.predict_proba(ozellik)[0].max() * 100
    print(f"{isim} [{durum}] -> Tahmin: {tahmin} (%{olasilik:.1f} güven) | QED: {fizik[0]:.2f}")