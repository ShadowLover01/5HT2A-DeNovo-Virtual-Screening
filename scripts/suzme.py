import pandas as pd
from rdkit import Chem
from rdkit import RDLogger
RDLogger.DisableLog("rdApp.*")

df = pd.read_csv("uretilen/adaylar_ham.csv")
kotu = [Chem.MolFromSmarts(s) for s in [
    "[#7,#8,#16,#15]-,=[#7,#8,#16,#15]", "[#15]", "[SX3,SX4]"]]
bazik = Chem.MolFromSmarts("[NX3;!$(N-C=[O,S,N]);!$(N-a);!$(N-S);!$(N-N);!$(N-O)]")

def sonuc(smi):
    m = Chem.MolFromSmiles(smi)
    return pd.Series({"tuhaf_grup": any(m.HasSubstructMatch(p) for p in kotu),
                      "bazik_amin": m.HasSubstructMatch(bazik)})

df = pd.concat([df, df.smiles.apply(sonuc)], axis=1)
temiz = df[(~df.tuhaf_grup) & (df.aromatik_halka >= 1)]
print("Toplam:", len(df), "| temiz:", len(temiz), "| temiz + bazik amin:", int(temiz.bazik_amin.sum()))
temiz.to_csv("uretilen/adaylar_temiz.csv", index=False)
