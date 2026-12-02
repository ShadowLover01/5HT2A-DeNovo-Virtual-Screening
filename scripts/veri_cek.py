import requests
import pandas as pd

# CHEMBL224 = İnsan 5-HT2A serotonin reseptörü
url = "https://www.ebi.ac.uk/chembl/api/data/activity.json"
params = {
    "target_chembl_id": "CHEMBL224",
    "action_type__isnull": "false",
    "limit": 1000
}

yanit = requests.get(url, params=params).json()
kayitlar = []

for veri in yanit.get("activities", []):
    smiles = veri.get("canonical_smiles")
    ham_etki = veri.get("action_type")
    etki = ham_etki.get("action_type") if isinstance(ham_etki, dict) else ham_etki

    if smiles and etki:
        etki = str(etki).upper()
        if etki in ["ANTAGONIST", "AGONIST"]:
            kayitlar.append({
                "ChEMBL_ID": veri.get("molecule_chembl_id"),
                "SMILES": smiles,
                "Etki_Yonu": etki,
                "Etiket": 1 if etki == "ANTAGONIST" else 0
            })

df = pd.DataFrame(kayitlar).drop_duplicates(subset=["SMILES"])
df.to_csv("mevcut_ilaclar.csv", index=False)

print(f"Toplam {len(df)} benzersiz ilaç kaydedildi.")
print(df["Etki_Yonu"].value_counts())