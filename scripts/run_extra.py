import os, glob, math, csv, subprocess, urllib.request
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, FilterCatalog

RDLogger.DisableLog('rdApp.*')

def parse_heavy_atoms(path, is_pdbqt=False, res_filter=None):
    atoms = []
    with open(path) as f:
        for line in f:
            if is_pdbqt and line.startswith("ENDMDL"):
                break
            if line.startswith(("ATOM", "HETATM")):
                if res_filter and (line[17:20].strip(), line[22:26].strip()) != res_filter:
                    continue
                elem = line[76:78].strip() if len(line) >= 78 else ""
                atom_name = line[12:16].strip()
                if elem == "H" or atom_name.startswith("H"):
                    continue
                atoms.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return atoms

def min_dist(atoms1, atoms2):
    return min(math.dist(a, b) for a in atoms1 for b in atoms2)

# 1. 3B Antagonist Anahtari (Trp336) & Asp155 Mesafe Analizi
trp336 = parse_heavy_atoms("pdb/6A93_protein.pdb", res_filter=("TRP", "336"))
asp155 = parse_heavy_atoms("pdb/6A93_protein.pdb", res_filter=("ASP", "155"))
risp_atoms = parse_heavy_atoms("pdb/6A93_ligand.pdb")
cand_atoms = parse_heavy_atoms("docking/aday_cikti/gen_s30_18_5HT2A_skor_out.pdbqt", is_pdbqt=True)

print("=== 1. 3B ANTAGONIST ANAHTARI (Trp336) & Asp155 MESAFE ANALIZI ===")
if trp336 and asp155:
    print(f"Risperidon (Kristal) -> Asp155: {min_dist(risp_atoms, asp155):.2f} A | Trp336 (Toggle Switch): {min_dist(risp_atoms, trp336):.2f} A")
    print(f"gen_s30_18 (Docked)  -> Asp155: {min_dist(cand_atoms, asp155):.2f} A | Trp336 (Toggle Switch): {min_dist(cand_atoms, trp336):.2f} A")

# 2. RDKit PAINS, Brenk & hERG Risk Profillemesi
print("\n=== 2. RDKIT PAINS / BRENK & hERG RISK PROFILLEMESI (8 ADAY) ===")
params = FilterCatalog.FilterCatalogParams()
params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
catalog = FilterCatalog.FilterCatalog(params)

smiles_map = {}
for csv_file in glob.glob("**/*.csv", recursive=True):
    try:
        with open(csv_file) as f:
            for row in csv.reader(f):
                cand_id = next((c.strip() for c in row if c.strip().startswith("gen_s")), None)
                if cand_id:
                    for cell in row:
                        val = cell.strip()
                        if val != cand_id and len(val) > 5 and any(ch.isalpha() for ch in val) and Chem.MolFromSmiles(val):
                            smiles_map[cand_id] = val
                            break
    except Exception:
        pass

smiles_map.setdefault("gen_s30_18", "CCC[C@@H]1C[C@@]2(C)c3c(c(C)cc(CNC[C@@H](O)CO)c31)SC1=CC[C@@]3(C)O[C@H]3[C@@H]12")
smiles_map.setdefault("gen_s25_1", "CC[C@@H]1N=C(OCC2=CN(c3ccccc3)CC=C2)O[C@H]2CCC[C@@H]12")

docked_names = sorted({os.path.basename(p).split("_5HT2A")[0] for p in glob.glob("docking/aday_cikti/*_5HT2A_skor_out.pdbqt")})
for name in docked_names:
    smi = smiles_map.get(name)
    mol = Chem.MolFromSmiles(smi) if smi else None
    if not mol:
        continue
    alerts = [entry.GetDescription() for entry in catalog.GetMatches(mol)]
    logp = Descriptors.MolLogP(mol)
    herg_flag = "Yuksek (LogP>3.7 + Amin)" if (logp > 3.7 and "N" in smi) else "Dusuk/Orta"
    print(f"{name:10s} | LogP: {logp:4.2f} | hERG Risk: {herg_flag:24s} | Yapisal Uyari: {', '.join(alerts) if alerts else 'Temiz'}")

# 3. 5-HT2B (PDB: 4IB4, Ligand: ERM) Yan Hedef Secicilik Docking Testi
print("\n=== 3. 5-HT2B (PDB: 4IB4) YAN HEDEF SECICILIK TESTI ===")
pdb_4ib4 = "ek_analiz/4IB4.pdb"
if not os.path.exists(pdb_4ib4):
    urllib.request.urlretrieve("https://files.rcsb.org/download/4IB4.pdb", pdb_4ib4)

erm_coords, prot_lines = [], []
with open(pdb_4ib4) as f:
    for line in f:
        if line.startswith("ATOM") and line[21] == "A":
            prot_lines.append(line)
        elif line.startswith("HETATM") and line[17:20].strip() == "ERM" and line[21] == "A":
            elem = line[76:78].strip() if len(line) >= 78 else ""
            if elem != "H" and not line[12:16].strip().startswith("H"):
                erm_coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))

cx, cy, cz = [sum(c[i] for c in erm_coords) / len(erm_coords) for i in range(3)]
with open("ek_analiz/4IB4_protein.pdb", "w") as f:
    f.writelines(prot_lines)

if not os.path.exists("ek_analiz/4IB4_receptor.pdbqt"):
    subprocess.run(["obabel", "ek_analiz/4IB4_protein.pdb", "-xr", "-O", "ek_analiz/4IB4_receptor.pdbqt"],
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)

scores_5ht2a = {"gen_s30_18": -9.01, "gen_s25_11": -7.30, "gen_s30_6": -9.07, "gen_s25_1": -10.47,
                "gen_s30_12": -8.50, "gen_s20_19": -8.36, "gen_s20_15": -6.89, "gen_s25_17": -8.79}

all_pdbqt = [p for p in glob.glob("**/*.pdbqt", recursive=True) if "_out" not in p and "receptor" not in p and "4IB4" not in p and "6A93" not in p and "6CM4" not in p]

for name, s_2a in scores_5ht2a.items():
    matches = [p for p in all_pdbqt if os.path.basename(p).startswith(name + ".") or os.path.basename(p).startswith(name + "_")]
    if not matches:
        continue
    lig_out = f"ek_analiz/{name}_5HT2B_out.pdbqt"
    res = subprocess.run([
        "vina", "--receptor", "ek_analiz/4IB4_receptor.pdbqt", "--ligand", matches[0],
        "--center_x", f"{cx:.2f}", "--center_y", f"{cy:.2f}", "--center_z", f"{cz:.2f}",
        "--size_x", "20", "--size_y", "20", "--size_z", "20",
        "--exhaustiveness", "32", "--seed", "42", "--out", lig_out
    ], capture_output=True, text=True)
    s_2b = None
    for line in res.stdout.splitlines():
        if line.strip().startswith("1 "):
            s_2b = float(line.split()[1])
            break
    if s_2b is not None:
        print(f"{name:10s} | 5-HT2A: {s_2a:6.2f} | 5-HT2B: {s_2b:6.2f} | ddG(2B-2A): {s_2b - s_2a:+6.3f} kcal/mol")
