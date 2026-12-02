# -*- coding: utf-8 -*-
import os, re, glob, subprocess
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rdkit import Chem
from rdkit.Chem import AllChem, Draw

C_LEAD = "#E64B35"
C_TGT  = "#3C5488"
C_REF  = "#8491B4"
C_TXT  = "#1E293B"
C_SUB  = "#64748B"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "mathtext.fontset": "dejavusans",
    "pdf.fonttype": 42,
    "savefig.dpi": 300,
})

D2R = r"D$_{\mathrm{2}}$R"

def hedef_klasor_bul():
    for p in [
        "/mnt/c/Users/burah/Desktop/Proje Gorselleri",
        "/mnt/c/Users/burah/OneDrive/Desktop/Proje Gorselleri",
        "/mnt/c/Users/burah/OneDrive/Masaüstü/Proje Gorselleri",
    ]:
        if os.path.isdir(p):
            return p
    os.makedirs("ek_analiz/Proje Gorselleri", exist_ok=True)
    return "ek_analiz/Proje Gorselleri"

OUT_DIR = hedef_klasor_bul()

def save_fig(fig, name):
    fig.savefig(os.path.join(OUT_DIR, f"{name}.png"), dpi=300, facecolor="white", bbox_inches="tight", pad_inches=0.18)
    fig.savefig(os.path.join(OUT_DIR, f"{name}.pdf"), facecolor="white", bbox_inches="tight", pad_inches=0.18)
    plt.close(fig)
    print(f"Kaydedildi -> {os.path.join(OUT_DIR, name)}.png / .pdf")

def search_roots():
    roots = [os.path.abspath("."), os.path.abspath("..")]
    home_proj = os.path.expanduser("~/ilac_ml")
    if os.path.isdir(home_proj):
        roots.append(home_proj)
    uniq = []
    for r in roots:
        if r not in uniq:
            uniq.append(r)
    return uniq

def build_smiles_index():
    idx = {}
    targets = {"gen_s25_1", "gen_s25_17", "gen_s30_18"}
    for root in search_roots():
        for dirpath, dirnames, filenames in os.walk(root):
            dirnames[:] = [d for d in dirnames if d not in (".git", "__pycache__", "node_modules")]
            for fn in filenames:
                f = os.path.join(dirpath, fn)
                ext = os.path.splitext(fn.lower())[1]
                if ext in (".csv", ".tsv", ".txt", ".smi", ".json", ".py", ".log"):
                    try:
                        txt = open(f, errors="ignore").read()
                    except Exception:
                        continue
                    if not any(t in txt for t in targets):
                        continue
                    for line in txt.splitlines():
                        for t in targets:
                            if t in idx or not re.search(rf"\b{t}\b", line):
                                continue
                            # SMILES karakterlerini (parantez, =, #, [, ], @, +, -, /, \) koruyarak ayır
                            for tok in re.split(r"[\s,;\"']+", line):
                                tok = tok.strip(":=<>")
                                if len(tok) >= 12 and any(c in tok for c in ("C", "c", "N", "n")) and any(c in tok for c in ("1", "2", "=", "(", "#")):
                                    m = Chem.MolFromSmiles(tok)
                                    if m and m.GetNumAtoms() >= 10:
                                        idx[t] = (m, f)
                                        break
                elif ext == ".sdf":
                    try:
                        for m in Chem.SDMolSupplier(f, removeHs=True):
                            if m is None:
                                continue
                            props = [m.GetProp("_Name")] if m.HasProp("_Name") else []
                            props += [m.GetProp(p) for p in m.GetPropNames()]
                            joined = " ".join(props)
                            for t in targets:
                                if t not in idx and re.search(rf"\b{t}\b", joined):
                                    idx[t] = (m, f)
                    except Exception:
                        pass
    return idx

def pdbqt_to_mol(pdbqt_path):
    block = []
    for line in open(pdbqt_path, errors="ignore"):
        block.append(line)
        if line.startswith("ENDMDL"):
            break
    raw = "".join(block)
    for ob_bin in ("obabel", "/usr/bin/obabel"):
        try:
            res = subprocess.run([ob_bin, "-ipdbqt", "-osmi"], input=raw.encode(),
                                 stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
            out = res.stdout.decode().strip()
            if out:
                m = Chem.MolFromSmiles(out.split()[0])
                if m:
                    return m
        except Exception:
            pass
    # Open Babel yoksa PDB koordinatlarından doğrudan RDKit ile oku
    pdb_lines = []
    for line in block:
        if line.startswith(("ATOM", "HETATM")):
            elem = line[76:78].strip() if len(line) >= 78 else ""
            if elem in ("A", "NA", "NS", "OA", "OS", "SA", "HD"):
                elem = elem[0]
            pdb_lines.append(f"{line[:66]:<66}          {elem:>2}\n")
    if pdb_lines:
        m = Chem.MolFromPDBBlock("".join(pdb_lines), removeHs=True)
        if m:
            return m
    return None

def load_mol(name, idx):
    if name in idx:
        m, src = idx[name]
        m = Chem.Mol(m)
        AllChem.Compute2DCoords(m)
        return m, src
    for root in search_roots():
        for dirpath, _, filenames in os.walk(root):
            for fn in filenames:
                fl = fn.lower()
                if name in fl and fl.endswith(".pdbqt") and "ref_" not in dirpath.lower():
                    p = os.path.join(dirpath, fn)
                    m = pdbqt_to_mol(p)
                    if m:
                        AllChem.Compute2DCoords(m)
                        return m, p
    return None, None

def run():
    idx = build_smiles_index()
    items = [
        ("gen_s25_1",  "gen_s25_1  |  2B: En İyi (QED 0,82 | RF %77,0)",
                       f"3B: ELENDİ  (ΔΔG({D2R}) = +0,062 — Seçici Değil)", C_REF),
        ("gen_s25_17", "gen_s25_17  |  2B: İkinci (QED 0,71 | RF %66,0)",
                       f"3B: ELENDİ  (ΔΔG({D2R}) = −0,499 — {D2R}-Yanlı)", C_REF),
        ("gen_s30_18", "gen_s30_18  |  2B: Sınırda (QED 0,57 | RF %41,7)",
                       f"3B: SEÇİLDİ  (ΔΔG({D2R}) = +1,703 | Trp336: 3,48 Å)", C_LEAD),
    ]

    fig, axs = plt.subplots(1, 3, figsize=(15.0, 5.1), gridspec_kw={"wspace": 0.22})
    for ax, (name, line1, line2, accent) in zip(axs, items):
        mol, src = load_mol(name, idx)
        if mol:
            print(f"Yapı yüklendi: {name} <- {src}")
            ax.imshow(Draw.MolToImage(mol, size=(850, 620)))
            if name == "gen_s30_18":
                f_single, ax_s = plt.subplots(figsize=(5.4, 4.4))
                ax_s.imshow(Draw.MolToImage(mol, size=(950, 760)))
                ax_s.axis("off")
                ax_s.set_title("gen_s30_18 — Öncü Aday 2B Kimyasal Yapısı",
                               fontsize=11.5, fontweight="bold", color=C_TGT, pad=6)
                save_fig(f_single, "figur5_gen_s30_18_2d")
        else:
            print(f"UYARI: {name} için yapı bulunamadı.")
            ax.text(0.5, 0.5, f"{name}\n(Yapı dosyası bulunamadı)", ha="center", va="center", color=C_SUB)
        ax.axis("off")
        ax.text(0.5, -0.04, line1, transform=ax.transAxes, ha="center", va="top", fontsize=9.1, color=C_TXT)
        ax.text(0.5, -0.14, line2, transform=ax.transAxes, ha="center", va="top", fontsize=9.2, fontweight="bold", color=accent)

    fig.suptitle("2B Makine Öğrenmesi Sıralaması ile 3B Yapısal Seçicilik Karşılaştırması",
                 fontsize=13.5, fontweight="bold", color=C_TXT, y=0.98)
    save_fig(fig, "figur4_2b_3b_karsilastirma")

if __name__ == "__main__":
    run()