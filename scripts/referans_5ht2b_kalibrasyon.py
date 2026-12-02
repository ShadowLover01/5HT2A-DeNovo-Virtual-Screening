import os, glob, re, subprocess
import numpy as np

recs = [f for f in glob.glob("**/*.pdbqt", recursive=True)
        if ("4ib4" in f.lower() or "5ht2b" in f.lower()) and not any(k in f.lower() for k in ("gen_", "out", "ref_5ht2b", "lig"))]
assert recs, "4IB4 / 5-HT2B reseptor .pdbqt dosyasi bulunamadi!"
rec_5ht2b = recs[0]

cx = cy = cz = None
for sf in glob.glob("**/*", recursive=True):
    if os.path.isfile(sf) and sf.endswith((".txt", ".conf", ".py", ".sh", ".log")) and "referans_5ht2b" not in sf:
        t = open(sf, errors="ignore").read()
        if "4ib4" in t.lower() or "5ht2b" in t.lower() or "4ib4" in sf.lower() or "5ht2b" in sf.lower():
            mx = re.search(r"center_x\s*[=:]?\s*([-\d.]+)", t)
            my = re.search(r"center_y\s*[=:]?\s*([-\d.]+)", t)
            mz = re.search(r"center_z\s*[=:]?\s*([-\d.]+)", t)
            if mx and my and mz:
                cx, cy, cz = float(mx.group(1)), float(my.group(1)), float(mz.group(1))
                break

if cx is None:
    ref_out = glob.glob("**/*gen_s30_18*5HT2B*out*.pdbqt", recursive=True) + glob.glob("**/*5HT2B*out*.pdbqt", recursive=True)
    assert ref_out, "4IB4 kutu merkezi ve referans cikti bulunamadi!"
    pts = [[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(ref_out[0]) if l.startswith(("ATOM", "HETATM"))]
    cx, cy, cz = [round(float(v), 2) for v in np.mean(pts, axis=0)]

print(f"Reseptor: {rec_5ht2b} | Kutu Merkezi: ({cx}, {cy}, {cz})")
drugs = ["mirtazapin", "risperidon", "buspiron", "ketanserin", "trazodon", "haloperidol"]
os.makedirs("ek_analiz/ref_5ht2b", exist_ok=True)

def best_sc(p):
    for l in open(p):
        if "REMARK VINA RESULT:" in l:
            return float(l.split()[3])
    return None

print(f"\n{'Bileşik':<14} | {'5-HT2A':<8} | {'D2R':<8} | {'ΔΔG(D2R)':<10} | {'5-HT2B':<8} | {'ΔΔG(2B)'}")
print("-" * 74)
print(f"{'gen_s30_18':<14} | {-9.01:<8.2f} | {-7.31:<8.2f} | {+1.703:<+10.3f} | {-8.55:<8.2f} | {+0.456:+.3f}")

for d in drugs:
    e2a = ed2 = lig = None
    for f in glob.glob("**/*.pdbqt", recursive=True):
        bn = os.path.basename(f).lower()
        if d in bn and "ref_5ht2b" not in f:
            if "out" not in bn and "skor" not in bn:
                lig = f
            else:
                if lig is None: lig = f
                sc = best_sc(f)
                if "5ht2a" in bn or "6a93" in bn: e2a = sc
                elif "d2r" in bn or "6cm4" in bn: ed2 = sc
    if not lig:
        print(f"{d.capitalize():<14} | Ligand bulunamadi")
        continue

    cin = f"ek_analiz/ref_5ht2b/{d}_in.pdbqt"
    with open(lig) as fin, open(cin, "w") as fout:
        for l in fin:
            if l.startswith("ENDMDL"): break
            if not l.startswith(("MODEL", "REMARK VINA")): fout.write(l)

    out_f = f"ek_analiz/ref_5ht2b/{d}_5HT2B_out.pdbqt"
    subprocess.run(["vina", "--receptor", rec_5ht2b, "--ligand", cin,
                    "--center_x", str(cx), "--center_y", str(cy), "--center_z", str(cz),
                    "--size_x", "20", "--size_y", "20", "--size_z", "20",
                    "--exhaustiveness", "32", "--seed", "42", "--out", out_f],
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    e2b = best_sc(out_f)
    dd2 = f"{(ed2 - e2a):+.3f}" if (e2a and ed2) else "N/A"
    d2b = f"{(e2b - e2a):+.3f}" if (e2a and e2b) else "N/A"
    print(f"{d.capitalize():<14} | {str(e2a):<8} | {str(ed2):<8} | {dd2:<10} | {str(e2b):<8} | {d2b}")
