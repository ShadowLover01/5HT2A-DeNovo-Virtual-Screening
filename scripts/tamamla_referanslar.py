import os, glob, subprocess, numpy as np

def f_rec(keys):
    for f in glob.glob("**/*.pdbqt", recursive=True):
        fl = f.lower()
        if any(k in fl for k in keys) and not any(x in fl for x in ("gen_", "out", "ref_5ht2b", "lig", "mirtazapin", "risperidon", "buspiron", "ketanserin", "trazodon", "haloperidol")):
            return f
    return None

def sc(p):
    if not p or not os.path.exists(p): return None
    for l in open(p):
        if "REMARK VINA RESULT:" in l: return float(l.split()[3])
    return None

r2a, rd2, r2b = f_rec(["6a93", "5ht2a"]), f_rec(["6cm4", "d2r"]), f_rec(["4ib4", "5ht2b"])
ref2b = glob.glob("**/*gen_s30_18*5HT2B*out*.pdbqt", recursive=True) + glob.glob("**/*5HT2B*out*.pdbqt", recursive=True)
pts = [[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(ref2b[0]) if l.startswith(("ATOM", "HETATM"))]
bx, by, bz = [round(float(v), 2) for v in np.mean(pts, axis=0)]

os.makedirs("ek_analiz/ref_5ht2b", exist_ok=True)
drugs = ["mirtazapin", "risperidon", "buspiron", "ketanserin", "trazodon", "haloperidol"]

print(f"\n{'Bileşik':<14} | {'5-HT2A':<8} | {'D2R':<8} | {'ΔΔG(D2R)':<10} | {'5-HT2B':<8} | {'ΔΔG(2B)'}")
print("-" * 74)
print(f"{'gen_s30_18':<14} | {-9.01:<8.2f} | {-7.31:<8.2f} | {+1.703:<+10.3f} | {-8.55:<8.2f} | {+0.456:+.3f}")

for d in drugs:
    e2a = ed2 = None
    for f in glob.glob("**/*out*.pdbqt", recursive=True):
        fl = f.lower()
        if d in fl and "ref_5ht2b" not in fl:
            if "5ht2a" in fl or "6a93" in fl: e2a = sc(f)
            elif "d2r" in fl or "6cm4" in fl: ed2 = sc(f)

    cin = f"ek_analiz/ref_5ht2b/{d}_in.pdbqt"
    if not os.path.exists(cin):
        ligs = [f for f in glob.glob("**/*.pdbqt", recursive=True) if d in os.path.basename(f).lower() and "ref_5ht2b" not in f]
        with open(ligs[0]) as fin, open(cin, "w") as fout:
            for l in fin:
                if l.startswith("ENDMDL"): break
                if not l.startswith(("MODEL", "REMARK VINA")): fout.write(l)

    runs = [
        (e2a, r2a, (13.75, -0.74, 60.46), f"ek_analiz/ref_5ht2b/{d}_5HT2A_out.pdbqt"),
        (ed2, rd2, (9.93, 5.85, -9.58), f"ek_analiz/ref_5ht2b/{d}_D2R_out.pdbqt"),
        (sc(f"ek_analiz/ref_5ht2b/{d}_5HT2B_out.pdbqt"), r2b, (bx, by, bz), f"ek_analiz/ref_5ht2b/{d}_5HT2B_out.pdbqt")
    ]
    for val, rec, c, outp in runs:
        if val is None and rec:
            subprocess.run(["vina", "--receptor", rec, "--ligand", cin,
                            "--center_x", str(c[0]), "--center_y", str(c[1]), "--center_z", str(c[2]),
                            "--size_x", "20", "--size_y", "20", "--size_z", "20",
                            "--exhaustiveness", "32", "--seed", "42", "--out", outp],
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)

    e2a = e2a if e2a is not None else sc(f"ek_analiz/ref_5ht2b/{d}_5HT2A_out.pdbqt")
    ed2 = ed2 if ed2 is not None else sc(f"ek_analiz/ref_5ht2b/{d}_D2R_out.pdbqt")
    e2b = sc(f"ek_analiz/ref_5ht2b/{d}_5HT2B_out.pdbqt")
    dd2 = f"{(ed2 - e2a):+.3f}" if (e2a is not None and ed2 is not None) else "N/A"
    d2b = f"{(e2b - e2a):+.3f}" if (e2a is not None and e2b is not None) else "N/A"
    print(f"{d.capitalize():<14} | {e2a:<8.2f} | {ed2:<8.2f} | {dd2:<10} | {e2b:<8.2f} | {d2b}")