import os, glob, subprocess

def ffind(pats):
    for p in pats:
        m = [x for x in sorted(glob.glob(p, recursive=True)) if "ligand" not in os.path.basename(x).lower()]
        if m: return m[0]
    raise FileNotFoundError(pats)

def m1(src, dst):
    with open(src) as f, open(dst, "w") as out:
        for l in f:
            if l.startswith("ENDMDL"): break
            if l.startswith(("ATOM", "HETATM")): out.write(l)
    return dst

p2a = ffind(["pdb/6A93_protein.pdb", "**/6A93*protein*.pdb", "**/6A93*.pdb"])
pd2 = ffind(["pdb/6CM4_protein.pdb", "**/6CM4*protein*.pdb", "**/6CM4*.pdb*"])
l2a = m1(ffind(["docking/aday_cikti/gen_s30_18_5HT2A_skor_out.pdbqt", "**/gen_s30_18*5HT2A*out*.pdbqt"]), "ek_analiz/t2a.pdb")
ld2 = m1(ffind(["docking/aday_cikti/gen_s30_18_D2R_skor_out.pdbqt", "**/gen_s30_18*D2R*out*.pdbqt"]), "ek_analiz/td2.pdb")

pml = f"""bg_color white
set ray_opaque_background, 1
set ray_shadows, 0
set antialias, 2
set cartoon_fancy_helices, 1
set cartoon_transparency, 0.62
set stick_radius, 0.22
load {p2a}, p2a
load {l2a}, l2a
load {pd2}, pd2
load {ld2}, ld2
remove hydrogens
align pd2 and name CA, p2a and name CA
matrix_copy pd2, ld2
orient p2a within 15 of l2a
turn z, 90
color gray85, p2a or pd2
color tv_orange, l2a or ld2
color marine, (l2a or ld2) and name N*
color firebrick, (l2a or ld2) and name O*
color yellow, (l2a or ld2) and name S*
select a2a, p2a and resi 155 and not name N+C+O
select ad2, pd2 and resi 114 and not name N+C+O
color magenta, a2a or ad2
zoom l2a, 11.5
hide everything
show cartoon, p2a
show sticks, l2a or a2a
ray 1200, 1250
png ek_analiz/raw_5ht2a.png, dpi=300
hide everything
show cartoon, pd2
show sticks, ld2 or ad2
ray 1200, 1250
png ek_analiz/raw_d2r.png, dpi=300
quit
"""
open("ek_analiz/r.pml", "w").write(pml)
subprocess.run(["pymol", "-c", "ek_analiz/r.pml"], check=True)
print("ADIM 1 TAMAM: 3D kareler uretildi.")
