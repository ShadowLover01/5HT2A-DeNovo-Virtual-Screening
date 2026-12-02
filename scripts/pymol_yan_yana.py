import os, glob, subprocess
import numpy as np
from PIL import Image, ImageDraw, ImageFont

def ffind(pats):
    for p in pats:
        m = [x for x in sorted(glob.glob(p, recursive=True)) if "ligand" not in os.path.basename(x).lower()]
        if m: return m[0]
    return None

def m1(src, dst):
    with open(src) as f, open(dst, "w") as out:
        for l in f:
            out.write(l)
            if l.startswith("ENDMDL"): break
    return dst

p2a = ffind(["pdb/6A93_protein.pdb", "**/6A93*protein*.pdb", "**/6A93*.pdb"])
pd2 = ffind(["pdb/6CM4_protein.pdb", "**/6CM4*protein*.pdb", "**/6CM4*.pdb*"])
l2a = m1(ffind(["docking/aday_cikti/gen_s30_18_5HT2A_skor_out.pdbqt", "**/gen_s30_18*5HT2A*out*.pdbqt"]), "ek_analiz/t2a.pdbqt")
ld2 = m1(ffind(["docking/aday_cikti/gen_s30_18_D2R_skor_out.pdbqt", "**/gen_s30_18*D2R*out*.pdbqt"]), "ek_analiz/td2.pdbqt")

def ca(pdb, r):
    with open(pdb) as f:
        for l in f:
            if l.startswith("ATOM") and l[12:16].strip()=="CA" and l[22:26].strip()==str(r):
                return np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return None

pts = [[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(l2a) if l.startswith(("ATOM","HETATM"))]
cen = np.mean(pts, axis=0)
pa, pd = ca(p2a, 155), ca(p2a, 173)
if pa is not None and pd is not None:
    u_up = (pa - pd) / np.linalg.norm(pa - pd)
    u_fr = np.array([0.,0.,1.]) - u_up[2]*u_up
    u_fr /= np.linalg.norm(u_fr)
    R = np.vstack([np.cross(u_up, u_fr), u_up, u_fr])
    t = cen - R @ cen
    M = [float(R[0,0]),float(R[0,1]),float(R[0,2]),float(t[0]), float(R[1,0]),float(R[1,1]),float(R[1,2]),float(t[1]), float(R[2,0]),float(R[2,1]),float(R[2,2]),float(t[2]), 0.,0.,0.,1.]
    t_cmd = f"/cmd.transform_selection('p2a',{M},homogenous=1)\n/cmd.transform_selection('l2a',{M},homogenous=1)\n/cmd.transform_selection('pd2',{M},homogenous=1)\n/cmd.transform_selection('ld2',{M},homogenous=1)\nreset"
else:
    t_cmd = "orient p2a within 16 of l2a\nturn z, 90"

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
align pd2, p2a
matrix_copy pd2, ld2
{t_cmd}
color gray85, p2a or pd2
color tv_orange, l2a or ld2
color marine, (l2a or ld2) and name N*
color firebrick, (l2a or ld2) and name O*
color sulfur, (l2a or ld2) and name S*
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
open("ek_analiz/render_sidebyside.pml", "w").write(pml)
subprocess.run(["pymol", "-c", "ek_analiz/render_sidebyside.pml"], check=True)

L, R_im = Image.open("ek_analiz/raw_5ht2a.png").convert("RGB"), Image.open("ek_analiz/raw_d2r.png").convert("RGB")
W, H = L.width + R_im.width, L.height
cv = Image.new("RGB", (W, H + 215), "white")
cv.paste(L, (0, 120)); cv.paste(R_im, (L.width, 120))
dr = ImageDraw.Draw(cv)
ft = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 40)
fs = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", 30)
fl = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 28)
dr.line([(W//2, 20), (W//2, H+105)], fill="#CCCCCC", width=3)
dr.text((W//4, 24), "5-HT2A (PDB: 6A93)", fill="#1B4F72", font=ft, anchor="mt")
dr.text((W//4, 74), "Baglanma Enerjisi: -9,01 kcal/mol (Hedef)", fill="#333333", font=fs, anchor="mt")
dr.text((3*W//4, 24), "D2R (PDB: 6CM4)", fill="#78281F", font=ft, anchor="mt")
dr.text((3*W//4, 74), "Baglanma Enerjisi: -7,31 kcal/mol | ddG = +1,703 kcal/mol", fill="#333333", font=fs, anchor="mt")
ly = H + 150
dr.rectangle([420, ly, 455, ly+32], fill="#FF8C00", outline="black")
dr.text((470, ly+2), "gen_s30_18 (Docked Poz)", fill="#222222", font=fl)
dr.rectangle([1060, ly, 1095, ly+32], fill="#FF00FF", outline="black")
dr.text((1110, ly+2), "Korunmus Asp3.32 (5-HT2A: Asp155 | D2R: Asp114)", fill="#222222", font=fl)
out = "/mnt/c/Users/burah/Downloads/ek_gorsel_5_5HT2A_vs_D2R_3D.png"
cv.save(out, dpi=(300,300))
print("TAMAMLANDI ->", out)
