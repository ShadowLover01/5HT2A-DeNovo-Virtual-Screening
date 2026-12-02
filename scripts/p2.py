from PIL import Image, ImageDraw, ImageFont

L = Image.open("ek_analiz/raw_5ht2a.png").convert("RGB")
R = Image.open("ek_analiz/raw_d2r.png").convert("RGB")
W, H = L.width + R.width, L.height
cv = Image.new("RGB", (W, H + 215), "white")
cv.paste(L, (0, 120)); cv.paste(R, (L.width, 120))

dr = ImageDraw.Draw(cv)
ft = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 40)
fs = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", 30)
fl = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 27)

dr.line([(W//2, 20), (W//2, H + 105)], fill="#CCCCCC", width=3)
dr.text((W//4, 24), "5-HT2A (PDB: 6A93)", fill="#1B4F72", font=ft, anchor="mt")
dr.text((W//4, 74), "Bağlanma Enerjisi: -9,01 kcal/mol (Hedef)", fill="#333333", font=fs, anchor="mt")
dr.text((3*W//4, 24), "D2R (PDB: 6CM4)", fill="#006677", font=ft, anchor="mt")
dr.text((3*W//4, 74), "Bağlanma Enerjisi: -7,31 kcal/mol | ΔΔG = +1,703 kcal/mol", fill="#333333", font=fs, anchor="mt")

ly = H + 150
dr.rectangle([160, ly, 195, ly + 32], fill="#FF8C00", outline="black")
dr.text((210, ly + 2), "gen_s30_18 (5-HT2A Pozu)", fill="#222222", font=fl)

dr.rectangle([760, ly, 795, ly + 32], fill="#00859E", outline="black")
dr.text((810, ly + 2), "gen_s30_18 (D2R Pozu)", fill="#222222", font=fl)

dr.rectangle([1330, ly, 1365, ly + 32], fill="#FF00FF", outline="black")
dr.text((1380, ly + 2), "Korunmuş Asp3.32 (Asp155 / Asp114)", fill="#222222", font=fl)

out = "/mnt/c/Users/burah/Downloads/ek_gorsel_5_5HT2A_vs_D2R_3D.png"
cv.save(out, dpi=(300, 300))
print("TAMAMLANDI ->", out)
