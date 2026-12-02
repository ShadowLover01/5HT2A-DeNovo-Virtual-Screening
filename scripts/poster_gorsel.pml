load pdb/6A93_protein.pdb, 5HT2A
load pdb/6A93_ligand.pdb, Risperidon
load docking/aday_cikti/gen_s30_18_5HT2A_skor_out.pdbqt, gen_s30_18
hide everything
show cartoon, 5HT2A
color gray80, 5HT2A
show sticks, Risperidon or (gen_s30_18 and state 1)
color cyan, Risperidon
color orange, gen_s30_18
select asp155, 5HT2A and resi 155
show sticks, asp155
color magenta, asp155
zoom asp155, 10
bg_color white
