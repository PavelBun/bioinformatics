load ../alignment/aligned_structures.pdb, aligned
bg_color white
hide everything
show cartoon, all
color tv_orange, chain A
color marine, chain B
set cartoon_fancy_helices, 1
orient
zoom all, 2
save alignment.pse
png ../screenshots/pymol_alignment.png, width=1600, height=1200, dpi=300, ray=0
