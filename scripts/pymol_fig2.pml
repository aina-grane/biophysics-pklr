# =====================================================================
#  PKLR (2VGB) - figure 2: hotspots at the A-C interface
#
#  Same layout as the first version (cartoon + hotspot side chains),
#  with only two changes: the unlabelled partner side chains of chain C
#  are gone, and only the six strongest hotspots carry a label.
#
#  Run from the folder holding 2vgb_fixed.pdb:
#      pymol -cq ../scripts/pymol_fig2.pml
# =====================================================================

reinitialize
bg_color white
set ray_opaque_background, 1
set antialias, 2
set cartoon_fancy_helices, 1
set label_size, 20
set label_color, black
set label_outline_color, white
set label_position, (0, 0, 8)
set stick_radius, 0.20

load 2vgb_fixed.pdb, pklr
remove solvent
remove hydrogens

select hotspotsA, chain A and resi 385+350+70+78+351+359+337+390+424+223+60+354+372
select topA, chain A and resi 385+350+70+78+351+359

hide everything
show cartoon, chain A or chain C
color grey70, chain A
color palecyan, chain C
set cartoon_transparency, 0.5, chain A or chain C

show sticks, hotspotsA and sidechain
color orange, hotspotsA and elem C
util.cnc("hotspotsA and sidechain")

label topA and name CA, "%s%s" % (resn, resi)

orient hotspotsA
zoom hotspotsA, 4
png ../figures/fig2_interface_hotspots.png, width=2000, height=1600, dpi=300, ray=1

print "---- done: fig2 written to ../figures/ ----"
