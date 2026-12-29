# =====================================================================
#  PKLR (2VGB) - figures 2 and 3 only (figure 1 is already fine)
#
#  Run from the folder holding 2vgb_fixed.pdb:
#      pymol -cq ../scripts/pymol_figures_2_3.pml
# =====================================================================

reinitialize
bg_color white
set ray_opaque_background, 1
set antialias, 2
set cartoon_fancy_helices, 1
set dash_width, 3.0
set dash_gap, 0.3
set label_color, black
set label_outline_color, white
set label_size, 22
set label_position, (0, 0, 10)
set stick_radius, 0.22
set surface_quality, 1

load 2vgb_fixed.pdb, pklr
remove solvent
remove hydrogens

select ifaceA, byres (chain A within 5.0 of chain C)
select hotspotsA, chain A and resi 385+350+70+78+351+359+337+390+424+223+60+354+372
# the six strongest, the only ones that get a label so the view stays readable
select topA, chain A and resi 385+350+70+78+351+359

# =====================================================================
#  FIGURE 2 - interface footprint on chain A
#  Chain A as a molecular surface seen face-on down the interface
#  normal, with the alanine-scan hotspots painted on it.
# =====================================================================
hide everything
show surface, chain A
color grey80, chain A
color tv_orange, hotspotsA
color skyblue, ifaceA and not hotspotsA
set transparency, 0.0

label topA and name CB, "%s%s" % (resn, resi)

orient ifaceA
zoom ifaceA, 3
png ../figures/fig2_interface_hotspots.png, width=2000, height=1600, dpi=300, ray=1

# a second viewpoint, rotated, in case the first one lands edge-on
turn y, 90
png ../figures/fig2b_interface_hotspots.png, width=2000, height=1600, dpi=300, ray=1

# =====================================================================
#  FIGURE 3 - specific inter-chain contacts (Table 9)
# =====================================================================
hide everything
hide labels
hide surface
show cartoon, chain A or chain C
color grey70, chain A
color palecyan, chain C
set cartoon_transparency, 0.65, chain A or chain C

select polarA, chain A and resi 348+385+321+372+389+359
select polarC, chain C and resi 427+221+77+385+338+390+74

show sticks, (polarA or polarC) and sidechain
# Gly338 and the Arg385 backbone N are contacted through the main chain
show sticks, chain C and resi 338+385 and name N+CA+C+O
color orange, polarA and elem C
color skyblue, polarC and elem C
util.cnc("(polarA or polarC) and sidechain")

distance sb1, chain A and resi 348 and name NZ,  chain C and resi 427 and name OE1
distance sb2, chain A and resi 385 and name NH2, chain C and resi 221 and name OD1
distance sb3, chain A and resi 321 and name NZ,  chain C and resi 77  and name OD1
color red, sb1
color red, sb2
color red, sb3

distance hb1, chain A and resi 372 and name OE1, chain C and resi 385 and name N
distance hb2, chain A and resi 385 and name NH2, chain C and resi 338 and name O
distance hb3, chain A and resi 389 and name OG,  chain C and resi 390 and name OD1
distance hb4, chain A and resi 359 and name NH1, chain C and resi 74  and name O
color marine, hb1
color marine, hb2
color marine, hb3
color marine, hb4

set label_size, 18
label (polarA or polarC) and name CB, "%s%s" % (resn, resi)

orient polarA or polarC
zoom polarA or polarC, 2
png ../figures/fig3_specific_contacts.png, width=2000, height=1600, dpi=300, ray=1

print "---- done: fig2, fig2b and fig3 written to ../figures/ ----"
