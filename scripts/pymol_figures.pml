# =====================================================================
#  PKLR (2VGB) - structural figures of the primary A-C interface
#
#  Uses 2vgb_fixed.pdb, the same structure the custom energy method and
#  the contact distances of Table 9 are measured on, so the distances
#  shown here match the text.
#
#  Run from the folder holding 2vgb_fixed.pdb:
#      conda run -n pymolos pymol -cq pymol_figures.pml
#  Writes three PNG files into ../figures/
# =====================================================================

reinitialize
bg_color white
set ray_opaque_background, 1
set antialias, 2
set cartoon_fancy_helices, 1
set dash_width, 3.0
set dash_gap, 0.3
set label_size, 19
set label_color, black
set label_bg_color, white
set label_bg_transparency, 0.25
set label_position, (0, 0, 6)
set stick_radius, 0.18

load 2vgb_fixed.pdb, pklr
remove solvent
remove hydrogens

# 5.0 A heavy-atom interface, the same criterion used in the report
select ifaceA, byres (chain A within 5.0 of chain C)
select ifaceC, byres (chain C within 5.0 of chain A)

# chain-A hotspots from the FoldX alanine scan (ddG_int >= 1.0 kcal/mol)
select hotspotsA, chain A and resi 385+350+70+78+351+359+337+390+424+223+60+354+372

# =====================================================================
#  FIGURE 1 - whole tetramer, A-C interface highlighted
# =====================================================================
hide everything
show cartoon, polymer
color grey80, chain A
color palecyan, chain B
color wheat, chain C
color lightpink, chain D
color marine, ifaceA
color firebrick, ifaceC
set cartoon_transparency, 0.6, chain B or chain D

orient polymer
turn x, -20
png ../figures/fig1_tetramer_AC.png, width=2000, height=1600, dpi=300, ray=1

# =====================================================================
#  FIGURE 2 - the 13 hotspots on chain A, facing chain C
#  Chain C is drawn as a transparent surface so the pocket they pack
#  into is visible without the clutter of unlabelled partner sticks.
# =====================================================================
hide everything
set cartoon_transparency, 0.0
show cartoon, chain A
color grey70, chain A
show surface, chain C and ifaceC
color palecyan, chain C
set transparency, 0.55

show sticks, hotspotsA and sidechain
color orange, hotspotsA and elem C
util.cnc("hotspotsA and sidechain")

label hotspotsA and name CB, "%s%s" % (resn, resi)

orient hotspotsA
zoom hotspotsA, 5
png ../figures/fig2_interface_hotspots.png, width=2000, height=1600, dpi=300, ray=1

# =====================================================================
#  FIGURE 3 - specific inter-chain contacts (Table 9)
# =====================================================================
hide everything
hide labels
hide surface
show cartoon, chain A or chain C
color grey80, chain A
color palecyan, chain C
set cartoon_transparency, 0.85, chain A or chain C

select polarA, chain A and resi 348+385+321+372+389+359
select polarC, chain C and resi 427+221+77+385+338+390+74
select apolarA, chain A and resi 350+70+78+351
select apolarC, chain C and resi 392+362+78+431

show sticks, (polarA or polarC or apolarA or apolarC) and sidechain
color orange, (polarA or apolarA) and elem C
color skyblue, (polarC or apolarC) and elem C
util.cnc("(polarA or polarC or apolarA or apolarC) and sidechain")

# --- salt bridges, red ---
distance sb1, chain A and resi 348 and name NZ,  chain C and resi 427 and name OE1
distance sb2, chain A and resi 385 and name NH2, chain C and resi 221 and name OD1
distance sb3, chain A and resi 321 and name NZ,  chain C and resi 77  and name OD1
color red, sb1
color red, sb2
color red, sb3

# --- hydrogen bonds, blue ---
distance hb1, chain A and resi 372 and name OE1, chain C and resi 385 and name N
distance hb2, chain A and resi 385 and name NH2, chain C and resi 338 and name O
distance hb3, chain A and resi 389 and name OG,  chain C and resi 390 and name OD1
distance hb4, chain A and resi 359 and name NH1, chain C and resi 74  and name O
color marine, hb1
color marine, hb2
color marine, hb3
color marine, hb4

# label only the residues taking part in a dashed contact
set label_size, 17
label (polarA or polarC) and name CB, "%s%s" % (resn, resi)

orient polarA or polarC
zoom polarA or polarC, 2
png ../figures/fig3_specific_contacts.png, width=2000, height=1600, dpi=300, ray=1

print "---- done: three PNG files written to ../figures/ ----"
