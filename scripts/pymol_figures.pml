# =====================================================================
#  PKLR (2VGB) - structural figures of the primary A-C interface
#
#  Reproduces Figures 9, 10 and 11 of the report.
#
#  Structure: 2vgb_fixed.pdb, the same coordinate set used for the
#  custom energy evaluation and for the contact distances of Table 9,
#  so every distance shown here matches the text.
#
#  Run from the folder holding 2vgb_fixed.pdb, with the open-source
#  PyMOL 3.1.0 environment active:
#      pymol -cq ../scripts/pymol_figures.pml
#  Writes three PNG files into ../figures/
# =====================================================================

reinitialize
bg_color white
set ray_opaque_background, 1
set antialias, 2
set cartoon_fancy_helices, 1
set label_color, black
set label_outline_color, white
set dash_width, 3.0
set dash_gap, 0.3

load 2vgb_fixed.pdb, pklr
remove solvent
remove hydrogens

# 5.0 A heavy-atom interface, the same criterion used in Section 2.2
select ifaceA, byres (chain A within 5.0 of chain C)
select ifaceC, byres (chain C within 5.0 of chain A)

# chain-A hotspots from the FoldX alanine scan (ddG_int >= 1.0 kcal/mol)
select hotspotsA, chain A and resi 385+350+70+78+351+359+337+390+424+223+60+354+372
# the six strongest, the only ones labelled in Figure 10
select topA, chain A and resi 385+350+70+78+351+359

# =====================================================================
#  FIGURE 9 - whole tetramer, A-C interface highlighted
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
#  FIGURE 10 - the 13 alanine-scanning hotspots on chain A
# =====================================================================
hide everything
set cartoon_transparency, 0.0
set label_size, 20
set label_position, (0, 0, 8)
set stick_radius, 0.20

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

# =====================================================================
#  FIGURE 11 - specific inter-chain contacts (Table 9)
# =====================================================================
hide everything
hide labels
show cartoon, chain A or chain C
color grey70, chain A
color palecyan, chain C
set cartoon_transparency, 0.65, chain A or chain C

select polarA, chain A and resi 348+385+321+372+389+359
select polarC, chain C and resi 427+221+77+385+338+390+74

show sticks, (polarA or polarC) and sidechain
# Gly338 and the Arg385 amide accept two of the hydrogen bonds through
# the main chain, so their backbone has to be drawn as well
show sticks, chain C and resi 338+385 and name N+CA+C+O
color orange, polarA and elem C
color skyblue, polarC and elem C
util.cnc("(polarA or polarC) and sidechain")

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

set label_size, 18
label (polarA or polarC) and name CB, "%s%s" % (resn, resi)

orient polarA or polarC
zoom polarA or polarC, 2
png ../figures/fig3_specific_contacts.png, width=2000, height=1600, dpi=300, ray=1

print "---- done: the three report figures written to ../figures/ ----"
