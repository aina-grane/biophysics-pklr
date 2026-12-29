# =====================================================================
#  PKLR (2VGB) - structural figures of the primary A-C interface
#  Run from the folder holding 2vgb_fixed_Repair.pdb:
#      pymol -cq pymol_figures.pml
#  Writes three PNG files into ../figures/
# =====================================================================

# ---------- global look ----------
reinitialize
bg_color white
set ray_opaque_background, 1
set antialias, 2
set cartoon_fancy_helices, 1
set cartoon_transparency, 0.0
set label_size, 16
set label_color, black
set label_outline_color, white
set dash_width, 2.5
set dash_gap, 0.35
set sphere_scale, 0.25

load 2vgb_fixed_Repair.pdb, pklr
remove solvent
remove hydrogens

# interface defined with the same 5.0 A heavy-atom criterion as the report
select ifaceA, byres (chain A within 5.0 of chain C)
select ifaceC, byres (chain C within 5.0 of chain A)

# chain-A hotspots from the FoldX alanine scan (ddG_int >= 1.0 kcal/mol)
select hotspotsA, chain A and resi 385+350+70+78+351+359+337+390+424+223+60+354+372
# the four CNSHA2 clinical variant positions on this interface
select variantsA, chain A and resi 385+359+337+390

# =====================================================================
#  FIGURE 1 - the whole tetramer, A-C interface highlighted
# =====================================================================
hide everything
show cartoon, polymer
color grey80, chain A
color palecyan, chain B
color wheat, chain C
color lightpink, chain D
color marine, ifaceA
color firebrick, ifaceC
set cartoon_transparency, 0.55, chain B or chain D

orient polymer
turn x, -20
png ../figures/fig1_tetramer_AC.png, width=2000, height=1600, dpi=300, ray=1

# =====================================================================
#  FIGURE 2 - A-C interface close-up with the 13 hotspots
# =====================================================================
hide everything
set cartoon_transparency, 0.0
show cartoon, chain A or chain C
color grey70, chain A
color palecyan, chain C
set cartoon_transparency, 0.65, chain A or chain C

show sticks, hotspotsA and sidechain
color orange, hotspotsA and elem C
show sticks, ifaceC and sidechain and byres (ifaceC within 4.5 of hotspotsA)
color skyblue, ifaceC and elem C
util.cnc("hotspotsA and sidechain")

label hotspotsA and name CA, "%s%s" % (resn, resi)

orient hotspotsA
zoom hotspotsA, 4
png ../figures/fig2_interface_hotspots.png, width=2000, height=1600, dpi=300, ray=1

# =====================================================================
#  FIGURE 3 - specific inter-chain contacts with distances
# =====================================================================
hide everything
hide labels
show cartoon, chain A or chain C
color grey80, chain A
color palecyan, chain C
set cartoon_transparency, 0.8, chain A or chain C

select contactA, chain A and resi 348+385+321+372+389+359+350+70
select contactC, chain C and resi 427+221+77+385+338+390+74+362+392
show sticks, (contactA or contactC) and sidechain
color orange, contactA and elem C
color skyblue, contactC and elem C
util.cnc("(contactA or contactC) and sidechain")

# --- salt bridges ---
distance sb_K348_E427, chain A and resi 348 and name NZ, chain C and resi 427 and name OE1
distance sb_R385_D221, chain A and resi 385 and name NH2, chain C and resi 221 and name OD1
distance sb_K321_D77,  chain A and resi 321 and name NZ, chain C and resi 77  and name OD1
color red, sb_K348_E427
color red, sb_R385_D221
color red, sb_K321_D77

# --- hydrogen bonds ---
distance hb_Q372_R385, chain A and resi 372 and name OE1, chain C and resi 385 and name N
distance hb_R385_G338, chain A and resi 385 and name NH2, chain C and resi 338 and name O
distance hb_S389_D390, chain A and resi 389 and name OG,  chain C and resi 390 and name OD1
distance hb_R359_C74,  chain A and resi 359 and name NH1, chain C and resi 74  and name O
color marine, hb_Q372_R385
color marine, hb_R385_G338
color marine, hb_S389_D390
color marine, hb_R359_C74

# --- hydrophobic packing ---
distance hp_F350_A392, chain A and resi 350 and name CZ, chain C and resi 392 and name CB
distance hp_L70_L362,  chain A and resi 70  and name CD1, chain C and resi 362 and name CD1
color grey30, hp_F350_A392
color grey30, hp_L70_L362

set label_size, 14
label (contactA or contactC) and name CA, "%s%s" % (resn, resi)

orient contactA or contactC
zoom contactA or contactC, 3
png ../figures/fig3_specific_contacts.png, width=2000, height=1600, dpi=300, ray=1

print "---- done: three PNG files written to ../figures/ ----"
