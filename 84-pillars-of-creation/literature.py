"""Published results this project compares against, each with its source.

Nothing here feeds a measurement, except the distance (config.py) and the extinction curve's R_V (dust.py): these
numbers grade ours. Values were read from the papers and press pages themselves unless a line says otherwise.
"""

from __future__ import annotations

# --------------------------------------------------------------------------
# Distance and age
# --------------------------------------------------------------------------

#: NGC 6611, the cluster that lights the pillars. Stoop et al. (2023, A&A 670, A108, arXiv:2207.08452): Gaia EDR3,
#: two generations of stars, 1.3 +- 0.2 and 7.5 +- 0.4 million years old.
STOOP2023 = dict(distance_pc=1706.0, err=7.0, ages_myr=((1.3, 0.2), (7.5, 0.4)))
#: Kuhn et al. (2019, ApJ 870, 32): Gaia DR2, with the systematic error of the parallax zero point.
KUHN2019 = dict(distance_kpc=1.74, err=0.13)
#: The press releases of 1995-2022 use 6,500 light-years.
PRESS_DISTANCE_PC = 2000.0
#: "Formation process of young stellar population in Messier 16 from a kinematic perspective" (2025, arXiv:2508.08666):
#: mean proper motion of NGC 6611 from Gaia DR3, mas/yr.
M16_KINEMATICS_2025 = dict(pmra=0.200, pmdec=-1.618)

# --------------------------------------------------------------------------
# The jet
# --------------------------------------------------------------------------

#: NASA/STScI, 5 January 2015, "Hubble Goes High-Definition to Revisit Iconic 'Pillars of Creation'": "Over the intervening 19 years, this jet has stretched farther into
#: space, across an additional 60 billion miles, at an estimated speed of about 450,000 miles per hour."
MILE_KM = 1.609344
NASA2015_JET = dict(miles=60e9, mph=450e3, kms=450e3 * MILE_KM / 3600)
#: McCaughrean & Andersen (2002, A&A 389, 513, arXiv:astro-ph/0202025): the globule E23 against the darkest part of
#: pillar 1 shows "a linear jet-like feature extending to the north, ending in a nebular knot, with a counter 'bowshock'
#: an equal distance to the south", and no star inside at 2 micron. 73 globules checked, 11 with a star in or near them.
#: They conclude: "This circumstantially implies the presence of a very deeply embedded protostar within E23, driving an
#: outflow." Gardner et al. (2006, Space Sci. Rev. 123, 485), the paper on Webb's science goals, shows E23 in its Figure 14
#: as "a globule with no near-IR point source, but thought to contain an embedded protostar driving a collimated jet".
MCCAUGHREAN2002 = dict(eggs=73, with_star=11)

# --------------------------------------------------------------------------
# The glowing skin
# --------------------------------------------------------------------------

#: Hester et al. (1996, AJ 111, 2349), a cut out of the tip of the middle pillar in the images of 1995: the H-alpha peak
#: lies ~100 au outside the [S II] peak; [S II] fades with a 1/e length of 1.9e16 cm, H-alpha with about twice that; [O III]
#: peaks about 2e16 cm out. They use 1" = 3e16 cm (2 kpc). In their Figure 7a the [O III] peak lies nearer: 0.4-0.5".
#: More than 70 globules (EGGs), numbered on their Figure 8.
HESTER1996 = dict(hydrogen_arcsec=0.05, sulfur_fades_arcsec=round(1.9 / 3, 2), hydrogen_fades_arcsec=round(3.8 / 3, 2), oxygen_arcsec=round(2 / 3, 2), oxygen_read_off_arcsec=(0.4, 0.5), eggs=73)

# --------------------------------------------------------------------------
# Erosion
# --------------------------------------------------------------------------

#: McLeod et al. (2015, MNRAS 450, 1057, arXiv:1504.03323), MUSE spectra of the pillars: mass loss 70 Msun/Myr, total
#: mass about 200 Msun, so a lifetime of about 3 Myr, which they call "an upper limit"; extinction A_V 1.5-3.2 with
#: R_V = 3.75, most in the left pillar, least in the right one; electron density above 2000 cm^-3 at the tips.
MCLEOD2015 = dict(mass_loss_msun_myr=70.0, mass_msun=200.0, lifetime_myr=3.0, av=(1.5, 3.2), rv=3.75)

# --------------------------------------------------------------------------
# Outflows and hidden protostars
# --------------------------------------------------------------------------

#: McLeod et al. (2015), Section 4: in the tip of the middle pillar a sulfur-bright lobe comes towards us at 20 km/s (the
#: pillar itself: 7) and another recedes at 10 km/s, along position angle 107.3 deg. "We suggest that the blue- and redshifted
#: regions trace the two counterparts of a bipolar outflow", tentatively from "a deeply embedded object" and not from the
#: star ES-2. Its catalogue name is HH 1176 (Flagey et al. 2020, A&A 635, A111, arXiv:2002.05313). In the left pillar they saw
#: "a candidate outflow" at -10 and +16 km/s. Places: read off the velocity maps in their Figure and Appendix, put on our
#: grid with the stars in them, to about 1".
MCLEOD2015_FLOWS = dict(axis_pa=107.3, approaching=dict(kms=-20.0, x=2393.0, y=2263.0), receding=dict(kms=10.0, x=2577.0, y=2552.0), pillar_kms=-7.0,
                        left_pillar_kms=(-10.0, 16.0))
#: Healy, Hester & Claussen (2004, ApJ 610, 835, arXiv:astro-ph/0404369), Table 3: a water maser in the middle pillar ("M16
#: Col. 2"), found with the radio telescope VLA. It "must be excited by a previously unseen protostar", and as no near-infrared
#: source was seen there, "likely ... a Class 0 source". No maser in the left pillar, to 0.1 Jy. The last night had the
#: sharpest beam (0.08"). On 2001 May 18 their other maser in M16 with one component (Col. 4) is displaced in the same
#: direction, by 0.8": the pointing of that night was off.
HEALY2004 = dict(sharpest="2002 Mar 14", nights={
    "2000 Apr 02": ("18 18 48.8950", "-13 49 50.100"), "2000 Jun 06": ("18 18 48.8950", "-13 49 50.100"), "2001 Mar 26": ("18 18 48.8871", "-13 49 49.950"),
    "2001 May 18": ("18 18 48.9186", "-13 49 50.429"), "2002 Mar 14": ("18 18 48.8918", "-13 49 50.075")})
#: Wen et al. (2026, arXiv:2605.29904): 253 young-star candidates from the same Webb images. Their table is not on arXiv, so
#: the positions were read from the vector marks of their Figure 1, registered on our F770W mosaic to about 0.1". Neither
#: of our two hidden sources is a candidate there. The nearest candidate to the one in the middle pillar is 1.9" away. Near
#: the one at the jet's foot there is none within 6", only one of their many fitted sources without a class, 0.4" away.
WEN2026 = dict(candidates=253, nearest_to_middle_arcsec=1.9)

# --------------------------------------------------------------------------
# What the released pictures show
# --------------------------------------------------------------------------

#: Channel colours as listed on the release pages (NASA/STScI).
RELEASE_COLOURS = {
    "Hubble 1995 and 2014": {"[S II] F673N": "red", "H-alpha F656N/F657N": "green", "[O III] F502N": "blue"},
    "Webb NIRCam 2022": {"F090W": "purple", "F187N": "blue", "F200W": "cyan", "F335M": "yellow", "F444W": "orange", "F470N": "red"},
    "Webb MIRI 2022": {"F770W": "blue", "F1130W": "green", "F1500W": "red"},
}

# --------------------------------------------------------------------------
# Physics
# --------------------------------------------------------------------------

#: Storey & Hummer (1995, MNRAS 272, 41), case B, 10^4 K, 10^3 cm^-3: H-alpha / Paschen-alpha energy ratio.
HA_PAA_CASE_B = 8.45


def jet_from_press() -> dict:
    """The two numbers of the press release do not agree with each other: what each means at the two distances."""
    years = 19.42
    km = NASA2015_JET["miles"] * MILE_KM
    arcsec = km / 1.495978707e8 / PRESS_DISTANCE_PC
    return dict(arcsec=arcsec, kms_from_length=km / (years * 3.15576e7), kms_quoted=NASA2015_JET["kms"],
                arcsec_from_speed=NASA2015_JET["kms"] * years * 3.15576e7 / 1.495978707e8 / PRESS_DISTANCE_PC)


def expected_retreat_kms(half_width_arcsec: float = 10.0, distance_pc: float = 1706.0) -> float:
    """Slowest speed at which surfaces must retreat to eat a pillar from both sides within McLeod's lifetime (an upper limit)."""
    km = half_width_arcsec * distance_pc * 1.495978707e8
    return km / (MCLEOD2015["lifetime_myr"] * 1e6 * 3.15576e7)


if __name__ == "__main__":
    print(jet_from_press())
    print("expected retreat", round(expected_retreat_kms(), 4), "km/s")
