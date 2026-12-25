"""Published numbers, used only to check our own results against.

Line strengths are corrected for dust and relative to H beta = 100.
"""

# --- Orion: Esteban et al. (2004, MNRAS 355, 229), Table 2 --------------------------------------
#: Echelle spectrum (VLT/UVES) of a 3" x 8.5" slit, long side east-west, 25" south and 10" west
#: of theta1 Ori C. {our line: (observed, dust-corrected, error in per cent)}
ESTEBAN = {
    "[O II] 3727": (59.488, 82.674, 4), "H12": (2.377, 3.280, 4), "[S II] 4069": (1.112, 1.392, 3),
    "[S II] 4076": (0.372, 0.464, 3), "Hd": (20.231, 25.090, 2), "Hg": (38.720, 44.932, 2),
    "[O III] 4363": (1.129, 1.301, 2), "He I 4388": (0.473, 0.542, 2),
    "He I 4471": (4.042, 4.523, 1),
    "O II V1": (0.460, 0.488, 4), "N II 4630": (0.044, 0.048, 10),
    "[Fe III] 4658": (0.517, 0.549, 2), "[Fe III] 4702": (0.165, 0.172, 4),
    "[Ar IV] 4711": (0.096, 0.100, 6), "He I 4713": (0.657, 0.685, 1),
    "[Fe III] 4734": (0.066, 0.069, 8), "[Ar IV] 4740": (0.116, 0.121, 5),
    "[Fe III] 4755": (0.100, 0.103, 6), "[Fe III] 4881": (0.255, 0.254, 3),
    "He I 4922": (1.240, 1.222, 1), "[O III] 4959": (131.389, 128.202, 0.7),
    "[O III] 5007": (398.147, 383.804, 0.7), "[N I] 5199": (0.223, 0.204, 5),
    "[Fe III] 5270": (0.305, 0.274, 2), "[Cl III] 5518": (0.454, 0.383, 3),
    "[Cl III] 5538": (0.704, 0.590, 2), "N II 5680": (0.053, 0.043, 11),
    "Si III 5740": (0.047, 0.037, 12), "[N II] 5755": (0.858, 0.680, 3),
    "He I 5876": (18.764, 14.418, 3), "[O I] 6300": (1.049, 0.707, 5),
    "[S III] 6312": (2.762, 1.853, 4), "Si II 6347": (0.266, 0.176, 5),
    "[O I] 6364": (0.368, 0.242, 5), "Si II 6371": (0.149, 0.098, 7),
    "[N II] 6548": (19.665, 12.201, 5), "Ha": (465.402, 287.378, 5),
    "C II 6578": (0.473, 0.291, 6), "[N II] 6584": (61.589, 37.769, 5),
    "He I 6678": (6.475, 3.848, 6), "[S II] 6716": (3.303, 1.938, 6),
    "[S II] 6731": (6.023, 3.518, 6), "He I 7065": (14.162, 7.398, 7),
    "[Ar III] 7136": (31.779, 16.197, 7), "C II 7231": (0.148, 0.073, 9),
    "C II 7236": (0.494, 0.243, 8), "He I 7281": (1.231, 0.597, 8),
    "[O II] 7319": (11.363, 5.432, 8), "[O II] 7330": (8.721, 4.154, 8),
    "[Ar III] 7751": (8.949, 3.682, 10), "O I 8446": (2.626, 0.882, 12),
    "P12": (3.175, 0.985, 13), "P11": (4.133, 1.245, 13), "P10": (3.320, 0.963, 14),
    "[S III] 9069": (105.114, 30.218, 14), "P9": (7.093, 1.989, 14),
}
ESTEBAN_OFFSET = (-10.0, -25.0)          #: arcsec east, north of theta1 Ori C
ESTEBAN_SIZE = (8.5, 3.0)                #: arcsec east-west, north-south
#: Their temperatures (K) and densities (cm-3): (value, +error, -error).
ESTEBAN_GAS = {
    "T[N II]": (10150, 350, 350), "T[S III]": (10400, 800, 1200), "T[O III]": (8300, 40, 40),
    "T[Ar III]": (8300, 400, 400), "T(Balmer)": (7900, 600, 600), "n[S II]": (6500, 2000, 1200),
    "n[Cl III]": (9400, 1200, 700), "n[Fe III]": (9800, 300, 300), "t2": (0.022, 0.002, 0.002),
    "O++ lines excited by collisions": (8.43, 0.01, 0.01),
    "O++ recombination lines": (8.57, 0.01, 0.01)}

# --- Orion: four slits of Hubble's STIS (Rubin et al. 2003, MNRAS 340, 362) ----------------------
#: Zero point of each slit (J2000 degrees) and its position angle; offsets grow to the north-west.
RUBIN_SLITS = {
    1: (15 * (5 + 35 / 60 + 15.94 / 3600), -(5 + 23 / 60 + 50.04 / 3600), 114.555),
    2: (15 * (5 + 35 / 60 + 16.96 / 3600), -(5 + 23 / 60 + 57.73 / 3600), 114.555),
    4: (15 * (5 + 35 / 60 + 21.34 / 3600), -(5 + 24 / 60 + 48.21 / 3600), 139.068),
    5: (15 * (5 + 35 / 60 + 19.74 / 3600), -(5 + 25 / 60 + 8.14 / 3600), 139.068)}
RUBIN_DENSITY = {1: 5000.0, 2: 5000.0, 4: 2000.0, 5: 2000.0}   #: cm-3, assumed for N+ in their plots
#: Their Table 1 for the visits they plot: mean temperature (K) and t2 over the sky, noise included.
RUBIN_TABLE = {
    (1, "O++"): (8258, 0.00925), (2, "O++"): (8358, 0.00682),
    (4, "O++"): (7790, 0.0157), (5, "O++"): (7678, 0.0176),
    (1, "N+"): (10226, 0.00695), (2, "N+"): (9938, 0.0130),
    (4, "N+"): (9133, 0.00952), (5, "N+"): (9427, 0.0175)}
#: Their appendix: noise of one temperature (K), estimated from the spectra in two ways (methods 1 and
#: 2) and, where they came three times, from the typical scatter between visits (method 3b). They
#: conclude that t2 is mostly real, except for O++ in slits 4 and 5.
RUBIN_NOISE = {
    (1, "O++"): (297, 234, 388), (2, "O++"): (424, 546, 513), (4, "O++"): (576, 985), (5, "O++"): (764, 810),
    (1, "N+"): (209, 258, 388), (2, "N+"): (471, 432, 729), (4, "N+"): (499, 410), (5, "N+"): (520, 458)}
RUBIN_OVERLAP = 0.6                     #: share of the sky that a piece has in common on two visits
#: O'Dell, Peimbert & Peimbert (2003, AJ 125, 2590), Hubble images with 0.1" pixels: t2 of the O++
#: temperature over the sky as measured, and less the noise they expected.
ODELL_ORION = {"t2_A O++ measured": 0.0096, "t2_A O++": 0.0079}

# --- Orion: Weilbacher et al. (2015, A&A 582, A114), from the same cube --------------------------
WEILBACHER = {
    "T[N II]": (8500, 13000), "T[S III]": (7800, 9200), "n[S II]": (500, 10000),
    "n[Cl III]": (4000, 25000), "c(Hb) max": 1.35}

#: Mesa-Delgado et al. (2012, MNRAS 426, 614), fibre spectra of proplyds, electrons per cm3.
MESA_DELGADO = {"density of proplyd 177-341": 3.8e5, "density of the nebula around it": 3800}
#: Densities (cm-3) at the bright edges of three discs, from fibre spectra (review of Mesa-Delgado
#: 2014, arXiv:1310.5631). With them, [O III] gives the discs 8,000-9,000 K.
DISC_DENSITY = {"167-317": 2e6, "177-341W": 4e5, "182-413": 1e5}
#: Radii (arcsec, in H alpha) of the fronts where the discs' gas is ionized: Aru et al. (2024,
#: arXiv:2403.12604), clear cases lit by theta1 Ori C; and the ionizing photons per second they use.
FRONTS = {"168-326": 0.10, "170-249": 0.23, "170-337": 0.17, "173-236": 0.23, "177-341W": 0.20}
PHOTONS = 1.6e49
#: Peak densities (cm-3) at the fronts, from their H alpha in Hubble images: Henney & O'Dell (1999,
#: AJ 118, 2350), who also quote Henney & Arthur (1998) for 159-350.
PEAK_DENSITY = {"170-337": 1.31e6, "177-341W": 6.36e5, "182-413": 1.53e5, "159-350": 6.5e5}
#: Temperatures (K) at the fronts of 17 discs from hydrogen's radio lines, which high density does
#: not fool, and densities (cm-3) from their radio glow: Boyden et al. (2025, arXiv:2503.02979). All
#: the gas is taken to sit in a thin shell; "5-10 times lower" if the layer is thicker, they warn.
RADIO_DISCS = (6000, 11000)
RADIO_DENSITY = {
    "167-317": 1.262e7, "168-326": 1.633e7, "163-317": 1.360e7, "158-323": 1.187e7,
    "161-324": 1.319e7, "168-328": 1.275e7, "177-341W": 2.69e6, "158-327": 2.45e6,
    "159-338": 4.34e6, "180-331": 2.34e6, "170-337": 4.18e6, "166-316": 1.026e7,
    "159-350": 2.44e6, "176-325": 6.36e6}
#: Ricci et al. (2008, AJ 136, 2136), the Hubble atlas of discs in Orion: every one with ionized gas
#: ("type i") within 2' of theta1 Ori C, nearest first: name, arcsec east and north. The names are
#: coordinates: 177-341 lies at right ascension 5h 35m 17.7s, declination -5d 23' 41".
IONIZED_DISCS = {k: (float(e), float(n)) for k, e, n in (row.split() for row in """
168-326 5.5 -3.0; 161-324 -6.2 -1.5; 168-328 4.6 -5.2; 163-317 -2.9 6.4; 166-316 2.2 6.7;
167-317 4.1 6.4; 161-328 -5.9 -4.9; 158-323 -9.5 0.3; 158-326 -9.8 -2.6; 161-314 -5.4 8.8;
158-327 -10.1 -3.6; 157-323 -11.1 0.3; 170-337 7.6 -14.3; 176-325 16.2 -2.1; 169-338 6.2
-15.2; 154-324 -16.6 -1.2; 159-338 -8.4 -15.1; 171-340 8.6 -16.9; 152-319 -18.9 4.1; 155-338
-14.2 -14.6; 173-341 12.8 -18.5; 174-305 13.5 18.0; 170-301 7.3 22.0; 149-329 -23.1 -6.2;
180-331 23.4 -7.9; 177-341W 17.9 -18.1; 147-323 -26.0 -0.1; 177-341E 18.9 -18.2; 159-350
-7.5 -27.4; 148-305 -24.8 18.1; 160-353 -6.8 -30.1; 178-258 20.6 24.7; 166-250 1.9 32.5;
163-249 -2.0 33.9; 187-314 33.1 8.9; 175-251 15.0 31.6; 170-249 7.4 34.4; 176-252 17.6 31.2;
175-355 16.1 -32.2; 189-329 35.9 -6.0; 179-354 22.3 -30.6; 139-320 -38.0 2.7; 142-301 -34.6
22.0; 166-406 1.6 -43.1; 181-247 24.1 35.8; 154-240 -16.2 43.0; 191-350 38.8 -26.6; 165-235
0.2 47.7; 168-235 5.2 48.2; 173-236 13.1 47.1; 190-251 38.3 32.2; 174-414 13.7 -51.0;
159-418 -8.4 -55.0; 133-353 -47.2 -30.2; 150-231 -21.6 51.8; 182-413 26.2 -50.6; 154-225
-16.3 57.5; 205-330 59.5 -7.1; 163-222 -2.4 61.4; 131-247 -50.1 35.8; 183-419 27.6 -56.0;
143-425 -32.8 -61.7; 184-427 28.2 -64.0; 119-340 -68.2 -16.8; 171-434 9.7 -71.5; 163-210
-2.9 72.4; 212-260 71.3 23.4; 215-317 75.1 6.2; 213-346 72.2 -23.2; 117-352 -70.7 -28.8;
135-220 -44.1 63.4; 202-228 55.0 54.6; 198-222 50.1 61.3; 197-427 47.6 -63.8; 212-400 70.6
-37.3; 183-439 27.1 -76.0; 178-441 20.1 -78.2; 218-339 79.2 -16.4; 218-306 80.3 16.4;
109-327 -82.3 -3.6; 177-444 18.9 -80.9; 205-421 60.7 -58.1; 138-207 -40.1 75.5; 146-201
-27.7 81.9; 210-225 68.2 57.7; 109-246 -83.1 36.5; 117-421 -71.9 -58.6; 177-454 18.3 -91.2;
102-322 -93.5 1.3; 121-434 -64.9 -70.9; 150-147 -21.9 95.5; 198-448 50.3 -85.1; 099-339
-98.2 -15.6; 223-414 87.3 -51.4; 106-417 -88.5 -53.8; 206-446 62.1 -83.6; 164-511 -1.7
-106.7; 102-233 -94.6 50.1; 221-433 83.9 -70.1; 238-334 109.6 -11.4; 162-133 -4.1 110.5;
209-151 67.7 90.6; 240-314 112.8 9.0; 203-504 56.7 -101.2""".split(";"))}

# --- NGC 7009: Fang & Liu (2011, MNRAS 415, 181), Table 7 ---------------------------------------
#: Long slit, 2" wide, along the long axis (position angle 79 degrees), 2-3" south of the star.
FANG_LIU = {
    "O II 4609": 0.1694, "N II 4630": 0.0666, "N III 4634": 1.1334, "N III 4641": 2.4882,
    "O II V1": 2.0558, "C III 4650": 0.3026, "[Fe III] 4658": 0.1460, "He II 4686": 15.4396,
    "[Ar IV] 4711": 3.5587, "He I 4713": 0.5878, "[Ar IV] 4740": 4.0186, "He I 4922": 1.1689,
    "[O III] 4959": 387.9524, "[O III] 5007": 1159.232, "[Ar III] 5192": 0.1009,
    "He II 5411": 1.1565, "[Cl III] 5518": 0.4539, "[Cl III] 5538": 0.5467,
    "N II 5667": 0.0652, "N II 5676": 0.0355, "N II 5680": 0.1355, "N II 5686": 0.0243,
    "N II 5711": 0.0196, "[N II] 5755": 0.3953, "He I 5876": 14.4191, "[O I] 6300": 0.5593,
    "[S III] 6312": 1.4792, "[O I] 6364": 0.1932, "[N II] 6548": 5.6254,
    "[N II] 6584": 15.6386, "He I 6678": 3.6768, "He II 6683": 0.1984, "[S II] 6716": 1.3771,
    "[S II] 6731": 2.2837, "He I 7065": 4.3592, "[Ar III] 7136": 14.9619, "He I 7281": 0.5052,
    "[O II] 7319": 1.1911, "[O II] 7330": 1.1099, "[Ar III] 7751": 3.3633, "P12": 0.7126,
    "P11": 1.1620, "P10": 1.4473, "[S III] 9069": 23.1453, "P9": 2.5173}
FANG_LIU_4363 = 7.3361                   #: [O III] 4363, outside MUSE's range
FANG_LIU_GAS = {
    "T[O III]": 10940, "T[S III]": 11500, "T[N II] as measured": 12100,
    "T[N II] corrected": 10780, "T(He I) 7281/6678": 5100, "T(Paschen jump)": 6750,
    "T(Balmer jump)": 6420, "n[S II]": 4100, "n[Cl III]": 3600, "n[Ar IV]": 4890}

# --- NGC 7009: Walsh et al. (2018, A&A 620, A169) and Tsamis et al. (2008, MNRAS 386, 22) -------
WALSH = {
    "T[S III]": (8900, 10300), "T(He I)": (5400, 6200), "T(Paschen jump)": (6610, 1010),
    "n[Cl III]": 3490, "T0": 7900, "t2": 0.075}
#: Integral-field spectra of an 11.5" x 7.2" field in the north of the bright shell.
TSAMIS = {
    "T[O III]": (10340, 380), "n[Ar IV]": (4780, 490), "O++ collisions": 3.54e-4,
    "O++ recombination 4649": 1.78e-3, "ADF 4649": 5.14, "ADF 4089": 9.10, "t2_A": 0.00075}

#: Richer et al. (2013, ApJ 773, 133), one echelle slit: T[N II] beyond 20,000 K near the star as
#: measured, about 10,000 K without the light of recombination, like T[O III] and T[Ne III].
RICHER = {"T[N II] as measured": 20000, "T[N II] corrected": 10000, "T[Ne III]": (10750, 10840)}
#: Rubin et al. (2002, MNRAS 334, 777), Hubble images and spectra of [O III] 4363/5007.
RUBIN = {"T[O III] map": (9000, 11000), "T[O III] mean": 10139, "t2_A": 0.0035}

# --- The Ring -----------------------------------------------------------------------------------
#: WEAVE spectra (Wesson et al. 2026, arXiv:2601.10635), 18" x 6.4" on the star, long side at
#: position angle 72 degrees: (value, error).
WEAVE = {
    "T[N II]": (10100, 100), "T[O III]": (11300, 100), "T[S III]": (8500, 260),
    "T[Ar III]": (9100, 610), "n[S II]": (380, 30), "n[O II]": (480, 180), "n[Ar IV]": (480, 100)}
#: O'Dell et al. (2013, AJ 145, 93): fit of T[O III] against distance from the star, and the
#: spread of temperature over the sky they derive at the smallest scale.
ODELL = {"T_in": 11350.0, "T_out": 9560.0, "R0": 17.6, "dR": 4.4, "t2_A O++": 0.009,
         "t2_A O++ extrapolated": 0.013, "t2_A N+ extrapolated": 0.008}
WESSON_GLOBULES = 17500                  #: Wesson et al. (2024): peaks found in the H2 image


#: The same paper, Fig. 9a: spread of the O++ temperature over the sky (t^2, in thousandths) after
#: subtraction of the noise they expected, for patches of 2, 4, 8 ... 64 pixels: (arcsec, t^2). Read
#: off the plot, good to about 5%.
ODELL_FINE = ((0.08, 5.5), (0.16, 3.1), (0.32, 1.72), (0.63, 1.17), (1.27, 0.97), (2.53, 0.87))
