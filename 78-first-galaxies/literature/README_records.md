# Redshift records, z > 9.5 confirmations and JWST-field brown dwarfs (compiled 2026-12-10)

Files (UTF-8 CSV with header; `where_read` gives the place each number was read):
- `spectroscopic_z_gt_9p5.csv`: 78 rows, 70 objects; some objects get one row per independent redshift (break, lines, ALMA).
- `redshift_record_history.csv`: 39 rows, galaxies only, 1996-2026; date = arXiv v1 date of the claim; unconfirmed claims marked UNCONFIRMED or PHOTOMETRIC.
- `key_objects.csv`: 138 quantity rows for GS-z14-0, GS-z14-1, MoM-z14, GN-z11, GS-z13-1-LA and CEERS-93316.
- `gnz11_lines.csv`: 64 line rows (Bunker+2023 table, one row per extraction) and 10 quantity rows (z, N/O, C/O, O/H).
- `brown_dwarfs_jwst_fields.csv`: 35 rows, one per dwarf per paper, so the same dwarf can appear 2-3 times.

How the values were checked:
- Read from the arXiv TeX source, the PDF (Curtis-Lake+2023 Table 1, Jiang+2021) or the arXiv abstract.
- Journal volume and page come from the arXiv journal_ref or DOI, or from ADS bibcodes in later papers' reference lists; otherwise "journal not verified".
- DJA: 42 queries on 2026-12-10 (about 57 in total with tests and earlier HTTP 503 failures); `size=1` returns nothing, so `size=2` was used.
- Every paper position matched a DJA spectrum within 0.2", except A2744-JD1 (Roberts-Borsani+2023 measured another lensed image, 8.2" away).

Conflicts found:
- Lyman-break redshifts run high where there is DLA absorption: GS-z14-0 14.32 (break) vs 14.1796 / 14.1793 (ALMA [OIII]); GS-z13-0 13.20 vs 12.85-12.93 (later line fits); GS-z11-0 11.58 vs 11.12; CEERS2_588 DJA 11.635 vs 11.043 from lines.
- GS-z14-1: 13.90 (Carniani+24), 13.86 (Wu+25), 14.044 (RB+25), 14.0848 (Heintz+26 lines); DJA prism 14.08 but DJA gratings 13.94-13.96.
- GS-z13-1-LA: systemic 13.01 / 13.07 from Lyman-alpha (Witstok) vs Heintz+2026 z_line = 12.7959.
- GS-z10-0: Roberts-Borsani+2025 Table 1 lists 10.075; every other source gives 10.31-10.40.
- CAPERS-EGS-65480 (12.344) and EGS-43539 (10.816) from RB+2025: Donnan+2026b call both inconclusive (65480 may be a z~3.1 Balmer break); DJA gives 12.709 and 11.265 (grade 2).
- UNCOVER-37126: 10.255 / 10.39 / 10.019 / 9.85 in four papers. CEERS-80041: 10.01 (AH+23b), 10.23 (Tang), DJA 9.849. CEERS-80026: 9.77 vs 9.566 (Pollock+26).
- CAPERS: UDS-88619 11.364 vs 11.51; UDS-z11 / z10 Kokorev 11.013 / 10.562 vs Heintz 11.174 / 10.498; EGS-22637 10.70 / 10.56 / 10.75; COSMOS-109917 10.28 vs 10.38.
- JADES-GS-z11-1: the Tang+2025 position is 0.53" from the RB+2025 / Heintz+2026 / DJA position.
- Inside single papers: GHZ2 ALMA error +/-0.0035 in the table vs +/-0.0005 in the abstract (Zavala+2024); Cameron+2023 conservative N/O limit >-0.49 in the table vs >-0.55 in the text (the text includes the disfavoured Te); Bunker+2023 Lyman-alpha EW footnote letter mismatch (g vs f).
- MoM-z14: M_UV -20.23 (Naidu) vs -19.86 (Heintz); log N_HI 19.42 (Pollock) vs <21.0 (Heintz).
- Labels: Harikane+2023 writes "93116" for CEERS-93316; Heintz+2026 "GS-z10" credits Curtis-Lake+2023 but its position is not GS-z10-0's.
- Brown dwarfs: SpT-magnitude distances are about half the spectral-fit distances (UNCOVER-BD-1: 2.6 vs 4.5-4.8 kpc).
- Brown-dwarf spectral types disagree: RUBIES-BD-3 sd:L6 vs M9-L1; UDS-170824 T8 vs T5; UDS-170428 T1 vs T3. Bullet-BD1 is DJA grade 2 at z=1.146 and not flagged as a star.

Not verified:
- Journals of the preprints Naidu+25, RB+25, Tang+25, Kokorev+25, Donnan+25/26, Hsiao+23, Witstok+26, Rodighiero+26; only the DOI is known for RB+23, Lehnert+10 and Finkelstein+13.
- Read from the abstract only, so no coordinates: Bullet arc z=11.10, Janus-11, EMBER z=10.361.
- GS-z11-0 z=11.122 (Hainline+2024c) is read only as quoted by Witstok+2025b; "MarquesChaves26" (cited by Pollock+26) is not identified.
- JADES DR4/DR5 and RUBIES z>9.5 confirmations were mined only through the compilations (RB+25, Tang+25, Heintz+26, Pollock+26).
- DJA gaps: ZENITH-z13 has no DJA spectrum; PAN-z14-1 is ungraded; UNCOVER-z12, UNCOVER-z13 and MACS0647-JD1 have no DJA redshift; about 30 objects were not queried because of the query budget (said in their notes).
- Record history: pre-1996 radio-galaxy records were not checked; the abstracts of Ono+12, Finkelstein+13 and Oesch+15 do not name the object.
