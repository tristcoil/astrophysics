# Major commercial remote-telescope rental services: iTelescope.net, Telescope Live, Chilescope (state as seen 2026-12-13)

All pages below were fetched on 2026-12-13 unless another date is given. "Seen" means the date I saw the page; "dated" means a date printed on the page or in its metadata. Where the main page did not render (JavaScript apps), I read the site's own JSON endpoints or Wayback Machine copies and say so.

## 1. iTelescope.net: pricing, billing model, expiry, cheapest entry point

### Takeaway
iTelescope is still a subscription-plus-points service, priced in USD only, on 28-day cycles. Plans run from Plan-40 (USD 39.95) to Plan-490 (USD 489.95), with 1 point = USD 1. The points cover imaging time at per-telescope hourly rates, and a higher plan gives lower rates. Points roll over while you are subscribed and stay valid for one year after you cancel. The cheapest realistic entry is Plan-40. Its 40 points buy only about 30–50 minutes on a mid-range telescope. Its real value is in the free 30-minute live sessions on two telescopes and the "Full Moon" free week on all telescopes.

### Cited Findings
- **Plan list from iTelescope's own public plan JSON.** Source: `https://go.itelescope.net/DataService.svc/GetPublicPlans`, the endpoint behind go.itelescope.net/info.aspx, seen 2026-12-13. It returns a single currency group, USD:
  - Plan-40: USD 39.95, 40 points
  - Plan-90: USD 89.95, 90 points
  - Plan-160: USD 159.95, 160 points
  - Plan-290: USD 289.95, 290 points
  - Plan-490: USD 489.95, 490 points
  - Every plan: "BillingInterval 28, BillingFrequency D"
  - Source: [go.itelescope.net info page](https://go.itelescope.net/info.aspx)
- **Plan-1000 is mentioned but not priced.** The same page says "Plan-1000 comes with no recurring points as it is a Unlimited." Plan-1000 has a 20-hour reservation quota. Reservation quotas by plan: Plan-40 8 h, Plan-90 10 h, Plan-160 12 h, Plan-290 14 h, Plan-490 16 h, Plan-1000 20 h. The page also says "Last rate review: Feb 2022". — [go.itelescope.net/info.aspx](https://go.itelescope.net/info.aspx)
- **Standard plans page (seen 2026-12-13, undated):**
  - Plan-40: USD 39.95 per 28 days, 10% telescope discount, "Affordable Telescope rate $21–$54/hr", "Premium Telescope rate $61–$118/hr", 10 GB cloud storage.
  - Plan-90: USD 89.95, 20% discount, affordable USD 19–48/hr, premium USD 54–105/hr, 20 GB storage, labelled "Recommended".
  - Both plans include "Free Live Telescopes (30 min session time, unlimited)", "Free Time at Full Moon (all telescopes free for 1 week)", "Live Telescope Control", "Science Photometry", "Premium Image Sets (every 14 days)", "Instant image data downloads (typically after 5 min)", and 1-on-1 tutorials.
  - "Try iTelescope for free. No credit card is required."
  - A Plan-20 tab appears on the page, but no Plan-20 price is shown.
  - Source: [iTelescope standard plans](https://www.itelescope.net/standard-plans)
- **Professional plans (seen 2026-12-13, undated):**
  - Plan-160: USD 159.95, 30% discount, 12 h reservations, 40 GB storage.
  - Plan-290: USD 289.95, 40% discount, 14 h, 80 GB.
  - Plan-490: USD 489.95, 50% discount, 16 h, 160 GB.
  - Premium-telescope rates: USD 47–92/hr, 40–79/hr and 34–66/hr respectively. The page does not label which range belongs to which plan; I assumed they run in plan order.
  - Source: [iTelescope pricing-premium](https://www.itelescope.net/pricing-premium)
- **The discount varies by telescope.** In the JSON, the per-telescope "AccessDiscount" for Plan-40 runs from 0.0 to 0.4, and for Plan-490 from 0.0 to 0.6. So the "10%/20%/…" headline discount is a typical value, not a fixed one. — [GetPublicPlans JSON via go.itelescope.net](https://go.itelescope.net/info.aspx)
- **What points are worth, and the two billing modes.** Support article, dated "Modified on: Mon, 3 Aug, 2026":
  - 1 point = USD 1.
  - **Session billing** (the default) charges for wall-clock session time.
  - **Exposure billing** charges only for shutter-open time.
  - System efficiency is "typically 0.7" on T21, i.e. one session-hour gives about 42 minutes of exposure.
  - Worked example on T21 with Plan-40: 2 h of exposures = 152 points; 2 h of session time = 104 points.
  - Reservation-length rule of thumb: 20 min + total exposure + 1 min per exposure.
  - Current rates are on pricing.itelescope.online.
  - Source: [iTelescope support 222670](https://support.itelescope.net/support/solutions/articles/222670-how-much-does-each-telescope-cost-to-use-)
- **The current rate app did not load.** `https://pricing.itelescope.online/` is a Blazor app. When fetched it showed only the plan columns (Plan-40 … Plan-490), an exposure/session toggle and "An unhandled error has occurred." I could not extract any per-telescope rates from it. — [pricing.itelescope.online](https://pricing.itelescope.online/)
- **Points roll over and do not expire while subscribed.** Support article dated 25 Sep 2023:
  - "Any unused iTelescope points in your account roll over each billing cycle (28 days) and can accumulate."
  - "Whilst you have an active Subscription, your iTelescope points will never expire."
  - After cancellation, points are "valid for up to one year after your Subscription expiration date."
  - An active subscription is required to use points and to reach the FTP server.
  - Points "cannot be exchanged for money."
  - Source: [iTelescope support 142963](https://support.itelescope.net/support/solutions/articles/142963-what-happens-to-my-unused-monthly-points-)
- **Your rate depends on your current plan, not on when you bought the points.** Changing plan restarts the 28-day cycle. (Article dated 2019, so it may be stale.) — [iTelescope support 142961](https://support.itelescope.net/support/solutions/articles/142961-if-i-switch-my-membership-plan-what-changes-)
- **Refund policy (seen 2026-12-13, undated):**
  - If "service offered is not as described", iTelescope "will refund the full purchase price of your last subscription transaction".
  - Purchased points have a 28-day refund term.
  - Refunds are "typically processed within 24 hours".
  - Points are lost after more than one year inactive with no subscription.
  - Source: [iTelescope refund policy](https://www.itelescope.net/refund-policy/)
- **Full-Moon offer (seen 2026-12-13):**
  - Reservation rates are standard at 0–50% Moon illumination and get a 25% discount at 50–100% illumination.
  - "All Telescopes at No Cost for one week during full moon period", subject to the acceptable-usage policy.
  - The same page also says "All Telescopes Free for 10 days", which contradicts the one-week figure.
  - Source: [iTelescope Full Moon Happy Hour](https://www.itelescope.net/telescope-full-moon)
- **Free telescopes for subscribers.** Subscribers get 30 minutes of free observing per session, with unlimited sessions, "First come first serve for live imaging only", on two telescopes:
  - T68: Celestron RASA 11, ZWO ASI2600C colour camera, USA.
  - T33: 12.5" RCOS, Apogee Alta U16 mono, Siding Spring, Australia.
  - Source: [iTelescope free telescopes](https://www.itelescope.net/telescope-rates-free)
- **VAT.** None of the iTelescope plan, policy or rate pages I read mention VAT, GST or sales tax. All prices are shown in USD. — [standard plans](https://www.itelescope.net/standard-plans), [refund policy](https://www.itelescope.net/refund-policy/)

### Inferences
- **What Plan-40's 40 points buy.** On T21 (17" CDK, Utah) at Plan-40, 52 points per session-hour gives about 46 session-minutes; at 76 points per exposure-hour it gives about 31 minutes of exposure. On T18 (12.5" CDK, Spain) the legacy exposure rate is 81 points/h, so about 30 minutes. A "finished" LRGB or narrowband image (typically 3–6 h of exposure) would need roughly 150–450 extra points (USD 150–450) at Plan-40 rates. The free-Moon week and the free T33/T68 sessions are the real budget levers.
- **Yearly cost.** Thirteen 28-day cycles a year means Plan-40 costs about USD 520/year (13.04 × 39.95), not 12 × 40. European buyers pay in USD, so card FX fees apply. Whether VAT is added at checkout could not be confirmed (see Gaps).
- **Session vs exposure rates.** The plan-page ranges (Plan-40 affordable USD 21–54/h) are lower than the legacy exposure-billing table below. This suggests the advertised ranges are session-billing rates. T21's Aug 2026 example (52/h session vs 76/h exposure) supports this.

### Gaps
- I could not read current per-telescope rates, because the pricing.itelescope.online app errored. The per-telescope figures in section 2 come from a page that says "Last rate review: Feb 2022". They do match the Aug 2026 T21 example exactly (85 × 0.9 = 76.5 points/h exposure at Plan-40).
- Plan-20 and Plan-1000 prices were not found.
- No VAT/tax statement was found, so EU tax treatment at checkout is unverified.
- Trial length and terms are not stated.

## 2. iTelescope.net: current sites, telescopes, optics, cameras, filters, per-hour costs

### Takeaway
iTelescope now advertises sites in "USA, Australia, Chile, Spain":
- USA: Utah Desert Remote Observatory (MPC code U94) and Sierra Remote Observatories, California (U69).
- Australia: Siding Spring (Q62).
- Chile: Deep Sky Chile, Rio Hurtado (X07).
- Spain: AstroCamp in Nerpio (I89) and "Entre Encinas y Estrellas".

The New Mexico (Mayhill) telescopes moved to Utah in January 2023. About 24 telescopes are listed, from 65 mm camera lenses to a 24" CDK, giving both northern and southern sky. Many carry Johnson–Cousins photometric filters, and T17 carries Sloan filters. Live online/offline status could not be verified without logging in.

### Cited Findings
- **Sites, MPC codes and full specs come from iTelescope's own telescope spec spreadsheet.** The support site says the telescope overview "is now being maintained via our Discord community" and links this Google Sheet (seen 2026-12-13, undated):
  - Utah Desert Remote Observatory (U94): T2, T5, T11, T14, T20, T21, T25, T26, T68.
  - Sierra Remote Observatory (U69): T24.
  - Siding Spring (Q62): T8, T17, T30, T32, T33, T59.
  - Deep Sky Chile (X07): T70, T71, T72, T73, T74 (row empty), T75.
  - AstroCamp, Spain (I89): T18.
  - Entre Encinas y Estrellas, Spain: T80.
  - Sources: [iTelescope telescope spec sheet (Google Sheets)](https://docs.google.com/spreadsheets/d/1jZWkkjewOuyNC9YzQ8y2d0pO1e4T7EBeysmQMPBVSOk/); [support 247371, modified 23 Jan 2024](https://support.itelescope.net/support/solutions/articles/247371-overview-of-all-telescopes)
- **The premium telescope page (seen 2026-12-13) lists the same set** (T08, T17, T30, T32, T59 Australia; T70–T75 Chile; T18, T80 Spain; T02, T05, T11, T14, T20, T21, T25, T26 Utah; T24 SRO). The free page adds T68 (USA) and T33 (Australia). The page headers say "~ USA, Australia, Chile, Spain ~". The free page also says "La Palma", but no La Palma telescope is listed. — [iTelescope premium telescopes](https://www.itelescope.net/telescope-rates-premium); [free telescopes](https://www.itelescope.net/telescope-rates-free)
- **The New Mexico to Utah move.** A Skyhound (SkyTools) forum post of 23 Jan 2023 says iTelescope "abruptly decided to move all of the telescopes that were hosted at New Mexico Skies to a new location in Utah" without prior notice. A post of 25 Jan 2023 says the "Utah Desert Remote Observatory Telescopes are Available". — [Skyhound forum RSS (fid=31)](https://skyhound.com/forums/syndication.php?fid=31)
- **Spec table.** Optics, camera, scale and FOV come from the spec sheet. Base rate is the points/hour exposure-billing rate from go.itelescope.net/info.aspx ("Last rate review: Feb 2022"). Plan rates are base × (1 − AccessDiscount) from the live plan JSON (2026-12-13). "n/l" means the telescope is not in the plan's discount list. Sources: [spec sheet](https://docs.google.com/spreadsheets/d/1jZWkkjewOuyNC9YzQ8y2d0pO1e4T7EBeysmQMPBVSOk/), [info.aspx + GetPublicPlans](https://go.itelescope.net/info.aspx). The derived rates match the iTelescope "exposure" rate page, e.g. T08 Plan-20 $144 / Plan-40 $129 / Plan-90 $115 and T11 $179/$161/$143 ([exposure rate page](https://www.itelescope.net/telescope-rates-exposure-premium-copy)).

| Tel | Site | Optics (aperture/FL mm, f/) | Camera | "/px | FOV (arcmin) | Filters (abridged) | Base pts/h (exp.) | Plan-40 | Plan-90 | Plan-490 |
|---|---|---|---|---|---|---|---|---|---|---|
| T2 | Utah | TOA-150, 150/1105 f/7.3 | QHY268C (colour) | 0.69 | 72.6×48.6 | none (OSC) | 55 | 49.5 | 44 | 27.5 |
| T5 | Utah | Epsilon 250, 250/850 f/3.4 | SBIG ST-10XME | 1.66 | 60.6×40.8 | RGB, Ha/SII/OIII, Clear, B V I | 75 | 67.5 | 60 | 37.5 |
| T11 | Utah | CDK20, 510/2280 f/4.5 | FLI PL11002M | 0.81 | 54.3×36.2 | LRGB, 3 nm NB, U B V R I | 179 | 161.1 | 143.2 | 89.5 |
| T14 | Utah | FSQ106, 106/530 f/5 | SBIG STX-16803 | 3.5 | 238.8×238.8 | LRGB, 5 nm NB, V | 108 | 97.2 | 86.4 | 54 |
| T20 | Utah | FSQ106ED, 106/530 | ZWO ASI2400C (colour) | 2.31 | 233.7×155.8 | L-Pro, L-Ultimate, NB | 99 | 89.1 | 79.2 | 49.5 |
| T21 | Utah | CDK17, 431/1940 f/4.5 | FLI PL6303E | 0.96 | 49.2×32.8 | LRGB, 5 nm NB, U B V Rc Ic | 85 | 76.5 | 68 | 42.5 |
| T25 | Utah | CDK20, 508/3454 f/6.8 | Player One Zeus 455M | 0.23 | 36.2×24.2 | LRGB, 3 nm NB | 322 | n/l | n/l | n/l |
| T26 | Utah | Delta Rho 500, 508/1537 f/3 | ASI6200MM (bin2) | 1.01 | 80.4×54 | LRGB, 3 nm NB | 394 | n/l | n/l | n/l |
| T68 | Utah | RASA 11, 279/620 f/2.2 | ASI2600 colour | 1.25 | 130.2×87 | none | free (30 min) | 0 | 0 | 0 |
| T24 | SRO, California | CDK24, 610/3962 f/6.5 | Zeus 455M (bin2) | 0.395 | 31.6×21.1 | LRGB, 3 nm NB, V, Ic | 207 | 186.3 | 165.6 | 103.5 |
| T8 | Siding Spring | FSQ-ED, 106/530 | FLI ML16803 | 3.5 | 238.8×238.8 | LRGB, EXO, NB, NIR | 144 | 129.6 | 115.2 | 72 |
| T17 | Siding Spring | CDK17, 432/2939 f/6.8 | ASI6200MM (bin2) | 0.53 | 42.4×28.3 | L, Clear, RGB, 5 nm NB (sheet) | 150 | 135 | 120 | 75 |
| T30 | Siding Spring | CDK20, 508/2262 f/4.4 | FLI PL6303E | 0.81 | 41.6×27.8 | LRGB, 5 nm NB, U B V Rc Ic | 179 | 161.1 | 143.2 | 89.5 |
| T32 | Siding Spring | CDK17, 431/2912 | ASI6200MM (bin2) | 0.53 | 42.4×28.3 | LRGB, 5 nm NB, V, Ic | 162 | 145.8 | 129.6 | 81 |
| T33 | Siding Spring | 12.5" RCOS, 320/2885 f/9 | Apogee Alta U16 | 0.54 | 37×37 | LRGB, NB | free (30 min) | 0 | 0 | 0 |
| T59 | Siding Spring | CDK20, 510/3411 f/6.8 | FLI PL16803 | 0.54 | 37.2×37.2 | LRGB, 5 nm NB, Ic, z | 89 | 80.1 | 71.2 | 44.5 |
| T70 | Chile | Samyang 135 mm f/3.5 | ASI2600MM | 4.51 (sheet) | 469.8×355.2 | LRGB, NB | 132 | 118.8 | 105.6 | 66 |
| T71 | Chile | Epsilon 180ED, 180/500 f/2.8 | ASI2600MM | 1.55 | 161.4×108 | LRGB, 5 nm NB | 132 | 105.6 | 92.4 | 52.8 |
| T72 | Chile | CDK20, 510/3411 f/6.8 | FLI ML16200 | 0.36 | 26.9×21.5 | LRGB, NB, U V B R I | 224 | 201.6 | 179.2 | 112 |
| T73 | Chile | CDK14, 356/2563 f/7.2 | ASI2600MM | 0.31 | 31.8×21 | LRGB, 3 nm NB | 224 | n/l | n/l | n/l |
| T74 | Chile | (premium page: "TOA 150", Moravian C3-61000C; spec-sheet row empty) | — | — | — | — | 295 | n/l | n/l | n/l |
| T75 | Chile | ASA N250, 250/950 f/3.8 | ASI6200MM (bin2) | 1.72 | 137.4×91.8 | LRGB, 3 nm NB | 224 | 201.6 | 179.2 | 112 |
| T18 | Nerpio, Spain | CDK12, 318/1683 f/5.3 | QHY600M (bin2) | 0.92 | 73.6×49.1 | LRGB, 5 nm NB, V, Ic | 90 | 81 | 72 | 45 |
| T80 | Entre Encinas y Estrellas, Spain | Samyang 135 mm f/3.5 | ASI2600MM | 5.98 (sheet) | 622.2×415.8 | LRGB, NB | 132 | 118.8 | 105.6 | 66 |

- **Older filter listings.** The Jan 2024 overview article lists T17 with "UVBRI … Astrodon Sloan g2r2i2z2 and Star Analyser 200 Spectroscopic Grating", and T8 with an "ExoPlanet Filter". The current spec sheet lists T17 filters only as L/Clear/RGB/NB, so T17's photometric filters may have changed. The same article also lists T9, T19, T31 and T69, which do not appear on the current premium page or spec sheet. — [support 247371](https://support.itelescope.net/support/solutions/articles/247371-overview-of-all-telescopes)
- **Live status lives elsewhere.** The "Telescope Status" support article (modified 10 Feb 2023) says only: "please visit our Discord server where we announce telescope and observatory updates or refer to the Launchpad banner". — [support 249471](https://support.itelescope.net/support/solutions/articles/249471-telescope-status-updates)
- **Errors on iTelescope's own pages.** The premium page gives T74 "Aperture: 737 mm" with a "TOA 150" tube, and T75 "Aperture: 850 mm" for an "ASA N250". These look like focal lengths entered as apertures; the spec sheet gives T75 as 250 mm, f/3.8, 950 mm. The spec sheet gives T70 4.51"/px but T80 5.98"/px for the same lens and camera; 3.76 µm on a 129–135 mm focal length works out to about 5.7–6.0"/px, so T70's figure looks wrong. — [premium page](https://www.itelescope.net/telescope-rates-premium), [spec sheet](https://docs.google.com/spreadsheets/d/1jZWkkjewOuyNC9YzQ8y2d0pO1e4T7EBeysmQMPBVSOk/)

### Inferences
- Cheapest paid telescopes on the legacy table at Plan-40 are T2 (colour, 49.5/h), T5 (67.5/h), T59 (80.1/h, a 20" in Australia) and T18 (81/h, Spain), all on exposure billing.
- **Northern sky:** Utah, California and Spain. **Southern sky:** Siding Spring and Chile.
- The Spanish telescopes (T18, T80) have the smallest longitude difference from Europe, which makes live sessions practical in the European evening. This is an inference from the site locations.
- Base rates for T25, T26, T73 and T74 are the highest (224–394 points/h). These telescopes are not in any plan's discount table, which may mean they are new or special-access. Unverified.

### Gaps
- Which telescopes are actually online today. Live status is only on Discord and the logged-in Launchpad.
- Current per-telescope rates (the 2026 rate app failed; the table above uses the Feb 2022 base rates).
- T74's actual specs.
- The current owner or operator of iTelescope. No ownership statement was found on itelescope.net, which names no company in the pages read.
- Whether La Palma hosts any iTelescope.

## 3. iTelescope.net: how observing works, data delivered, science use, scriptability / AI-assistant feasibility, weather losses

### Takeaway
iTelescope offers three ways to observe:
- **Real-time:** log in to a telescope and drive it live.
- **One-click:** pick a visible target from a menu.
- **Scheduled:** reserve a time slot and launch a saved ACP observing plan.

Plans are plain text files in a modified ACP format, so an AI assistant can write them (including MPC one-line orbital elements for comets and asteroids), and downloads go over FTP. Uploading plans and booking reservations goes through the web UI; I found no documented public API. Data are FITS files, and calibration frames or calibrated data are available. The telescopes have MPC observatory codes, photometric filters and member tutorials on asteroids, variables and exoplanets, so iTelescope is the most science-capable of the three services.

### Cited Findings
- **Imaging modes.**
  - "Login to a telescope in real-time and watch other members observations run live".
  - Telescopes are "fully automated so your imaging plans are run at the date and time you select".
  - A "one click image service" emails a JPEG.
  - Advanced control covers "RA/DEC, select filters, exposure times, repeat loops, dithering, focus control and plate-solving".
  - Source: [itelescope.net home](https://itelescope.net/)
- **ACP plan files (support article modified 15 Aug 2022):**
  - "You can write custom scripts for special missions with iTelescope ACP. You will need to upload your finished scripts to the telescope you wish to use via your itelescope interface."
  - "iTelescope systems are based on a highly modified version of ACP."
  - Plans can come from four places: One Click; "Run Image Series", which writes "last-plan-from-web.txt"; a Plan Generator in the reservation system, used through "Launch a Plan"; or hand-written / ACP Planner files.
  - "Plan files are text files". Lines are directives starting with "#", target lines, or ";" comments.
  - Source: [support 143037](https://support.itelescope.net/support/solutions/articles/143037-how-do-i-write-my-own-scripts-or-plans-to-control-the-telescopes-)
- **Comets and asteroids (support article modified 2018):**
  - Get MPC 1-line elements for the observatory code (e.g. "H06 Q62 I89").
  - Image either live through "Acquire Comet/NEO" or with a scripted plan.
  - Example plan: `#count 5`, `#interval 180`, `#binning 1`, `#filter Luminance`, the MPC 1-line elements, then `#shutdown`.
  - "the automatic plan generator doesn't handle comets and asteroids."
  - Source: [support 142929](https://support.itelescope.net/support/solutions/articles/142929-how-can-i-image-comets-or-asteroids-)
- **Undocumented JSON.** The public plan data comes from an undocumented JSON service at `go.itelescope.net/DataService.svc/GetPublicPlans`. I found no documentation of any submission API. — [go.itelescope.net/info.aspx](https://go.itelescope.net/info.aspx) (page source)
- **Downloads.** The support site has an "FTP Server" section, including "How do I use an FTP client to access my image files?" and "How can I connect to the FTP server?". Plans advertise "Instant image data downloads (typically after 5 min)". — [iTelescope support index](https://support.itelescope.net/support/solutions); [standard plans](https://www.itelescope.net/standard-plans)
- **Calibration.** The spec sheet says:
  - T72: "Raw calibration frames can be found at data.itelescope.net (Bias … Darks 900s … scaled with high precision for photometry calibrated image data from 0 to 900 seconds)".
  - T71: "Calibrated data available for 10, 30, 60, 120, 180, 300, 600s".
  - T24: "Best to use 60, 120, 180, 300, 600 and 900s exposures to match with calibration data".
  - Several CMOS telescopes are "Bin2 only due to current software limitations".
  - Source: [spec sheet](https://docs.google.com/spreadsheets/d/1jZWkkjewOuyNC9YzQ8y2d0pO1e4T7EBeysmQMPBVSOk/)
- **Science framing.** All professional plans list "Science photometry (comets, minor planets, asteroids, exoplanets)". — [pricing-premium](https://www.itelescope.net/pricing-premium)
- **Member tutorials.** Titles include "Discovering Asteroids at iTelescope.Net" (Parts 1–5, Norman Falla, originally 2012), "Getting Started with Variable Stars", "Eclipsing Binaries and Comments on Imaging Exoplanets", "Cataclysmic Variables", and "Using Pinpoint Astrometric Engine with iTelescope.Net". — [iTelescope support index](https://support.itelescope.net/support/solutions)
- **Data-quality complaints from experienced users (Skyhound forum, 2023):**
  - 14 Mar 2023: for the Utah-moved T02, T21 and T11 "the most recent calibration files are from 2020".
  - 14 Mar 2023: on T72, measured gain 0.69 e-/ADU against a listed 6.0, and read noise "13.5 e" in the fast readout mode.
  - 14 Feb 2023: support "had very recently discovered a bug that was causing all telescopes on Paramounts to be unable to track at orbital rates".
  - Source: [Skyhound forum RSS](https://skyhound.com/forums/syndication.php?fid=31)
- **Weather and quality refunds.** Plans list "Refunds" with a "We guarantee highest standards" policy. The formal policy covers refunds of the last subscription and purchased points when "service offered is not as described". I found no explicit per-session cloud-out rule in the pages read. — [pricing-premium](https://www.itelescope.net/pricing-premium); [refund policy](https://www.itelescope.net/refund-policy/)
- **Planning software.** Third-party planning software (SkyTools 4 Imaging) supports iTelescope imaging systems. Its developer wrote on 2 Dec 2024 that "Keeping up with the constant upheaval at iTelescope has become more than I can handle". — [Skyhound forum RSS](https://skyhound.com/forums/syndication.php?fid=31)

### Inferences
- **What an AI assistant could do.** From a terminal, a coding assistant can:
  - generate ACP plan text, including MPC elements;
  - compute reservation lengths with the 20 min + exposure + 1 min/frame rule;
  - fetch FITS by FTP and calibrate them with astropy.

  It cannot book or launch reservations without driving the browser UI with the user's login. That would need browser automation of a site whose terms I did not check for automation clauses.
- **Science fit.** MPC codes, B/V/I/Rc/Ic filters, short download latency and live control make iTelescope usable for asteroid astrometry and MPC reports, variable-star and transit photometry, and comet work. Expect to check calibration-frame freshness and camera settings yourself, given the 2023 reports.

### Gaps
- Whether an explicit weather or roof-closure credit policy exists beyond "Refunds included". Exposure billing reduces the risk, since you pay only for shutter-open time.
- Whether calibrated frames are delivered automatically for every telescope.
- No documented API, and no terms-of-use clause on automation was checked.

## 4. Telescope Live: current model, plans and prices, data, telescopes, requests, API

### Takeaway
Telescope Live is no longer a telescope-rental service. With "Telescope Live 4", which went live around early June 2025, it retired Advanced Requests and one-click observing. It now sells pre-calibrated datasets from its own telescopes in Chile, Spain and Australia, plus "Partner Network" telescopes, for credits. Plans are Bronze (5 credits/month), Silver (20) and Gold (50, with 20% off datasets), plus tutorial-only plans. A full dataset costs 5–15 credits and a sample costs 1 credit. Raw frames and calibration frames are no longer provided.

Current cash prices could not be read: they are region-dependent and shown only inside the app. The last published figures (2022) were USD 5 / 19 / 49 per month, and prices rose from 1 Jan 2024. For a budget European hobbyist the service is cheap ready-made data for processing practice, not telescope time and not a science tool.

### Cited Findings
- **TL4 dropped requests.**
  - "No More Remote Imaging via Advanced Requests … This feature is no longer supported in Telescope Live 4."
  - "there is no longer the option to request custom observations or imaging."
  - "Through our network of partner telescopes, you can still request observing time, but this must be done through external platforms or directly with the partner observatories."
  - Article dateModified 2025-01-26.
  - Source: [TL help 10466694](https://intercom.help/telescope-live/en/articles/10466694-does-telescope-live-support-remote-imaging-or-advanced-requests)
- **TL4 is centred on datasets.** "The biggest shift in Telescope Live 4 is its focus on Datasets as the central offering. While earlier versions emphasized individual observations like One-Click Observations and Bundles…". Datasets come as samples ("1 credit") or full datasets. Partners contribute data for a profit share. Article dateModified 2025-01-25. — [TL help 10460914](https://intercom.help/telescope-live/en/articles/10460914-what-makes-telescope-live-4-different-from-earlier-versions)
- **Transition post (undated, written before the spring-2025 launch).**
  - Advanced Requests would stay available in TL3 for "at least three months after TL4 launches".
  - Credits "are not going anywhere".
  - Possible future "Syndicate Rentals" and "individual Rentals" were "still being evaluated".
  - Source: [TL blog: Retirement of Advanced Requests in TL4](https://telescope.live/blog/update-3-retirement-advanced-requests-tl4-your-questions-answered)
- **Launch timing from users.** An AstroBin user on 2025-06-13 refers to "the previous version of the website (before earlier this month)", which dates TL4 going live to early June 2025. Another user on 2025-06-14: "not happy that the advanced scheduling in TL is gone". — [AstroBin "Recent changes to Telescope.live"](https://app.astrobin.com/forum/topic/177912/recent-changes-to-telescopelive) (read via AstroBin's forum API)
- **Plans.** Dataset plans: Bronze, 5 monthly credits; Silver, 20; Gold, 50 with "a 20% discount on datasets". Tutorial plans: Beginner and Unlimited. Billing is "recurring monthly"; there are no prepaid multi-month or annual options. "Subscription prices vary based on your local currency and region." No prices are shown. Article dated Jan 26, 2025. — [TL help 10460860](https://intercom.help/telescope-live/en/articles/10460860-what-are-the-subscription-plans-available)
- **Credits (help article dateModified 2026-08-13, the most recent):**
  - "Full datasets typically cost between 5 and 15 credits, while sample datasets cost just 1 credit."
  - Extra credits can be bought with "Buy Credits".
  - "unused credits do roll over to the next billing cycle … as long as your subscription is active."
  - "If you unsubscribe, your unused credits will expire 6 months after the cancellation date"; they are reinstated if you resubscribe within 6 months.
  - "Credits are not refundable for cash", but there is a credit refund under the quality guarantee.
  - Source: [TL help 10460869](https://intercom.help/telescope-live/en/articles/10460869-how-do-credits-work)
- **Subscribe, upgrade and cancel (dateModified 2026-04-07).** Payment by card, PayPal, Apple Pay or Google Pay. An upgrade charges the full price of the new plan immediately and resets the billing cycle. A downgrade takes effect at renewal. — [TL help 10460937](https://intercom.help/telescope-live/en/articles/10460937-how-do-i-subscribe-upgrade-or-cancel-my-plan)
- **Last published cash prices (blog written before 1 Jan 2022, so old).**
  - Bronze USD 5/month (5 credits), Silver USD 19 (20), Gold USD 49 (50, 20% discount), Platinum USD 99 (100), Diamond USD 249 (250).
  - Pay-as-you-go credits: 5 for USD 7 up to 2000 for USD 1680.
  - Per-credit price in other currencies: "€1.50, £1.40, A$2.20, C$1.80".
  - Source: [TL blog: New Plans and Credit Pricing Coming in 2022](https://telescope.live/blog/new-plans-and-credit-pricing-coming-2022)
- **Price rise from 1 Jan 2024.** A founder post announced a "price adjustment" effective January 1, 2024, to monthly plan prices and to credit prices outside plans for some currencies. The new figures are only in images I could not read. — [TL blog comment/2093](https://telescope.live/comment/2093)
- **Currencies.** The app's embedded data on 2026-12-13 includes currency records `{"code":"EUR","symbol":"€"}` and USD, so EUR pricing is offered. The code also enumerates "Bronze, Silver, Gold, Platinum". — [app.telescope.live](https://app.telescope.live/) (page source)
- **Data format.** Datasets are "Monochromatic FITS Files" with metadata, delivered as a .zip. File sizes run from "a few hundred megabytes to tens of gigabytes"; single FITS files are "a few tens of megabytes and more than 100 MB". Article dateModified 2025-01-26. — [TL help 10460961](https://intercom.help/telescope-live/en/articles/10460961-what-are-datasets-and-how-do-i-use-them)
- **No raw data.** "Telescope Live 4 focuses entirely on pre-calibrated datasets … raw frames and calibration files (bias, darks, flats) were offered in the past, they're no longer available." — [TL help 10466752](https://intercom.help/telescope-live/en/articles/10466752-why-doesn-t-telescope-live-provide-raw-or-calibration-frames)
- **Free tier.** An anonymous user can browse all datasets and "Download Free Datasets", and can watch free beginner tutorials. — [TL help 10460877](https://intercom.help/telescope-live/en/articles/10460877-what-free-resources-are-available-on-telescope-live)
- **Network.** Robotic telescopes "in … Chile, Spain and AUstralia" (sic); the network was launched with TL1 in 2019, and "the future lies in the expansion of the Partner Network". No USA site is named. — [TL help 10461035](https://intercom.help/telescope-live/en/articles/10461035-what-is-the-telescope-live-network-of-telescopes)
- **Telescope names and fields in the app's homepage data (seen 2026-12-13):**
  - CHI-1-CMOS: FOV "21X31" arcmin. Datasets priced 0 and 6 credits.
  - CHI-5-CCD: FOV "378X473".
  - CHI-6-CCD: FOV "124X155".
  - SPA-1-CMOS (Spain): FOV "214X321".
  - SPA-2-CMOS (Spain).
  - AUS-2-CCD (Australia): FOV "324X324".
  - Sample dataset prices seen: 0, 1, 3, 6 and 8 credits.
  - Source: [app.telescope.live](https://app.telescope.live/) (embedded JSON)
- **Quality control.** Datasets are "manually inspected" since TL3. Older (TL3-era and earlier) datasets "may include a few imperfect frames". You can flag a dataset for frame removal or a refund. — [TL help 10460921](https://intercom.help/telescope-live/en/articles/10460921-how-does-telescope-live-ensure-data-quality)
- **Spam on the homepage.** When fetched on 2026-12-13, the telescope.live homepage's datasets section contained "several paragraphs promoting online gambling sites" unrelated to the service. This was reported by the fetch tool's page summary; I did not inspect the raw HTML myself. — [telescope.live](https://telescope.live/)

### Inferences
- **Cheapest realistic entry.** Free datasets cost nothing. Bronze's 5 credits a month buy about one cheap full dataset (5 credits) or five 1-credit samples. At the old €1.50 per pay-as-you-go credit, a 5–15 credit full dataset would cost about €7.50–22.50. The 2024 price rise makes the current figure unknown.
- **No observing at all.** There is nothing to submit, so the question of an AI assistant preparing observation requests does not apply. Downloads are browser zips from a logged-in app; no API is documented.
- **Science fit.** Pre-calibrated stacks from curated targets with no chosen epochs and no raw or calibration frames are unsuitable for transit timing, variable-star monitoring or asteroid astrometry. They are fine for processing practice in Python/astropy (stacking, colour combination).

### Gaps
- Current Bronze/Silver/Gold prices in EUR or USD, and whether VAT is included. They are only visible in the logged-in app, and no 2025–2026 price page was found.
- Apertures and cameras of the CHI-/SPA-/AUS- telescopes. The help pages describe them only generically.
- Whether "Syndicate"/rental features ever launched; I found no evidence that they did.

## 5. Chilescope: pricing, booking, real-time control, data, telescopes, current status

### Takeaway
Chilescope is a pay-as-you-go service with points (about USD 1 each, no subscription), at a single dark site in Chile, so it covers the southern sky only. It offers a 1 m Ritchey–Chrétien (0.27"/px), two 0.5 m f/3.8 Newtonians and two wide-field lens or astrograph systems. Deep-sky sessions are booked in a web scheduler and run automatically from your saved plan. Planetary sessions on the 1 m are run live by the customer with an operator.

Its last published prices (March 2023) were USD 40–200 per hour, with free overhead time, moon-phase discounts up to 60% and cumulative volume discounts. Status is uncertain: chilescope.com refused connections on 2026-12-13, although the Wayback Machine shows the site up with a "© 2026" footer in September 2026. The newest newsletter is dated 29 Dec 2023.

### Cited Findings
- **Site down on 2026-12-13.** chilescope.com and www.chilescope.com both resolve to 20.91.184.70, but HTTP and HTTPS connections were refused (WebFetch: "connect ECONNREFUSED 20.91.184.70:443"; curl status 000). — [chilescope.com](https://www.chilescope.com/)
- **Up in September 2026.** A Wayback capture of 22 Sep 2026 shows a live site with "Start observing", "sign up today! or Sign In", "Usual average seeing less than 1 arc second", "Minimum 280-300 clear nights per year", and "© 2026 CHILESCOPE INC". — [Wayback 2026-09-22](http://web.archive.org/web/20260922003137/http://www.chilescope.com/)
- **No news since 2023.** Newsletters captured in May 2026 (IDs 1091–1093) all show "Happy 2024! DECEMBER 29 2023". — [Wayback newsletter 1093](http://web.archive.org/web/20260515222002/http://www.chilescope.com/about/newsletter/1093)
- **Pricing page (Wayback capture 22 Mar 2023, the latest available):**
  - "The currency used on CHILESCOPE is points, one point typical is $1 USD."
  - Points are "consumed based on the amount of imaging time".
  - Prices (USD/hour): **Telescope 1: 200; Telescope 3: 60; Telescope 4: 40; Telescope 5: 50**. Telescope 2 is not listed.
  - Free "technical time" is added on booking: +60% of observing time (T2, T3, T5), +80% (T1), +50% (T4).
  - Cumulative discount: 0% (USD 0–500), 5% (501–2000), 10% (2001–4000), 15% (4001–6000), 20% (6001+).
  - Moon-phase discount: new moon 0%; crescent 20%; quarter or gibbous 40%; full moon 60%. Not applicable to planetary sessions.
  - "Deep View" prepaid single-target projects of USD 500+ get bonus points.
  - Source: [Wayback: chilescope pricing, 2023-03-22](http://web.archive.org/web/20230322064309/http://www.chilescope.com/services-and-pricing/pricing)
- **How it works (Wayback, 2023):**
  - Sign up, pay, then pick telescope, date, start time and duration in "Sessions & Plans". The system checks dark time and your balance.
  - Create an observing plan (exposures, filters). "They will be automatically executed in date and time you have planned."
  - "In case of bad weather conditions the session would not be started and balance will be deposited accordingly."
  - "We guaranty money back in case of system malfunction, bad weather".
  - "download your object images and all necessary calibration images".
  - Source: [Wayback: service description](http://web.archive.org/web/20230322070757/http://www.chilescope.com/services-and-pricing/service-description)
- **Delivery terms (Wayback, Oct 2023):**
  - Reservations must be made at least 3 h ahead.
  - Planetary sessions are T1 only, operator-assisted. The customer logs in to the observatory PC and controls the planetary camera, filter wheel and focuser. Minimum 1 hour. Processing happens on a remote PC within 24 h.
  - Deep-sky sessions are "fully automated".
  - "All image data … is offered in a uncalibrated and pre-calibrated format"; bias, darks and flats come from an FTP library.
  - "All monochromatic CCD images are offered in a 16bit FITS format."
  - Source: [Wayback: delivery of product](http://web.archive.org/web/20231003005348/http://chilescope.com/services-and-pricing/terms-of-use/delivery-of-product)
- **Refund policy (Wayback, Oct 2023).**
  - Refunds given for: out-of-focus stars, bad tracking, "Very bad seeing (FWHM more than 3"", wrong pointing (more than 5'), incomplete images, clouds, hardware or software errors.
  - No refund for: Moon gradients, satellite trails, user coordinate errors, or a forgotten plan.
  - Source: [Wayback: refund policy](http://web.archive.org/web/20231003004208/http://chilescope.com/services-and-pricing/terms-of-use/refund-policy)
- **Telescopes (Deep Sky Imaging Manual PDF; Wayback capture Jan 2026, PDF created 8 Oct 2022):**
  - **T1:** RC, 1000 mm aperture, f/6.8, alt-az direct drive, FLI ProLine 16803, FOV 18.2'×18.2', 0.27"/px. Filters "LRGB, Ha, Oiii, Sii, R-Sloan". Dead zone above about 82° altitude.
  - **T2 and T3:** ASA 500 mm Newtonian, f/3.8, FLI PL16803, 65'×65', 0.9"/px. Filters LRGB, Ha, OIII, SII.
  - **T4 ("VST"):** Nikkor 200 mm f/2, FLI ML16200, 7.7°×6.3°, 6.3"/px.
  - **T5:** Officina Stellare RH200 f/3, FLI ML16200, 2.6°×2.1°, 2"/px.
  - FITS files are uploaded to FTP after the session; calibration files are "acquired automatically".
  - Source: [Wayback: Chilescope Deep Sky Imaging Manual](http://web.archive.org/web/20260124204555/http://www.chilescope.com/Data/Files/CHILESCOPE%20DEEP%20SKY%20IMAGING%20MANUAL%20V999.pdf)
- **Telescope list (Wayback, Oct 2023):** "Telescope 1 (RC-1000, F/6,8, Chile)", "Telescope 3 (Newtonian 500mm. F/3,8)", "Telescope 4 (Nikon 100mm, F/2)", "Telescope 5 (RH200, F/2,8)". Telescope 2 was no longer listed. — [Wayback: telescopes](http://web.archive.org/web/20231003013059/http://chilescope.com/equipment-and-infrastructure/telescopes)

### Inferences
- **Cheapest realistic entry (2023 prices).** One hour on T4 (wide field) costs USD 40; one hour on a 0.5 m (T3) costs USD 60. With the moon-phase discount, a full-moon hour on T3 is about USD 24, best spent on narrowband. Overheads are free. A finished 3–4 h LRGB image on T3 would cost about USD 180–240 at new moon. There is no subscription to keep paying, which suits occasional use, provided the service is still running.
- **Hosting site.** The homepage embeds Obstech's all-sky image (`https://www.obstech.org/environment/latest_image.png`), which suggests Chilescope is hosted at Obstech's site in Chile. This is an inference; the site location is not stated in the pages read.
- **Science fit.** 0.27"/px on a 1 m telescope is excellent for faint asteroid astrometry and small galaxies, but the only photometric filter listed is R-Sloan. The web-portal-only booking and the uncertain status make it a poor first choice in December 2026.
- **AI assistant.** Booking and plan entry go through a browser portal and downloads come by FTP. I found no API or text plan format.

### Gaps
- Whether Chilescope is operating now, and its current prices. The newest pricing capture is from March 2023, and the live site was unreachable on 2026-12-13.
- Its MPC observatory code, if any.
- Whether T2 still exists.
- I found no 2024–2026 user reports on Chilescope.

## 6. Cross-service comparison: science suitability and whether an AI coding assistant could prepare or submit requests

### Takeaway
- **iTelescope** is the only one of the three that currently sells telescope time with live control and scriptable plan files. It is the only one documenting MPC codes and photometric filters across many telescopes, which makes it the realistic choice for photometry, transits and asteroid work.
- **Chilescope** offers scheduled time on large southern telescopes, but its status is uncertain.
- **Telescope Live** sells only pre-calibrated datasets.

None of the three documents a public REST API for submitting observations.

### Cited Findings
- iTelescope: ACP text plans ("Plan files are text files"), uploaded "via your itelescope interface"; FTP download support. — [support 143037](https://support.itelescope.net/support/solutions/articles/143037-how-do-i-write-my-own-scripts-or-plans-to-control-the-telescopes-); [support index](https://support.itelescope.net/support/solutions)
- iTelescope: MPC codes U94, U69, Q62, X07, I89, and Johnson–Cousins filters on T5, T11, T18, T21, T24, T30, T32, T72. — [spec sheet](https://docs.google.com/spreadsheets/d/1jZWkkjewOuyNC9YzQ8y2d0pO1e4T7EBeysmQMPBVSOk/)
- Telescope Live: "there is no longer the option to request custom observations or imaging." — [TL help 10466694](https://intercom.help/telescope-live/en/articles/10466694-does-telescope-live-support-remote-imaging-or-advanced-requests)
- Chilescope: sessions and plans are created in the web scheduler; FITS files are on FTP. — [Wayback: service description](http://web.archive.org/web/20230322070757/http://www.chilescope.com/services-and-pricing/service-description); [manual](http://web.archive.org/web/20260124204555/http://www.chilescope.com/Data/Files/CHILESCOPE%20DEEP%20SKY%20IMAGING%20MANUAL%20V999.pdf)

### Inferences
- **A realistic AI-assisted iTelescope workflow:**
  1. The assistant picks targets and visibility, using astropy/astroplan and the site coordinates.
  2. It writes ACP plan files, including MPC 1-line elements for minor planets.
  3. The human uploads the plan or launches the reservation in the browser.
  4. The assistant pulls FITS by FTP and calibrates and measures them, with astropy/photutils, and Astrometrica-style workflows for MPC reports.
- **Pretty pictures vs science.**
  - Telescope Live suits pretty pictures and processing practice only.
  - iTelescope suits both.
  - Chilescope, if it is alive, suits deep high-resolution southern imaging.

### Gaps
- No service publishes an API, and I did not check whether iTelescope's terms permit browser automation.

## 7. User sentiment (forums and reviews), with dates

### Takeaway
I found recent (2025) user discussion mainly on AstroBin, plus the Skyhound/SkyTools forum for iTelescope (2023–2024). On Telescope Live, users were unhappy about losing Advanced Requests and about the new site's navigation, but still rated the data "quite good … given the price". On iTelescope, the recurring theme is operational churn: the unannounced 2023 site move, stale calibration files and changing equipment. I found no 2024–2026 Cloudy Nights, Reddit or Stargazers Lounge threads on these services, so this is a gap.

### Cited Findings
- **AstroBin, 2025-06-13 to 06-14 (Telescope Live):**
  - "The website's new design makes it difficult to determine what is new in their inventory."
  - "now you're stuck with either a sample, which has just a little bit of data for 1 credit, or the entire dataset, which might cost 20 credits or more."
  - "the number of useful frames for each DSO was a bit of a lottery as little QC was applied … I suspect many frames was taken in moonlight" (about the older packages).
  - "I find the TL data quality quite good overall. Especially given the price … when I have [asked for a refund], the refund was forthcoming without argument."
  - "not happy that the advanced scheduling in TL is gone."
  - One user said they quit earlier because the site was "one of the slowest websites I have ever visited."
  - Source: [AstroBin topic 177912](https://app.astrobin.com/forum/topic/177912/recent-changes-to-telescopelive)
- **AstroBin, 2025-07-03 (alternatives thread):**
  - "ive been using telescope.live for about 18 months. they recently changed their business model so i'm looking to compare altenatives. slooh ive ruled out."
  - Another user: "I, too, will quit Telescope. Live after their format and policy changes."
  - Replies recommend data vendors rather than rentals (see section 8).
  - Source: [AstroBin topic 180382](https://app.astrobin.com/forum/topic/180382/remote-telescope-reviews)
- **Skyhound forum (iTelescope, posted by the SkyTools developer and long-time users):**
  - 23 Jan 2023: "As a long-time iTelescope customer, I am very unhappy with their lack of transparency" (about the unannounced move from New Mexico to Utah).
  - 14 Mar 2023: Utah calibration files dated 2020.
  - 14 Feb 2023: Paramount orbit-tracking bug.
  - 2 Dec 2024: "constant upheaval at iTelescope".
  - Source: [Skyhound forum RSS](https://skyhound.com/forums/syndication.php?fid=31)
- **iTelescope service request (Skyhound, 23 Jan 2026).** A newcomer asked for a paid helper to image 55 stars on iTelescope, noting the need for "two different remote telescopes" for northern and southern targets. This shows there is demand for done-for-you service, but says nothing about service quality. — [Skyhound forum RSS](https://skyhound.com/forums/syndication.php?fid=31)

### Inferences
- **Telescope Live sentiment** splits between processing hobbyists, who are content with cheap data, and people who wanted to control their own imaging, who are leaving.
- **iTelescope sentiment** among serious users centres on reliability and documentation churn, not price. The money-back refund policy is its main safety net.

### Gaps
- Cloudy Nights, Reddit and Stargazers Lounge 2024–2026 threads were not found in my searches.
- Trustpilot pages (telescope.live has about 93 reviews per search snippets) returned HTTP 403, so I could not read them.
- I found no user reports on Chilescope after 2023.

## 8. Other comparable commercial services discovered (one line each, not researched in depth)

### Takeaway
Since Telescope Live's pivot, users point to data-subscription vendors and hosted-rental outfits rather than to classic per-hour rentals.

### Cited Findings
- **Dark Matters Astrophotography:** sells pre-processed "master data" and data subscriptions ("all the data from a particular scope for a year", confirmed by its owner), with long integrations (for example "30 hours in my dataset"). AstroBin, 2025-07-03. — [AstroBin topic 180382](https://app.astrobin.com/forum/topic/180382/remote-telescope-reviews)
- **AstroPhotoMarket:** a marketplace selling amateurs' datasets "at reasonable prices". AstroBin, 2025-07-03. — [AstroBin topic 180382](https://app.astrobin.com/forum/topic/180382/remote-telescope-reviews)
- **Roboscopes and Martin Pugh Astrophotography:** "data subscriptions, or you can even rent the remote gear". AstroBin, 2025-07-03. — [AstroBin topic 180382](https://app.astrobin.com/forum/topic/180382/remote-telescope-reviews)
- **OmiAstro (omiastro.com):** suggested as an alternative. AstroBin, 2025-07-04. — [AstroBin topic 180382](https://app.astrobin.com/forum/topic/180382/remote-telescope-reviews)
- **Slooh:** subscription service with a pricing page; one AstroBin user "ruled out" Slooh in July 2025. — [slooh.com/pricing](https://slooh.com/pricing); [AstroBin topic 180382](https://app.astrobin.com/forum/topic/180382/remote-telescope-reviews)
- **Utah Desert Remote Observatories:** mentioned as a remote-observatory option, primarily hosting. AstroBin, 2025-07-03. — [AstroBin topic 180382](https://app.astrobin.com/forum/topic/180382/remote-telescope-reviews)
- **Las Cumbres Observatory:** a global robotic telescope network with news items through 2026 (for example a new director named 14 Sep 2026). It is a non-profit, education/science partner network rather than a commercial rental. — [lco.global highlights](https://lco.global/highlights)

### Inferences
- For someone comfortable with Python/astropy who mainly wants data to process, data vendors (Telescope Live, Dark Matters, AstroPhotoMarket) are the cheapest per finished image. Only iTelescope (and possibly Chilescope) gives control over target, timing and filters, which science projects need.

### Gaps
- Prices, sites and science suitability of the vendors in this section were not researched, by design.
