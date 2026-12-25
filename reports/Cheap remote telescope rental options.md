# Start free, rent by the second, script later

As of December 2026, a Europe-based beginner can get their own FITS data from a dark-sky telescope for €12–25 a session, and can get science-grade photometry almost free. What no commercial rental offers is an API that would let an AI assistant submit the observations. The cheapest paid sessions come from four services:

| Service | Cheapest entry |
|---|---|
| Turismo Astronómico (Granada) | €12 for one hour of raw FITS |
| SkyGems | €20 top-up, billed per second the shutter is open, raw and calibrated FITS by FTP/WebDAV |
| Roboscopes | €25 in tokens, about one hour on a 130 mm astrograph |
| Telescope Network | €50 a month for unlimited queued sessions on about 16 small telescopes |

iTelescope costs more: USD 39.95 per 28-day cycle, about USD 520 a year. But it has a free full-moon week, free 30-minute live sessions and plain-text ACP plan files (ACP is the observatory-control software it runs; a plan is a short text script). That makes a single, well-timed cycle the best rental for Claude to prepare.

The best value for science is not a rental at all:

- **AAVSOnet:** an AAVSO membership (about USD 95–105 a year) gives access to its 7–24-inch telescopes, which carry standard Johnson–Cousins and Sloan filters. You apply with short proposals. Every proposal on the public list in late 2026 was marked "allocated", including exoplanet transit timing.
- **Liverpool Telescope (PATAG scheme):** free, by email.
- **LCO archive:** LCO (Las Cumbres Observatory) runs a robotic telescope network. Its data archive is open through a documented REST API.

For every commercial service, Claude can do most of the work: pick targets, compute observing windows, write request values or ACP plans, download over FTP/WebDAV and reduce the data. A human still clicks "submit" in a web form.

Only two options let Claude operate a session from end to end:

- LCO, if you hold time there.
- An owned ZWO Seestar smart telescope. The €999 S50 Pro officially supports ASCOM Alpaca, a standard network protocol for telescope control. A community controller also ships an MCP server packaged as a Claude Code plugin. Firmware changes keep breaking this route.

Several well-known names are now dead ends. Telescope Live stopped selling telescope time in mid-2025, Sierra Stars is a parked domain, and Chilescope refused connections on 13 December 2026.

The recommended path, in order:

1. Practise your reduction pipeline on free LCO archive data.
2. Run a €20 SkyGems session.
3. Submit an AAVSOnet transit proposal.
4. Buy one iTelescope Plan-40 cycle that spans the 22 January or 20 February 2027 full moon.
5. Only then consider a Seestar, if having Claude drive the telescope turns out to be what you enjoy.

## Twelve to twenty-five euros buys a first session; three familiar names are gone

### Three familiar services no longer sell telescope time

**Telescope Live** was the service a European beginner was most likely to find first. It stopped renting telescopes with "Telescope Live 4". Its help centre now says "there is no longer the option to request custom observations or imaging" ([TL help](https://intercom.help/telescope-live/en/articles/10466694-does-telescope-live-support-remote-imaging-or-advanced-requests)). AstroBin users date the switch to early June 2025 ([AstroBin](https://app.astrobin.com/forum/topic/177912/recent-changes-to-telescopelive)). What remains are pre-calibrated datasets at **5–15 credits each**. Raw frames and calibration files are "no longer available" ([TL credits](https://intercom.help/telescope-live/en/articles/10460869-how-do-credits-work); [TL no raw](https://intercom.help/telescope-live/en/articles/10466752-why-doesn-t-telescope-live-provide-raw-or-calibration-frames)).

**Sierra Stars Observatory Network** is gone. Its domain serves an unrelated spam page and has been parked since 2022 ([sierrastars.com](https://sierrastars.com/); [Wayback CDX](https://web.archive.org/cdx/search/cdx?url=sierrastars.com/&output=json&fl=timestamp,statuscode,digest&collapse=digest&from=2022)).

**Chilescope** refused HTTP and HTTPS connections on 13 December 2026 ([chilescope.com](https://www.chilescope.com/)). A Wayback capture from 22 September 2026 still shows a working site ([Wayback](http://web.archive.org/web/20260922003137/http://www.chilescope.com/)). Its newest newsletter is dated 29 December 2023. Its last archived price list, from March 2023, charged **USD 200/h for the 1 m RC** and **USD 60/h for a 0.5 m Newtonian**, with moon-phase discounts of up to 60% ([Chilescope pricing, 2023](http://web.archive.org/web/20230322064309/http://www.chilescope.com/services-and-pricing/pricing)). Treat it as unverified until the site answers again.

### Who still sells sessions you choose yourself

Several services still sell imaging time on targets you choose. The table summarises them as seen on 13 December 2026. Rates are for the cheapest useful instrument. "Queue" means you submit target, filters and exposures, and a scheduler runs them when weather and Moon allow.

| Service (where) | Cheapest entry and effective rate | How you observe | FITS you get | Instruments and sky | Parts Claude can script |
|---|---|---|---|---|---|
| [Turismo Astronómico](https://www.turismoastronomico.org/en/?p=24874) (non-profit, Gorafe, Spain) | €12 for 1 h; €7.50/h with the 10-h voucher (€75); full night €65–85 | Queue; +20% for a fixed date | Raw only on the €12 plan; darks, flats and bias from the 5-h plan up | Equipment not published; northern sky | Nothing documented (web shop or WhatsApp) |
| [SkyGems](https://www.skygems-observatories.com/) (Italian operator; Namibia, Italy, USA) | €20 top-up, 1 point = €1. AG70 refractor 20 pts/h, CDK17 55 pts/h, −40% if run at "any moon". Billed per second of open shutter | Queue; +30% for a fixed time | Raw and calibrated FITS every 5 min; master frames on request; auto-calibration +5 pts | [CDK17 at Hakos](https://skygems-observatories.com/observatory/1/hakos-cdk17): 0.26″/px, 42′×28′, MPC code L81; FSQ106; AG70 | FTP/WebDAV download |
| [Roboscopes](https://www.roboscopes.com/store-a/prices) (UK company, site in Spain) | Free Silver account plus €25 tokens = 1 h on the Epsilon 130 or Samyang 135 (20 tokens/h) | Queue only: 7–28 days, no fixed time, no live access | All raw frames plus a flat/dark library; colour (OSC) frames come undebayered | Wide-field astrographs at 38°N | WebDAV download |
| [Telescope Network](https://www.telescopenetwork.it/) (Italy) | €50/month unlimited, max. 2 sessions at once; or 5 sessions for €50 | Queue; paid fixed-time "absolute priority" | FITS plus calibration files; sessions are shared with other subscribers unless bought "private" | [About 16 small scopes](https://www.telescopenetwork.it/ourscopes/) in USA, Spain, Italy, China, Australia, Namibia and Chile | Web portal; delivery method not stated |
| [Slooh](https://slooh.com/pricing) | Advanced USD 19.95/month or 199/year (Explorer at USD 4.95 gives PNG only) | Time-slotted 5–10-min missions; one Advanced reservation at a time | Calibrated FITS with full headers | CDK17/CDK20 with Bessel/Johnson–Cousins filters at Teide (G40), Chile (W88) and Siding Spring (E62) | None found |
| [iTelescope](https://www.itelescope.net/standard-plans) | Plan-40: USD 39.95 per 28 days for 40 points (≈30–50 min on a 17-inch). Free 30-min live sessions on two scopes; free full-moon week on all scopes | Real-time live control, or a reserved slot that runs an ACP plan | FITS via FTP, typically after ~5 min; calibration library (some files stale) | About 24 scopes from 65 mm to 24″ in Utah, California, Spain, Siding Spring and Chile | Plain-text ACP plans; FTP download |
| [Insight Observatory](https://www.insightobservatory.com/p/access-telescopes.html) | USD 13.50 for the 30-min minimum on a 107 mm refractor in China (USD 0.45/min); the Spanish unit costs USD 0.79/min | Queue via the ATEO web portal | Format not stated | 13 units; several are the same hardware Telescope Network sells | None |

These figures show three things.

**Turismo Astronómico is cheapest per hour but a black box.** It publishes no telescope or camera details. Its €12 Starter plan delivers raw FITS without calibration frames, which only come with the 5-hour plan ([Turismo Astronómico](https://www.turismoastronomico.org/en/?p=24874)).

**SkyGems has the most beginner-friendly billing.** "You pay only for the seconds the shutter is open" ([SkyGems](https://www.skygems-observatories.com/)). Slewing and focusing cost nothing, a clouded-out night costs nothing, and short-exposure photometry carries no overhead. €20 buys about an hour on the AG70 at full rate, or about 36 minutes on the 17-inch CDK at the −40% "any moon" rate.

**Roboscopes rounds up.** Anything over 3,600 s of imaging "will be charged for the next full hour" ([Roboscopes memberships](https://www.roboscopes.com/store-a/membership/memberships-3)). Its €100/year Gold membership cuts the rate to 14 tokens/h. By my arithmetic that pays off only after roughly 15–20 hours a year.

### The same telescopes are sold at very different prices

Several Telescope Network units match Insight Observatory units in site, optics, camera and mount. For example, USA1 is AFIL-6 (a 300 mm f/3.8 with an ASI2600MM DUO at Pie Town), and CHINA1 is AFIL-30. Insight lists Telescope Network as a partner ([Telescope Network scopes](https://www.telescopenetwork.it/ourscopes/); [Insight](https://www.insightobservatory.com/p/access-telescopes.html)). The same hardware therefore costs either a flat €50 a month or USD 0.45–1.10 per minute. There is no reason to pay Insight's per-minute rates for a unit that Telescope Network also offers. One catch: Telescope Network shares non-private sessions with other subscribers, and private sessions cost €50 for five ([Telescope Network](https://www.telescopenetwork.it/)).

### iTelescope looks expensive, but its free time is the real offer

iTelescope bills in **USD only**, on **28-day cycles**. That means thirteen charges a year, so Plan-40 costs about **USD 520/year**, not 480 ([iTelescope plan data](https://go.itelescope.net/info.aspx)). One point is worth USD 1. On the 17-inch T21 in Utah, a Plan-40 member pays about 104 points for 2 hours of session time, or 152 points for 2 hours of open-shutter exposure. So 40 points buy only about 46 session-minutes or 31 exposure-minutes ([iTelescope support 222670](https://support.itelescope.net/support/solutions/articles/222670-how-much-does-each-telescope-cost-to-use-)).

The real value is the free time:

- **Free live sessions:** unlimited 30-minute live sessions on two telescopes. T68 is a RASA 11 with a colour camera in Utah. T33 is a 12.5-inch RCOS with a mono CCD at Siding Spring ([iTelescope free telescopes](https://www.itelescope.net/telescope-rates-free)).
- **Free full-moon week:** "All Telescopes at No Cost for one week during full moon period", subject to an acceptable-usage policy. The same page also says "10 days" elsewhere ([iTelescope Full Moon](https://www.itelescope.net/telescope-full-moon)).
- **Points that last:** points roll over between cycles and stay valid for a year after you cancel. But both using them and reaching the FTP server need an active subscription ([iTelescope support 142963](https://support.itelescope.net/support/solutions/articles/142963-what-happens-to-my-unused-monthly-points-)).
- **Free trial:** the plans page also advertises "Try iTelescope for free. No credit card is required", with no terms stated ([iTelescope standard plans](https://www.itelescope.net/standard-plans)).

A caveat on per-telescope rates: iTelescope's current rate app returned an error when checked. The rates above come from a table marked "Last rate review: Feb 2022". That table does exactly reproduce an August 2026 worked example for T21 ([iTelescope plan data](https://go.itelescope.net/info.aspx)).

### Tax, currency and the expensive end

Tax treatment is mostly unstated:

- Roboscopes says it charges no VAT to buyers outside the UK ([Roboscopes prices](https://www.roboscopes.com/store-a/prices)).
- SkyGems is run by an Italian company, but its pages do not say whether VAT is included.
- iTelescope, Slooh, Telescope Network and Turismo do not mention VAT at all.

Budget a margin for VAT and for card currency-conversion fees on USD services.

At the top end, real-time rigs cost hundreds a month:

- First Light Optics' remote observatory in Spain cost "from £349/month" in its 2023 review ([Sky at Night](https://skyatnightmagazine.com/reviews/first-light-optics-remote-observatory)).
- Roboscopes rents whole systems for €500–550/month ([Roboscopes rentals](https://www.roboscopes.com/store-a/rental-prices)).
- Hosting your own rig runs USD 99–650/month on 12-month terms, before buying the rig ([Roboscopes Pie Town](https://www.roboscopes.com/location/new-mexico/pie-town); [SRO](https://www.sierra-remote.com/)).

The one cheap real-time rental is **Starfront's Seestar**: USD 99/month for an S30 Pro in Texas, month to month, controlled "live from the Seestar app" ([Starfront](https://starfront.space/collections/telescope-rental)).

## Free telescope time exists, but you earn it with a science case

### AAVSOnet: the best science value for an individual

AAVSOnet is the robotic network of the AAVSO, the American Association of Variable Star Observers. It gives the most capable free time open to an unaffiliated adult. The rule is that "you must be a member of the AAVSO in good standing in order to receive telescope time" ([AAVSO proposal guide](https://archive.aavso.org/index.php/node/74989)). Membership costs about USD 95–105 a year; AAVSO's own pages conflict, and aavso.org blocked automated fetching ([AAVSO become a member](https://wp-live.aavso.org/become-a-member/); [AAVSO product page](https://aavso.org/product/1)). A proposal asks for:

- the target's J2000 coordinates;
- its V-magnitude range;
- comparison stars with standard photometry;
- a time window;
- a short scientific or educational summary.

Volunteers then queue the targets into ACP, and "images are calibrated and uploaded directly to your AAVSO VPhot account" ([AAVSO BSM section](https://www.aavso.org/index.php/node/65467)).

Every proposal on the public list from July to December 2026 shows "Allocated" ([AAVSOnet proposals](https://apps.aavso.org/aavsonet/)). Examples include:

- #745: "Transit timing of ExoClock" targets.
- #751: a TOI-6201 exoplanet light curve.
- #709: nightly BVRI imaging of supernova 2026qf.
- #755: the eclipsing binary KL Cep.

The telescopes carry real photometric filters:

| Telescope | Site | Optics | Field / scale | Filters | Status, Dec 2026 |
|---|---|---|---|---|---|
| [DBO40](https://apps.aavso.org/aavsonet/detail/dbo40/no/) | Arizona | 16-inch, described as "Exoplanet" | 0.6″/px | UBVRI | Producing |
| [DSO35](https://apps.aavso.org/aavsonet/detail/dso35/no/) | West Texas | 13.8-inch f/3 | 2°×1.3° | B, V + Sloan | Producing |
| [BSM_S](https://apps.aavso.org/aavsonet/detail/bsm_s/no/) and two northern twins | Australia; New Hampshire, New Mexico | 7-inch Takahashi E180 | 77′ | BVRI + Sloan; for bright stars | BSM_S offline until 14 Dec |
| [MPO61](https://apps.aavso.org/aavsonet/detail/mpo61/no/) | Texas | 24-inch | — | Standard set | Offline |
| [OC61](https://apps.aavso.org/aavsonet/detail/oc61/no/) | New Zealand | 24-inch | — | Standard set | Offline |

### Liverpool Telescope's PATAG scheme: free, small and selective

PATAG gives amateur and semi-professional astronomers "a _limited_ amount" of time on the 2-m-class Liverpool Telescope on La Palma, at no charge ([PATAG](https://telescope.livjm.ac.uk/PropInst/Alloc/PATAG)). You apply by plain-text email with a reason of up to 500 words. Two warnings on the page set expectations:

- "Requests for more than an hour or two of telescope time are also likely to be rejected."
- Requests made "for no other reason than 'I'd like to have a go'" will probably be rejected.

Awards were 65 h in semester 26A and 45 h in 26B. Most of it, 55 h and 35 h, went to a single comet and asteroid astrometrist. That says what kind of case wins.

### LCO: the only API-first network, but hard for an individual to get time on

LCO is the only programme here built API-first. Its education scheme, Global Sky Partners, is free but aimed at organisations. "Individual astronomical societies are generally not expected to apply", groups under about 20 people are pointed to existing programmes, and pilot partners get "at most 10 hours" ([LCO GSP](https://lco.global/education/partners/becoming-global-sky-partner/)). No 2026 statement on selling time to individuals was found.

Its archive, however, is a gift to a Python user:

- **Anonymous access:** 1,000 API calls a day without an account ([LCO developer docs](https://developers.lco.global/)).
- **Three reduction levels:** raw (0), quicklook (11) and final (91).
- **Rich final frames:** the final BANZAI pipeline frames carry a bad-pixel mask, an uncertainty array and a source catalogue ([LCO BANZAI](https://lco.global/observatory/data/BANZAIpipeline/)).
- **Public education data:** data taken for education are public immediately ([LCO archive](https://lco.global/observatory/data/archive)).

### Smaller free routes

The remaining free routes are small, restricted or uncertain:

- **MicroObservatory:** a 6-inch telescope with a 650×500 CCD and a fixed menu of bright targets; FITS arrive the next day ([MicroObservatory](https://mo-www.cfa.harvard.edu/OWN/about.html)).
- **NASA Exoplanet Watch:** one archived transit dataset every 48 hours, for a randomly assigned planet ([Exoplanet Watch](https://science.nasa.gov/citizen-science/exoplanet-watch/how-to-contribute/data-checkout/)).
- **ExoClock:** gives a free, personalised transit schedule for the ESA Ariel mission, but you supply the telescope ([ExoClock](https://www.exoclock.space/)).
- **Burke-Gaffney Observatory:** a free CDK24 in Halifax, Canada, run through chat commands, with priority to its own students ([BGO](https://observatory.smu.ca/bgo-useme)).
- **Open University telescope.org:** opens in week four of a free OpenLearn course ([telescope.org](https://www.telescope.org/)).
- **Schools' Observatory "Explorer" account:** open to anyone, but "full access" is reserved for educators ([Schools' Observatory](https://www.schoolsobservatory.org/register)).
- **Skynet Global Observatory:** has a "Create Account" button and promises more than 100 telescopes onboarding through 2029, with no prices yet ([Skynet GO](https://skynetgo.org/)).

## Claude can plan, write and fetch everywhere, but submit almost nowhere

### Queue versus real-time

Remote observing comes in two modes:

- **Queue:** you hand over a target with constraints such as airmass, Moon distance and time window, and a scheduler runs it unattended when conditions allow.
- **Real-time:** you drive the telescope live during a booked slot.

Most budget services are queues. Roboscopes is the extreme case: "Can I book my imaging run at a specific time? This is not how Roboscopes works", and delivery takes "anything from 7-28 days" ([Roboscopes FAQ](https://www.roboscopes.com/more/faq-s); [Roboscopes memberships](https://www.roboscopes.com/store-a/membership/memberships-3)). SkyGems "wait[s] for the right night" unless you pay +30% to pin a time ([SkyGems](https://www.skygems-observatories.com/)). Real-time control at hobby prices means iTelescope's live sessions, Slooh's 5–10-minute missions ([Slooh support](https://support.slooh.com/astronomer-membership)), or a smart telescope. For someone who has never operated a telescope remotely, a queue is the gentler start: the only skill needed is choosing target, filters and sub-exposure lengths.

### What Claude can do at each service

The useful split for an AI assistant is between preparing a request, submitting it and retrieving the data.

| Service | What Claude can prepare from a terminal | How the request is submitted | How data comes back |
|---|---|---|---|
| LCO (needs an allocated proposal) | JSON request groups, validated before sending | REST API: `POST /api/requestgroups/` | Archive API (raw and reduced) |
| Owned Seestar | Goto, schedules, mosaics, exposures | Alpaca or seestar_alp; its MCP server asks for confirmation before physical actions | Files over the local network |
| iTelescope | Plain-text ACP plans, including MPC one-line orbital elements | Upload or launch in the web UI | FTP |
| SkyGems | Target, filter and exposure values | Web planner | FTP / WebDAV |
| Roboscopes | Target, filter and sub-exposure values (300 s maximum per sub) | Web booking form | WebDAV (link live for 2 weeks to 28 days) |
| AAVSOnet | Proposal text, comparison stars, time window | Web proposal; volunteers enter it into ACP | VPhot (no API confirmed) |
| PATAG | Email text | Email | FITS plus JPEG previews |
| BGO | Text commands | Email, Mastodon or other chat | Not checked |
| Slooh, Insight, Telescope Network, Turismo | Values to paste | Web app, web portal or WhatsApp | Browser; method mostly unstated |

**iTelescope's plan files are the closest any commercial service comes to machine-readable requests.** "Plan files are text files": lines are "#" directives, target lines or ";" comments, run by a "highly modified version of ACP" ([iTelescope support 143037](https://support.itelescope.net/support/solutions/articles/143037-how-do-i-write-my-own-scripts-or-plans-to-control-the-telescopes-)). For a minor planet, the plan is a handful of directives (`#count 5`, `#interval 180`, `#filter Luminance`), then the MPC one-line elements, then `#shutdown`. iTelescope's own plan generator "doesn't handle comets and asteroids" ([iTelescope support 142929](https://support.itelescope.net/support/solutions/articles/142929-how-can-i-image-comets-or-asteroids-)), so that is exactly where Claude adds value. iTelescope's rule of thumb for booking length is 20 minutes, plus total exposure, plus 1 minute per frame ([iTelescope support 222670](https://support.itelescope.net/support/solutions/articles/222670-how-much-does-each-telescope-cost-to-use-)). Claude can compute that from the plan it just wrote.

**LCO shows what AI-operated observing could look like everywhere.** Authentication is by API token. There are endpoints to validate, submit and cancel request groups, and to query airmass, telescope availability and contention. Submitted requests "cannot be edited ... but they can be canceled". Python examples are on GitHub ([LCO developer docs](https://developers.lco.global/)). A Burke-Gaffney request is a plain-text command sent by email or Mastodon, so it could in principle be scripted ([BGO](https://observatory.smu.ca/bgo-useme)).

### Keep a human on the submit button

None of the services' terms of use were checked for clauses on automation. Driving their web forms with a browser-automation tool is technically possible but undocumented, and it could breach those terms. The safer pattern is the one the community Seestar controller already uses: Claude prepares everything, and "physical actions ... always require your explicit confirmation" ([seestar_alp](https://github.com/smart-underworld/seestar_alp)). The human click is a cheap safeguard against a mistyped coordinate burning paid hours.

## Filters, MPC codes and uptime separate science services from picture shops

### What each kind of science needs

Each kind of science places a different demand on a service:

- **Exoplanet transits** need 2–5 hours of continuous photometry at a fixed time, with timestamps you can trust.
- **Variable stars** need standard passbands, such as Johnson–Cousins B, V, Rc, Ic or Sloan g′r′i′, so your magnitudes compare with catalogues and other observers. LRGB imaging filters are not standardised.
- **Asteroid astrometry** needs a fine image scale, plus a Minor Planet Center observatory code under which to submit positions.

### How the paid services measure up

**iTelescope is the strongest commercial option for science.** Johnson–Cousins filters sit on T5, T11, T18, T21, T24, T30, T32 and T72. Its sites carry MPC codes U94 (Utah), U69 (California), Q62 (Siding Spring), X07 (Chile) and I89 (Nerpio, Spain) ([iTelescope spec sheet](https://docs.google.com/spreadsheets/d/1jZWkkjewOuyNC9YzQ8y2d0pO1e4T7EBeysmQMPBVSOk/)). Member tutorials cover asteroid discovery, variable stars and exoplanets ([iTelescope support](https://support.itelescope.net/support/solutions)). Experienced users have raised quality problems on the SkyTools forum:

- In March 2023, calibration files for the Utah telescopes dated from 2020.
- T72's measured gain was 0.69 e⁻/ADU against a listed 6.0.
- In February 2023, a bug stopped Paramount-mounted telescopes from tracking at orbital rates.

([Skyhound forum](https://skyhound.com/forums/syndication.php?fid=31)). Check calibration-frame dates before trusting the library.

**Slooh Advanced is science-ready on paper.** It offers calibrated FITS, Bessel and Johnson–Cousins filters on CDK17/20s, MPC codes G40, W88 and E62, and an "MPC Astrometry Quest" that leads to submission rights ([Slooh amateurs](https://slooh.com/amateurs); [Slooh spec PDF](https://vega.slooh.com/docs/Slooh_Observatories_and_Telescope_Specifications_Brief.pdf)). But its 5–10-minute mission slots make a continuous transit series awkward.

**SkyGems suits transits but not standard-band photometry.** Its CDK17 is tagged "exoplanets", has code L81 and a 0.26″/px scale, and per-second billing keeps short exposures cheap. Its filters are LRGB and narrowband only, so it suits differential transit photometry but not standard-band variable-star work without transformations ([SkyGems CDK17](https://skygems-observatories.com/observatory/1/hakos-cdk17)).

**Telescope Network has one photometric unit.** Its FF80 unit USA4 has "Photometric filters". USA1 and USA2 carry codes U95 and U92, and fixed-time sessions are sold ([Telescope Network scopes](https://www.telescopenetwork.it/ourscopes/)).

**Roboscopes is built for pictures.** It has no fixed-time booking, the operator sets binning, comets are imaged with the mount tracking the stars rather than the comet, and no MPC code was found for it ([Roboscopes FAQ](https://www.roboscopes.com/more/faq-s)).

On the free side, AAVSOnet and LCO have full standard filter sets. LCO's 1-m Sinistro cameras, for example, carry UBVRI and a Sloan/Pan-STARRS set ([LCO instruments](https://lco.global/observatory/instruments/)).

### No service documents its timestamps

No service, paid or free, documents GPS-synchronised timestamps in its FITS headers. That matters for transit timing, which is exactly what ExoClock collects. Before submitting a mid-transit time, have Claude check the DATE-OBS and exposure-time conventions on a planet with a well-known ephemeris.

### For pretty pictures, the cheap services suffice

For pretty pictures the picture shops are fine. Roboscopes' Pier 17 works out (my calculation from the published sensor and optics) at about 1.8″/px over 3.1°×2.1°, and Pier 17B at about 15°×10°. Both are nebula and Milky Way instruments, not galaxy-detail scopes ([Roboscopes Pier 17](https://www.roboscopes.com/more/equipment-spain/pier-17)). Telescope Live's free and 1-credit sample datasets remain good practice material for a processing pipeline.

### About one budget telescope in four was offline on 13 December

Live status pages are more informative than reviews. On 13 December 2026:

| Network | Telescopes down | Detail |
|---|---|---|
| Telescope Network | 2 of 16 | In maintenance, one marked "CAM IS BROKEN"; two more were rented out ([status](https://www.telescopenetwork.it/ourscopes/)) |
| SkyGems | 2 of 6 | "Not connected" or "Offline" ([SkyGems](https://www.skygems-observatories.com/)) |
| Insight | 3 of 13 | Offline ([Insight](https://www.insightobservatory.com/p/access-telescopes.html)) |
| AAVSOnet | 3 of 7 | Listed below |

That is **10 of 42 telescopes, about 24%**. This is a one-day snapshot, but it is consistent with a January 2023 BAA forum post in which an experienced observer found "many of [SkyGems'] instruments are offline or broken" and called iTelescope's kit "unreliable" ([BAA forum](https://britastro.org/?p=615217)).

AAVSOnet's three outages each had a stated cause:

- MPO61: offline since 23 October with an RA limit-sensor fault.
- OC61: focuser issues since June.
- BSM_S: offline until 14 December.

Yet the network still logged 66–751 images per telescope per night on 7–11 December ([AAVSOnet operations](https://apps.aavso.org/aavsonet/operations/20261210/3); [MPO61](https://apps.aavso.org/aavsonet/detail/mpo61/no/)).

The two big commercial names carry their own reputational warnings:

- **iTelescope:** in January 2023 it moved its New Mexico telescopes to Utah without prior notice, and in December 2024 the developer of the SkyTools planning software wrote that "keeping up with the constant upheaval at iTelescope has become more than I can handle" ([Skyhound forum](https://skyhound.com/forums/syndication.php?fid=31)).
- **Slooh:** its Trustpilot score is 2.5/5 from five reviews, all one-star. The latest, from February 2026, complains of offline telescopes and refused refunds ([Trustpilot](https://www.trustpilot.com/review/www.slooh.com)).

### Billing as weather insurance

Given this downtime, the billing model is your weather insurance:

- SkyGems' per-second billing puts the risk of cloud on the operator.
- iTelescope's exposure billing does the same.
- Roboscopes' queue waits for good conditions but can take weeks.
- Telescope Live refunds credits under a quality guarantee ([TL credits](https://intercom.help/telescope-live/en/articles/10460869-how-do-credits-work)).

One risk is easy to miss. Several brands share host sites: Hakos in Namibia, Pie Town in New Mexico, Castilléjar in Spain and Swan Reach in Australia. A cloudy night at one site can take out several "different" services at once.

## An owned Seestar buys Claude-driven nights, not depth

### Prices and specifications

New smart telescopes in the EU now start at €430–530. The table shows prices and specifications on 13 December 2026, with VAT included where the shop says so.

| Model | EU price | Aperture / focal length | Scale and field | Scripting route |
|---|---|---|---|---|
| ZWO Seestar S30 Plus | €474 | 30/160 mm | ≈3.7″/px (assumes 2.9 µm pixels; pixel size not published), "3°" | Alpaca not mentioned on its product page; community route only |
| DWARF 3 | €529 | 35/150 mm | ~2.75–3″/px, 3° | Reverse-engineered JavaScript/TypeScript libraries only |
| ZWO Seestar S50 Pro | €999 | 50/260 mm, f/5.2 | 2.30″/px, 2.45°×1.38° | Official ASCOM Alpaca, plus seestar_alp with an MCP server |
| Vaonis Vespera 3 | €1,990 | 50/245 mm | 2.44″/px | A one-star reverse-engineered client, confirmed only on the older Stellina |
| Unistellar Odyssey | ~€1.9–2.4k | 85/320 mm | 34′×45′ | No third-party control |

Sources: [Seestar EU store](https://eu.seestar.com/products.json?limit=250); [ZWO S50 Pro](https://www.zwoastro.com/product/seestar-s50-pro/); [ZWO S30 Plus](https://www.zwoastro.com/product/seestar-s30-plus/); [DWARF 3](https://dwarflab.com/de-de/products/dwarf-3-smart-telescope); [Vaonis](https://vaonis.com/products.json?limit=250); [pyvaonis](https://github.com/DouweM/pyvaonis); [Unistellar EU](https://www.unistellar.com/en-eu); [Unistellar US store](https://shop.unistellar.com/products.json?limit=250). Pixel scales are computed from published pixel sizes and focal lengths.

### Scripting a Seestar

The S50 Pro is the only smart telescope whose maker states that it "supports the open ASCOM Alpaca protocol and connects to third-party astronomy software such as N.I.N.A." ([ZWO S50 Pro](https://www.zwoastro.com/product/seestar-s50-pro/)). Alpaca exchanges REST-style JSON messages, so the official Python client `alpyca` can drive it directly ([ASCOM Alpaca](https://ascom-standards.org/AlpacaDeveloper/Index.htm)).

The community controller **seestar_alp** (v3.4.0, released 2 December 2026) goes further. It wraps goto, schedules, mosaics and file download in a command-line tool and a Python library. It also ships an "MCP server shipped as a Claude Code plugin" that "lets an AI assistant … point, image, and schedule" ([seestar_alp](https://github.com/smart-underworld/seestar_alp)).

The catch is firmware churn. ZWO has tightened third-party access twice:

- **Firmware 7.18** added a challenge-response key. Community tools use an extracted key, and seestar_alp's own notice says "the legality of key use varies by jurisdiction" ([config notice](https://github.com/smart-underworld/seestar_alp/blob/main/device/config.toml.example)).
- **Firmware 10.03**, from late November 2026, encrypts the command channel. The seestar_alp fix was merged on 1 December but is marked "Not verified: Real hardware" ([PR #825](https://github.com/smart-underworld/seestar_alp/pull/825)). An open issue reports the alternative library `seestarpy` failing its handshake on 10.03 ([seestarpy #8](https://github.com/astronomyk/seestarpy/issues/8)).

ZWO's own Alpaca implementation has bugs too. Park and Unpark move the arm "to an unspecified position", and the telescope clock does not update from N.I.N.A. ([ZWO forum](https://bbs.zwoastro.com/d/25506-seestar-alpaca-settings); [ZWO forum](https://bbs.zwoastro.com/d/25916/3)). A clock you cannot set is a direct hazard for transit timing.

The practical rule is to switch off automatic firmware updates, and to prefer the official Alpaca route on an S50 Pro over the extracted-key route.

### Data and science

**The data are usable but limited.** You can save each frame as FITS, but Siril's official tutorial notes that "the seestar only gives access to light images. Calibration is therefore not possible", and in alt-az mode the field rotates from frame to frame ([Siril](https://siril.org/tutorials/seestar/)). An AAVSO forum post says the app has since gained flat frames and an all-night planning mode ([AAVSO forum](https://forums.aavso.org/t/using-the-zwo-seestar-s50-for-photometry/422)).

The same thread sets realistic expectations:

- Eclipsing binaries with ~1 mag variation "look pretty good after averaging ~4-6 images", but the precision is "certainly not ~0.01 mag level from the city".
- Long-period variables agree with other observers to 0.05–0.1 mag.
- Results should be reported as TG, the green channel of the colour (Bayer) sensor, not as V.
- Equatorial mode on a wedge removes the field-rotation problem for long photometric series.

([AAVSO forum](https://forums.aavso.org/t/using-the-zwo-seestar-s50-for-photometry/422))

For transits, Unistellar's network "routinely measure[s] transit depths of ≳1%" with similar small apertures ([Peluso et al. 2023](https://ui.adsabs.harvard.edu/abs/2023PASP..135a5001P)). Asteroid positions have been measured in Seestar frames with Astrometrica ([AstroBin](https://app.astrobin.com/forum/topic/216550/can-one-do-asteroid-orbit-determination-with-a-seestar-s50)). Owning a telescope also opens the route to your own MPC code: you submit under the placeholder code XXX with a new-code request ([MPC](https://docs.minorplanetcenter.net/mpc-ops-docs/observatory-and-program-codes/observatory-codes/)).

### What owning costs you in depth

My own estimate shows how much depth you give up. Light collected per unit of sky scales with aperture area, so a 432 mm CDK17 gathers (432/50)² ≈ 75 times more than a 50 mm S50 Pro. A suburban sky about 3 mag/arcsec² brighter than a remote dark site needs 10^(0.4×3) ≈ 16 times longer integration for the same broadband signal-to-noise. Together, that is roughly a **thousandfold** gap on faint galaxies and dust. One hour on a rented 17-inch in Namibia is worth something like a thousand suburban Seestar hours on those targets.

The gap shrinks a lot for bright emission nebulae shot through the Seestar's built-in dual-band filter (OIII 30 nm and Hα 20 nm). What the owned telescope offers is unlimited free hours on every clear night, and the experience of operating a telescope yourself, rather than depth.

In money: €999 buys either an S50 Pro or about 30 shutter-open hours on SkyGems' CDK17 at the −40% rate, before any VAT. If you want to try a dark-sky Seestar before buying, Starfront rents one for USD 99 a month. Whether that rental gives raw subframes or allows scripted control was not verified ([Starfront](https://starfront.space/collections/telescope-rental)).

## A three-month path costs about €20 plus USD 140

The path below is ordered so that each step teaches the skill the next one needs. It front-loads free work and spends money only where it buys something the free routes cannot. Full-moon dates come from my own astropy calculation: 24 December 2026, 22 January 2027 and 20–21 February 2027.

| When | Step | Cost | Claude's job | What you end up with |
|---|---|---|---|---|
| Now to early January | Pull public raw (level 0) and BANZAI (level 91) LCO frames of the same field; request an Exoplanet Watch dataset; create a free AAVSO web account and an ExoClock observatory profile; try iTelescope's free trial | €0 | Write the anonymous archive queries; build a ccdproc and photutils pipeline and check it against BANZAI; run EXOTIC | A validated reduction pipeline and a first transit light curve |
| January | First session of your own on SkyGems | €20 | Compute visibility from Hakos (23°14′S), pick sub-exposures, produce values to paste into the planner; pull the FITS over FTP/WebDAV; calibrate | Your own frames from a 17-inch CDK or a wide refractor |
| January to February | Join AAVSO; submit an AAVSOnet proposal for an ExoClock-priority hot Jupiter (DBO40) or an eclipsing binary in BVRI; optionally email PATAG with a short asteroid-astrometry case | ~USD 95–105 | Draft the proposal: coordinates, V range, comparison stars, window, summary; reduce the VPhot images | A standard-band light curve suitable for AAVSO or ExoClock |
| Cycle starting ~15 January (or ~13 February) | One iTelescope Plan-40 cycle covering the full-moon free week | USD 39.95 | Write ACP plans, with MPC elements for a bright asteroid and V/Ic sequences for a variable; compute reservation lengths; pull everything over FTP before cancelling | Photometry and astrometry on photometric-filter CDKs (T21 Utah, T18 Spain, T30/T32 Siding Spring), plus live-operation practice on T33 |
| March | Decide | €0–999 | Either drive a Seestar S50 Pro through Alpaca or seestar_alp, or plan new-moon bursts on Telescope Network (€50/month) or Turismo vouchers | A setup matched to what you enjoyed |

**Why SkyGems first.** Its equipment is documented, its billing is per open-shutter second, it delivers both raw and calibrated frames, and the data can be downloaded with a script. That makes a first session close to risk-free. Turismo's €12 hour is a fine extra if you want a pretty-picture test on the northern sky.

**Why time the iTelescope cycle around the full moon.** The free full-moon week turns a USD 40 subscription into a week on photometric-filter telescopes at MPC-coded sites. Moonlight hurts faint broadband imaging but barely matters for bright-star photometry, astrometry of brighter asteroids, or narrowband. The free T33 sessions are also conveniently timed. By my astropy calculation, Siding Spring's astronomical night in late December runs from about 10:50 to 17:15 UTC, so you can learn real-time operation during the European afternoon. Confirm the free-week dates in iTelescope's announcements before subscribing. Download everything before you cancel, because the FTP server needs an active subscription.

**What to skip:**

- Telescope Live, for sessions of your own: it sells only datasets now.
- Slooh Explorer: PNG only.
- Insight's per-minute rates on units that Telescope Network sells flat.
- Chilescope, until its site is back.
- Hosting or whole-rig rentals, which cost more per year than all of the above combined.

## Conclusion

The bottleneck for AI-assisted remote observing in 2026 is the booking interface, not the telescope. The professional network (LCO) was built API-first. The hobby market is web-form-first, and the only hobby hardware Claude can genuinely drive is a smart telescope whose maker keeps changing the lock. In practice, Claude's leverage sits upstream and downstream of the submit button: planning, request authoring, retrieval, reduction and reporting. All of that carries over to any service. So the most durable investment is a Claude-maintained pipeline (astroplan planning, ACP and JSON request writers, FTP/WebDAV fetchers, ccdproc/photutils reduction, AAVSO/ExoClock/MPC formatters). It outlives whichever company is still in business next year. Two things are worth watching because they could change this: whether Skynet Global Observatory's public accounts come with an API, and whether LCO ever sells time to individuals again.

The other lesson is that for a science-minded beginner, aperture matters less than three dull details: standard filters, an observatory code, and trustworthy timestamps. By that measure a roughly USD 100 AAVSO membership beats most rentals. A free, well-argued email to La Palma can win a 2-m-class telescope. And the shared host sites behind many brands mean that spreading money across several cheap services gives less weather diversity than it appears to. In 2026, the best telescope a hobbyist can get on a tight budget is often a good proposal.
