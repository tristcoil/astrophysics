"""The numbers of README.md, written anew from results.json.

Each function returns the passages of one part of the README exactly as they have to stand there.
``test_physics.py`` looks for them, so a number that changes in the results cannot stay behind in
the text.
"""

from __future__ import annotations


def tens(x: float, step: int = 10) -> str:
    """12345.6 -> '12,350'."""
    return f"{int(x / step + 0.5) * step:,}"


def hundreds(x: float) -> str:
    return tens(x, 100)


def cells(*values: str) -> str:
    """A row of a table."""
    return "| " + " | ".join(values) + " |"


def kelvins(*values: float) -> str:
    return cells(*(tens(v) + " K" for v in values))


def with_error(q: list) -> str:
    return f"{q[0]:,.0f} ± {q[1]:.0f} K"


def thousandths(q: list) -> str:
    """[0.00202, 0.00089] -> '2.0 ± 0.9'."""
    return f"{1e3 * q[0]:.1f} ± {1e3 * q[1]:.1f}".replace("-", "−")


def answers(r: dict) -> list[str]:
    whole, rings, core = r["orion"]["whole nebula, MUSE"], r["orion"]["rings"], r["ngc7009"][
        "inner 4 arcsec, 2016 and 2014"]
    oxygen = r["orion"]["whole nebula, fibres"]["T[O III]"]
    return [
        f"nitrogen gives {tens(whole['T[N II]'])} K, ionized oxygen {tens(oxygen)} K",
        f"{hundreds(rings['T[N II]'][0])} K around the central stars to "
        f"{hundreds(rings['T[N II]'][-1])} K at the",
        f"light of {r['orion']['their density']['discs']} discs",
        f"{hundreds(core['T[N II] raw'][0])} K become {hundreds(core['T[N II]'][0])}",
        f"differ by a factor of {r['ngc7009']['readings, 2016 and 2014']['ADF']:.1f}"]


def orion_map(r: dict) -> list[str]:
    rings, whole = r["orion"]["rings"], r["orion"]["whole nebula, MUSE"]
    fibres = r["orion"]["whole nebula, fibres"]

    def row(name: str, key: str, write, everything: float) -> str:
        return cells(name, write(rings[key][0]), write(rings[key][-1]), write(everything))

    kelvin = lambda t: tens(t) + " K"                                                      # noqa: E731
    return [
        row("Temperature from N⁺", "T[N II]", kelvin, whole["T[N II]"]),
        row("Temperature from S⁺⁺", "T[S III]", kelvin, whole["T[S III]"]),
        row("Temperature from O⁺⁺", "T[O III], fibres", kelvin, fibres["T[O III]"]),
        cells("Electrons per cm³, from S⁺", hundreds(rings["n[S II]"][0]),
              hundreds(rings["n[S II]"][-1]), tens(whole["n[S II]"], 50)),
        row("Blue-green light dimmed by dust", "c", lambda c: f"{10 ** c:.2g} times", whole["c"]),
        row("Oxygen light over hydrogen light", "[O III]/Hb", "{:.1f}".format, whole["[O III]/Hb"])]


def orion_checked(r: dict) -> list[str]:
    slit, maps = r["orion"]["slit of Esteban et al. (2004)"], r["orion"]["our maps over the published ones"]
    ours, raw = slit["MUSE"], slit["their raw lines, our sums"]
    theirs_law, our_law, _ = slit["P9 over theory: their dust law, ours on their light, ours on MUSE"]
    vapour = slit["P10 over P9 against theory: theirs, ours"]
    moved = slit["our slit moved by 3 arcsec"]["T[N II]"]
    faint = maps["5755 against theirs"]["ratio"]
    boxes = r["orion"]["5755, plain sum of light over our fit"]["boxes"]
    slits = r["orion"]["four slits of Hubble, Rubin et al. (2003)"]
    nitrogen, oxygen = slits["N+, Hubble over MUSE"], slits["O++, Hubble over our fibres"]
    return [
        "| Temperature from N⁺ " + kelvins(ours["T[N II]"], raw["T[N II]"]),
        "| Temperature from O⁺⁺ (fibres) " + kelvins(slit["fibres"]["T[O III]"], raw["T[O III]"]),
        "| Temperature from S⁺⁺ " + kelvins(ours["T[S III]"], raw["T[S III]"]),
        "| Electrons per cm³, from S⁺ " + cells(tens(ours["n[S II]"]), tens(raw["n[S II]"])),
        "| Electrons per cm³, from Cl⁺⁺ " + cells(tens(ours["n[Cl III]"]), tens(raw["n[Cl III]"])),
        f"keeps {vapour[1]:.0%} of its due strength in our spectra and only {vapour[0]:.0%} in theirs",
        f"between {tens(moved[0])} and {tens(moved[1])} K",
        f"numbers give {tens(slit['T[S III] of their lines, their dust law, our atoms'])} K",
        f"keeps only {theirs_law:.0%} of its due strength, with ours {our_law:.0%}",
        f"ours are {1 - maps['T[N II]'][0]:.0%} lower",
        f"{1 / faint[-1] - 1:.0%} more light in it than we find", f"{1 / faint[0]:.1f} times as much",
        f"light in {boxes} large boxes",
        f"from N⁺ is {100 * min(nitrogen):.0f}–{max(nitrogen):.0%} of ours at the same places, the one from "
        f"O⁺⁺ {100 * min(oxygen):.0f}–{max(oxygen):.0%}"]


def bright_bar(r: dict) -> list[str]:
    bar = r["orion"]["Bright Bar"]
    before, behind = bar["light of O++ 12 arcsec before and behind"]
    nitrogen, sulphur = (-q for q in bar["brightest at, N+ and S+"])
    dens = [hundreds(q) for q in bar["density before, at its peak, behind"]]
    low_n, high_n, _ = bar["lowest just before and highest near the front"]["T[N II]"]
    low_s, high_s, _ = bar["lowest just before and highest near the front"]["T[S III]"]
    return [
        f"falls to {behind / before:.0%} between", f"peak {nitrogen:.1f}″ and {sulphur:.1f}″ before",
        f"from {dens[0]} to {dens[1]} electrons per cm³, then drops to {dens[2]}",
        f"from {tens(low_n)} to {tens(high_n)} K for N⁺ and from {tens(low_s)} to {tens(high_s)} K for S⁺⁺"]


def discs(r: dict) -> list[str]:
    test, dens, light = (r["orion"][q] for q in ("evaporating discs", "their density", "their own light"))
    alone, radio = test["stars without a disc"], dens["radio over ours"]
    high = "hotter than 95% of random places"
    beside = light["177-341W"]["nebula's density"]
    return [
        f"tested {test['tested']} discs", f"**{test[high]} of them read hotter",
        f"By chance it would be {test['expected by chance']:.0f}.", f"({alone[high]} of {alone['tested']})",
        f"| 167-317 | {light['167-317']['density'] / 1e6:.1f} million |",
        f"| 177-341 | {tens(light['177-341W']['density'], 10_000)} |",
        f"| 182-413 | {tens(light['182-413']['density'], 10_000)} |",
        f"only about {hundreds(beside)}", f"power −{-dens['slope']:.2f} ± {dens['slope error']:.2f}",
        f"densities are {radio['median']:.1f} times ours",
        f"give or take {10 ** radio['scatter (dex)'] - 1:.0%}"]


def hot_core(r: dict) -> list[str]:
    core, fed = (r["ngc7009"][q] for q in ("inner 4 arcsec, 2016 and 2014",
                                           "nitrogen: how much of 5755 is recombination"))
    return [
        f"climbs to {hundreds(core['T[N II] raw'][0])} K",
        f"makes up {core['fed share'][0]:.0%} of the line", f"{fed['boxes']} patches of the nebula",
        f"{fed['b']:.3f} ± {fed['b_err']:.3f} times",
        f"says {fed['theory']['2000']:.2f} to {fed['theory']['4000']:.2f} for",
        f"scatter by {fed['scatter without']:.0%}; with both, by {fed['scatter']:.1%}",
        f"core reads {hundreds(core['T[N II]'][0])} K"]


def five_thermometers(r: dict) -> list[str]:
    shell = r["ngc7009"]["readings, 2016 and 2014"]
    return [
        "| N⁺, the same, corrected " + kelvins(*shell["T[N II]"]),
        "| S⁺⁺, the same " + kelvins(*shell["T[S III]"]),
        "| Hydrogen: the step in its continuous light " + kelvins(*shell["T(Paschen jump)"]),
        "| Helium catching electrons " + kelvins(*shell["T(He I)"])]


def oxygen_twice(r: dict) -> list[str]:
    n = r["ngc7009"]
    return [
        f"**{n['readings, 2016 and 2014']['ADF']:.1f} times** as many",
        f"{n['rings']['ADF'][0]:.1f} near the star",
        f"falls from {n['rings']['O++ recombination'][0] * 1e5:.0f} to",
        f"We find {n['ADF in the field of Tsamis et al. (2008)']:.1f}."]


def two_ideas(r: dict) -> list[str]:
    n = r["ngc7009"]
    even, gases = (n["two explanations"][q] for q in ("fluctuations", "two gases"))
    cold, adf = gases["30.0"]["2000.0"], n["readings, 2016 and 2014"]["ADF"]
    tried = [gases[helium][t]["T[O III]"] for helium in ("10.0", "30.0")
             for t in ("1000.0", "2000.0", "4000.0")]
    asked, seen = n["uneven temperature: asked for and seen (rms)"]
    fed = n["nitrogen: how much of 5755 is recombination"]
    return [
        f"spread of **{asked:.0%}** (t² = {even['t2']:.3f}) around {tens(even['T0'])} K",
        f"differ by a factor of {even['ADF']:.1f}, not {adf:.1f}",
        f"makes up {cold['mass share']:.1%} of", f"with {tens(cold['metals'])} times the metals",
        f"a spread of **{seen:.1%}**", f"read {hundreds(min(tried))} to {hundreds(max(tried))} K",
        f"Our own factor of {fed['b']:.3f} in", f"theory asks for {fed['theory']['10000']:.2f}"]


def ring_pictures(r: dict) -> list[str]:
    oxygen, box = r["ring"]["rings"]["T[O III]"][0], r["ring"]["slit of the WEAVE spectra"]["ours"]
    return [
        f"from {hundreds(max(oxygen))} K inside", f"to {tens(min(oxygen))} K at its bright rim",
        f"we get {tens(box['T[O III]'])} K", f"we {tens(box['T[N II]'])} K"]


def ring_noise(r: dict) -> list[str]:
    fine, published = r["ring"]["fine structure, O++"], dict(r["ring"]["fine structure, published"])
    same, other = ([q * 1e3 for q in (fine[k][3], fine[k][0], *fine[k + " rise"])]
                   for k in ("same pixels", "other pixels"))
    return [
        f"noise | {published[0.63]:.1f} | {published[0.08]:.1f} | {published[0.08] - published[0.63]:.1f} |",
        "twice | {:.1f} | {:.1f} | {:.1f} ± {:.1f} |".format(*same),
        "detector | {:.1f} | {:.1f} | **{:.1f} ± {:.2f}** |".format(*other),
        f"about {fine['electrons'][0]:.0f} electrons"]


def molecules(r: dict) -> list[str]:
    one, two = (r["ring"]["JWST spectra"][q] for q in "12")
    images = [q["Hubble at the same spot"]["T[O III]"] for q in (one, two)]
    return [
        "| Most of the H₂ " + cells(with_error(one["H2 warm (K)"]), with_error(two["H2 warm (K)"])),
        f"| The rest ({one['hot share']:.0%} and {two['hot share']:.0%}) "
        + kelvins(one["H2 hot (K)"][0], two["H2 hot (K)"][0]),
        "from S⁺⁺ " + cells(*(f"{tens(q['T[S III]'][0])} ± {tens(q['T[S III]'][1])} K" for q in (one, two))),
        "images " + kelvins(*images)]


def layers_and_knots(r: dict) -> list[str]:
    peak, knots = r["ring"]["layers peak at (arcsec)"], r["ring"]["knots"]
    share = [r["ring"]["JWST spectra"][q]["share of the named light in Webb's images"] for q in "12"]
    pure = {name: [f"{q[name]:.0%}" for q in share] for name in peak}
    at = {limit: {q: knots[q][i] for q in ("peaks", "dips", "scrambled")}
          for i, limit in enumerate(knots["threshold"])}
    return [
        "S³⁺ peaks at {F1000W:.0f}″, Ne⁺⁺ at {F1500W:.0f}″ and H₂ at {F212N:.0f}″".format(**peak),
        f"At {peak['F1130W']:.0f}″ follow warm dust", "{} and {} come from Ne⁺⁺".format(*pure["F1500W"]),
        "{} and {} from H₂".format(*pure["F212N"]), "less pure ({} and {})".format(*pure["F1000W"]),
        "PAH make up only {} and {} of".format(*pure["F1130W"]), f"we count {hundreds(at[3]['peaks'])} peaks",
        f"times {hundreds(at[6]['peaks'])}, above", f"above 15 times {tens(at[15]['peaks'])}",
        f"It has {hundreds(at[3]['scrambled'])} peaks",
        f"there are {at[10]['peaks']:,} bright peaks and only {at[10]['dips']} dark dips",
        f"picture has {at[10]['scrambled']} peaks"]


def missing_atoms(r: dict) -> list[str]:
    missed, ring = r["orion"]["oxygen missed"], r["ring"]["fine structure, O++"]["other pixels"][0]
    images = missed["with the t2 of O'Dell et al. (2003)"]
    fibres = 1e3 * r["orion"]["real spread on the sky"]["T[O III], fibres"]["t2"]
    slits = r["orion"]["four slits of Hubble, Rubin et al. (2003)"]
    points, same = slits["plotted points"], slits["N+ with MUSE at the same places"]
    jumps, repeats = slits["jumps against brightness"], [
        slits["scatter between visits (K)"][f"slit {s}, N+"] for s in (1, 2)]
    trios = {k: [tens(q[k]) for q in repeats] for k in repeats[0]}
    drawn = {k: q["t2"] / q["published"][1] for k, q in points.items()}
    rows = []
    for ion, name in (("N+", "N⁺"), ("O++", "O⁺⁺")):
        q = [points[f"{slit}, {ion}"] for slit in same]
        rows += [cells(name + ", as published", *(f"{1e3 * v['published'][1] + 1e-9:.1f}" for v in q)),
                 cells(name + ", shared by neighbouring points",
                       *(thousandths(v["shared by neighbours"]) for v in q))]
    alone, density = (1e3 * same["slit 2"][k] for k in ("t2, MUSE", "t2, MUSE, own density"))
    return rows + [
        cells("N⁺, shared with MUSE", *(thousandths(v["shared by both"]) for v in same.values())),
        f"on the sky | {fibres:.1f} | {missed['with the spread seen on the sky']:.2f} |",
        f"et al. 2003) | 7.9 | {images:.2f} |",
        f"et al. (2004) | 22 | {missed['with the t2 of Esteban et al.']:.2f} |",
        f"we see on the sky | {1e3 * ring:.1f} | {r['ring']['oxygen missed']:.2f} |",
        f"and got {missed['oxygen discrepancy of Esteban et al.']:.2f} times more",
        f"falls from {alone:.1f} to {density:.1f}",
        f"let {slits['share of a real jump that MUSE would show']:.0%} of each real jump through",
        "real part of the jumps is {:.0f} ± {:.0f}%".format(
            *(100 * q for q in slits["real part of the jumps, all slits"])),
        "power {:.1f} ± {:.1f} for N⁺ and {:.1f} ± {:.1f} for O⁺⁺".format(
            *jumps["N+"]["power"], *jumps["O++"]["power"]).replace("-", "−"),
        f"about {slits['share of the sky that two visits had in common']:.0%} of the sky in the slit was",
        "scatter by {} and {} K from visit to visit".format(*trios["if the jumps are real"]),
        "noise, by {} and {} K. The team found {} and {} K".format(
            *trios["if they are noise"], *trios["found"]),
        "gives only {:.0f}0% of the scatter between visits".format(10 * sum(
            q["noise estimated from the spectra"] / q["found"] for q in repeats) / len(repeats)),
        f"the published values within {max(abs(drawn[k] - 1) for k in drawn if 'slit 1' not in k):.0%}",
        f"together leave {thousandths(slits['O++ shared by neighbours, all slits'])}, close to the "
        f"{fibres:.1f} of our fibres"]


def checks_and_caveats(r: dict) -> list[str]:
    n, orion = r["ngc7009"], r["orion"]
    shell, core = n["readings, 2016 and 2014"], n["inner 4 arcsec, 2016 and 2014"]
    slit, fang = orion["slit of Esteban et al. (2004)"]["summary"]["Orion, MUSE"], n[
        "lines over those of Fang & Liu (2011)"]
    guess = n["T[N II] and fed share in the shell, T[N II] in the inner 4 arcsec, for recombining gas at"]
    atoms = n["T[S III] with other atomic data"]
    slits = orion["four slits of Hubble, Rubin et al. (2003)"]
    ours = [1 / q for q in slits["N+, Hubble over MUSE"] + slits["O++, Hubble over our fibres"]]
    return [
        f"{slit['lines']} lines in Orion (Esteban et al. 2004) | {slit['median']:.2f} "
        f"(middle two thirds: {slit['16%']:.2f}–{slit['84%']:.2f}) |",
        f"{fang['lines']} lines in the Saturn Nebula (Fang & Liu 2011) | {fang['median'] + 1e-9:.2f} "
        f"({fang['16%']:.2f}–{fang['84%']:.2f}) |",
        f"reads {tens(min(atoms))} to {tens(max(atoms))} K instead of {tens(shell['T[S III]'][0])} K",
        f"would read {tens(guess['2000'][0])} K instead of {tens(shell['T[N II]'][0])} K, at 8,000 K only "
        f"{tens(guess['8000'][0])} K",
        f"most {hundreds(guess['2000'][2] - guess['2000'][0])} K hotter than the shell, not "
        f"{hundreds(core['T[N II] raw'][0] - shell['T[N II] raw'][0])} K",
        f"up to {orion['stars against Gaia']['largest correction']:.0f}″ off",
        f"(Rubin et al. 2003) | {min(ours):.2f}–{max(ours):.2f} |"]


PARTS = {"the answers": answers, "section 2": orion_map, "section 3": orion_checked,
         "section 4": bright_bar, "section 5": discs, "section 6": hot_core,
         "section 7": five_thermometers, "section 8": oxygen_twice, "section 9": two_ideas,
         "section 10": ring_pictures, "section 11": ring_noise, "section 12": molecules,
         "section 13": layers_and_knots, "section 14": missing_atoms,
         "checks and caveats": checks_and_caveats}
