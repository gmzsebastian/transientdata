"""Passband wavelengths and explicitly published magnitude systems."""

from __future__ import annotations

from . import space

# Warnings that also have to be visible in the flag column of the final table.
TITLE_NOTE = "Table title also describes other data"
CAMERA_NOTE = "Camera not stated, nominal filter values used"
SYSTEMS = {
    "ab": "AB", "abmag": "AB", "vega": "Vega", "vegamag": "Vega", "st": "ST", "stmag": "ST",
}


def wavelength(r):
    if r["passband_class"] != "filtered":
        return "", "no passband"
    fid = r["filter_id"]
    if not r["lambda_eff_A"]:
        return "", "missing"
    proxy = fid.startswith(("Generic/", "SLOAN/", "2MASS/")) or r["filter_basis"].startswith("inferred")
    return r["lambda_eff_A"], "nominal proxy" if proxy else "registry"


def explicit_system(r):
    """The publication's unit takes precedence over a comparison-star catalog."""
    token = r.get("system_pub", "").lower().replace(" ", "")
    return SYSTEMS.get(token)


def infer(r):
    """Fill blanks, retain source_* and system_pub, and record evidence. Idempotent."""
    unit = explicit_system(r)
    if unit and not r.get("magsys_basis", "").startswith("stated"):
        r["mag_sys"], r["magsys_basis"] = unit, "stated_in_table"
        r["system_inference"] = ""
    r["lambda_eff_A"], r["wavelength_basis"] = wavelength(r)
    r.setdefault("system_inference", "")
    return r


# Approximate passband centers in Angstrom for tables with no transmission curves.
OPTICAL = {
    "u": 3551, "g": 4686, "r": 6165, "i": 7481, "z": 8931, "y": 9620,
    "U": 3650, "B": 4450, "V": 5510, "R": 6580, "I": 8060,
    "J": 12350, "H": 16620, "Ks": 21590, "W1": 33526, "W2": 46028,
    "c": 5330, "o": 6790,
}
UVOT = {"UVW2": 1928, "UVM2": 2246, "UVW1": 2600, "U": 3465, "B": 4392, "V": 5468}


def passband(label, telescope, instrument, caption=""):
    """Interpret common filter labels, preserving case and the publishing facility.

    The last value returned is True when an HST or JWST camera had to be assumed.
    """
    import re

    name = label.strip().replace("′", "'").rstrip("'")
    if band := space.find_name(name):
        camera, assumed = space.identify(band, f"{label} {telescope} {instrument}", caption)
        if camera:
            info = (band, f"{camera}.{band}", "filtered", str(space.pivot(f"{camera}.{band}")))
            observatory, _, detector = camera.partition("/")
            if not assumed:
                instrument = instrument or detector.replace("_", "/")
            return info, "AB", telescope or observatory, instrument, assumed
    parts = re.split(r"[_:/\s-]+", name)
    band = parts[-1]
    prefix = name[:-len(band)].rstrip("_:/ -") if band else ""
    context = f"{prefix} {telescope} {instrument}".casefold()
    swift = "swift" in context or "uvot" in context or band.upper() in {"UVW1", "UVM2", "UVW2"}
    if swift:
        band = {"W1": "UVW1", "W2": "UVW2", "M2": "UVM2"}.get(band.upper(), band.upper())
        telescope = telescope or "Swift"
        instrument = instrument or "UVOT"
    else:
        band = {"Rc": "R", "Ic": "I", "K_s": "Ks", "Kshort": "Ks"}.get(name, band)
        band = {"orange": "o", "cyan": "c"}.get(band.casefold(), band)
        if name == "K_s":
            prefix = ""
        if prefix and prefix.casefold() not in {"sdss", "sloan", "johnson", "cousins", "2mass"}:
            telescope = telescope or prefix
    if band.casefold() in {"open", "clear", "unfiltered", "unf"}:
        info = ("Clear", label, "unfiltered", "")
        system = "unknown"
    elif band in (UVOT if swift else OPTICAL):
        family = "Swift/UVOT" if swift else (prefix or "Generic")
        wave = (UVOT if swift else OPTICAL)[band]
        info = (band, f"{family}.{band}", "filtered", str(wave))
        # Swift has no safe default. Assume AB here, and compare with other data at calibration.
        system = "AB" if swift or band in {"u", "g", "r", "i", "z", "y", "c", "o"} else "Vega"
    else:
        info = (label, label, "unknown", "")
        system = "unknown"
    return info, system, telescope, instrument, False
