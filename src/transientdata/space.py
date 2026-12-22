"""HST and JWST imaging filters. Pivot wavelengths and Vega zero points.

Source: SVO Filter Profile Service, https://svo2.cab.inta-csic.es/theory/fps/
(Rodrigo et al. 2012, Rodrigo & Solano 2020), retrieved 2026-12-22. SVO computes the HST
bandpasses with STScI's stsynphot and takes the JWST throughputs from STScI's JWST
documentation. SVO profiles used: WFC3_UVIS1, WFC3_IR, ACS_WFC, ACS_HRC, ACS_SBC,
WFPC2-WF, NIRCam2025, NIRISS and MIRI. Ramp, polarizer, grism and coronagraph elements are
left out, and so is WFPC2 F953N, whose listed pivot (6973 A) contradicts its name. WFC3 values
agree with WFC3 ISR 2021-04 (F814W: pivot 8039.1 A, AB - Vega 0.428).

ST magnitudes convert as AB = ST - 5 log10(pivot in Angstrom) + 18.692
(WFC3 Data Handbook, section 9.1.1).
"""

from __future__ import annotations

import math
import re

# Camera -> filter -> (pivot wavelength in Angstrom, flux density of a zero Vega magnitude in Jy).
# When a filter exists on several cameras and the paper names none, the first one listed here
# supplies the nominal values.
FILTERS = {
    "HST/WFC3_UVIS": {
        "F218W": (2225.2, 780.96), "FQ232N": (2327.0, 776.49), "F225W": (2371.1, 803.24),
        "FQ243N": (2420.5, 778.29), "F275W": (2709.3, 927.75), "F280N": (2796.9, 920.07),
        "F300X": (2820.0, 997.26), "F336W": (3354.4, 1241.9), "F343N": (3435.2, 1276.3),
        "F373N": (3730.1, 1625.9), "FQ378N": (3792.4, 2379.4), "FQ387N": (3873.6, 3416.2),
        "F390M": (3897.2, 3385.7), "F390W": (3923.7, 3022.9), "F395N": (3955.2, 3779.9),
        "F410M": (4108.8, 4261.9), "FQ422M": (4219.2, 4589.7), "F438W": (4326.2, 4225.7),
        "FQ436N": (4367.4, 3793.6), "FQ437N": (4371.3, 4078.1), "F467M": (4682.2, 4219.7),
        "F469N": (4688.2, 4232.7), "F475W": (4773.1, 4001.4), "F487N": (4871.4, 3078.8),
        "FQ492N": (4933.5, 3874.1), "F475X": (4940.7, 3827.9), "F200LP": (4972.0, 2399.2),
        "F502N": (5009.8, 3954.6), "FQ508N": (5091.1, 3899), "F555W": (5308.4, 3726.5),
        "F547M": (5447.5, 3641.7), "FQ575N": (5756.9, 3439.8), "F350LP": (5873.9, 3148.3),
        "F606W": (5889.2, 3362.6), "FQ619N": (6198.4, 3186.5), "F621M": (6218.9, 3161.2),
        "F625W": (6242.6, 3159), "F631N": (6304.2, 3128.5), "FQ634N": (6349.3, 3085.7),
        "F645N": (6453.4, 3032.3), "F656N": (6561.5, 2124.6), "F657N": (6566.6, 2688.8),
        "F658N": (6585.6, 2618.2), "F665N": (6655.9, 2900.6), "FQ672N": (6717.1, 2921),
        "FQ674N": (6730.6, 2913.9), "F673N": (6766.0, 2896.5), "F689M": (6876.8, 2798.6),
        "F680N": (6877.6, 2848.2), "FQ727N": (7275.8, 2670.7), "F600LP": (7468.1, 2671),
        "FQ750N": (7502.4, 2578.9), "F763M": (7614.4, 2536.7), "F775W": (7651.4, 2531.8),
        "F814W": (8039.0, 2446.3), "F845M": (8439.1, 2277), "FQ889N": (8892.3, 2246.7),
        "FQ906N": (9057.9, 2249), "F850LP": (9176.1, 2227.6), "FQ924N": (9247.7, 2097.7),
        "FQ937N": (9372.7, 2332), "F953N": (9530.9, 2045.4),
    },
    "HST/ACS_WFC": {
        "F435W": (4329.8, 4036.4), "F475W": (4746.9, 4004.4), "F502N": (5023.0, 3942.9),
        "F555W": (5361.0, 3662.2), "F550M": (5581.4, 3554.7), "F606W": (5921.9, 3351.1),
        "F625W": (6311.8, 3113.9), "F658N": (6584.0, 2580.3), "F660N": (6599.5, 2791),
        "F775W": (7693.5, 2516.5), "F814W": (8045.5, 2440.7), "F892N": (8915.0, 2286.5),
        "F850LP": (9031.5, 2232.9),
    },
    "HST/WFPC2": {
        "F160BW": (1506.8, 423.32), "F122M": (1705.2, 247.3), "F157W": (1729.8, 486.87),
        "F170W": (1828.9, 656.84), "F185W": (1968.5, 742.11), "F218W": (2203.4, 780.2),
        "F255W": (2599.4, 868.87), "F300W": (2984.5, 1074.2), "F336W": (3344.1, 1240.6),
        "F343N": (3426.9, 1281.2), "F375N": (3732.3, 1652.6), "F390N": (3888.3, 3427.5),
        "F380W": (3982.3, 3248.1), "F410M": (4087.8, 4189.4), "F439W": (4311.5, 4202.1),
        "F437N": (4369.2, 3977.3), "F450W": (4556.2, 3964.7), "F467M": (4669.9, 4223.3),
        "F469N": (4694.4, 4229.7), "F487N": (4865.2, 2659.8), "F502N": (5012.4, 3949.7),
        "F555W": (5442.2, 3643.7), "F547M": (5483.8, 3618.5), "F569W": (5644.1, 3526.2),
        "F130LP": (5808.0, 2752.3), "F165LP": (5849.2, 2788), "F588N": (5893.5, 3355.1),
        "F606W": (6001.0, 3306.1), "F622W": (6187.8, 3178.7), "F631N": (6306.4, 3127.9),
        "F656N": (6563.8, 2224.4), "F658N": (6590.8, 2678.9), "F675W": (6718.1, 2895.9),
        "F673N": (6732.3, 2912.4), "F702W": (6918.8, 2830.6), "F791W": (7875.6, 2467.8),
        "F814W": (8001.6, 2453.8), "F785LP": (8693.7, 2281.2), "F850LP": (9119.9, 2234),
        "F1042M": (10224.9, 2022.2),
    },
    "HST/WFC3_IR": {
        "F098M": (9862.7, 2136.1), "F105W": (10550.2, 1974.8), "F110W": (11534.5, 1775.6),
        "F125W": (12486.1, 1555.4), "F126N": (12585.4, 1524.5), "F127M": (12741.1, 1470),
        "F128N": (12836.7, 1366.2), "F130N": (13010.4, 1448.4), "F132N": (13193.5, 1419.3),
        "F139M": (13841.8, 1317.2), "F140W": (13923.2, 1321.4), "F153M": (15332.7, 1119),
        "F160W": (15370.3, 1122.8), "F164N": (16450.0, 983.46), "F167N": (16676.0, 1006.7),
    },
    "HST/ACS_HRC": {
        "F220W": (2254.4, 788.94), "F250W": (2716.1, 931.99), "F330W": (3363.0, 1245.8),
        "F344N": (3433.9, 1282.2), "F435W": (4323.1, 3980.5), "F475W": (4775.7, 3989.3),
        "F502N": (5023.0, 3942.9), "F555W": (5355.7, 3665.2), "F550M": (5579.7, 3555.7),
        "F606W": (5887.1, 3370.5), "F625W": (6295.2, 3123.5), "F658N": (6583.9, 2579.9),
        "F660N": (6599.4, 2790.9), "F775W": (7665.1, 2527.4), "F814W": (8100.4, 2436.5),
        "F892N": (8916.4, 2288.9), "F850LP": (9143.9, 2226.1),
    },
    "HST/ACS_SBC": {
        "F122M": (1267.1, 91.668), "F115LP": (1392.6, 290.66), "F125LP": (1426.2, 350.1),
        "F140LP": (1518.8, 502.03), "F150LP": (1605.0, 587.32), "F165LP": (1757.3, 663.12),
    },
    "JWST/NIRCam": {
        "F070W": (7047.1, 2765.5), "F090W": (9024.0, 2244.6), "F115W": (11540.8, 1746.5),
        "F140M": (14053.4, 1288.6), "F150W": (15009.0, 1171.9), "F162M": (16272.2, 1023.1),
        "F164N": (16445.1, 985.52), "F150W2": (16720.2, 1142.8), "F182M": (18452.1, 844.9),
        "F187N": (18740.5, 794.64), "F200W": (19876.0, 758.3), "F210M": (20955.9, 687.95),
        "F212N": (21212.4, 674.88), "F250M": (25031.2, 504.69), "F277W": (27762.1, 426.48),
        "F300M": (29960.9, 368.09), "F323N": (32367.5, 320.96), "F322W2": (32467.8, 339.88),
        "F335M": (33622.5, 298.92), "F356W": (35654.8, 271.89), "F360M": (36233.6, 260.43),
        "F405N": (40531.2, 206.95), "F410M": (40829.7, 208.68), "F430M": (42813.0, 190.7),
        "F444W": (44017.5, 184.27), "F460M": (46296.0, 164.13), "F466N": (46544.0, 157.78),
        "F470N": (47077.9, 159.5), "F480M": (48165.5, 153.3),
    },
    "JWST/NIRISS": {
        "F090W": (9003.9, 2246), "F115W": (11501.0, 1755.7), "F140M": (14051.3, 1288.9),
        "F150W": (14982.9, 1175.5), "F158M": (15866.5, 1063.5), "F200W": (19836.8, 761.01),
        "F277W": (27757.9, 426.91), "F356W": (35948.2, 268.44), "F380M": (38283.6, 233.65),
        "F430M": (42855.1, 190.6), "F444W": (44346.0, 182.02), "F480M": (48168.2, 153.38),
    },
    "JWST/MIRI": {
        "F560W": (56352.6, 115.29), "F770W": (76393.3, 65.08), "F1000W": (99531.2, 38.508),
        "F1130W": (113085.0, 29.664), "F1280W": (128101.4, 23.523), "F1500W": (150635.1, 17.118),
        "F1800W": (179837.2, 11.993), "F2100W": (207950.1, 9.0644), "F2550W": (253640.0, 6.0691),
    },
}
# NICMOS is not supported, but it shares names with WFC3/IR, so these names need a stated camera.
NICMOS = frozenset((
    "F090M", "F095N", "F097N", "F108N", "F110M", "F110W", "F113N", "F140W", "F145M", "F150W", "F160W",
    "F164N", "F165M", "F166N", "F170M", "F171M", "F175W", "F180M", "F187N", "F187W", "F190N", "F196N",
    "F200N", "F204M", "F205W", "F207M", "F212N", "F215N", "F216N", "F222M", "F237M", "F240M",
))

NAME = re.compile(r"(?i)(?<![a-z0-9])(FQ?\d{3,4}(?:W2|BW|W|M|N|LP|X))(?![a-z0-9])")
KNOWN = {band for bands in FILTERS.values() for band in bands}


def find_name(label):
    """The one HST or JWST filter named in a label such as HST_F814W, or None."""
    names = {m.upper() for m in NAME.findall(label.replace("_", " "))} & KNOWN
    return names.pop() if len(names) == 1 else None


def cameras_named(text):
    """Cameras mentioned in a label, a table column or a caption."""
    words = set(re.findall(r"[a-z]+[0-9]?", text.casefold().replace("_", " ")))
    words = {re.sub(r"^uvis\d?$", "uvis", w) for w in words}
    found = set()
    if words & {"wfc3", "uvis"}:
        channel = {c for c, w in (("HST/WFC3_UVIS", "uvis"), ("HST/WFC3_IR", "ir")) if w in words}
        found |= channel or {"HST/WFC3_UVIS", "HST/WFC3_IR"}
    if words & {"acs", "hrc", "sbc"}:
        channel = {c for c, w in (("HST/ACS_HRC", "hrc"), ("HST/ACS_SBC", "sbc")) if w in words}
        found |= channel or {"HST/ACS_WFC", "HST/ACS_HRC", "HST/ACS_SBC"}
    for word, camera in (("wfpc2", "HST/WFPC2"), ("nircam", "JWST/NIRCam"),
                         ("niriss", "JWST/NIRISS"), ("miri", "JWST/MIRI")):
        if word in words:
            found.add(camera)
    return found


def other_camera(text):
    """HST and JWST cameras that share filter names but are not covered here."""
    names = r"(?:nicmos|nic[123]|stis|foc|wfpc1?|wf/pc|nirspec|fgs)"
    return re.search(rf"(?i)(?<![a-z0-9]){names}(?![a-z0-9])", text.replace("_", " "))


def identify(band, label, caption=""):
    """Return the camera and whether it was only assumed. The table takes priority over the caption."""
    having = [c for c, bands in FILTERS.items() if band in bands]
    if other_camera(label):
        return None, False
    for text in (label, caption):
        named = [c for c in having if c in cameras_named(text)]
        # ACS on its own means the Wide Field Channel when that channel has the filter.
        if len(named) == 1 or (named and all(c.startswith("HST/ACS") for c in named)):
            return named[0], False
        for observatory in ("HST", "JWST"):
            if not named and re.search(rf"(?i)(?<![a-z]){observatory}(?![a-z])", text.replace("_", " ")):
                having = [c for c in having if c.startswith(observatory)] or having
    return having[0], len(having) > 1 or band in NICMOS


def pivot(filter_id):
    camera, _, band = filter_id.rpartition(".")
    return FILTERS.get(camera, {}).get(band, (None,))[0]


def ab_offset(filter_id, system):
    """AB minus the published magnitude for a Vega or ST value. None for any other filter."""
    camera, _, band = filter_id.rpartition(".")
    if band not in FILTERS.get(camera, {}):
        return None
    wave, zero = FILTERS[camera][band]
    if system == "Vega":
        return 2.5 * math.log10(3631 / zero)
    if system == "ST":
        return 18.692 - 5 * math.log10(wave)
    return 0.0 if system == "AB" else None
