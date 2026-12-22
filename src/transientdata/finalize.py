"""Generate the compact, foreground-corrected light curve for a configured target.

main(project=project) reads master_photometry.csv. main(project=project, rebuild=True)
starts from the local publication files. See README.md for assumptions and units.
"""

from __future__ import annotations

import csv
import math
import tempfile
from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import astropy.units as u
import numpy as np
from dust_extinction.parameter_averages import F99, G23
from scipy.linalg import cho_factor, cho_solve

from . import combine as merge
from . import space
from .metadata import CAMERA_NOTE, SYSTEM_NOTE, TITLE_NOTE, infer
from .project import Project

AB0 = (0 * u.ABmag).to_value(u.uJy)
K = math.log(10) / 2.5
FIELDS = [
    "MJD",
    "Magnitude",
    "Magnitude Error",
    "Flux",
    "Flux Error",
    "Filter",
    "Telescope",
    "Instrument",
    "Upper Limit",
    "bibcode",
    "flag",
    "included",
]
# AB minus Vega. Johnson/Cousins and 2MASS approximations (Blanton & Roweis),
# WFCAM Y and K (Hewett et al. 2006, MNRAS 367, 454, Table 7),
# WISE All-Sky IV.4.h Table 3, and the Swift/UVOT calibration digest.
STANDARD = {
    "U": 0.79,
    "B": -0.09,
    "V": 0.02,
    "R": 0.21,
    "I": 0.45,
    "Y": 0.634,
    "J": 0.91,
    "H": 1.39,
    "K": 1.900,
    "Ks": 1.85,
    "W1": 2.699,
    "W2": 3.339,
}
# States in which the extinction treatment of the published value is known.
KNOWN_TREATMENT = {"as_published", "restored", "corrected"}
UVOT = {"U": 1.02, "B": -0.13, "V": -0.01, "UVW1": 1.51, "UVM2": 1.69, "UVW2": 1.73}

# Thresholds for deciding whether unlabelled Swift magnitudes are AB or Vega. They are looser than
# those of check_systems because most Swift tables have few epochs, and because the question here
# is only which of two values 1.0 to 1.7 mag apart is right, not the size of a small offset.
#
# Filters that can tell AB from Vega. For B and V the systems differ by at most 0.13 mag.
SWIFT_DECISIVE = {"U", "UVW1", "UVM2", "UVW2"}
# Two measurements are close in time within 10% of the time since phase zero, but at least 0.1 d
# and at most 3 d. Supernovae change quickly at first and slowly later.
SWIFT_GAP_FRACTION, SWIFT_GAP_MIN, SWIFT_GAP_MAX = 0.10, 0.1, 3.0
# Change allowed between a measurement and a single reference at another time, mag per day.
SWIFT_DRIFT = 0.3
# Share of the AB - Vega offset by which a magnitude may miss the system it is assigned to.
# Below 0.5, so that one value cannot agree with both systems.
SWIFT_TOLERANCE = 0.35
# Share of the offset by which AB must fail, beyond any dust correction, before Vega is chosen.
# The error of a comparison may not exceed this either.
SWIFT_MARGIN = 0.25
# Reddening E(B-V) that authors may already have removed when a table does not say. A dust
# correction brightens the UV, so an AB value can look like a Vega value.
SWIFT_DUST_EBV = 0.10
# Two filters this close in ln(wavelength) are compared directly (Swift U with ground-based u or U).
# The color between them adds an error of SWIFT_COLOR mag per unit of ln(wavelength).
SWIFT_ADJACENT, SWIFT_COLOR = 0.08, 4.0
# Otherwise interpolate between a bluer and a redder filter, both within SWIFT_NEIGHBOR in
# ln(wavelength), with an error for the curvature of the spectrum in mag.
SWIFT_NEIGHBOR, SWIFT_CURVATURE = 0.35, 0.15
# Thermal light is never bluer than the Rayleigh-Jeans slope, F_nu ~ nu^2. AB is ruled out when it
# would be bluer by this many mag and by three times the error. This is after allowing for authors
# who removed too much dust, by E(B-V) = SWIFT_OVERCORRECTION.
SWIFT_BLUE_EXCESS, SWIFT_OVERCORRECTION = 0.15, 0.03
# Votes needed, one per night and filter, and the share of them that must agree. Unclear comparisons
# do not vote, because papers can differ in the UV by several tenths of a mag, but at least
# SWIFT_DECIDED of all comparisons must give a vote. A lone vote counts only for a match in the same
# filter that lands within SWIFT_LONE mag of the expected value.
SWIFT_VOTES, SWIFT_AGREEMENT, SWIFT_DECIDED, SWIFT_LONE = 2, 0.75, 0.5, 0.15


def ab_offset(r):
    if r["mag_sys"] == "AB":
        return 0.0
    if space.pivot(r["filter_id"]):
        return space.ab_offset(r["filter_id"], r["mag_sys"])
    if r["mag_sys"] == "Vega":
        table = UVOT if r["filter_id"].startswith("Swift/UVOT") else STANDARD
        return table.get(r["band_id"])


@lru_cache(None)
def extinction(wave, ebv, rv=3.1, law="G23"):
    """Monochromatic A_lambda, mag. Never extrapolate the extinction law."""
    if ebv == 0:
        return 0.0
    model = G23(Rv=rv, renorm=True) if law == "G23" else {"F99": F99}[law](Rv=rv)
    return float(model(wave * u.AA)) * ebv * rv


def mag_to_flux(m):
    return AB0 * math.exp(-K * m)


def flux_to_mag(f):
    return -math.log(f / AB0) / K if f > 0 else None


def number(x):
    return float(x) if x not in (None, "", "unknown", "na") else 0.0


def normalized_band(r):
    fid, band = r["filter_id"], r["band_id"]
    if fid.startswith("Swift/UVOT.") and band in {"U", "B", "V"}:
        return "UVOT." + band
    if r["passband_class"] != "filtered":
        return {"unknown": "Unk", "unfiltered": "Clear"}.get(r["passband_class"], fid.split("/")[-1])
    return band


@dataclass
class SystemCheck:
    """Independent comparison in magnitudes, before fitted corrections."""

    result: str
    method: str = ""
    nights: int = 0
    gap: float | None = None
    ab_residual: float | None = None
    vega_residual: float | None = None
    references: str = ""
    evidence: str = ""


@dataclass
class Point:
    row: dict
    t: float  # observer days
    wave: float
    band: str
    series: str
    paper: str
    limit: bool
    native: float | None
    err: float | None
    system: str
    project: Project
    ab: float = 0.0
    mw: float = 0.0
    removed: float = 0.0  # estimated Milky Way extinction that the authors already removed
    restore: float = 0.0  # native -> observed, excluding system change
    state: str = "uncertain"
    offset: float = 0.0  # additive in magnitude
    extra: float = 0.0  # calibration uncertainty, shared within series
    reason: str = ""
    pred: float | None = None
    sigma: float | None = None
    support: int = 0
    reference: str = ""
    system_check: SystemCheck | None = None

    @property
    def key(self):
        return self.series, self.band

    @property
    def native_only(self):
        return self.state == "native"

    @property
    def role(self):
        if self.reason:
            return "excluded"
        if self.limit:
            return "native_limit" if self.native_only else "filtered_limit"
        return "native_detection" if self.native_only else "photometry"

    @property
    def timing_note(self):
        if not self.native_only and not self.limit:
            return ""
        r = self.row
        if self.limit:
            sigma = r.get("limit_sigma")
            return (
                f"Published {sigma}σ limit." if sigma else "Published limit. Significance unspecified."
            )
        if self.err and self.err > 0.5:
            return "Large quoted error. Use for timing or inspection only."
        if r.get("mag_err_adopted") and not r["mag_err"]:
            return "Adopted uncertainty. Native magnitude only."
        if self.native_only:
            return "Compare within the same instrument and response only."
        return ""

    @property
    def mag(self):
        if self.native is None:
            return None
        return self.native + self.ab + self.restore - self.mw + self.offset

    @property
    def flag(self):
        if self.reason:
            return self.reason
        # These always show. A row can have more than one, and keeps its limit or error flag.
        notes = self.warnings
        base = self.quality_flag
        if notes:
            return "|".join(([base] if base in {"limit", "natLim", "noisy", "check"} else []) + notes)
        return base

    @property
    def warnings(self):
        note = self.row.get("warning", "")
        result = self.system_check.result if self.system_check else ""
        shown = (
            ("synth", self.row["is_synthetic"] == "yes"),
            ("title?", TITLE_NOTE in note),
            ("mwCor", self.state == "corrected"),
            ("noSys", SYSTEM_NOTE in note),
            ("sys?", result == "assumed"),
            ("sysFit", result == "chosen"),
            ("cam?", CAMERA_NOTE in note),
        )
        return [flag for flag, on in shown if on]

    @property
    def quality_flag(self):
        if self.limit:
            return "natLim" if self.native_only else "limit"
        if self.native_only:
            return "noisy" if self.err and self.err > 0.5 else "native"
        if self.pred is not None and abs(self.mag - self.pred) > 0.60:
            return "check"
        if self.row["det_flag"] == "measurement":
            return "flux"
        if self.row["err_zero_flag"] == "yes" and not self.row["flux"]:
            return "floor"
        if self.system_check:
            if self.system_check.result in {"review", "ambiguous", "unverified"}:
                return "sys?"
            if self.system_check.result == "switched":
                return "sysFit"
        if self.state == "inferred":
            return "dust"
        if self.offset:
            return "zp"
        if self.state == "uncertain":
            return "ext?"
        if self.row["duplicate_review"]:
            return "reuse"
        if self.row["system_inference"] and self.row.get("magsys_basis") != "configured":
            return "infer"
        return "ok"

    def values(self):
        """Return m_AB, sigma_m, F_nu and sigma_F. Keep signed flux likelihoods."""
        if self.native_only or self.reason in {"raw", "sys", "dist", "law"}:
            return self.native, None if self.limit else self.err, None, None
        if self.row["flux"]:
            scale = math.exp(-K * (self.restore - self.mw + self.offset))
            flux = float(self.row["flux"]) * scale
            fe = math.hypot(number(self.row["flux_err"]) * scale, K * flux * self.extra) or None
            mag = flux_to_mag(flux)
            me = fe / (flux * K) if fe and mag is not None else None
        else:
            mag = self.mag
            me = math.hypot(self.err, self.extra) if self.err else None
            flux = mag_to_flux(mag)
            fe = K * flux * me if me else None
        return mag, None if self.limit else me, flux, None if self.limit else fe

    def export(self):
        r = self.row
        return [
            r["mjd"],
            *self.values(),
            self.band,
            r["telescope"],
            r["instrument"],
            self.limit,
            r["bibcode"],
            self.flag,
            not self.reason,
        ]


def prepare(r, project):
    infer(r)
    native = float(r["mag"]) if r["mag"] else None
    error = number(r["mag_err"]) or number(r["mag_err_adopted"])
    p = Point(
        r,
        float(r["mjd"]) - float(project.t0),
        number(r["lambda_eff_A"]),
        normalized_band(r),
        r["dataset_id"],
        r["bibcode"],
        r["det_flag"] == "upper_limit",
        native,
        error or None,
        r["mag_sys"],
        project=project,
    )
    if r["mag_err"] and error == 0 and p.wave and not r["flux"] and not p.limit:
        p.err = 0.01  # conservative floor for quantized uncertainties
    if r["passband_class"] != "filtered":
        # Keep source-system timing constraints separate from calibrated flux.
        p.state = "native"
        if native is None or not math.isfinite(native) or r["distmod_applied"] == "yes":
            p.reason = "raw"
        elif r["saturated"] == "yes":
            p.reason = "sat"
        elif r["source_flag"].startswith("0x") and int(r["source_flag"], 16):
            p.reason = "mask"
        elif not p.limit and (not p.err or p.err <= 0):
            p.reason = "err"
        return p
    if not p.wave:
        p.reason = "raw"
        return p
    if r["distmod_applied"] == "yes" and r["mag_obs_status"] != "restored":
        p.reason = "dist"
        return p
    if native is not None:
        delta = ab_offset({**r, "mag_sys": p.system})
        if delta is None:
            p.reason = "sys"
            return p
        p.ab = delta
    if native is None and number(r["flux"]) > 0 and (p.limit or number(r["flux_err"]) > 0):
        p.native = flux_to_mag(float(r["flux"]))
        p.err = None if p.limit else float(r["flux_err"]) / (K * float(r["flux"]))
    if r["system_inference"] and r.get("magsys_basis") != "configured":
        p.extra = max(p.extra, 0.03)
    if p.system == "Vega":
        p.extra = max(p.extra, 0.02)
    status = r["mag_obs_status"]
    treatment = r["mw_ext"], r["host_ext"]
    corrected = project.ebv and status == "not_restorable" and treatment == ("yes", "no")
    covered = G23.x_range[0] <= 1e4 / p.wave <= G23.x_range[1]
    if project.ebv and not covered and not corrected:
        p.reason = "law"
        return p
    p.mw = extinction(p.wave, project.ebv, project.rv) if covered else 0.0
    if status in {"restored", "as_published"}:
        p.restore = float(r["mag_obs"]) - native
        p.state = status
    elif status == "flux_restored":
        amounts = dict(v.split("=") for v in r["ext_per_band"].split(";"))
        p.restore = float(amounts[r["filter_pub"]])
        p.state = "restored"
    elif corrected:
        # Already on the scale of the final table. Do not subtract the extinction again.
        p.removed, p.mw = p.mw, 0.0
        p.state = "corrected"
    elif status == "not_restorable":
        p.reason = "law"
        return p
    elif r["mw_ext"] == r["host_ext"] == "no":
        p.state = "as_published"
    if r["source_flag"].startswith("0x") and int(r["source_flag"], 16):
        p.reason = "mask"
    elif r["saturated"] == "yes":
        p.reason = "sat"
    elif not p.limit and not (p.err or number(r["flux_err"])):
        p.reason = "err"
    elif (
        r["flux"]
        and native is not None
        and (float(r["flux"]) <= 0 or abs(flux_to_mag(float(r["flux"])) - native) > 0.04)
    ):
        p.reason = "unit"
    elif native is not None and p.err and p.err > 0.5:
        p.reason = "poor"
    return p


def load_master(path, *, project):
    ids, papers, points = set(), set(), []
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, strict=True)
        required = merge.REQUIRED | {
            merge.PHASE,
            "mw_ext",
            "host_ext",
            "mjd_err",
            "time_quant",
            "distmod_applied",
            "passband_class",
            "source_flag",
        }
        if (
            not reader.fieldnames
            or len(set(reader.fieldnames)) != len(reader.fieldnames)
            or required - set(reader.fieldnames)
        ):
            raise ValueError("Incomplete master. Run combine_photometry(project) first.")
        for r in reader:
            project.verify(r)
            for field in ("mjd", "mag", "flux", "mag_err", "flux_err", "lambda_eff_A"):
                if r[field] and not math.isfinite(float(r[field])):
                    raise ValueError(f"Nonfinite {field} in master")
            if r["mjd"] and not math.isclose(
                float(r[merge.PHASE]), float(r["mjd"]) - float(project.t0), abs_tol=1e-9
            ):
                raise ValueError("Master has inconsistent phases")
            rid = r["row_id"]
            if (
                not rid
                or rid in ids
                or None in r.values()
                or None in r
                or r["status"] not in {"excluded", "included", "warning"}
                or r["selected"] not in {"yes", "no"}
                or (r["status"] == "excluded") != (r["selected"] == "no")
            ):
                raise ValueError(f"Invalid master row {rid}")
            ids.add(rid)
            papers.add(r["bibcode"])
            if r["selected"] == "no":
                continue
            if (
                "differs from download" in r["warning"]
                or not r["mjd"]
                or r["selected_row_id"] != rid
                or (r["flux"] and r["flux_unit"] != "uJy")
            ):
                raise ValueError(f"Unverified measurement {rid}")
            points.append(prepare(r, project))
    if not points:
        raise ValueError("No selected observations")
    if papers != set(project.papers):
        raise ValueError("Incomplete publication inventory")
    points.sort(key=lambda p: (p.t, p.row["row_id"]))
    return points


def group(items, key):
    result = defaultdict(list)
    for x in items:
        result[key(x)].append(x)
    return result


def mad(values):
    return 1.4826 * np.median(np.abs(values - np.median(values)))


def robust_shift(nights):
    """Treat a night as one vote. Estimate a constant on alternating nights and
    require improvement on the complementary nights in both directions."""
    y = np.array([np.median(v) for _, v in sorted(nights.items())])
    if len(y) < 6:
        return None
    loc = float(np.median(y))
    scatter = float(mad(y))
    folds = (y[::2], y[1::2])
    test = np.empty_like(y)
    for i, hold in enumerate(folds):
        test[i::2] = hold - np.median(folds[1 - i])
    before, after = float(np.median(abs(y))), float(np.median(abs(test)))
    se = max(0.012, 1.253 * scatter / math.sqrt(len(y)))
    stable = (
        scatter < 0.10
        and abs(loc) < 0.60
        and abs(loc) > 2.5 * se
        and abs(np.median(folds[0]) - np.median(folds[1])) < 0.08
        and all(np.median(abs(test[i::2])) < np.median(abs(v)) for i, v in enumerate(folds))
        and after < 0.8 * before
    )
    return loc, se, before, after, stable


def coordinate(p, delta=0.0):
    """Stretch time smoothly near the reference epoch."""
    return 5.0 * math.asinh((p.t + delta) / 3.0)


def usable(p):
    # Synthetic points are often scaled to the photometry, so they are not independent.
    return (
        not p.reason
        and p.row["is_synthetic"] != "yes"
        and not p.native_only
        and not p.limit
        and p.mag is not None
        and p.err is not None
        and p.err < 0.25
        and not (p.system_check and p.system_check.result in {"review", "ambiguous", "assumed"})
    )


def feature(p):
    return coordinate(p), math.log(p.wave), p.mag, math.hypot(p.err, p.extra), p.paper


def compress(points):
    # One vote per paper, filter and small time cell limits correlated bursts.
    bins = group(points, lambda p: (p.paper, p.row["filter_id"], round(coordinate(p) * 20)))
    collapsed = []
    for window in bins.values():
        values = np.array([feature(p)[:4] for p in window])
        t, w, m, e = np.median(values, axis=0)
        collapsed.append((t, w, m, max(e, 0.025, mad(values[:, 2])), window[0].paper))
    return collapsed


def kernel(x, w):
    d = np.sqrt(3 * (x * x + (w / 0.18) ** 2))
    return 0.40**2 * (1 + d) * np.exp(-d)


def predict(train, test, internal=False):
    """Local Matérn-3/2 GP. Return predictions only within the data support.

    Exclude the entire test publication. For sparse single-source passbands,
    the internal test excludes its whole time cell and demands bracketing.
    """
    if not train or not test:
        return
    rows = compress(train)
    t, w, m, e = np.array([v[:4] for v in rows]).T
    src = np.array([v[4] for v in rows])
    for p in test:
        x, y = coordinate(p), math.log(p.wave)
        dt, dw = t - x, w - y
        ok = (abs(dt) < 1.6) & (abs(dw) < 0.055) & (e < 0.25)
        if internal:
            ok &= (abs(dt) > 0.08) & (src == p.paper)
        else:
            ok &= src != p.paper
        idx = np.flatnonzero(ok)
        if len(idx) < 3:
            continue
        dist = dt[idx] ** 2 + (dw[idx] / 0.18) ** 2
        j = idx[np.argsort(dist, kind="stable")[:24]]
        both = min(dt[j]) <= 0 <= max(dt[j])
        if not both and (internal or min(abs(dt[j])) > 0.12):
            continue
        if min(abs(dt[j])) > 0.60 or (p.t < 3 and min(abs(dt[j])) > 0.20):
            continue
        # Local level from the nearest points, downweight discordant training
        # measurements before solving. No tested flux enters its own fit.
        a, b = dt[j], dw[j]
        center = np.median(m[j[:7]])
        v = m[j] - center
        noise = e[j] ** 2 + np.maximum(abs(v) - 0.30 - 0.7 * abs(a), 0) ** 2
        cov = kernel(a[:, None] - a, b[:, None] - b) + np.diag(noise + 0.018**2)
        cross = kernel(a, b)
        factor = cho_factor(cov, check_finite=False)
        weights = cho_solve(factor, cross, check_finite=False)
        var = max(0.0, kernel(0.0, 0.0) - cross @ weights)
        # Timing uncertainty enters through the local derivative of the kernel.
        slope = abs(
            3
            * 0.40**2
            * (a * np.exp(-np.sqrt(3 * (a * a + (b / 0.18) ** 2))))
            @ cho_solve(factor, v, check_finite=False)
        )
        dt_day = max(number(p.row["time_quant"]) / math.sqrt(12), number(p.row["mjd_err"]))
        dcoord = coordinate(p, dt_day) - x
        p.pred = float(center + weights @ v)
        p.sigma = math.sqrt(var + p.err**2 + p.extra**2 + 0.035**2 + (slope * dcoord) ** 2)
        p.support = len(set(src[j]))
        p.reference = "internal" if internal else "independent"


def compare(points, anchors=False):
    for p in points:
        p.pred, p.sigma, p.support, p.reference = None, None, 0, ""
    for sample in group([p for p in points if usable(p)], lambda p: p.band).values():
        if anchors:
            ref = [p for p in sample if p.state in KNOWN_TREATMENT]
            predict(ref, [p for p in sample if p.state not in KNOWN_TREATMENT])
        else:
            predict(sample, sample)
            predict(sample, [p for p in sample if p.pred is None], internal=True)


def night_residuals(sample):
    nights = defaultdict(list)
    for p in sample:
        if p.pred is not None and p.sigma < 0.16 and p.t > 2:
            nights[int(float(p.row["mjd"]))].append(p.mag - p.pred)
    return nights


def dust_hypothesis(p):
    """Total correction possibly applied by the authors. Never set a missing
    host value to a universal host reddening for the final product."""
    r = p.row
    if p.state != "uncertain" or not p.wave:
        return 0.0
    total = (number(r["mw_ebv"]) or p.project.ebv) + number(r["host_ebv"])
    return extinction(
        p.wave, total, number(r["ext_rv"]) or p.project.rv, "F99" if r["ext_law"] == "F99" else "G23"
    )


def boundary_difference(sample, refs):
    """Screen a break between late campaigns. Never calibrate from a gap alone."""
    if not sample:
        return None
    camera = ("telescope", "instrument")
    identity = tuple(sample[0].row[k] for k in camera)
    if any(v in ("", "unknown") for v in identity):
        return None
    same = [q for q in refs if tuple(q.row[k] for k in camera) == identity]
    if not same:
        return None
    a, b = sorted(sample, key=lambda x: x.t), sorted(same, key=lambda x: x.t)
    if a[0].t <= b[-1].t and b[0].t <= a[-1].t:
        return None
    target, ref = (a[0], b[-1]) if a[0].t > b[-1].t else (a[-1], b[0])
    dt = target.t - ref.t
    if min(target.t, ref.t) < 110 or abs(dt) > 14:
        return None
    # Estimate the local decline *within* each campaign. Including cross-gap
    # pairs here would absorb a discontinuity into the decline rate.
    slopes = []
    for side, edge in ((a, target), (b, ref)):
        near = [x for x in side if x.paper == edge.paper and abs(x.t - edge.t) <= 20]
        nights = group(near, lambda x: int(float(x.row["mjd"])))
        bins = [(np.median([x.t for x in g]), np.median([x.mag for x in g])) for g in nights.values()]
        slopes.extend((m2 - m1) / (t2 - t1) for t1, m1 in bins for t2, m2 in bins if t2 - t1 >= 3)
    if len(slopes) < 3 or abs(np.median(slopes)) > 0.04 or mad(np.array(slopes)) > 0.025:
        return None
    return target.mag - ref.mag - dt * np.median(slopes), abs(dt), ref.paper


def system_comparison(sample, refs, conversion):
    """Compare both systems against other papers with stated units in this response."""
    p = sample[0]
    change = conversion if p.system == "AB" else -conversion
    nights, sources, reference_nights = defaultdict(list), set(), set()
    good = [x for x in sample if usable(x) and not x.row["duplicate_review"]]
    for x in good:
        if x.t < 2:
            continue
        matches = [
            q for q in refs if abs(q.t - x.t) <= 0.5 and abs(coordinate(q) - coordinate(x)) <= 0.12
        ]
        if matches:
            # One observation per reference paper, one vote per observing night.
            nearest = [
                min(g, key=lambda q: abs(q.t - x.t)) for g in group(matches, lambda q: q.paper).values()
            ]
            sources.update(q.paper for q in nearest)
            reference_nights.update(int(float(q.row["mjd"])) for q in nearest)
            nights[int(float(x.row["mjd"]))].append(x.mag - np.median([q.mag for q in nearest]))
    gap = None
    if nights:
        y = np.array([np.median(v) for _, v in sorted(nights.items())])
    else:
        edge = boundary_difference(good, refs)
        if not edge:
            return SystemCheck("unverified" if abs(change) >= 0.4 else "insufficient"), False
        residual, gap, source = edge
        sources.add(source)
        y = np.array([residual])
    center = float(np.median(y))
    ab = center - p.ab
    check = SystemCheck(
        "consistent",
        "boundary" if gap else "overlap",
        len(nights),
        gap,
        ab,
        ab + conversion,
        " | ".join(sorted(sources)),
    )
    # Allow the alternative explanation of a prior extinction correction.
    dust = dust_hypothesis(p)

    def error(v):
        return min(abs(v), abs(v + dust))

    if error(center + change) + max(0.12, 0.45 * abs(change)) >= error(center):
        if error(center) > 0.5 * abs(change):
            check.result = "ambiguous"
        return check, False
    check.result = "review"
    # The change is fixed by the passband. Check both alternating sets of
    # nights independently before allowing a band to vote for a switch.
    decisive = (
        abs(change) >= 0.4
        and min(len(nights), len(reference_nights)) >= 6
        and mad(y) < 0.10
        and all(
            np.median(abs(fold + change)) < 0.10 and error(np.median(fold)) > 0.75 * abs(change)
            for fold in (y[::2], y[1::2])
        )
    )
    return check, decisive


def check_systems(points):
    """Test inferred systems before fitted offsets can absorb an AB/Vega error."""
    measurements = [
        p
        for p in points
        if not p.reason
        and not p.limit
        and not p.native_only
        and not p.row["flux"]
        and p.native is not None
        and p.system in ("AB", "Vega")
    ]
    refs = group(
        [
            p
            for p in measurements
            if usable(p)
            and not p.row["duplicate_review"]
            and p.row.get("magsys_basis", "").startswith("stated")
            and not p.row["system_inference"]
        ],
        lambda p: p.row["filter_id"],
    )
    candidates = [
        p
        for p in measurements
        if p.row.get("magsys_basis", "").startswith("inferred") and not p.row.get("system_pub")
        and not p.system_check  # already settled by settle_systems
    ]
    votes = defaultdict(list)
    for (paper, series, instrument, fid, system), sample in group(
        candidates, lambda p: (p.paper, p.series, p.row["instrument"], p.row["filter_id"], p.system)
    ).items():
        p = sample[0]
        conversion = ab_offset({**p.row, "mag_sys": "Vega"})
        if conversion is None:
            continue
        if abs(conversion) < 0.18:
            check, decisive = SystemCheck("low contrast"), False
        else:
            other = [q for q in refs.get(fid, []) if q.paper != paper and q.band == p.band]
            check, decisive = system_comparison(sample, other, conversion)
        for x in sample:
            x.system_check = check
        if decisive:
            votes[paper, series, instrument, system].append((conversion, sample))
    for (_, _, _, system), bands in votes.items():
        # Require two different conversion amplitudes to rule out a grey shift.
        if len(bands) < 2 or np.ptp([c for c, _ in bands]) < 0.25:
            continue
        for conversion, sample in bands:
            for p in sample:
                p.system = "AB" if system == "Vega" else "Vega"
                p.ab = 0.0 if p.system == "AB" else conversion
                p.extra = max(0.03, p.extra)
                p.system_check.result = "switched"


def source_table(p):
    return p.paper, p.row.get("src_file") or p.series


def is_swift(p):
    return p.row["filter_id"].startswith("Swift/UVOT")


def unlabelled(p):
    """A magnitude whose system was neither printed in the table nor set in a project file."""
    return (
        p.native is not None
        and not p.row["flux"]
        and p.row["passband_class"] == "filtered"
        and p.row.get("magsys_basis", "").startswith("inferred")
        and not p.row.get("system_pub")
        and (is_swift(p) or space.pivot(p.row["filter_id"]) is not None)
    )


def trusted(p):
    """Reference points. Never an inferred system that could be wrong by more than 0.1 mag."""
    if not usable(p) or p.row["duplicate_review"] or TITLE_NOTE in p.row.get("warning", ""):
        return False
    basis = p.row.get("magsys_basis", "")
    if p.row["flux"] or p.row.get("system_pub") or basis.startswith("stated") or basis == "configured":
        return True
    # Ground-based griz and ATLAS are always AB. For B and V, AB and Vega differ by under 0.1 mag.
    return not is_swift(p) and p.band in {"g", "r", "i", "z", "o", "c", "B", "V"}


def observed_mag(p):
    """AB magnitude without any Milky Way correction, by the authors or applied here."""
    return p.mag + p.mw + p.removed


def as_ab_magnitude(p):
    """Published value read as AB, without any Milky Way correction."""
    return p.native + p.restore + p.removed


def at_epoch(p, refs):
    """Reference magnitude at the time of p, its error and its papers, or None."""
    gap = min(SWIFT_GAP_MAX, max(SWIFT_GAP_MIN, SWIFT_GAP_FRACTION * p.t))
    before = max((q for q in refs if 0 <= p.t - q.t <= gap), key=lambda q: q.t, default=None)
    after = min((q for q in refs if 0 < q.t - p.t <= gap), key=lambda q: q.t, default=None)
    if before and after:
        change = observed_mag(after) - observed_mag(before)
        mag = observed_mag(before) + change * (p.t - before.t) / (after.t - before.t)
        return mag, math.hypot(max(before.err, after.err), change / 4), {before.paper, after.paper}
    if q := before or after:
        return observed_mag(q), math.hypot(q.err, SWIFT_DRIFT * abs(q.t - p.t)), {q.paper}


def possible_dust(p):
    """Largest E(B-V) the authors may have removed from this table."""
    r = p.row
    if p.state in KNOWN_TREATMENT:
        return 0.0
    known = (number(r.get("mw_ebv")) or p.project.ebv) + number(r.get("host_ebv"))
    return max(SWIFT_DUST_EBV, known)


def judge_system(difference, sigma, offset, dust):
    """Which system fits, given (published value read as AB) - (expected AB magnitude)."""
    allowed = SWIFT_TOLERANCE * offset
    if sigma > SWIFT_MARGIN * offset:
        return ""
    if abs(difference) <= allowed:
        return "AB"
    if (
        -difference - dust >= SWIFT_MARGIN * offset
        and -dust - allowed <= difference + offset <= allowed
    ):
        return "Vega"
    return ""


def compare_same_filter(p, refs, own):
    """Other papers' Swift data in the same filter."""
    match = at_epoch(p, [q for q in refs if q.paper != p.paper and q.row["filter_id"] == p.row["filter_id"]])
    if not match:
        return
    mag, sigma, papers = match
    difference = as_ab_magnitude(p) - mag
    offset, sigma = UVOT[p.band.removeprefix("UVOT.")], math.hypot(sigma, p.err)
    vote = judge_system(difference, sigma, offset, extinction(p.wave, possible_dust(p), p.project.rv))
    return vote, difference, difference + offset, sigma, papers, f"{p.band} in the same filter"


def compare_nearby(p, refs, own):
    """Expected magnitude from filters at nearby wavelengths, allowing for the color between them."""
    found = []
    for sample in group(refs, lambda q: q.row["filter_id"]).values():
        distance = math.log(sample[0].wave / p.wave)
        if abs(distance) <= SWIFT_NEIGHBOR and (match := at_epoch(p, sample)):
            found.append((distance, *match, sample[0].band))
    if not found:
        return
    near = min(found, key=lambda x: abs(x[0]))
    if abs(near[0]) <= SWIFT_ADJACENT:
        distance, mag, sigma, papers, name = near
        sigma = math.hypot(sigma, SWIFT_COLOR * distance)
    else:
        blue = max((x for x in found if x[0] < 0), default=None, key=lambda x: x[0])
        red = min((x for x in found if x[0] > 0), default=None, key=lambda x: x[0])
        if not blue or not red:
            return
        weight = -blue[0] / (red[0] - blue[0])
        mag = blue[1] + weight * (red[1] - blue[1])
        sigma = math.hypot(max(blue[2], red[2]), SWIFT_CURVATURE)
        papers, name = blue[3] | red[3], f"{blue[4]} and {red[4]}"
    difference = as_ab_magnitude(p) - mag
    offset, sigma = UVOT[p.band.removeprefix("UVOT.")], math.hypot(sigma, p.err)
    vote = judge_system(difference, sigma, offset, extinction(p.wave, possible_dust(p), p.project.rv))
    return vote, difference, difference + offset, sigma, papers, f"{p.band} from {name}"


def compare_blue_limit(p, refs, own):
    """Test whether the AB reading would be bluer than any thermal source.

    This can only show that a table is not AB. A color within the limit is no evidence for AB.
    Swift B and V of the same table take part, with both filters read in the same system.
    """
    groups = group([q for q in refs if 3800 < q.wave < 6000], lambda q: (q.row["filter_id"], ""))
    for band in ("B", "V"):
        if same := [q for q in own if q.band == "UVOT." + band and q.mag is not None and q.err]:
            groups["Swift/UVOT." + band, "own"] = same
    offset = UVOT[p.band.removeprefix("UVOT.")]
    tests = []
    for (_, origin), sample in groups.items():
        if not (match := at_epoch(p, sample)):
            continue
        q = sample[0]
        mag, sigma, papers = match
        limit = -5 * math.log10(q.wave / p.wave)
        as_ab = as_ab_magnitude(p) - mag - limit
        as_vega = as_ab + offset - (UVOT[q.band.removeprefix("UVOT.")] if origin else 0)
        if papers == {p.paper}:
            # Within one paper both filters had the same treatment. Only an excess correction counts.
            allowed = SWIFT_OVERCORRECTION * (
                extinction(p.wave, 1, p.project.rv) - extinction(q.wave, 1, p.project.rv)
            )
        else:
            allowed = extinction(p.wave, possible_dust(p), p.project.rv)
        sigma = math.hypot(sigma, p.err)
        fails = -as_ab - allowed >= max(SWIFT_BLUE_EXCESS, 3 * sigma)
        works = as_vega >= -allowed
        text = f"{p.band} - {q.band} = {as_ab + limit:.2f} as AB, bluer than the thermal limit {limit:.2f}"
        tests.append((-as_ab - allowed, "Vega" if fails and works else "", as_ab, as_vega, sigma, papers, text))
    if not tests:
        return
    # Use the best-timed references, and of those the median (the more cautious of the middle two).
    best = min(x[4] for x in tests)
    tests = sorted((x for x in tests if x[4] <= 2 * best), key=lambda x: x[0])
    return tests[(len(tests) - 1) // 2][1:]


def decide_swift(sample, refs):
    """Settle one table from the best evidence available, or assume AB."""
    tested = [
        p for p in sample
        if p.band.removeprefix("UVOT.") in SWIFT_DECISIVE
        and not p.reason and not p.limit and p.err and p.err < 0.25
        and p.row["is_synthetic"] != "yes"
    ]
    reason = "no U or UV measurement to test" if not tested else "no comparison data close enough"
    for method, compare_one in (
        ("same filter", compare_same_filter),
        ("nearby filters", compare_nearby),
        ("thermal limit", compare_blue_limit),
    ):
        cells = {}
        for p in tested:
            if result := compare_one(p, refs, sample):
                key = int(float(p.row["mjd"])), p.band
                if key not in cells or result[3] < cells[key][3]:
                    cells[key] = result
        votes = Counter(result[0] for result in cells.values() if result[0])
        if method == "thermal limit":
            # A color inside the limit says nothing either way.
            if cells and not votes and reason.startswith("no comparison"):
                reason = "UV colors are possible in either system"
            cells = {k: v for k, v in cells.items() if v[0]}
        if not cells:
            continue
        ab, vega, sigma = (float(np.median([v[i] for v in cells.values()])) for i in (1, 2, 3))
        nights = len({night for night, _ in cells})
        papers = " | ".join(sorted(set().union(*(v[4] for v in cells.values()))))
        texts = "; ".join(sorted({v[5] for v in cells.values()}))
        if not votes:
            reason = f"unclear, {texts}"
            continue
        system, count = votes.most_common(1)[0]
        lone = (
            len(cells) == 1 and method == "same filter"
            and min(abs(ab), abs(vega)) <= SWIFT_LONE
        )
        cast = sum(votes.values())
        agree = count >= SWIFT_AGREEMENT * cast and cast >= SWIFT_DECIDED * len(cells)
        if (count >= SWIFT_VOTES or lone) and agree:
            return system, SystemCheck(
                "chosen", method, nights, None, ab, vega, papers,
                f"{system} from {method}, {count} of {len(cells)} comparisons: {texts}",
            )
        reason = f"unclear, {count} of {len(cells)} comparisons favor {system}: {texts}"
        if len(votes) > 1:
            # Better evidence that contradicts itself is not settled by weaker evidence.
            return "AB", SystemCheck("assumed", method, nights, None, ab, vega, papers, f"AB assumed, {reason}")
    return "AB", SystemCheck("assumed", evidence=f"AB assumed, {reason}")


def settle_systems(points, previous=None, report=None):
    """Choose AB or Vega for Swift tables that do not say. Runs on every calibration.

    Also mark HST and JWST magnitudes without a system, which are read as AB. Printed and
    configured systems never change, and neither does anything in the master table.
    """
    refs = [p for p in points if trusted(p)]
    todo = group([p for p in points if unlabelled(p)], lambda p: (*source_table(p), is_swift(p)))
    for (paper, file, swift), sample in sorted(todo.items()):
        if swift:
            system, check = decide_swift(sample, refs)
        else:
            system, check = "AB", SystemCheck("assumed", evidence="AB assumed, no system given")
        for p in sample:
            p.system, p.system_check = system, check
            p.ab = ab_offset({**p.row, "mag_sys": system})
            if system == "Vega":
                p.extra = max(p.extra, 0.02)
        if not report:
            continue
        size = ""
        if check.ab_residual is not None:
            what = "color minus thermal limit" if check.method == "thermal limit" else "published minus expected"
            size = f" | {what} {check.ab_residual:+.2f} mag if AB, {check.vega_residual:+.2f} if Vega"
        report(
            f"  Magnitude system | {paper} {file} | {'Swift' if swift else 'HST/JWST'}, {len(sample):,} rows "
            f"without a system | {check.evidence}{size}"
            + (f" | compared with {check.references}" if check.references else "")
        )
        old = {previous[p.row["row_id"]] for p in sample if p.row["row_id"] in (previous or {})}
        if old and old != {system}:
            report(f"    Changed from {' and '.join(sorted(old))} to {system} since the last run")


def previous_systems(project):
    """Systems used in the last run, to report when new data change an answer."""
    folders = [project.workdir]
    if project.workdir.parent == project.root:
        folders.append(project.root)  # process_paper builds in a temporary folder inside the project
    for folder in folders:
        path = folder / "calibration_audit.csv"
        if path.is_file():
            with path.open(encoding="utf8", newline="") as f:
                return {r["row_id"]: r["system"] for r in csv.DictReader(f) if r.get("row_id")}
    return {}


def calibrate(points, previous=None, report=None):
    settle_systems(points, previous, report)
    if points and points[0].project.fit:
        check_systems(points)
        compare(points, anchors=True)
    stats = {}
    by_series = group(points, lambda p: p.key)
    evidence = defaultdict(list)
    for key, sample in by_series.items():
        fit = [p for p in sample if not p.native_only and not p.limit and p.reason != "law"]
        nights = night_residuals(fit)
        delta = dust_hypothesis(fit[0]) if fit else 0.0
        residuals = np.array([np.median(y) for _, y in sorted(nights.items())])
        test = robust_shift(nights)
        summary = {
            "nights": len(nights),
            "trial": delta,
            "residual": None,
            "trial_residual": None,
            "before": None,
            "held_out": None,
            "method": "none",
        }
        stats[key] = summary
        if nights:
            center = np.median(residuals)
            summary.update(residual=center, trial_residual=center + delta)
            if test:
                summary.update(before=test[2], held_out=test[3])
                # Demand wavelength-dependent, consistent evidence in more than
                # one band. A constant grey offset alone is not evidence of dust.
                if (
                    test[-1]
                    and abs(delta) > 0.05
                    and abs(center + delta) < max(0.045, 0.40 * abs(delta))
                    and abs(center + delta) < 0.5 * abs(center)
                ):
                    evidence[key[0]].append((key, center, delta))
    physical = set()
    for rows in evidence.values():
        shifts = np.array([x[2] for x in rows])
        residuals = np.array([x[1] for x in rows])
        if (
            len(rows) >= 2
            and np.ptp(shifts) >= 0.045
            and np.mean(abs(residuals + shifts)) + 0.01 < np.mean(abs(residuals - np.median(residuals)))
        ):
            physical.update(x[0] for x in rows)
    for key, sample in by_series.items():
        if stats[key]["residual"] is None:
            continue
        test = robust_shift(night_residuals(sample))
        if not test or not test[-1]:
            continue
        loc, se, *_ = test
        dust = key in physical
        shift = stats[key]["trial"] if dust else -loc
        # In the UV even modest reddening can move a whole sequence by
        # half a magnitude. Require agreement in sign with the dust trial.
        uv = sample[0].wave < 3000 and abs(stats[key]["trial"] + loc) < 0.20
        if abs(shift) > (0.55 if uv else 0.32):
            continue
        stats[key]["method"] = "dust" if dust else "offset"
        for p in sample:
            if p.limit or p.native_only or p.reason in {"raw", "law", "sys", "dist"}:
                continue
            if dust:
                p.restore += shift
                p.state = "inferred"
            else:
                p.offset += shift
            p.extra = math.hypot(p.extra, se, abs(loc + shift))
    for p in points:
        # Keep a systematic allowance for unresolved correction states. Include
        # the sign-ambiguous correction as an uncertainty, not a second shift.
        if p.state == "uncertain" and p.wave and not p.reason and not p.limit:
            possible = dust_hypothesis(p)
            p.extra = math.hypot(p.extra, max(p.mw, possible / 2) if not p.offset else 0.03)
    return stats


def series_conflicts(points):
    """Resolve competing sequences only with a separate, nearby standard.

    A leave-publication-out test alone could reject BOTH sides of a discrepancy.
    Require the same sign against two disjoint sets, including a nearby
    independently restored passband. This check never transfers a color offset.
    """
    compare(points)
    anchors = [p for p in points if usable(p) and p.state in KNOWN_TREATMENT]
    for key, sample in group([p for p in points if usable(p)], lambda p: p.key).items():
        residuals = [p.mag - p.pred for p in sample if p.reference == "independent" and p.t > 3]
        if len(residuals) < 6 or abs(np.median(residuals)) < 0.70:
            continue
        # Limit this veto to the optical continuum. UV and emission-line
        # dominated nebular colors can vary more steeply across close filters.
        other = [
            p
            for p in anchors
            if p.band != key[1]
            and p.paper != sample[0].paper
            and 3200 < p.wave < 8500
            and abs(math.log(p.wave / sample[0].wave)) < 0.07
        ]
        diffs = defaultdict(list)
        for p in sample:
            if not 3 < p.t < 40:
                continue
            near = [q.mag for q in other if abs(coordinate(p) - coordinate(q)) < 0.38]
            if near:
                diffs[int(p.t)].append(p.mag - np.median(near))
        medians = [np.median(a) for a in diffs.values()]
        if (
            len(medians) >= 4
            and abs(np.median(medians)) > 0.55
            and np.median(residuals) * np.median(medians) > 0
            and np.mean(np.sign(np.median(medians)) * np.array(medians) > 0.40) >= 0.8
        ):
            for p in sample:
                p.reason = "seq"


def quality(points):
    series_conflicts(points)
    compare(points)
    for p in points:
        if p.pred is None or p.limit or p.reason:
            continue
        # Threshold in log flux plus a floor in magnitudes. Test the measured
        # flux against the predicted flux in both directions, including the
        # full model error. Never reject unsupported extrapolations.
        residual = abs(p.mag - p.pred)
        floor = 0.55 if p.reference == "internal" or p.support < 2 else 0.38
        if p.t < 3:
            floor = max(0.60 if p.support >= 2 else 0.85, floor)
        if residual > max(floor, 5 * p.sigma):
            p.reason = "out"
    # Rapid excursions inside a well-sampled sequence are checked at their
    # actual cadence, so a night of poor photometry cannot anchor itself.
    for items in group([p for p in points if usable(p) and p.t > 3], lambda p: p.key).values():
        times = np.array([p.t for p in items])
        mags = np.array([p.mag for p in items])
        for i, p in enumerate(items):
            select = abs(times - p.t) < 0.025
            select[i] = False
            if select.sum() < 4:
                continue
            v = mags[select]
            if abs(p.mag - np.median(v)) > max(0.25, 6 * math.hypot(p.err, mad(v), 0.02)):
                p.reason = "out"


def clean_cell(x):
    if isinstance(x, (float, np.floating)):
        if not math.isfinite(x):
            raise ValueError("Nonfinite export")
        return f"{x:.10g}"
    return x


def write_tables(folder, points, stats):
    """Keep provenance in a separate, same-order audit table."""
    with (
        (folder / "final_photometry.csv").open("w", encoding="utf8", newline="") as out,
        (folder / "calibration_audit.csv").open("w", encoding="utf8", newline="") as detail,
    ):
        final, audit = (csv.writer(f, lineterminator="\n") for f in (out, detail))
        final.writerow(FIELDS)
        audit.writerow(
            [
                "row_number",
                "row_id",
                "filter_id",
                "wavelength_A",
                "wavelength_basis",
                "system",
                "system_evidence",
                "facility_note",
                "native_mag",
                "native_flux_uJy",
                "ab_minus_native",
                "restoration_mag",
                "foreground_mag",
                "correction_state",
                "offset_mag",
                "added_sigma_mag",
                "method",
                "nights",
                "anchor_residual_mag",
                "dust_trial_mag",
                "trial_residual_mag",
                "median_abs_before",
                "median_abs_heldout",
                "gp_reference",
                "gp_papers",
                "gp_mag",
                "gp_sigma",
                "residual_mag",
                "duplicate_review",
                "flag",
                "included",
                "role",
                "passband_class",
                "observer",
                "reported_filter",
                "limit_sigma",
                "limit_basis",
                "timing_error_days",
                "timing_note",
                "master_selected",
                "input_system",
                "system_basis",
                "system_check",
                "system_test",
                "system_nights",
                "system_gap_days",
                "residual_if_ab_mag",
                "residual_if_vega_mag",
                "system_reference",
                "mw_ext",
                "host_ext",
                "extinction_evidence",
            ]
        )
        for n, p in enumerate(points, 1):
            row = p.export()
            r, s = p.row, stats[p.key]
            check = p.system_check or SystemCheck("")
            if p.limit or p.native_only:
                s = {
                    "method": "none",
                    "nights": 0,
                    "residual": None,
                    "trial": None,
                    "trial_residual": None,
                    "before": None,
                    "held_out": None,
                }
            if p.limit and (row[2] is not None or row[4] is not None):
                raise ValueError(f"Threshold has a detection error at {r['row_id']}")
            if (p.native_only or p.limit) and (p.pred is not None or p.offset):
                raise ValueError(f"Timing data entered the GP fit at {r['row_id']}")
            if p.native_only:
                if p.wave or row[3] is not None or p.mw or p.restore or p.ab or row[1] != p.native:
                    raise ValueError(f"Unsupported native correction at {r['row_id']}")
            elif not p.reason:
                m, _, flux, fe = row[1:5]
                if flux is None or (not p.limit and (fe is None or fe <= 0)):
                    raise ValueError(f"Missing calibrated flux/error at {r['row_id']}")
                if m is not None and not math.isclose(mag_to_flux(m), flux, rel_tol=1.0e-10):
                    raise ValueError(f"AB and flux disagree at {r['row_id']}")
            final.writerow(map(clean_cell, row))
            audit.writerow(
                map(
                    clean_cell,
                    [
                        n,
                        r["row_id"],
                        r["filter_id"],
                        p.wave or None,
                        r["wavelength_basis"],
                        p.system,
                        check.evidence or r["system_inference"] or r["magsys_basis"],
                        r["facility_note"],
                        r["mag"],
                        r["flux"],
                        p.ab,
                        p.restore,
                        p.mw,
                        p.state,
                        p.offset,
                        p.extra,
                        s["method"],
                        s["nights"],
                        s["residual"],
                        s["trial"],
                        s["trial_residual"],
                        s["before"],
                        s["held_out"],
                        p.reference,
                        p.support,
                        p.pred,
                        p.sigma,
                        p.mag - p.pred if p.pred is not None else None,
                        r["duplicate_review"],
                        p.flag,
                        not p.reason,
                        p.role,
                        r["passband_class"],
                        r["observer_pub"] or r["observer"],
                        r["filter_pub"],
                        r["limit_sigma"] if p.limit else "",
                        r["limit_basis"] if p.limit else "",
                        r["mjd_err"],
                        p.timing_note,
                        r["selected"],
                        r["mag_sys"],
                        r["magsys_basis"],
                        check.result,
                        check.method,
                        None if check.method == "boundary" else check.nights or None,
                        check.gap,
                        check.ab_residual,
                        check.vega_residual,
                        check.references,
                        r["mw_ext"],
                        r["host_ext"],
                        r.get("extinction_evidence", ""),
                    ],
                )
            )


EXCLUSION_REASONS = {
    "raw": "insufficient passband or apparent magnitude information",
    "sat": "saturation",
    "mask": "source quality mask",
    "err": "missing or unusable uncertainty",
    "dist": "cannot restore apparent magnitude",
    "sys": "unknown or unsupported magnitude system",
    "law": "cannot apply or undo extinction correction",
    "unit": "inconsistent flux and magnitude",
    "poor": "magnitude uncertainty above 0.5 mag",
    "seq": "inconsistent sequence",
    "out": "outlier",
}


def report_extinction(points, project, report):
    """Say once per paper what to do when the extinction treatment limits the calibration."""
    for paper, sample in group([p for p in points if not p.native_only], lambda p: p.paper).items():
        unknown = [p for p in sample if p.mw and p.row["mw_ext"] == "unknown" and not p.reason]
        if unknown:
            report(
                f"  WARNING {paper} | E(B-V) = {project.ebv:g} was applied to {len(unknown):,} rows, but "
                "the paper's extinction treatment is unknown. If they are already corrected, this corrects "
                'them twice. State it with process_paper(..., mw_ext="yes" or "no", host_ext="yes" or "no")'
            )
        rejected = {(p.row["mw_ext"], p.row["host_ext"]) for p in sample if p.reason == "law"}
        if ("yes", "no") in rejected and not project.ebv:
            report(f"  {paper} | already corrected for Milky Way extinction. Set mw_ebv to use the values")
        if ("yes", "unknown") in rejected:
            report(
                f"  {paper} | already corrected for extinction, and the host treatment is unknown. If the "
                'host was not corrected, use host_ext="no" and set mw_ebv'
            )


def main(*, project, rebuild=False, report=print):
    """Write the calibrated table and audit, optionally rebuilding from local sources."""
    root = project.paths().workdir
    master = root / (merge.NAME + ".csv")
    if rebuild:
        from . import check, extract

        report("Extracting photometry and applying selection rules")
        extract.main(project=project, report=report)
        report("Checking source hashes, measurements and selection links")
        check.main(project=project, report=report)
        report("Combining all rows by MJD in master_photometry.csv")
        merge.main(project=project, report=report)
    if not master.is_file():
        raise FileNotFoundError(
            f"Missing {master}. Use main(project=project, rebuild=True) with the publication inputs present."
        )
    report("Calibrating selected measurements to AB magnitudes and flux densities in µJy")
    points = load_master(master, project=project)
    stats = calibrate(points, previous_systems(project), report)
    if project.fit:
        quality(points)
    root.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        folder = Path(tmp)
        write_tables(folder, points, stats)
        for item in sorted(folder.iterdir()):
            item.replace(root / item.name)
    kept = [p for p in points if not p.reason]
    report(
        f"  {len(points):,} candidates, {len(kept):,} included, {len(points) - len(kept):,} rejected "
        f"at calibration. Included rows contain {sum(p.limit for p in kept):,} upper limits "
        f"and {sum(p.native_only for p in kept):,} timing-only measurements."
    )
    rejected = Counter((p.paper, p.reason) for p in points if p.reason)
    for (paper, reason), count in rejected.most_common():
        report(f"    {paper} | rejected {count:,} | {EXCLUSION_REASONS[reason]} ({reason})")
    report_extinction(points, project, report)
    for (series, band, result), rows in sorted(
        group(
            [
                p
                for p in points
                if p.system_check
                and p.system_check.result in {"review", "ambiguous", "unverified", "switched"}
            ],
            lambda p: (p.series, p.band, p.system_check.result),
        ).items()
    ):
        report(f"  AB/Vega {result} | {series} {band} ({len(rows)} rows, using {rows[0].system})")
    return root / "final_photometry.csv"
