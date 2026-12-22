"""Regression checks using synthetic measurements."""

from __future__ import annotations

import tempfile
import unittest
from dataclasses import replace
from pathlib import Path

import astropy.units as u
import numpy as np
from dust_extinction.parameter_averages import G23

from transientdata import download
from transientdata import finalize as f
from transientdata.project import load_project

EXAMPLE = Path(__file__).parent / "data" / "project.json"
PROJECT = replace(load_project(EXAMPLE, output_dir=Path(tempfile.gettempdir())), fit=True)
T0 = float(PROJECT.t0)


def phot(**kw):
    values = {
        "row_id": "test",
        "arxiv_id": "example",
        "dataset_id": "example__camera",
        "bibcode": "publication",
        "mag": "15",
        "mag_err": ".02",
        "mag_err_adopted": "",
        "mag_obs": "15",
        "mag_obs_status": "as_published",
        "flux": "",
        "flux_err": "",
        "mjd": str(T0 + 10),
        "band_id": "g",
        "passband_class": "filtered",
        "filter_id": "SLOAN/SDSS.g",
        "lambda_eff_A": "4671.8",
        "filter_basis": "stated_in_table",
        "det_flag": "detection",
        "mag_sys": "AB",
        "telescope": "Example",
        "instrument": "unknown",
        "facility_note": "",
        "distmod_applied": "no",
        "is_synthetic": "no",
        "source_flag": "",
        "saturated": "no",
        "err_zero_flag": "no",
        "duplicate_review": "",
        "system_inference": "",
        "mw_ext": "no",
        "host_ext": "no",
        "time_quant": "0.001",
        "mjd_err": "",
    }
    values.update(kw)
    return f.prepare(values, PROJECT)


class CalibrationTests(unittest.TestCase):
    def test_mw_once(self):
        apparent = phot()
        corrected = phot(mag="14.8", mag_obs_status="restored")
        expected = 15 - PROJECT.ebv * PROJECT.rv * G23(Rv=3.1, renorm=True)(4671.8 * u.AA)
        self.assertAlmostEqual(apparent.mag, float(expected))
        self.assertAlmostEqual(apparent.mag, corrected.mag)
        self.assertAlmostEqual(apparent.values()[2], (expected * u.ABmag).to_value(u.uJy))
        self.assertAlmostEqual(apparent.values()[3], f.K * 0.02 * apparent.values()[2])

    def test_system_specific(self):
        opt = phot(band_id="U", mag_sys="Vega", filter_id="Generic/Bessell.U")
        uv = phot(band_id="U", mag_sys="Vega", filter_id="Swift/UVOT.U")
        self.assertAlmostEqual(uv.ab - opt.ab, 0.23)
        self.assertEqual(phot(mag_sys="unknown").reason, "sys")
        self.assertEqual(phot(instrument="Declared").row["instrument"], "Declared")

    @staticmethod
    def series(
        assumed="Vega",
        true="AB",
        bands=("J", "H", "Ks"),
        days=range(120, 130),
        target_days=None,
        grey=0,
        target_basis="inferred_from_instrument_default",
    ):
        points = []
        for b in bands:
            for source in ("reference", "test"):
                ref = source == "reference"
                for day in days if ref or target_days is None else target_days:
                    delta = f.STANDARD[b] if not ref and true == "Vega" else 0
                    mag = str(14 + 0.015 * (day - 120) - delta + (0 if ref else grey))
                    points.append(
                        phot(
                            dataset_id=source + "__camera",
                            bibcode=source,
                            instrument="camera",
                            mag_sys="AB" if ref else assumed,
                            band_id=b,
                            filter_id="2MASS/2MASS." + b,
                            lambda_eff_A=str({"J": 12350, "H": 16620, "Ks": 21590}[b]),
                            magsys_basis="stated_in_table" if ref else target_basis,
                            mag=mag,
                            mag_obs=mag,
                            mjd=str(T0 + day),
                            calib_ref="2MASS",
                        )
                    )
        return points

    def test_system_recovery_both_directions(self):
        for initial, actual in (("AB", "Vega"), ("Vega", "AB")):
            points = self.series(initial, actual)
            f.calibrate(points)
            for p in points:
                self.assertAlmostEqual(p.mag + p.mw, 14 + 0.015 * (p.t - 120))
                if p.paper == "test":
                    self.assertEqual(p.row["mag_sys"], initial)
                    self.assertEqual(p.system, actual)
                    self.assertEqual(p.flag, "sysFit")
                    self.assertEqual(p.system_check.nights, 10)
                    self.assertEqual(p.offset, 0)
                    self.assertAlmostEqual(f.flux_to_mag(p.values()[2]), p.mag)
                else:
                    self.assertIsNone(p.system_check)

    def test_no_switch_on_weak_or_dependent_evidence(self):
        for points in (
            self.series(bands=("J",)),
            self.series(days=[120] * 30),
            self.series("AB", "AB", grey=0.91),
            self.series("Vega", "Vega"),
        ):
            f.check_systems(points)
            for p in points:
                self.assertEqual(p.system, p.row["mag_sys"])
        for change in ("same paper", "wrong filter", "duplicate", "limit", "inferred reference"):
            points = self.series()
            targets = [p for p in points if p.paper == "test"]
            for p in points:
                if p.paper == "reference":
                    if change == "same paper":
                        p.paper = "test"
                    elif change == "wrong filter":
                        p.row["filter_id"] = "Other/" + p.band
                    elif change == "duplicate":
                        p.row["duplicate_review"] = "possible reuse"
                    elif change == "limit":
                        p.limit = True
                    else:
                        p.row["magsys_basis"] = "inferred_from_context"
            f.check_systems(points)
            self.assertTrue(
                all(p.system == "Vega" and p.system_check.result == "unverified" for p in targets)
            )

    def test_protect_explicit_and_flux_data(self):
        points = self.series(target_basis="stated_in_text")
        points += [
            phot(
                band_id="J",
                mag_sys="Vega",
                magsys_basis="inferred_from_instrument_default",
                filter_id="2MASS/2MASS.J",
                system_pub="ABMag",
            ),
            phot(flux="56", mag="", flux_err="1.5", mag_sys="na", mag_obs_status="na"),
        ]
        f.check_systems(points)
        self.assertTrue(all(p.system_check is None for p in points))
        self.assertTrue(all(p.system == "Vega" for p in points if p.paper == "test"))
        self.assertEqual(points[-2].system, "AB")
        self.assertEqual(points[-2].ab, 0)
        self.assertIsNone(points[-1].system_check)

    def test_late_gap_flags_without_extrapolating_flux(self):
        points = self.series(days=range(130, 139), target_days=range(146, 155))
        f.check_systems(points)
        for p in points:
            if p.paper == "test":
                self.assertEqual(p.flag, "sys?")
                self.assertEqual(p.system_check.method, "boundary")
                self.assertEqual(p.system_check.gap, 8)
                self.assertAlmostEqual(p.system_check.ab_residual, 0)
                self.assertAlmostEqual(p.system_check.vega_residual, f.STANDARD[p.band])
                self.assertEqual(p.system, "Vega")
                self.assertIsNone(p.pred)
        for early, late in [(range(75, 85), range(90, 99)), (range(120, 125), range(160, 170))]:
            points = self.series(days=early, target_days=late)
            f.check_systems(points)
            self.assertTrue(
                all(p.system_check.result == "unverified" for p in points if p.paper == "test")
            )

    def test_system_test_allows_prior_extinction(self):
        points = self.series()
        for p in points:
            if p.paper == "test":
                p.state = "uncertain"
                p.row.update(
                    mw_ebv=str(f.STANDARD[p.band] / f.extinction(p.wave, 1)),
                    host_ebv="",
                    ext_rv="3.1",
                    ext_law="G23",
                )
                # Test the opposite sign, where reversal of dust can explain a negative residual.
                p.system = p.row["mag_sys"] = "AB"
                p.ab = 0
                p.native -= f.STANDARD[p.band]
        f.check_systems(points)
        self.assertTrue(all(p.system == "AB" for p in points))

    def test_raw_and_limit(self):
        for mode in ("unfiltered", "unknown", "nonstandard"):
            r = phot(passband_class=mode, det_flag="upper_limit")
            self.assertEqual(r.wave, 0)
            self.assertEqual(r.values(), (15.0, None, None, None))
            self.assertEqual(r.role, "native_limit")
            self.assertEqual(r.flag, "natLim")
            self.assertIs(r.export()[8], True)
            self.assertIs(r.export()[-1], True)
            self.assertFalse(f.usable(r))
        p = phot(det_flag="upper_limit", mag_err="")
        self.assertIsNone(p.values()[3])
        self.assertFalse(f.usable(p))
        self.assertGreater(p.values()[2], f.mag_to_flux(15))

    def test_native_photometry_is_timing_only(self):
        p = phot(passband_class="unfiltered", mag_sys="unknown", band_id="Clear")
        self.assertEqual(p.role, "native_detection")
        self.assertEqual(p.values(), (15, 0.02, None, None))
        self.assertTrue(p.export()[-1])
        self.assertFalse(f.usable(p))
        noisy = phot(passband_class="nonstandard", mag_err="0.65")
        self.assertEqual(noisy.flag, "noisy")
        self.assertTrue(noisy.export()[-1])
        for kw in ({"saturated": "yes"}, {"source_flag": "0x0040"}):
            self.assertFalse(phot(passband_class="unfiltered", **kw).export()[-1])
        synthetic = phot(passband_class="unfiltered", is_synthetic="yes")
        self.assertEqual((synthetic.flag, synthetic.export()[-1]), ("synth", True))
        self.assertFalse(f.usable(phot(is_synthetic="yes")))

    def test_signed_flux(self):
        for flux in ("-7", "0", "10"):
            p = phot(
                mag="",
                mag_err="",
                flux=flux,
                flux_err="2",
                mag_sys="na",
                det_flag="measurement",
                mag_obs_status="na",
            )
            mag, _, val, err = p.values()
            self.assertAlmostEqual(val / err, float(flux) / 2)
            self.assertEqual(mag is None, float(flux) <= 0)
            self.assertFalse(p.limit)
            self.assertFalse(p.reason)

    def test_distinct_passbands(self):
        for band in ("U", "B", "V"):
            space = phot(band_id=band, filter_id="Swift/UVOT." + band)
            ground = phot(band_id=band, filter_id="Generic/Bessell." + band)
            self.assertNotEqual(space.band, ground.band)
        self.assertEqual(phot(band_id="Custom", filter_id="Example/Custom").band, "Custom")
        self.assertEqual(phot().row["instrument"], "unknown")

    def test_offsets_and_cadence(self):
        self.assertIsNone(f.robust_shift({1: [0.3] * 100}))
        self.assertFalse(f.robust_shift({i: [0.1 * (-1) ** i] for i in range(8)})[-1])
        self.assertTrue(f.robust_shift({i: [-0.14, -0.14] for i in range(8)})[-1])
        train = [phot(mjd=str(T0 + day)) for day in np.arange(8.0, 12.0, 0.2)]
        t = phot(mag="17", mag_obs="17")
        f.predict(train, [t])
        self.assertIsNone(t.pred)
        t.paper = "another"
        f.predict(train, [t])
        self.assertAlmostEqual(t.pred, train[0].mag)
        t.t = 900.0
        t.pred = None
        f.predict(train, [t])
        self.assertIsNone(t.pred)

    def test_recover_dust_and_outlier(self):
        points = []
        for b, w in [("B", 4381), ("i", 7500), ("V", 5445)]:
            delta = f.extinction(w, 0.04)
            for d in range(12, 35):
                for ref in (True, False):
                    v = 15 + d * 0.002 - (0 if ref else delta)
                    points.append(
                        phot(
                            mjd=str(T0 + d),
                            band_id=b,
                            lambda_eff_A=str(w),
                            filter_id="Test." + b,
                            mag=str(v),
                            mag_obs=str(v),
                            bibcode="ref" if ref else "shifted",
                            dataset_id="sample__" + str(ref),
                            mag_obs_status="as_published" if ref else "uncertain",
                            mw_ext="no" if ref else "unknown",
                            host_ext="no" if ref else "unknown",
                            mw_ebv="0.01",
                            host_ebv="0.03",
                            ext_law="",
                            ext_rv="3.1",
                        )
                    )
        stats = f.calibrate(points)
        self.assertTrue(all(stats[("sample__False", b)]["method"] == "dust" for b in "BiV"))
        self.assertAlmostEqual(points[1].mag, points[0].mag)
        points[21].native += 1.3
        f.quality(points)
        self.assertEqual(points[21].reason, "out")
        self.assertFalse(points[7].reason)

    def test_input_validation(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "bad.csv"
            p.write_text("mjd,mag\n59000,10\n", encoding="utf8")
            with self.assertRaises(ValueError):
                f.load_master(p, project=PROJECT)
        self.assertTrue(download.skip_asset("image.fits"))


if __name__ == "__main__":
    unittest.main()
