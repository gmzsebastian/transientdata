"""Filters, magnitude systems, time columns, table titles and synthetic data, using made-up tables."""

from __future__ import annotations

import contextlib
import csv
import io
import json
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import transientdata as td
from transientdata import download, extinction, space, tables
from transientdata import finalize as f

A, B = "2020ApJ...900...11X", "2021ApJ...900...10X"
NAME = "SN Example"


def mrt(title, columns, rows):
    """A fixed-width table with 14-character columns."""
    head = [f"Title: Paper\nTable: {title}\n" + "=" * 20, "Byte-by-byte Description of file: x.mrt",
            "-" * 20, " Bytes Format Units Label Explanations", "-" * 20]
    for i, (label, unit) in enumerate(columns):
        head.append(f" {i * 14 + 1}-{i * 14 + 13} A13 {unit} {label} text")
    body = ["".join(str(v).ljust(14) for v in row).rstrip() for row in rows]
    return "\n".join([*head, "-" * 20, *body]) + "\n"


class ReaderCase(unittest.TestCase):
    def setUp(self):
        tmp = self.enterContext(tempfile.TemporaryDirectory())
        self.root = Path(tmp).resolve()
        self.folder = self.root / NAME
        self.enterContext(contextlib.chdir(tmp))
        self.log = self.enterContext(contextlib.redirect_stdout(io.StringIO()))
        self.enterContext(patch.dict("os.environ", {"ADS_TOKEN": "", "ADS_DEV_KEY": ""}))
        self.enterContext(patch.object(download.Network, "read", side_effect=OSError("offline")))

    def run_paper(self, files, code=A, **kw):
        """Process the given tables as one paper and return the final rows."""
        folder = self.folder / "papers" / code / "source/manual"
        folder.mkdir(parents=True, exist_ok=True)
        for name, text in files.items():
            (folder / name).write_text(text, encoding="utf8")
        path = td.process_paper(code, target=NAME, offline=True, **kw)
        return self.read(path.name)

    def read(self, name):
        with (self.folder / name).open(encoding="utf8", newline="") as stream:
            return list(csv.DictReader(stream))

    def master(self):
        return self.read("master_photometry.csv")

    def audit(self):
        return self.read("calibration_audit.csv")


class SwiftSystemTests(ReaderCase):
    """SN with a flat AB spectrum at 15 mag, so the expected AB color of any two filters is 0."""

    header = "MJD,filter,mag,mag_err\n"
    days = (59020, 59021, 59022)

    def swift(self, system, bands=("UVW1", "UVM2", "B", "V"), days=days, shift=0.0):
        lines = [
            f"{day},Swift_{band},{15 + shift - (f.UVOT[band] if system == 'Vega' else 0):.2f},0.05"
            for day in days for band in bands
        ]
        return self.header + "\n".join(lines) + "\n"

    def reference(self, bands=("UVW1", "UVM2"), days=days, system="Vega"):
        lines = ["58999,g,AB,15.0,0.05"]
        for day in days:
            for band in bands:
                offset = f.UVOT.get(band.removeprefix("Swift_"), 0) if system == "Vega" else 0
                lines.append(f"{day + 0.3},{band},{system},{15 - offset:.2f},0.05")
        return "MJD,filter,magsys,mag,mag_err\n" + "\n".join(lines) + "\n"

    def check(self, system, result, method=None):
        audit = [r for r in self.audit() if r["row_id"].startswith(B)]
        self.assertEqual({r["system"] for r in audit}, {system})
        self.assertEqual({r["system_check"] for r in audit}, {result})
        flag = {"chosen": "sysFit", "assumed": "sys?"}[result]
        self.assertEqual({r["flag"] for r in audit}, {flag})
        if method:
            self.assertEqual({r["system_test"] for r in audit}, {method})
            self.assertTrue(all(r["system_reference"] and r["residual_if_ab_mag"] for r in audit))
        self.assertEqual(self.log.getvalue().count(f"Magnitude system | {B}"), 1)

    def test_clear_answers_from_another_paper(self):
        for system in ("AB", "Vega"):
            with self.subTest(system=system):
                self.run_paper({"phot.csv": self.reference([f"Swift_{b}" for b in ("UVW1", "UVM2")])})
                self.log.truncate(0)
                rows = [r for r in self.run_paper({"uvot.csv": self.swift(system)}, B) if r["bibcode"] == B]
                self.check(system, "chosen", "same filter")
                # Swift B and V follow the UV filters.
                for r in rows:
                    self.assertAlmostEqual(float(r["Magnitude"]), 15, places=6)
                self.assertTrue(all(r["included"] == "True" for r in rows))

    def test_nearby_filters(self):
        # UVM2 lies between UVW2 and UVW1. Only those two have a stated system.
        for system in ("AB", "Vega"):
            with self.subTest(system=system):
                self.run_paper({"phot.csv": self.reference(["Swift_UVW1", "Swift_UVW2"])})
                self.log.truncate(0)
                self.run_paper({"uvot.csv": self.swift(system, ("UVM2", "V"))}, B)
                self.check(system, "chosen", "nearby filters")

    def test_ground_and_swift_u_are_different_filters(self):
        text = "MJD,filter,magsys,mag,mag_err\n" + "".join(f"{d},U,AB,15,.05\n" for d in self.days)
        self.run_paper({"phot.csv": text})
        self.run_paper({"uvot.csv": self.swift("Vega", ("U",))}, B)
        self.check("Vega", "chosen", "nearby filters")
        self.assertEqual({r["Filter"] for r in self.read("final_photometry.csv")}, {"U", "UVOT.U"})

    def test_thermal_limit(self):
        # Hot supernova close to the Rayleigh-Jeans limit, with no other UV data at all.
        def hot(band):
            wave = {"UVW1": 2600, "UVM2": 2246, "V": 5468}[band]
            return 15 + 5 * f.math.log10(wave / 5468) + (0 if band == "V" else 0.8)

        def table(system):
            return self.header + "".join(
                f"{day},Swift_{b},{hot(b) - (f.UVOT[b] if system == 'Vega' else 0):.2f},.03\n"
                for day in self.days for b in ("UVW1", "UVM2", "V")
            )

        self.run_paper({"phot.csv": self.header + "58999,r,18,.1\n"})
        self.run_paper({"uvot.csv": table("Vega")}, B)
        self.check("Vega", "chosen", "thermal limit")
        # The same supernova in AB is possible in either system, which leaves the default.
        self.log.truncate(0)
        self.run_paper({"uvot.csv": table("AB")}, B)
        self.check("AB", "assumed")

    def test_no_evidence_gives_ab_and_a_flag(self):
        self.run_paper({"phot.csv": self.header + "58999,r,18,.1\n"})
        rows = self.run_paper({"uvot.csv": self.swift("Vega", ("UVW1", "V"))}, B)
        self.check("AB", "assumed")
        self.assertEqual([r["Magnitude"] for r in rows if r["Filter"] == "UVW1"], ["13.49"] * 3)

    def test_dust_correction_is_not_mistaken_for_vega(self):
        # AB magnitudes corrected for E(B-V) = 0.1 are 0.6 to 0.9 mag brighter.
        text = self.header + "".join(
            f"{d},Swift_{b},{15 - f.extinction(f.number(w), 0.1):.2f},.05\n"
            for d in self.days for b, w in (("UVW1", 2600), ("UVM2", 2246))
        )
        self.run_paper({"phot.csv": self.reference(["Swift_UVW1", "Swift_UVM2"])})
        self.run_paper({"uvot.csv": text}, B)
        self.check("AB", "assumed")

    def test_unclear_comparisons_do_not_vote(self):
        # Vega data in one filter. A point 0.7 mag too faint fits neither system, and one 1.51 mag
        # too faint looks like AB.
        days = range(59020, 59025)
        self.run_paper({"phot.csv": self.reference(["Swift_UVW1"], days)})
        for shifts, system, result in (
            ((0, 0, 0, 0.7, 0.7), "Vega", "chosen"),  # 3 agree, 2 unclear
            ((0, 0, 0.7, 0.7, 0.7), "AB", "assumed"),  # most are unclear
            ((0, 0, 0, 1.51, 1.51), "AB", "assumed"),  # 3 against 2
            ((0, 0, 0, 1.51, 0.7), "Vega", "chosen"),  # 3 against 1
        ):
            with self.subTest(shifts=shifts):
                self.log.truncate(0)
                text = self.header + "".join(
                    f"{day},Swift_UVW1,{15 - f.UVOT['UVW1'] + shift:.2f},.05\n"
                    for day, shift in zip(days, shifts, strict=True)
                )
                self.run_paper({"uvot.csv": text}, B)
                self.check(system, result)

    def test_later_paper_changes_an_earlier_answer(self):
        self.run_paper({"uvot.csv": self.swift("Vega")}, B)
        self.assertEqual({r["flag"] for r in self.audit()}, {"sys?"})
        self.log.truncate(0)
        self.run_paper({"phot.csv": self.reference(["Swift_UVW1", "Swift_UVM2"])})
        self.check("Vega", "chosen", "same filter")
        self.assertIn("Changed from AB to Vega since the last run", self.log.getvalue())

    def test_printed_system_never_changes(self):
        self.run_paper({"phot.csv": self.reference(["Swift_UVW1", "Swift_UVM2"])})
        for printed in ("AB", "Vega"):
            text = "MJD,filter,magsys,mag,mag_err\n" + "".join(
                f"{d},Swift_{b},{printed},15,.05\n" for d in self.days for b in ("UVW1", "UVM2")
            )
            self.run_paper({"uvot.csv": text}, B)
            rows = [r for r in self.audit() if r["row_id"].startswith(B)]
            self.assertEqual({(r["system"], r["system_check"]) for r in rows}, {(printed, "")})

    def test_inferred_and_synthetic_data_are_not_references(self):
        # Both papers lack a system, so neither can settle the other.
        self.run_paper({"phot.csv": self.swift("AB", days=(58999, *self.days))})
        self.run_paper({"uvot.csv": self.swift("Vega")}, B)
        self.assertEqual({r["flag"] for r in self.audit()}, {"sys?"})
        text = mrt(
            "Synthetic photometry from spectra", [("MJD", "d"), ("Band", "---"), ("Magsys", "---"),
            ("Mag", "mag"), ("e_Mag", "mag")],
            [(d, f"Swift_{b}", "Vega", f"{15 - f.UVOT[b]:.2f}", "0.05")
             for d in (58999, *self.days) for b in ("UVW1", "UVM2")],
        )
        (self.folder / "papers" / A / "source/manual/phot.csv").unlink()
        self.run_paper({"phot.mrt": text})
        self.assertEqual({r["row_id"][:19]: r["flag"] for r in self.audit()}, {A: "synth", B: "sys?"})


class SpaceFilterTests(ReaderCase):
    def test_published_reference_values(self):
        # WFC3 ISR 2021-04, F814W on UVIS1: ST 25.961, AB 25.127, Vega 24.699, pivot 8039.1 A.
        fid = "HST/WFC3_UVIS.F814W"
        self.assertAlmostEqual(space.pivot(fid), 8039.1, delta=0.2)
        self.assertAlmostEqual(space.ab_offset(fid, "Vega"), 25.127 - 24.699, places=2)
        self.assertAlmostEqual(space.ab_offset(fid, "ST"), 25.127 - 25.961, places=2)

    def test_values_in_a_filter_column(self):
        rows = self.run_paper({"phot.csv": (
            "MJD,filter,instrument,magsys,mag,mag_err\n"
            "59001,F814W,WFC3/UVIS,AB,20,.1\n"
            "59002,HST_F814W,ACS/WFC,Vega,20,.1\n"
            "59003,F814W,WFPC2,ST,20,.1\n"
            "59004,F814W,,AB,20,.1\n"
            "59005,ACS_F814W,,,20,.1\n"
            "59006,F814W,,,20,.1\n"
            "59007,JWST/NIRCam F200W,,Vega,20,.1\n"
            "59008,I,,Vega,20,.1\n"
            "59009,F160W,NICMOS,AB,20,.1\n"
        )})
        audit = self.audit()
        self.assertEqual([r["filter_id"] for r in audit], [
            "HST/WFC3_UVIS.F814W", "HST/ACS_WFC.F814W", "HST/WFPC2.F814W", "HST/WFC3_UVIS.F814W",
            "HST/ACS_WFC.F814W", "HST/WFC3_UVIS.F814W", "JWST/NIRCam.F200W", "Generic.I", "F160W",
        ])
        self.assertEqual([r["Filter"] for r in rows[:8]], ["F814W"] * 6 + ["F200W", "I"])
        self.assertEqual([r["flag"] for r in rows], [
            "ext?", "ext?", "ext?", "cam?", "sys?", "sys?|cam?", "ext?", "ext?", "native",
        ])
        offsets = [float(r["Magnitude"]) - 20 for r in rows[:7]]
        self.assertEqual(offsets[0], 0)
        self.assertAlmostEqual(offsets[1], 2.5 * f.math.log10(3631 / 2440.7), places=4)
        self.assertAlmostEqual(offsets[2], 18.692 - 5 * f.math.log10(8001.6), places=4)
        self.assertEqual(offsets[3:6], [0, 0, 0])
        self.assertGreater(offsets[6], 1.6)
        self.assertTrue(all(float(r["Flux"]) > 0 for r in rows[:8]))
        # Published values are never overwritten.
        self.assertEqual({r["mag_pub"] for r in self.master()}, {"20"})

    def test_headings_and_caption(self):
        columns = [("MJD", "d"), ("F814W", "mag"), ("F814W_err", "mag"), ("F606W", "mag"), ("e_F606W", "mag")]
        for title, flag in (("HST ACS/WFC photometry", "sys?"), ("Late photometry", "sys?|cam?")):
            rows = self.run_paper({"phot.mrt": mrt(title, columns, [(59001, 20, 0.1, 21, 0.2)])})
            self.assertEqual({(r["Filter"], r["Magnitude"], r["flag"]) for r in rows},
                             {("F814W", "20", flag), ("F606W", "21", flag)})
            self.assertEqual({r["mag_err"] for r in self.master()}, {"0.1", "0.2"})

    def test_st_is_only_for_space_filters(self):
        with self.assertRaisesRegex(ValueError, "ST magnitudes are only supported"):
            self.run_paper({"phot.csv": "MJD,filter,magsys,mag,mag_err\n59001,g,ST,20,.1\n"})


class CellTests(ReaderCase):
    def test_errors_in_the_same_cell(self):
        cells = ("15.0(0.1)", "15.0 (0.1)", "15.0 +/- 0.1", "15.0+/-0.1", "15.0 ± 0.1", r"15.0 \pm 0.1")
        text = "MJD,filter,mag\n" + "".join(f"{59001 + i},g,{c}\n" for i, c in enumerate(cells))
        self.assertEqual(len(self.run_paper({"phot.csv": text})), len(cells))
        self.assertEqual({(r["mag"], r["mag_err"]) for r in self.master()}, {("15.0", "0.1")})
        rows = self.run_paper({"phot.csv": "MJD,filter,flux (mJy)\n59001,g,2.0(0.5)\n"})
        self.assertEqual((float(rows[0]["Flux"]), float(rows[0]["Flux Error"])), (2000, 500))

    def test_ambiguous_errors_stop(self):
        for cell in ("15.02(3)", "15.02 (12)"):
            with self.assertRaises(ValueError) as caught:
                self.run_paper({"phot.csv": f"MJD,filter,mag\n59000,g,15.0(0.1)\n59001,g,{cell}\n"})
            for text in ("record 2", cell, "last printed digits"):
                self.assertIn(text, str(caught.exception))
        with self.assertRaisesRegex(ValueError, "Ambiguous measurement or uncertainty"):
            self.run_paper({"phot.csv": "MJD,filter,mag,mag_err\n59001,g,15.0(0.1),0.2\n"})
        # An empty error column is not a second error.
        rows = self.run_paper({"phot.csv": "MJD,filter,mag,mag_err\n59001,g,15.0(0.1),\n"})
        self.assertEqual(rows[0]["included"], "True")


class AtlasTests(ReaderCase):
    def found(self, text):
        self.run_paper({"phot.csv": text})
        return {(r["filter_id"].split(".")[-1], r["mag"], r["mag_err"]) for r in self.master()}

    def test_per_filter_headings(self):
        for text, expected in (
            ("MJD,g,g_err,o,o_err\n59001,15,.1,16,.2\n", {("g", "15", ".1"), ("o", "16", ".2")}),
            ("MJD,o,o_err,c,c_err\n59001,15,.1,16,.2\n", {("o", "15", ".1"), ("c", "16", ".2")}),
            ("MJD,o,e_o,c,e_c\n59001,15,.1,16,.2\n", {("o", "15", ".1"), ("c", "16", ".2")}),
            ("MJD,orange,orange_err,cyan,cyan_err\n59001,15,.1,16,.2\n",
             {("o", "15", ".1"), ("c", "16", ".2")}),
            ("MJD,ATLAS_orange,e_ATLAS_orange,ATLAS_c\n59001,15,.1,16\n",
             {("o", "15", ".1"), ("c", "16", "")}),
            ("MJD,omag,e_omag\n59001,15,.1\n", {("o", "15", ".1")}),
        ):
            with self.subTest(text=text):
                self.assertEqual(self.found(text), expected)

    def test_filter_column(self):
        self.run_paper({"phot.csv": "MJD,filter,mag,mag_err\n" + "".join(
            f"{59001 + i},{name},15,.1\n" for i, name in enumerate(
                ("o", "orange", "ATLAS_orange", "ATLAS-o", "c", "Cyan", "ATLAS_cyan"))
        )})
        self.assertEqual([r["Filter"] for r in self.read("final_photometry.csv")], ["o"] * 4 + ["c"] * 3)

    def test_other_c_column_is_left_out_and_logged(self):
        self.assertEqual(self.found("MJD,g,g_err,c\n59001,15,.1,3\n"), {("g", "15", ".1")})
        self.assertRegex(self.log.getvalue(), r"Left out of .*phot\.csv .*: c\n")

    def test_omag_is_observed_with_a_filter_column(self):
        self.assertEqual(self.found("MJD,filter,omag,e_omag\n59001,g,15,.1\n"), {("g", "15", ".1")})

    def test_omag_limits(self):
        self.run_paper({"phot.csv": "MJD,omag,e_omag,l_omag\n59001,19,,>\n59002,15,.1,\n"})
        self.assertEqual([r["Upper Limit"] for r in self.read("final_photometry.csv")], ["True", "False"])

    def test_columns_left_out_are_logged(self):
        self.found("MJD,filter,mag,mag_err,absMag,e_absMag,flux,image\n59001,g,15,.1,-18,.1,3,a\n")
        self.assertRegex(self.log.getvalue(), r"not read as photometry: absMag, flux\n")


class TimeTests(ReaderCase):
    def test_heliocentric_and_barycentric(self):
        for kind, frame, error in (("HJD", "heliocentric", "0.006"), ("BJD", "barycentric", "0.007")):
            with self.subTest(kind=kind):
                rows = self.run_paper({"phot.csv": f"{kind},filter,mag,mag_err\n2459001.75,g,15,.1\n"})
                self.assertEqual(rows[0]["MJD"], "59001.25")
                master = self.master()[0]
                self.assertEqual((master["mjd_err"], master["time_frame"]), (error, frame))
                self.assertEqual(master["time_pub"], "2459001.75")
                self.assertIn(f"{frame.capitalize()} time", master["warning"])
                self.assertEqual(self.audit()[0]["timing_error_days"], error)

    def test_priority(self):
        self.run_paper({"phot.csv": "HJD,MJD,filter,mag,mag_err\n2459009.5,59001,g,15,.1\n"})
        self.assertEqual((self.master()[0]["mjd"], self.master()[0]["mjd_err"]), ("59001", ""))
        self.run_paper({"phot.csv": "date,BJD,HJD,filter,mag,mag_err\n2020-01-01,2459002.5,2459001.5,g,15,.1\n"})
        self.assertEqual(self.master()[0]["mjd"], "59001.0")

    def test_shifted_times_do_not_match(self):
        good = {"good.csv": "MJD,filter,mag,mag_err\n59001,g,15,.1\n"}
        rows = self.run_paper(good | {"bad.csv": "HJD-2450000,filter,mag,mag_err\n9001.5,g,16,.1\n"})
        self.assertEqual(len(rows), 1)
        with self.assertWarns(UserWarning):
            rows = self.run_paper(good | {"bad.csv": "HJD,filter,mag,mag_err\n9001.5,g,16,.1\n"})
        self.assertEqual(len(rows), 1)
        self.assertIn("looks shifted", self.log.getvalue())


class TitleTests(ReaderCase):
    good = {"phot.csv": "MJD,filter,mag,mag_err\n59001,g,15,.1\n"}
    columns = [("MJD", "d"), ("Band", "---"), ("Mag", "mag"), ("e_Mag", "mag")]
    rows = [(55000, "g", 24, 0.2), (59003, "g", 16, 0.1)]

    def zero(self):
        return {r["reference_mjd"] for r in self.master()}

    def test_judgement(self):
        for title, kind in (
            ("Progenitor and SN photometry", "mixed"),
            ("Photometry of SN 2020abc and comparison stars", "mixed"),
            ("Host galaxy subtracted photometry", "mixed"),
            ("Pre-explosion Differential Flux", "other"),
            ("Pre-explosion photometry of SN 2020abc", "other"),
            ("Comparison stars in the field of SN 2020abc", "other"),
            ("Synthetic photometry from the spectra", "synthetic"),
            ("Synthetic photometry", "aside"),
            ("Synthetic photometry of model spectra", "aside"),
            ("Model light curves", "aside"),
            ("Photometry of SN 2020abc", ""),
            ("Photometry used in the model fits", ""),
        ):
            with self.subTest(title=title):
                self.assertEqual(tables.judge_title(title)[0], kind)

    def test_mixed_title_keeps_rows_with_a_visible_warning(self):
        text = mrt("Progenitor and SN photometry", self.columns, self.rows)
        rows = self.run_paper(self.good | {"mixed.mrt": text})
        self.assertEqual([(r["MJD"], r["flag"]) for r in rows], [("59001", "ext?"), ("59003", "title?")])
        self.assertEqual(self.zero(), {"59001"})
        self.assertEqual({r["selection_reason"] for r in self.master() if r["mjd"] == "55000"},
                         {"Before reference epoch"})

    def test_label_column_separates_rows(self):
        columns = [*self.columns, ("Object", "---")]
        rows = [(*self.rows[0], "Progenitor"), (59002, "g", 24, 0.2, "Progenitor"), (*self.rows[1], "SN")]
        result = self.run_paper(self.good | {"mixed.mrt": mrt("Progenitor and SN photometry", columns, rows)})
        self.assertEqual([(r["MJD"], r["flag"]) for r in result], [("59001", "ext?"), ("59003", "ext?")])
        reasons = [r["selection_reason"] for r in self.master() if r["selected"] == "no"]
        self.assertEqual(reasons, ["Row labelled 'Progenitor' in Object"] * 2)

    def test_object_column_with_the_target(self):
        columns = [*self.columns, ("Object", "---")]
        rows = [(*self.rows[1], NAME), (59003, "g", 12, 0.1, "Star 1")]
        result = self.run_paper(self.good | {"stars.mrt": mrt("SN and comparison stars", columns, rows)})
        self.assertEqual([r["Magnitude"] for r in result], ["15", "16"])
        self.assertIn("Skipped 1 measurements of other objects", self.log.getvalue())
        # Names of stars alone say nothing about the target.
        result = self.run_paper(self.good | {"stars.mrt": mrt("Comparison stars", columns, rows[1:])})
        self.assertEqual(len(result), 1)

    def test_other_title_is_set_aside_with_a_reason(self):
        text = mrt("Pre-explosion photometry", self.columns, self.rows)
        rows = self.run_paper(self.good | {"early.mrt": text})
        self.assertEqual([r["MJD"] for r in rows], ["59001"])
        aside = [r for r in self.master() if r["selected"] == "no"]
        self.assertEqual([r["mjd"] for r in aside], ["55000", "59003"])
        self.assertTrue(all("not about the supernova" in r["selection_reason"] for r in aside))
        self.assertEqual(self.zero(), {"59001"})

    def test_unreadable_table_that_is_set_aside_does_not_stop_the_run(self):
        text = mrt("Comparison stars", self.columns, [(59001, "g", "15.02(3)", "")])
        self.assertEqual(len(self.run_paper(self.good | {"stars.mrt": text})), 1)
        self.assertIn("could not be read", self.log.getvalue())

    def test_doubtful_tables_never_set_phase_zero(self):
        text = mrt("Progenitor and SN photometry", self.columns, self.rows)
        with self.assertRaisesRegex(ValueError, "Supply reference_mjd"):
            self.run_paper({"mixed.mrt": text})
        self.assertEqual(len(self.run_paper({"mixed.mrt": text}, reference_mjd=59000)), 1)

    def test_early_upper_limits_in_a_mixed_table_are_kept(self):
        rows = [(55000, "g", 24, 0.2), (56000, "g", ">25.0", ""), (59000.5, "g", ">20.0", ""), *self.rows[1:]]
        text = mrt("Progenitor and SN photometry", self.columns, rows)
        result = self.run_paper(self.good | {"mixed.mrt": text})
        self.assertEqual([(r["MJD"], r["flag"], r["included"]) for r in result], [
            ("56000", "limit|title?", "True"), ("59000.5", "limit|title?", "True"),
            ("59001", "ext?", "True"), ("59003", "title?", "True"),
        ])
        self.assertEqual(self.zero(), {"59001"})
        # A label column that separates the rows keeps the limits of the supernova only.
        columns = [*self.columns, ("Object", "---")]
        rows = [(56000, "g", ">25.0", "", "Progenitor"), (59000.5, "g", ">20.0", "", "SN"),
                (*self.rows[1], "SN")]
        result = self.run_paper(self.good | {"mixed.mrt": mrt("Progenitor and SN photometry", columns, rows)})
        self.assertEqual([r["MJD"] for r in result], ["59000.5", "59001", "59003"])

    def phase_zero(self, tex):
        source = self.root / "main.tex"
        source.write_text(tex, encoding="utf8")
        paper = type("Paper", (), {"files": lambda _: {"source/main.tex": ""}, "file": lambda _, n: source})()
        return tables.phase_zero_in_text(paper, NAME).get("text_mjd")

    def test_phase_zero_from_latex(self):
        for tex, expected in (
            (r"We choose May 18 (MJD 59000.75), midway between two epochs, as phase = 0.", "59000.75"),
            (r"We use the first light (${\rm MJD} = 59000.743 \pm 0.083$) as the zeropoint reference for"
             r" all phases.", "59000.743"),
            (r"All phases are relative to the explosion at JD~2459001.25.", "59000.75"),
            (r"We adopt an explosion epoch of MJD $= 59,000.7^{+0.1}_{-0.2}$.", "59000.7"),
            (r"The fit gives $t_{0} = 59000.7$ for the explosion.", "59000.7"),
            (r"We set $\mathrm{MJD}_0 = 59000.7$.", "59000.7"),
            # The definition of phase zero wins over another explosion date.
            ("The explosion was on MJD 58990.\n\nPhases are measured from MJD 59000.7.", "59000.7"),
            ("The explosion was on MJD 59000.7.\n\nWe estimate the explosion at MJD 58990.", None),
            ("Phases are relative to the $B$-band peak on MJD 59015.", None),
            ("A spectrum was taken on MJD 59005, 4 days after explosion.", None),
            ("The explosion of SN 1999em was on MJD 51475.", None),
            (r"Explosion time & $t_0$ & 83.98 & $\mathrm{MJD} - 60000$ \\", None),
            ("% Phase zero is MJD 59000.7\nNo date here.", None),
        ):
            with self.subTest(tex=tex):
                self.assertEqual(self.phase_zero(tex), expected)

    def test_latex_date_is_only_a_fallback(self):
        text = mrt("Progenitor and SN photometry", self.columns, [*self.rows, (59000.2, "g", ">20", "")])
        stated = {"text_mjd": "59000.75", "text_source": "main.tex"}
        with patch.object(tables, "phase_zero_in_text", return_value=stated) as search:
            rows = self.run_paper({"mixed.mrt": text})
            self.assertEqual((self.zero(), [r["MJD"] for r in rows]), ({"59000.75"}, ["59000.2", "59003"]))
            self.assertIn("stated in the paper text", self.log.getvalue())
            search.assert_called_once()
            # A paper with an ordinary table takes over.
            self.run_paper(self.good, B)
            search.assert_called_once()
        self.assertEqual(self.zero(), {"59001"})


class SyntheticTests(ReaderCase):
    columns = [("MJD", "d"), ("Band", "---"), ("Mag", "mag"), ("e_Mag", "mag")]
    good = TitleTests.good

    def test_included_and_flagged(self):
        text = mrt("Synthetic photometry from spectra", self.columns, [(59002, "g", 16, 0.1), (59003, "g", 17, "")])
        rows = self.run_paper(self.good | {"synth.mrt": text})
        self.assertEqual([(r["flag"], r["included"]) for r in rows],
                         [("ext?", "True"), ("synth", "True"), ("err", "False")])

    def test_models_and_unclear_tables_stay_out(self):
        for title in ("Synthetic model light curves", "Simulated light curves", "Synthetic light curves"):
            with self.subTest(title=title):
                text = mrt(title, self.columns, [(59002, "g", 16, 0.1)])
                self.assertEqual(len(self.run_paper(self.good | {"synth.mrt": text})), 1)
                aside = [r for r in self.master() if r["selected"] == "no"]
                self.assertEqual(len(aside), 1)
                self.assertRegex(aside[0]["selection_reason"], "(?i)model|synthetic")

    def test_never_used_as_a_reference(self):
        # Fifteen nights of agreeing photometry, and a synthetic sequence 2 mag away from it.
        lines = [f"{59010 + d},g,15,.02\n" for d in range(15)]
        synth = mrt("Synthetic photometry from spectra", self.columns,
                    [(59010 + d, "g", 17, 0.02) for d in range(15)])
        self.run_paper({"phot.csv": "MJD,filter,mag,mag_err\n" + "".join(lines), "synth.mrt": synth})
        recipe = self.folder / "transientdata.json"
        config = json.loads(recipe.read_text(encoding="utf8"))
        config["target"]["fit"] = True
        recipe.write_text(json.dumps(config), encoding="utf8")
        td.run_pipeline(td.load_project(recipe))
        rows, audit = self.read("final_photometry.csv"), self.audit()
        for r, a in zip(rows, audit, strict=True):
            if r["flag"] == "synth":
                self.assertEqual((a["gp_mag"], r["included"], r["Magnitude"]), ("", "True", "17"))
            else:
                self.assertEqual(r["included"], "True")
                if a["gp_mag"]:  # the first and last nights have no prediction
                    self.assertAlmostEqual(float(a["gp_mag"]), 15, places=3)
        self.assertGreater(sum(bool(a["gp_mag"]) for a in audit), 5)
        self.assertEqual(sum(r["flag"] == "synth" for r in rows), 15)


class PhaseZeroTests(ReaderCase):
    header = "MJD,filter,mag,mag_err\n"
    late = {"phot.csv": header + "59005,g,15,.1\n"}

    def zero(self):
        return {r["reference_mjd"] for r in self.master()}

    def saved(self, change=None):
        """The project file, optionally after a change."""
        recipe = self.folder / "transientdata.json"
        config = json.loads(recipe.read_text(encoding="utf8"))
        if change:
            change(config)
            recipe.write_text(json.dumps(config), encoding="utf8")
        return config

    def test_limits_in_every_form(self):
        for text in (
            self.header + "59001,g,>20,\n59003,g,17,.1\n",
            "MJD,filter,mag,mag_err,limit\n59001,g,20,,1\n59003,g,17,.1,0\n",
            "MJD,filter,mag,mag_err,limit\n59001,g,20,,True\n59003,g,17,.1,False\n",
            "MJD,filter,mag,mag_err,UL\n59001,g,20,,UL\n59003,g,17,.1,\n",
            "MJD,filter,mag,mag_err,l_mag\n59001,g,20,,>\n59003,g,17,.1,\n",
            "MJD,filter,flux (uJy),flux_err\n59001,g,<5,\n59003,g,50,1\n",
            "MJD,filter,flux (uJy),flux_err,l_flux\n59001,g,5,,<\n59003,g,50,1,\n",
            "MJD,g,g_err,r,r_err\n59001,>20,,>21,\n59003,17,.1,18,.1\n",
        ):
            with self.subTest(text=text):
                rows = self.run_paper({"phot.csv": text})
                self.assertEqual(self.zero(), {"59003"})
                self.assertEqual({r["Upper Limit"] for r in rows if r["MJD"] == "59001"}, {"True"})
                self.assertTrue(all(r["included"] == "True" for r in rows))
        self.assertIn("phase zero MJD 59003 (first detection)", self.log.getvalue())

    def test_flux_significance(self):
        rows = self.run_paper({"phot.csv": (
            "MJD,filter,flux (uJy),flux_err\n"
            "59000,g,-9,1\n59001,g,2.9,1\n59002,g,8,\n59003,g,3,1\n59004,g,9,1\n"
        )})
        self.assertEqual(self.zero(), {"59003"})
        self.assertEqual([(r["MJD"], r["included"]) for r in rows], [
            ("59000", "True"), ("59001", "True"), ("59002", "False"),
            ("59003", "True"), ("59004", "True"),
        ])
        self.assertEqual(rows[2]["flag"], "err")
        self.assertNotIn("Before reference epoch", self.log.getvalue())

    def test_explicit_reference_still_rejects(self):
        text = "MJD,filter,flux (uJy),flux_err\n59001,g,1,1\n59002,g,<5,\n59003,g,50,1\n"
        rows = self.run_paper({"phot.csv": text}, reference_mjd=59003)
        self.assertEqual([r["MJD"] for r in rows], ["59003"])
        self.assertIn("(specified)", self.log.getvalue())
        self.assertEqual(len(self.run_paper({"phot.csv": text}, reference_mjd="first")), 3)

    def test_paper_with_only_limits(self):
        limits = {"phot.csv": self.header + "59001,g,>20,\n59002,g,>21,\n"}
        self.assertEqual(len(self.run_paper(limits)), 2)
        self.assertEqual(self.zero(), {"59001"})
        self.assertIn("from an upper limit or non-significant flux", self.log.getvalue())
        rows = self.run_paper(self.late, B)
        self.assertEqual((self.zero(), len(rows)), ({"59005"}, 3))
        self.assertEqual({r["included"] for r in rows}, {"True"})

    def test_doubtful_table_does_not_set_it(self):
        columns = [("MJD", "d"), ("Band", "---"), ("Mag", "mag"), ("e_Mag", "mag")]
        text = mrt("Progenitor and SN photometry", columns, [(59001, "g", 24, 0.2)])
        limits = {"phot.csv": self.header + "59003,g,>20,\n"}
        self.run_paper(limits | {"mixed.mrt": text})
        self.assertEqual(self.zero(), {"59003"})

    def test_malformed_early_row_is_still_reported(self):
        with self.assertRaisesRegex(ValueError, "record 1.*last printed digits"):
            self.run_paper({"phot.csv": "MJD,filter,mag\n59001,g,15.02(3)\n59002,g,15.0(0.1)\n"})

    def make_old(self, config):
        """Epochs as saved by earlier versions, the earliest measurement of each paper."""
        for code, first in ((A, "59001"), (B, "59005")):
            if code in config["papers"]:
                for key in ("first_detection_mjd", "first_limit_mjd"):
                    config["papers"][code].pop(key, None)
                config["papers"][code]["first_mjd"] = first

    def test_file_from_an_earlier_version_is_updated(self):
        self.run_paper({"phot.csv": self.header + "59001,g,>20,\n59003,g,17,.1\n"})
        self.saved(self.make_old)
        with self.assertWarnsRegex(UserWarning, "earlier version"):
            self.assertEqual(str(td.load_project(self.folder / "transientdata.json").t0), "59001")
        self.run_paper(self.late, B)
        self.assertEqual(self.zero(), {"59003"})
        self.assertEqual(len(self.read("final_photometry.csv")), 3)
        self.assertRegex(self.log.getvalue(), f"Updated {A} .*first detection MJD 59003")
        papers = self.saved()["papers"]
        self.assertTrue(all("first_mjd" not in p for p in papers.values()))
        epochs = {code: paper["first_detection_mjd"] for code, paper in papers.items()}
        self.assertEqual(epochs, {A: "59003", B: "59005"})

    def test_old_and_new_epochs_are_never_mixed(self):
        self.run_paper({"phot.csv": self.header + "59001,g,>20,\n59003,g,17,.1\n"})
        self.run_paper(self.late, B)

        def mix(config):
            config["papers"][A] = {"first_mjd": "59001", "tables": config["papers"][A]["tables"]}

        self.saved(mix)
        with self.assertRaisesRegex(ValueError, "earlier version"):
            td.load_project(self.folder / "transientdata.json")
        self.run_paper(self.late, B)
        self.assertEqual(self.zero(), {"59003"})


class ExtinctionTests(ReaderCase):
    columns = [("MJD", "d"), ("Band", "---"), ("Mag", "mag"), ("e_Mag", "mag")]
    plain = {"phot.csv": "MJD,filter,mag,mag_err\n59001,g,15,.1\n"}
    dust = f.extinction(4686, 0.1)

    def table(self, about="Apparent magnitude", caption="Photometry", extra=None, note=""):
        """A table with a described magnitude column and optionally one more column."""
        columns, row = list(self.columns), [59001, "g", 15, 0.1]
        if extra:
            columns.append((extra[0], "mag"))
            row.append(14)
        text = mrt(caption, columns, [row])
        text = text.replace("mag Mag text", f"mag Mag {about}")
        if extra:
            text = text.replace(f"mag {extra[0]} text", f"mag {extra[0]} {extra[1]}")
        if note:
            head, line, body = text.rpartition("-" * 20)
            text = head + line + "\n" + note + "\n" + line + body
        return {"phot.mrt": text}

    def treatment(self):
        r = self.audit()[0]
        return r["mw_ext"], r["host_ext"]

    def test_statements(self):
        for text, mw, host in (
            ("Magnitudes are corrected for Milky Way extinction.", "yes", None),
            ("Corrected for Galactic and host extinction", "yes", "yes"),
            ("Corrected for Milky Way extinction, but not for the host galaxy.", "yes", "no"),
            ("Corrected for Galactic extinction only.", "yes", "no"),
            ("Extinction-corrected photometry", "yes", None),
            ("Host extinction-corrected photometry", None, "yes"),
            ("Not corrected for extinction.", "no", "no"),
            ("Photometry isn't corrected for extinction.", "no", "no"),
            ("Magnitudes are not dereddened.", "no", "no"),
            ("No extinction correction has been applied.", "no", "no"),
            ("Extinction corrections have been applied.", "yes", None),
            ("Neither Galactic nor host extinction corrections were applied.", "no", "no"),
            ("Not corrected for host extinction.", None, "no"),
            ("Not corrected for Milky Way extinction but corrected for host extinction.", "no", "yes"),
            ("Not K-corrected, but corrected for Galactic extinction.", "yes", None),
            ("Corrected for host galaxy contamination and Milky Way extinction.", "yes", None),
            # These do not say how the values of this table were treated.
            ("Observed and dereddened magnitudes.", None, None),
            ("Absolute magnitudes are corrected for extinction.", None, None),
            ("Magnitudes should be corrected for extinction.", None, None),
            ("Column 5 is corrected for extinction.", None, None),
            ("Extinction correction in mag", None, None),
            ("Magnitudes are S-corrected.", None, None),
        ):
            with self.subTest(text=text):
                result = extinction.combine(list(extinction.statements(text)))
                self.assertEqual((result.get("mw"), result.get("host")), (mw, host))

    def test_what_the_table_says(self):
        dered = ("drMag", "Dereddened magnitude (1)")
        for table, expected, words in (
            (self.table(), ("unknown", "unknown"), ""),
            (self.table("Dereddened magnitude"), ("yes", "unknown"), "column Mag: Dereddened magnitude"),
            (self.table("Magnitude not corrected for extinction"), ("no", "no"), "column Mag"),
            (self.table(extra=dered, note="Note (1): For the Milky Way and host extinction."),
             ("no", "no"), "separate column drMag"),
            (self.table(extra=("Mag2", "Magnitude corrected for host extinction")),
             ("unknown", "no"), "separate column Mag2"),
            (self.table(extra=("absMag", "Absolute magnitude, dereddened")), ("unknown", "unknown"), ""),
            (self.table(extra=("Acor", "Extinction correction in mag")), ("unknown", "unknown"), ""),
            (self.table(caption="Photometry corrected for Milky Way\n    extinction only"),
             ("yes", "no"), "caption"),
            (self.table(note="Note (1): Not corrected for extinction."), ("no", "no"), "notes"),
            # The caption and the columns disagree.
            (self.table(caption="Photometry corrected for Milky Way extinction", extra=dered),
             ("unknown", "no"), "separate column drMag"),
            ({"phot.csv": "MJD,filter,mag,mag_err,mag_dered\n59001,g,15,.1,14\n"},
             ("no", "no"), "mag_dered"),
            ({"phot.csv": "# Not corrected for extinction\nMJD,filter,mag,mag_err\n59001,g,15,.1\n"},
             ("no", "no"), "comments"),
        ):
            with self.subTest(table=table):
                shutil.rmtree(self.folder, ignore_errors=True)
                self.run_paper(table)
                self.assertEqual(self.treatment(), expected)
                self.assertIn(words, self.audit()[0]["extinction_evidence"])
                self.assertEqual(bool(words), bool(self.audit()[0]["extinction_evidence"]))

    def test_already_corrected_magnitudes_are_used_as_they_are(self):
        rows = self.run_paper(self.plain, mw_ebv=0.1, mw_ext="yes", host_ext="no")
        row = rows[0]
        self.assertEqual((row["Magnitude"], row["flag"], row["included"]), ("15", "mwCor", "True"))
        audit = self.audit()[0]
        self.assertEqual((audit["correction_state"], audit["foreground_mag"]), ("corrected", "0"))
        self.assertIn("stated by the user", audit["extinction_evidence"])
        # Only the usual term for a system that is not stated, and none for the extinction.
        self.assertEqual(float(audit["added_sigma_mag"]), 0.03)
        self.assertNotIn("WARNING", self.log.getvalue())

    def test_already_corrected_fluxes_and_limits(self):
        text = "MJD,filter,flux (uJy),flux_err\n59001,g,50,1\n59002,g,-1,2\n59003,g,<5,\n"
        rows = self.run_paper({"phot.csv": text}, mw_ebv=0.1, mw_ext="yes", host_ext="no")
        self.assertEqual([float(r["Flux"]) for r in rows], [50, -1, 5])
        self.assertEqual([r["flag"] for r in rows], ["mwCor", "mwCor", "limit|mwCor"])

    def test_what_cannot_be_undone_is_rejected(self):
        for ebv, mw, host, flag in (
            (0, "yes", "no", "law"), (0.1, "yes", "yes", "law"), (0.1, "no", "yes", "law"),
            (0.1, "yes", "unknown", "law"), (0.1, "no", "no", "infer"), (0, "no", "no", "infer"),
        ):
            with self.subTest(ebv=ebv, mw=mw, host=host):
                rows = self.run_paper(self.plain, mw_ebv=ebv, mw_ext=mw, host_ext=host)
                self.assertEqual((rows[0]["flag"], rows[0]["included"]), (flag, str(flag != "law")))
                if flag != "law":
                    self.assertAlmostEqual(float(rows[0]["Magnitude"]), 15 - (self.dust if ebv else 0))

    def test_known_amounts_are_still_undone(self):
        self.run_paper(self.plain, mw_ebv=0.1, mw_ext="yes", host_ext="no")
        recipe = self.folder / "transientdata.json"
        config = json.loads(recipe.read_text(encoding="utf8"))
        config["papers"][A]["tables"]["series1"]["extinction_mag"] = {"g": 0.5}
        recipe.write_text(json.dumps(config), encoding="utf8")
        td.run_pipeline(td.load_project(recipe))
        magnitude = float(self.read("final_photometry.csv")[0]["Magnitude"])
        self.assertAlmostEqual(magnitude, 15.5 - self.dust)
        self.assertEqual(self.audit()[0]["correction_state"], "restored")

    def test_unknown_treatment_gives_one_warning_per_paper(self):
        more = {"more.csv": "MJD,filter,mag,mag_err\n59002,r,15,.1\n"}
        self.run_paper(self.plain | more, mw_ebv=0.1)
        self.assertEqual(self.log.getvalue().count("WARNING"), 1)
        self.assertIn("process_paper(..., mw_ext=", self.log.getvalue())
        self.assertAlmostEqual(float(self.read("final_photometry.csv")[0]["Magnitude"]), 15 - self.dust)
        self.log.truncate(0)
        self.run_paper({}, mw_ebv=0)
        self.assertNotIn("WARNING", self.log.getvalue())

    def test_statement_takes_priority_and_is_remembered(self):
        table = self.table("Dereddened magnitude")
        self.run_paper(table, mw_ext="no", host_ext="no")
        self.assertEqual(self.treatment(), ("no", "no"))
        self.run_paper(self.plain, B)
        self.run_paper(table)
        treatments = {(r["row_id"][:19], r["mw_ext"]) for r in self.audit()}
        self.assertEqual(treatments, {(A, "no"), (B, "unknown")})
        # Stating one of the two keeps the other.
        self.run_paper(table, mw_ext="yes")
        treatments = {(r["mw_ext"], r["host_ext"]) for r in self.audit() if r["row_id"].startswith(A)}
        self.assertEqual(treatments, {("yes", "no")})
        with self.assertRaisesRegex(ValueError, "yes, no or unknown"):
            self.run_paper(table, mw_ext="maybe")

    def test_swift_comparison_uses_observed_magnitudes(self):
        # Vega magnitudes corrected by the authors for the same E(B-V) that is used here.
        days = (59020, 59021, 59022)
        waves = {"UVW1": 2600, "UVM2": 2246}
        reference = "MJD,filter,magsys,mag,mag_err\n58999,g,AB,15,.05\n" + "".join(
            f"{d}.3,Swift_{b},AB,15,.05\n" for d in days for b in waves)
        swift = "MJD,filter,mag,mag_err\n" + "".join(
            f"{d},Swift_{b},{15 - f.UVOT[b] - f.extinction(w, 0.3):.3f},.05\n"
            for d in days for b, w in waves.items())
        self.run_paper({"phot.csv": reference}, mw_ebv=0.3, mw_ext="no", host_ext="no")
        self.run_paper({"uvot.csv": swift}, B, mw_ext="yes", host_ext="no")
        audit = [r for r in self.audit() if r["row_id"].startswith(B)]
        self.assertEqual({(r["system"], r["flag"]) for r in audit}, {("Vega", "mwCor|sysFit")})
        for r in audit:
            self.assertAlmostEqual(float(r["residual_if_vega_mag"]), 0, places=2)


class LabelTests(ReaderCase):
    def labels(self, names, columns="filter,mag,mag_err", rest=",15,.1"):
        lines = [f"{59001 + i},{name}{rest}\n" for i, name in enumerate(names)]
        text = f"MJD,{columns}\n" + "".join(lines)
        return self.run_paper({"phot.csv": text})

    def test_primed_and_zs_labels(self):
        names = ["up", "gp", "rp", "ip", "zs", "LCO_gp", "LCO_zs", "g'"]
        rows = self.labels(names)
        self.assertEqual([r["Filter"] for r in rows], ["u", "g", "r", "i", "z", "g", "z", "g"])
        self.assertTrue(all(float(r["Magnitude"]) == 15 and r["Flux"] for r in rows))
        self.assertEqual([r["Telescope"] for r in rows[4:7]], ["unknown", "LCO", "LCO"])
        self.assertEqual([r["filter_pub"] for r in self.master()], names)
        self.assertEqual([r["reported_filter"] for r in self.audit()], names)

    def test_gaia_and_other_labels_do_not_match(self):
        names = ["RP", "BP", "G", "GP", "ZS", "zp", "G_rp", "Gaia_rp", "J-K", "K'", "2MASS_K"]
        rows = self.labels(names)
        self.assertEqual({r["Filter"] for r in rows}, {"Unk"})
        self.assertEqual([r["Filter"] for r in self.labels(["bp", "rp"])], ["Unk", "Unk"])
        self.assertEqual([r["Filter"] for r in self.labels(["bp", "LCO_rp"])], ["Unk", "r"])

    def test_primed_headings_are_left_out(self):
        self.run_paper({"phot.csv": "MJD,g,g_err,gp,rp,rp_err,ip,zp\n59001,15,.1,1,2,.1,3,25\n"})
        self.assertEqual([r["filter_pub"] for r in self.master()], ["g"])
        self.assertRegex(self.log.getvalue(), r"not read as photometry: gp, rp, ip\n")

    def test_k_is_not_ks(self):
        rows = self.labels(["K", "Ks", "K_s"])
        self.assertEqual([r["Filter"] for r in rows], ["K", "Ks", "Ks"])
        self.assertEqual([float(r["Magnitude"]) for r in rows], [16.9, 16.85, 16.85])
        self.assertEqual([r["wavelength_A"] for r in self.audit()], ["22010", "21590", "21590"])

    def test_y_needs_a_stated_system(self):
        text = "MJD,filter,magsys,mag,mag_err\n59001,Y,AB,15,.1\n59002,Y,Vega,15,.1\n59003,Y,,15,.1\n" \
               "59004,Y,,>18,\n59005,y,,15,.1\n"
        rows = self.run_paper({"phot.csv": text})
        self.assertEqual([r["Filter"] for r in rows], ["Y", "Y", "Unk", "Unk", "y"])
        self.assertEqual([r["flag"] for r in rows], ["ext?", "ext?", "noSys", "natLim|noSys", "ext?"])
        self.assertEqual([float(r["Magnitude"]) for r in rows], [15, 15.634, 15, 18, 15])
        self.assertEqual([bool(r["Flux"]) for r in rows], [True, True, False, False, True])
        self.assertIn("both AB and Vega", self.master()[2]["warning"])
        self.assertEqual(self.labels(["Y"], "filter,flux (uJy),flux_err")[0]["Filter"], "Y")

    def test_y_and_k_headings(self):
        self.run_paper({"phot.csv": "MJD,J,J_err,K,K_err,Ymag\n59001,15,.1,14,.1,16\n"})
        self.assertEqual({r["filter_pub"] for r in self.master()}, {"J", "K", "Y"})
        self.run_paper({"phot.csv": "MJD,J,J_err,K,Y\n59001,15,.1,14,16\n"})
        self.assertEqual({r["filter_pub"] for r in self.master()}, {"J"})

    def test_wise_and_swift_labels_are_unchanged(self):
        rows = self.labels(["W1", "W2", "UVW1", "Swift_W1", "Swift_V"])
        self.assertEqual([r["Filter"] for r in rows], ["W1", "W2", "UVW1", "UVW1", "UVOT.V"])


if __name__ == "__main__":
    unittest.main()
