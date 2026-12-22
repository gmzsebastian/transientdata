"""End-to-end safeguards for portable projects, using only local synthetic data."""

from __future__ import annotations

import contextlib
import csv
import hashlib
import io
import json
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import transientdata as td
from transientdata import check, download, extract
from transientdata import combine as merge
from transientdata import finalize as final
from transientdata.project import load_project

EXAMPLE = Path(__file__).parent / "data"


def read(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream))


class ProjectTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name).resolve()
        self.recipe = self.root / "project.json"
        demo = EXAMPLE
        shutil.copytree(demo / "papers", self.root / "papers")
        self.data = json.loads((demo / "project.json").read_text(encoding="utf8"))
        self.camera = self.data["papers"]["demo_a"]["tables"]["camera"]
        self.monitor = self.data["papers"]["demo_b"]["tables"]["monitor"]
        self.optical = self.root / "papers/demo_a/source/optical.csv"
        self.flux = self.root / "papers/demo_b/source/flux.tsv"
        self.enterContext(contextlib.redirect_stdout(io.StringIO()))

    def project(self):
        self.recipe.write_text(json.dumps(self.data), encoding="utf8")
        return load_project(self.recipe)

    def run_final(self):
        return read(final.main(project=self.project(), rebuild=True))

    def test_batch_example(self):
        project = self.project()
        output = self.run_final()
        self.assertEqual(check.main(project=project, check_individual=True)["total"], 13)
        self.assertEqual(len(output), 11)
        self.assertEqual(len(list(extract.combined(project=project))), 11)
        self.assertTrue(all(r["included"] == "True" for r in output))
        self.assertEqual([r["flag"] for r in output if r["Upper Limit"] == "True"], ["limit", "limit"])
        self.assertTrue(all(not r["Flux Error"] for r in output if r["Upper Limit"] == "True"))
        self.assertEqual(output[1]["Magnitude"], "19.3")
        self.assertFalse(output[1]["Flux"])
        self.assertFalse(output[2]["Magnitude"])
        self.assertLess(float(output[2]["Flux"]), 0)
        self.assertEqual(float(output[2]["MJD"]), 59000.4)
        expected = final.extinction(4671.8, 0.025, 3.1)
        self.assertAlmostEqual(float(output[3]["Magnitude"]), 17 - expected)
        self.assertAlmostEqual(float(output[2]["Flux"]), -24 * 10 ** (0.4 * expected))
        master = read(self.root / "master_photometry.csv")
        self.assertEqual(master[-1]["phase_days"], "1321.00")
        self.assertEqual({r["target_name"] for r in master}, {"SN Example"})
        self.assertNotIn("10.2", {r["mag"] for r in master})
        self.assertEqual(sum(r["selection_reason"] == "published repeat" for r in master), 1)
        self.assertEqual(sum(r["selection_reason"] == "Before reference epoch" for r in master), 1)
        self.assertTrue(all(not r["gp_mag"] for r in read(self.root / "calibration_audit.csv")))

    def test_limits_use_the_configured_reference_window(self):
        self.data["target"].update(reference_mjd=59002, pre_limit_days=1)
        self.optical.write_text(
            "target,MJD,filter,m,dm,exposure\n"
            "Demo-A,59000.99,g,>22,,a\n"
            "Demo-A,59001,g,>21,,b\n"
            "Demo-A,59001.5,g,19,0.2,c\n"
            "Demo-A,59002,g,18,0.1,d\n"
        )
        rows = [r for r in self.run_final() if r["bibcode"] == "demo_a"]
        self.assertEqual(
            [(r["MJD"], r["Upper Limit"]) for r in rows], [("59001", "True"), ("59002", "False")]
        )

    def test_numeric_wavelength_and_custom_filters(self):
        self.data["registry"]["Example/narrow"] = ["filtered", 6575]
        self.data["filters"]["Halpha"][0] = "Custom"
        project = self.project()
        td.extract_photometry(project)
        td.check_photometry(project)
        td.combine_photometry(project)
        self.assertIn(
            "Custom", {r["Filter"] for r in read(td.finalize_photometry(project))}
        )

    def test_new_target_same_paper_and_stale_products(self):
        old = self.project()
        self.run_final()
        self.data["target"].update(name="SN Example B", aliases=[], mw_ebv=0, reference_mjd=58990)
        other = self.project()
        with self.assertRaisesRegex(ValueError, "Wrong target"):
            merge.main(project=other)
        with self.assertRaisesRegex(ValueError, "Wrong target"):
            final.main(project=other)
        self.assertEqual(len(extract.compile_papers("demo_a", project=other)["demo_a"]), 1)
        self.assertEqual(len(extract.compile_papers("demo_a", project=old)["demo_a"]), 10)
        self.assertNotEqual(other.fingerprint, old.fingerprint)

    def test_custom_publication_id_uses_configured_mapping(self):
        code = "2021ApJ...900...10X"
        paper = self.data["papers"].pop("demo_a")
        self.data["papers"][code] = paper
        (self.root / "papers/demo_a").rename(self.root / "papers" / code)
        result = self.run_final()
        self.assertEqual(result[0]["flag"], "limit")
        self.assertEqual(result[1]["Filter"], "Clear")

    def test_utc_and_rest_phases(self):
        self.monitor.update(time_type="phase", time_zero_mjd="59001", phase_frame="rest", redshift=0.1)
        self.flux.write_text("JD\tvalue\tsigma\n10\t1.1\t.1\n")
        r = extract.compile_papers("demo_b", project=self.project())["demo_b"][0]
        self.assertEqual(r["mjd"], "59012")
        self.assertEqual(r["flux"], "1100")
        self.assertEqual(extract.timestamp("2020-05-31T01:00:00+01:00", "UT_datetime")[0], "59000.00000")
        self.assertEqual(extract.timestamp("2020-05-31", "UT_date")[0], "59000.5")
        del self.monitor["redshift"]
        with self.assertRaisesRegex(ValueError, "redshift"):
            extract.compile_papers("demo_b", project=self.project())

    def test_prior_correction_and_flux_limits(self):
        self.monitor.update(mw_ext="yes", extinction_mag={"g": 0.4})
        self.data["target"]["mw_ebv"] = 0
        rows = self.run_final()
        self.assertAlmostEqual(float(rows[2]["Flux"]), -24 * 10 ** (-0.16))
        del self.monitor["extinction_mag"]
        output = self.run_final()
        self.assertTrue(all(r["flag"] == "law" for r in output if r["bibcode"] == "demo_b"))

    def test_unknown_system_is_not_calibrated(self):
        self.data["filters"]["g"][-1] = "unknown"
        output = self.run_final()
        self.assertEqual(output[3]["flag"], "sys")
        self.assertFalse(output[3]["Flux"])
        self.assertEqual(output[2]["flag"], "flux")

    def test_missing_object_filter_or_units(self):
        del self.camera["columns"]["object"]
        with self.assertRaisesRegex(ValueError, "single_object"):
            extract.compile_papers("demo_a", project=self.project())
        del self.monitor["flux_unit"]
        with self.assertRaisesRegex(ValueError, "flux_unit"):
            extract.compile_papers("demo_b", project=self.project())
        self.camera["columns"]["object"] = "target"
        del self.data["filters"]["g"]
        with self.assertRaisesRegex(ValueError, "No filter mapping"):
            extract.compile_papers("demo_a", project=self.project())

    def test_bad_data_preserves_export(self):
        project = self.project()
        path = extract.main("demo_a", project=project)
        before = path.read_bytes()
        for line in (
            "SN Example,NaN,g,15,0.1,a",
            "SN Example,59001,g,<15,0.2,b",
            "SN Example,59001,g,15,-0.1,b",
            "SN Other,59001,g,15,0.1,a",
        ):
            with self.subTest(line=line):
                self.optical.write_text("target,MJD,filter,m,dm,exposure\n" + line + "\n")
                with self.assertRaises(ValueError):
                    extract.main("demo_a", project=project)
                self.assertEqual(path.read_bytes(), before)

    def test_configuration_limits(self):
        self.data["target"]["mw_ebv"] = -1
        with self.assertRaises(ValueError):
            self.project()
        self.data["target"]["mw_ebv"] = 0
        self.camera["src_file"] = "../demo_b/source/flux.tsv"
        with self.assertRaisesRegex(ValueError, "unsafe relative"):
            extract.compile_papers(project=self.project())
        self.data["unexpected_key"] = "invalid"
        with self.assertRaisesRegex(ValueError, "Unknown project settings"):
            self.project()
        self.recipe.write_text('{"target":{},"target":{}}')
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            load_project(self.recipe)

    def test_new_bibcode_download_and_hash(self):
        code = "2020ApJ...900...11X"
        url = "https://example.org/measurements.tsv"
        paper = self.data["papers"]["demo_b"]
        paper["resources"] = {"source/flux.tsv": url}
        self.data["papers"] = {code: paper}
        data = self.flux.read_bytes()
        self.monitor["sha256"] = hashlib.sha256(data).hexdigest()
        project = self.project()
        with (
            patch.dict("os.environ", {"ADS_TOKEN": "", "ADS_DEV_KEY": ""}),
            patch.object(download.Network, "read", return_value=(data, url)) as request,
        ):
            output = download.main(code, project=project)
            request.assert_called_once_with(url)
        self.assertEqual(output, self.root / "papers" / code)
        self.assertEqual(download.main(code, project=project, offline=True), output)
        self.assertEqual(len(self.run_final()), 3)
        (output / "source/flux.tsv").write_bytes(data + b"\n")
        with self.assertWarns(UserWarning), self.assertRaisesRegex(ValueError, "SHA-256"):
            extract.compile_papers(project=project)

    def test_tex_groups_and_limits(self):
        self.optical.write_text(r"""\startdata
SN~Example & g & 59005 & $15.3 \pm 0.2$ \\
           & g & 59006 & $> 18.5$ \\
\hline
SN~ExampleB & g & 59007 & $17.5 \pm 0.3$ \\
            & g & 59008 & $17.6 \pm 0.1$
\enddata""")
        self.camera.update(
            format="tex",
            header=["sn", "band", "t", "m"],
            carry_object=True,
            columns={"object": "sn", "filter": "band", "time": "t", "mag": "m"},
        )
        rows = extract.compile_papers("demo_a", project=self.project())["demo_a"]
        self.assertEqual([r["mag"] for r in rows], ["15.3", "18.5"])
        self.assertEqual(rows[0]["mag_err"], "0.2")
        self.assertEqual(rows[1]["det_flag"], "upper_limit")


class PackageTests(unittest.TestCase):
    """Public API and relocated inputs and outputs."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name).resolve()
        self.enterContext(contextlib.redirect_stdout(io.StringIO()))

    def test_separate_papers_and_output_directories(self):
        recipe = shutil.copytree(EXAMPLE, self.root / "config") / "project.json"
        papers = self.root / "cache"
        shutil.move(self.root / "config" / "papers", papers)
        project = td.load_project(recipe, papers_dir=papers, output_dir=self.root / "products")
        self.assertEqual(project.sources, papers)
        td.extract_photometry(project)
        td.check_photometry(project, individual=True)
        td.combine_photometry(project)
        path = td.finalize_photometry(project)
        self.assertEqual(path, self.root / "products" / "final_photometry.csv")
        self.assertEqual(len(read(path)), 11)
        self.assertTrue((self.root / "products" / "photometry" / "demo_a.csv").is_file())
        self.assertFalse((self.root / "config" / "master_photometry.csv").exists())
        with self.assertRaisesRegex(ValueError, "outside the publication inputs"):
            td.load_project(recipe, papers_dir=papers, output_dir=papers / "x")
        with self.assertRaisesRegex(ValueError, "separate project directory"):
            td.load_project(recipe, output_dir=Path(td.__file__).parent)


class ProcessPaperTests(unittest.TestCase):
    """Exercise the public entry point with simulated journal responses."""

    a, b = "2020ApJ...900...11X", "2021ApJ...900...10X"
    name = "SN Example"
    header = b"target,MJD,filter,mag,mag_err,obsid\n"

    def setUp(self):
        tmp = self.enterContext(tempfile.TemporaryDirectory())
        self.root = Path(tmp).resolve()
        self.folder = self.root / self.name
        self.enterContext(contextlib.chdir(tmp))
        self.log = self.enterContext(contextlib.redirect_stdout(io.StringIO()))
        self.enterContext(patch.dict("os.environ", {"ADS_TOKEN": "fake", "ADS_DEV_KEY": ""}))
        self.request = self.enterContext(patch.object(download.Network, "read", side_effect=self.web))
        self.files = {
            self.a: {"phot.csv": self.header + b"SNExample,59002,g,17,.1,a\nOther,59000,i,12,.1,b\n"},
            self.b: {"phot.csv": self.header + b"SN Example,59001,r,>20,,c\n"},
        }

    def web(self, url):
        code = next(c for c in self.files if c in url)
        doi = "10.1234/" + code
        if url.startswith(download.ADS):
            content = json.dumps({"bibcode": code, "doi": [doi], "title": ["Demo"]}).encode()
        elif "semanticscholar" in url:
            content = json.dumps({"externalIds": {"DOI": doi}}).encode()
        elif url.endswith(doi):
            links = "".join(f'<a href="/supplements/{code}/{key}">data</a>' for key in self.files[code])
            content = f"<html>{doi}{links}</html>".encode()
        else:
            content = self.files[code][url.split("/")[-1]]
            if content is None:
                raise OSError("publisher unavailable")
        return content, url

    def test_accumulate_replay_and_replace(self):
        path = td.process_paper(self.a, target=self.name)
        self.assertEqual(path, self.folder / "final_photometry.csv")
        self.assertEqual(len(read(path)), 1)
        self.request.reset_mock()
        self.assertEqual(td.process_paper(self.b, target="snexample"), path)
        self.assertTrue(all(self.a not in call.args[0] for call in self.request.call_args_list))
        self.assertEqual([r["bibcode"] for r in read(path)], [self.b, self.a])
        master = self.folder / "master_photometry.csv"
        self.assertEqual([r["phase_days"] for r in read(master)], ["-1", "0"])
        self.assertEqual({r["target_name"] for r in read(master)}, {self.name})
        self.assertEqual(len(read(self.folder / "calibration_audit.csv")), 2)
        before = master.read_bytes()
        self.request.reset_mock()
        td.process_paper(self.a, target=self.name, offline=True)
        self.request.assert_not_called()
        self.assertEqual(master.read_bytes(), before)
        self.files[self.b]["phot.csv"] = self.header + b"SNExample,59004,r,18,.2,d\n"
        td.process_paper(self.b, target=self.name, refresh=True)
        self.assertEqual([r["MJD"] for r in read(path)], ["59002", "59004"])
        self.assertEqual([r["phase_days"] for r in read(master)], ["0", "2"])
        project = td.load_project(self.folder / "transientdata.json")
        self.assertEqual(td.check_photometry(project)["total"], 2)

    def test_shared_settings_and_isolation(self):
        path = td.process_paper(self.a, target=self.name, reference_mjd=59002, mw_ebv=0.03)
        before = path.read_bytes()
        td.process_paper(self.b, target=self.name)
        self.assertEqual(path.read_bytes(), before)
        self.assertLess(float(read(path)[0]["Magnitude"]), 17)
        self.assertIn("Rejected 1 | Before reference epoch", self.log.getvalue())
        other = td.process_paper(self.a, target="Other")
        self.assertEqual([r["MJD"] for r in read(other)], ["59000"])
        self.assertEqual(path.read_bytes(), before)
        self.assertEqual(td.process_paper(self.b), self.root / self.b / "final_photometry.csv")
        self.assertEqual(path.read_bytes(), before)

    def test_diagnostics_and_manual_recovery(self):
        self.files[self.a].update({
            "phot.csv": self.header + b"SNExample,59002,g,17,.1,a\n" * 2
                        + b"SNExample,59003,r,18,,d\nOther,59003,g,18,.1,e\n",
            "pre_flux.csv": self.header + b"SNExample,58000,g,15,.2,f\n",
            "missing.csv": None,
        })
        path = td.process_paper(self.a, target=self.name)
        self.assertEqual([r["included"] for r in read(path)], ["True", "False"])
        for text in (
            "Downloaded", "Check manually", f"https://doi.org/supplements/{self.a}/missing.csv",
            "publisher unavailable", "pre_flux.csv", "other objects", "published repeat",
            "missing or unusable uncertainty", "source/manual", "master_photometry.csv",
            "calibration_audit.csv", str(path),
        ):
            self.assertIn(text, self.log.getvalue())
        folder = self.folder / "papers" / self.a / "source/manual"
        folder.mkdir()
        (folder / "new.csv").write_bytes(self.header + b"SNExample,59005,i,19,.1,z\n")
        with contextlib.redirect_stdout(io.StringIO()) as quiet:
            td.process_paper(self.a, target=self.name, offline=True, verbose=False)
        self.assertEqual(quiet.getvalue(), "")
        self.assertEqual([r["MJD"] for r in read(path)], ["59002", "59003", "59005"])

    def test_no_network_no_metadata(self):
        with self.assertRaisesRegex(ValueError, "Cannot resolve"):
            td.process_paper(self.a, target=self.name, offline=True)
        self.assertIn("unavailable offline", self.log.getvalue())
        folder = self.folder / "papers" / self.a / "source/manual"
        folder.mkdir(parents=True)
        (folder / "measurements.csv").write_bytes(self.files[self.a]["phot.csv"])
        path = td.process_paper(self.a, target=self.name, offline=True)
        self.assertEqual(len(read(path)), 1)
        self.request.assert_not_called()

    def test_failed_add_and_refresh_leave_last_successful_run_reusable(self):
        path = td.process_paper(self.a, target=self.name)
        products = [*self.folder.glob("*.csv"), self.folder / "transientdata.json",
                    self.folder / "photometry" / f"{self.a}.csv"]
        before = {p: p.read_bytes() for p in products}
        self.files[self.b]["phot.csv"] = self.header + b"Other,59002,i,16,.1,b\n"
        with self.assertRaisesRegex(ValueError, "No measurements"):
            td.process_paper(self.b, target=self.name)
        self.files[self.a]["phot.csv"] = self.header + b"SNExample,59003,g,19,-.1,d\n"
        with self.assertRaisesRegex(ValueError, "Negative uncertainty"):
            td.process_paper(self.a, target=self.name, refresh=True)
        self.assertEqual({p: p.read_bytes() for p in products}, before)
        self.assertFalse((self.folder / "photometry" / f"{self.b}.csv").exists())
        td.process_paper(self.a, target=self.name, offline=True)
        self.assertEqual(path.read_bytes(), before[path])

    def test_mirrored_fixed_width_tables(self):
        body = (
            b"Byte-by-byte Description\n----------\nBytes Format Units Label\n----------\n"
            b"1-5 I5 d MJD\n7 A1 --- l_omag\n9-12 F4.1 mag omag\n14-16 F3.1 mag e_omag\n"
            b"18 A1 --- filter\n----------\n59001 > 20.0     r\n59002   18.0 0.1 g\n"
        )
        self.files[self.a] = {
            "a.mrt": body, "b.mrt": b"Title: Mirror\n" + body.replace(b"filter", b"Filter")
        }
        rows = read(td.process_paper(self.a, target=self.name))
        self.assertEqual([r["Upper Limit"] for r in rows], ["True", "False"])
        self.assertEqual(read(self.folder / "master_photometry.csv")[1]["mag_err"], "0.1")
        self.assertIn("duplicate table", self.log.getvalue())

    def test_failed_write_rolls_back_all_outputs(self):
        td.process_paper(self.a, target=self.name)
        products = [*self.folder.glob("*.csv"), *self.folder.glob("photometry/*.csv"),
                    self.folder / "transientdata.json"]
        before = {p: p.read_bytes() for p in products}
        replace = Path.replace

        def fail_last(path, dest):
            if dest == self.folder / "transientdata.json":
                raise OSError("cannot publish")
            return replace(path, dest)

        with patch.object(Path, "replace", fail_last), self.assertRaisesRegex(OSError, "cannot publish"):
            td.process_paper(self.b, target=self.name)
        self.assertEqual({p: p.read_bytes() for p in products}, before)
        self.assertFalse((self.folder / "photometry" / f"{self.b}.csv").exists())
        td.process_paper(self.b, target=self.name, offline=True)
        self.assertEqual(len(read(self.folder / "final_photometry.csv")), 2)

    def test_unsafe_target(self):
        for target in ("", ".", "..", "../escaped", "/absolute", "a\\b"):
            with self.subTest(target=target), self.assertRaises(ValueError):
                td.process_paper(self.a, target=target)
        self.request.assert_not_called()


if __name__ == "__main__":
    unittest.main()
