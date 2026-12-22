"""Download an astronomy paper's data by ADS bibcode. Standard library only.

    from transientdata import download
    download.main(bibcode, project=project)          # one publication
    download.main(project=project)                   # all configured publications
    download.main(offline=True, project=project)     # replay verified files from papers/
    download.main(refresh=True, use_cache=False, project=project)  # require fresh web resources

Use ADS when a key is available and SIMBAD for public DOI lookup.
Never execute downloaded code.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import html
import io
import json
import os
import re
import socket
import stat
import tarfile
import tempfile
import time
import zipfile
from collections import Counter, defaultdict
from datetime import UTC, datetime
from html.parser import HTMLParser
from http.client import HTTPException
from pathlib import Path, PurePosixPath
from urllib.error import HTTPError, URLError
from urllib.parse import quote, unquote, urlencode, urljoin, urlsplit
from urllib.request import HTTPRedirectHandler, Request, build_opener
from xml.etree import ElementTree as ET

from . import __version__
from .project import PACKAGE

# Partial downloads are recoverable. Programming errors should propagate.
RESOURCE_ERRORS = (
    OSError,
    HTTPException,
    ValueError,
    LookupError,
    EOFError,
    ET.ParseError,
    tarfile.TarError,
    zipfile.BadZipFile,
    csv.Error,
)
TIMEOUT = 120
MAX_FILE = 64 * 1024**2  # hard upper bound even without Content-Length
MAX_EXPANDED = 256 * 1024**2
USER_AGENT = f"transientdata/{__version__} (astronomy research)"
EXT = "source/external/"
ADS = "https://api.adsabs.harvard.edu/v1/search/query"
ADS_FIELDS = (
    "bibcode,title,author,first_author,abstract,identifier,doi,alternate_bibcode,"
    "pub,pubdate,doctype,keyword,property,citation_count,reference,bibstem"
)
AID = r"(?:\d{4}\.\d{4,5}|[a-zA-Z.-]+/\d{7})"
ARCHIVES = (".zip", ".tar.gz", ".tgz", ".tar", ".tar.bz2", ".tar.xz")
TEXT_TABLES = {".csv", ".tsv", ".txt", ".mrt", ".dat", ".ecsv", ".ascii", ".phot", ".cat"}
DATA = ARCHIVES + (
    ".txt",
    ".mrt",
    ".csv",
    ".tsv",
    ".dat",
    ".xls",
    ".xlsx",
    ".ecsv",
    ".ascii",
    ".phot",
    ".cat",
    ".vot",
    ".votable",
    ".json",
)
IMAGE = re.compile(
    r"\.(?:fits?|fts|fz|png|jpe?g|gif|tiff?|eps|svg|webp)(?:\.(?:gz|bz2|fz|zip))?(?:$|[/#?&;\"'\s])",
    re.IGNORECASE,
)


def skip_asset(name):
    """Apply before cache reuse, HTTP requests and archive extraction."""
    name = unquote(name)
    if is_pdf(name) or IMAGE.search(name):
        return "image or PDF"
    if re.search(
        r"(?i)(?:^|[/_.-])(?:spectra|spectroscopy|images?|cutouts|models?|simulations?|inlists|spectroscopic)(?:[/_.-]|$)",
        name,
    ):
        return "non-photometric product"
    if name.lower().endswith(
        (".spec", ".flm", ".pyc", ".py", ".ipynb", ".h5", ".hdf5", ".npy", ".npz", ".sav")
    ):
        return "non-table format"
    return ""


def now():
    return datetime.now(UTC).isoformat(timespec="seconds")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def file_hash(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024**2), b""):
            h.update(block)
    return h.hexdigest()


def safe_name(name):
    p = PurePosixPath(name)
    if not p.parts or p.is_absolute() or ".." in p.parts or "\\" in name or "\0" in name:
        raise ValueError(f"unsafe relative path {name!r}")
    return p.as_posix()


def output(path, root):
    """No existing symlink may redirect any output, including temporary files."""
    rel = path.relative_to(root)
    safe_name(rel.as_posix())
    cur = root
    for part in rel.parts:
        cur = cur / part
        if cur.is_symlink():
            raise ValueError(f"output path contains a symlink: {cur}")
    return path


def write(path, content, root):
    output(path, root)
    if isinstance(content, str):
        content = content.encode()
    if is_pdf(path.name, content):
        raise ValueError("PDF output refused")
    digest = sha(content)
    if path.is_file() and path.stat().st_size == len(content) and file_hash(path) == digest:
        return digest
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
        tmp = Path(f.name)
        try:
            f.write(content)
            f.close()
            tmp.replace(path)
        finally:
            tmp.unlink(missing_ok=True)
    return digest


def encode_json(obj):
    return (json.dumps(obj, indent=2, ensure_ascii=False) + "\n").encode()


def csv_bytes(records):
    buf = io.StringIO(newline="")
    csv.writer(buf, lineterminator="\n").writerows(records)
    return buf.getvalue().encode()


def text_of(data):
    try:
        return data.decode("utf-8-sig")
    except UnicodeDecodeError:
        return data.decode("cp1252", "replace")


def is_pdf(name, data=b""):
    return bool(
        re.search(r"\.pdf(?:\.gz)?$", name, re.IGNORECASE)
        or data[:1024].lstrip(b"\xef\xbb\xbf\x00 \t\r\n").startswith(b"%PDF-")
    )


# HTTP is intentionally separate from parsing so recorded responses can be replayed.
def check_url(url):
    u = urlsplit(url)
    if u.scheme != "https" or not u.hostname or u.username or u.password:
        raise ValueError("expected an HTTPS URL")
    if re.search(r"(?i)(?:/pdf(?:[/?#]|$)|\.pdf(?:\.gz)?(?:[/?#]|$)|[?&]format=pdf\b)", unquote(url)):
        raise ValueError("PDF URL refused")
    if IMAGE.search(unquote(url)):
        raise ValueError("image URL refused")


class Redirects(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        check_url(newurl)
        if req.has_header("Authorization"):
            raise ValueError("refused redirect of an authenticated request")
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def quiet(message):
    pass


class Network:
    def __init__(self, offline, report=quiet):
        self.offline = offline
        self.report = report
        self.opener = build_opener(Redirects)
        self.last = {}
        self.blocked = set()
        self.dns = set()

    def read(self, url):
        check_url(url)
        host = urlsplit(url).hostname
        if self.offline:
            raise OSError("offline mode")
        if host in self.blocked:
            raise OSError("host unavailable earlier in this run")
        headers = {"User-Agent": USER_AGENT, "Accept-Encoding": "identity"}
        if url.startswith(ADS + "?"):
            token = os.getenv("ADS_DEV_KEY") or os.getenv("ADS_TOKEN")
            if not token:
                raise ValueError("no ADS_DEV_KEY or ADS_TOKEN")
            headers["Authorization"] = "Bearer " + token.strip()
        group = "arxiv.org" if host.endswith("arxiv.org") else host
        delay = 3.1 if group == "arxiv.org" else 1.0
        for attempt in range(3):
            time.sleep(max(0, self.last.get(group, -10) + delay - time.monotonic()))
            self.last[group] = time.monotonic()
            try:
                with self.opener.open(Request(url, headers=headers), timeout=TIMEOUT) as r:
                    check_url(r.url)
                    size = int(r.headers.get("Content-Length", "0"))
                    limit = MAX_FILE
                    if r.status != 200 or size > limit:
                        raise ValueError(f"HTTP {r.status}, announced bytes {size}")
                    mime = r.headers.get_content_type().lower()
                    disposition = unquote(r.headers.get("Content-Disposition", ""))
                    if (
                        mime.startswith("image/")
                        or "fits" in mime
                        or "pdf" in mime
                        or ".pdf" in disposition.lower()
                        or IMAGE.search(disposition)
                    ):
                        raise ValueError("image or PDF refused before reading body")
                    head = r.read(min(1024, limit))
                    if is_pdf("", head) or head.startswith(b"SIMPLE  ="):
                        raise ValueError("PDF or FITS signature, stopped reading")
                    body = io.BytesIO()
                    body.write(head)
                    while body.tell() <= limit:
                        chunk = r.read(min(1024**2, limit + 1 - body.tell()))
                        if not chunk:
                            break
                        body.write(chunk)
                    data = body.getvalue()
                    if not data or len(data) > limit or (size and len(data) != size):
                        raise ValueError("empty, truncated or oversized response")
                    if re.search(
                        rb"(?i)cf-chl-|cf-challenge|<title>\s*(just a moment|access denied|captcha|robot check)",
                        data[:12000],
                    ):
                        self.blocked.add(host)
                        raise ValueError("access challenge")
                    return data, r.url
            except HTTPError as exc:
                exc.close()
                if exc.code not in (429, 500, 502, 503, 504) or attempt == 2:
                    raise
                retry = exc.headers.get("Retry-After", "")
                if retry.isdigit() and int(retry) > 60:
                    self.blocked.add(host)
                    raise
                wait = max(2 ** (attempt + 1), int(retry) if retry.isdigit() else 0)
                self.report(f"    HTTP {exc.code} from {host}, retrying in {wait}s")
                time.sleep(wait)
            except (URLError, TimeoutError, ConnectionError) as exc:
                if isinstance(getattr(exc, "reason", None), socket.gaierror):
                    self.dns.add(host)
                    self.blocked.add(host)
                    if len(self.dns) >= 3:
                        self.offline = True
                    raise
                if attempt == 2:
                    raise
                self.report(f"    {exc} from {host}, retrying in {2 ** (attempt + 1)}s")
                time.sleep(2 ** (attempt + 1))


def read_atom(data, arxiv):
    root = ET.fromstring(data)
    entries = [root] if root.tag.endswith("entry") else root.findall("{*}entry")
    for entry in entries:
        vid = entry.findtext("{*}id", "").split("/abs/")[-1]
        if re.fullmatch(re.escape(arxiv) + r"v\d+", vid):
            return vid, entry.findtext("{*}doi", ""), entry.findtext("{*}title", "").strip()
    raise ValueError("missing or mismatched arXiv entry")


def check_bibcode(code):
    if not isinstance(code, str) or not re.fullmatch(r"[12][0-9]{3}[a-zA-Z0-9.&+_-]{15}", code):
        raise ValueError("Expected a 19-character ADS bibcode")


def read_simbad(data, code):
    rows = json.loads(data).get("data", [])
    matches = [row for row in rows if len(row) == 3 and row[0] == code and row[1]]
    if len(matches) != 1:
        raise ValueError(f"No unique DOI for {code} in SIMBAD")
    _, doi, title = matches[0]
    return {"doi": [doi], "title": [title or ""]}


def read_identifiers(data, doi):
    ids = json.loads(data).get("externalIds") or {}
    if (ids.get("DOI") or "").casefold() != doi.casefold():
        raise ValueError("Mismatched DOI in external identifiers")
    return ids.get("ArXiv") or ""


def read_ads(data, code):
    obj = json.loads(data)
    if "response" in obj:
        docs = obj["response"]["docs"]
    else:
        docs = [obj]
    matches = [
        r
        for r in docs
        if code in [r.get("bibcode"), *r.get("alternate_bibcode", []), *r.get("identifier", [])]
    ]
    if len(matches) != 1:
        raise ValueError(f"expected one ADS match, found {len(matches)}")
    return matches[0]


def validate_body(name, data):
    if not data or is_pdf(name, data) or data.startswith(b"SIMPLE  =") or len(data) > MAX_FILE:
        raise ValueError("empty, oversized, FITS or PDF response")
    head = data[:12000].lower()
    page = re.search(rb"<(?:!doctype\s+html|html\b|head>|body\b)", head)
    lower = name.lower()
    if lower.endswith(".html"):
        if not page or b"</html" not in data.lower():
            raise ValueError("incomplete HTML")
    elif page:
        raise ValueError("received HTML in place of a data file")
    if lower.endswith(".json"):
        json.loads(data)
    elif lower.endswith(".xlsx"):
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            if "xl/workbook.xml" not in z.namelist() or z.testzip():
                raise ValueError("invalid Excel workbook")
    elif lower.endswith(".xls") and not data.startswith(bytes.fromhex("d0cf11e0a1b11ae1")):
        raise ValueError("invalid Excel binary file")
    elif lower.endswith((".txt", ".dat", ".tsv", ".csv", ".mrt")):
        if b"\n" not in data or head.strip().startswith(
            (b"access denied", b"forbidden", b"error:", b"not found")
        ):
            raise ValueError("invalid text data")
    elif lower.endswith(".jpg") and not data.startswith(b"\xff\xd8"):
        raise ValueError("invalid JPEG")


def members(data, include=None):
    """Yield untrusted archive contents without calling extractall or following links."""
    seen, total = set(), 0
    stream = io.BytesIO(data)
    is_zip = zipfile.is_zipfile(stream)
    stream.seek(0)
    with zipfile.ZipFile(stream) if is_zip else tarfile.open(fileobj=stream, mode="r:*") as z:
        for info in z.infolist() if is_zip else z:
            if is_zip:
                if info.is_dir():
                    continue
                if stat.S_ISLNK(info.external_attr >> 16):
                    raise ValueError("zip symlink refused")
                name, size = info.filename, info.file_size
            else:
                if info.isdir():
                    continue
                if not info.isfile():
                    raise ValueError("tar link or special file refused")
                name, size = info.name, info.size
            name = safe_name(name)
            total += size
            if total > MAX_EXPANDED or size > MAX_FILE or len(seen) > 50000:
                raise ValueError("archive exceeds configured size limits")
            if name.casefold() in seen:
                raise ValueError(f"duplicate archive member {name}")
            seen.add(name.casefold())
            if name.startswith("__MACOSX/") or Path(name).name in {".DS_Store", "Thumbs.db"}:
                continue
            if is_pdf(name):
                yield name, None
                continue
            if include is not None and not include(name):
                continue
            with z.open(info) if is_zip else z.extractfile(info) as f:
                body = f.read(size + 1)
            if len(body) != size:
                raise ValueError("truncated member")
            yield name, None if is_pdf(name, body) else body


def keep_member(key, name):
    """Keep source and tables. Mixed data releases also carry images, code and spectra."""
    if skip_asset(name) or "PaxHeader" in PurePosixPath(name).parts:
        return False
    if key.startswith(EXT):
        return name.lower().endswith(DATA[len(ARCHIVES) :]) or Path(name).name.lower().startswith(
            "readme"
        )
    return True


def unpack(data, key, is_source):
    if is_source:
        prefix = key
    else:
        prefix = key[: -len(next(ext for ext in ARCHIVES if key.lower().endswith(ext)))]
    # Some e-prints are a single gzipped or uncompressed TeX file.
    if is_source and not zipfile.is_zipfile(io.BytesIO(data)):
        try:
            with tarfile.open(fileobj=io.BytesIO(data), mode="r:*"):
                pass
        except tarfile.ReadError:
            if data.startswith(b"\x1f\x8b"):
                with gzip.GzipFile(fileobj=io.BytesIO(data)) as f:
                    data = f.read(MAX_FILE + 1)
            if (
                len(data) > MAX_FILE
                or is_pdf("", data)
                or not re.search(rb"\\(?:documentclass|begin|input|def|documentstyle)\b", data)
            ):
                raise ValueError("no usable TeX source") from None
            return {prefix + "/main.tex": data}, []
    files, skipped = {}, []
    for name, body in members(data, lambda n: keep_member(key, n)):
        if body is None:
            skipped.append(name)
        elif body.startswith(b"SIMPLE  ="):
            continue
        else:
            files[prefix + "/" + name] = body
    if not files:
        raise ValueError("no usable archive members")
    if is_source and not any(n.lower().endswith((".tex", ".ltx")) for n in files):
        raise ValueError("arXiv archive contains no TeX")
    # Keep only extracted members. A raw bundle may contain unrelated material.
    return files, skipped


class Paper:
    def __init__(self, code, net, use_cache=True, refresh=False, *, sources, profile=None):
        check_bibcode(code)
        self.code, self.net, self.use_cache, self.refresh = code, net, use_cache, refresh
        self.report = net.report
        self.guesses = set()
        self.sources = sources
        self.profile = profile or {}
        self.root = output(sources / code, sources)
        self.root.mkdir(parents=True, exist_ok=True)
        self.assets, self.errors, self.notes, self.links = {}, {}, [], set()
        self.requests, self.skipped = {}, {}
        self.old, self.old_issues = {}, {}
        previous = self.root / "manifest.json"
        if previous.is_file():
            try:
                previous_run = json.loads(previous.read_bytes())
                self.old = previous_run["assets"]
                self.old_issues = previous_run.get("issues", {})
            except (KeyError, ValueError):
                self.notes.append("Unreadable old manifest. Rebuilding.")
        self.arxiv = self.version = self.doi = self.title = ""
        self.doc = {}
        self.tables = []
        self.derivatives = {}
        self.started = now()

    def file(self, rel):
        return output(self.root / safe_name(rel), self.sources)

    def write(self, path, data):
        return write(path, data, self.sources)

    def derived(self, rel, data):
        self.derivatives[rel] = self.write(self.file(rel), data)

    def existing(self, old):
        if not old or not old.get("files"):
            return False
        for name, digest in old["files"].items():
            p = self.file(name)
            if not p.is_file() or file_hash(p) != digest:
                return False
        return True

    def get(self, key, urls, *, source=False, check=None, checksum=None):
        """Reuse only verified files from this paper or acquire a web resource."""
        key = safe_name(key)
        if reason := skip_asset(key):
            self.skipped[key] = reason
            return {}
        if key in self.assets:
            return self.assets[key]["files"]
        if isinstance(urls, str):
            urls = [urls]
        self.requests[key] = list(dict.fromkeys(urls))
        old = self.old.get(key)
        if old and (source or key.lower().endswith(ARCHIVES)):
            # An older run can include many products we no longer want. Do not
            # require them on a rerun, even if the user has since removed them.
            prefix = key if source else key[: -len(next(x for x in ARCHIVES if key.lower().endswith(x)))]
            old = dict(
                old,
                files={
                    n: h
                    for n, h in old["files"].items()
                    if n.startswith(prefix + "/") and keep_member(key, n[len(prefix) + 1 :])
                },
            )
        reusable = self.use_cache and self.existing(old)
        if reusable and not self.refresh:
            self.assets[key] = old
            self.report(f"  Verified cache | {key}")
            if self.net.offline and key in self.old_issues:
                self.errors[key] = self.old_issues[key]
            return old["files"]
        issues = []

        def accept(data, origin, url, location):
            validate_body(key, data)
            digest = sha(data)
            if checksum:
                algorithm, value = checksum.split(":", 1)
                if (
                    algorithm not in {"md5", "sha256"}
                    or hashlib.new(algorithm, data).hexdigest() != value
                ):
                    raise ValueError("repository checksum mismatch")
            if check:
                check(data)
            if source or key.lower().endswith(ARCHIVES):
                files, skip = unpack(data, key, source)
            else:
                files, skip = {key: data}, []
            result = {name: self.write(self.file(name), content) for name, content in files.items()}
            self.assets[key] = {
                "origin": origin,
                "url": url,
                "location": location,
                "recorded": now(),
                "bytes": len(data),
                "sha256": digest,
                "skipped_pdfs": skip,
                "files": result,
            }
            if issues:
                self.errors[key] = issues
            action = "Downloaded" if origin == "web" else "Recovered from disk"
            detail = f", extracted {len(files)} files" if len(files) > 1 else ""
            self.report(f"  {action} {key} | {len(data):,} bytes{detail}")
            return result

        if not self.net.offline:
            for url in dict.fromkeys(urls):
                try:
                    self.report(f"  Fetching {key} from {urlsplit(url).hostname}")
                    data, final_url = self.net.read(url)
                    return accept(data, "web", url, final_url)
                except RESOURCE_ERRORS as exc:
                    self.report(f"    Failed | {exc}")
                    issues.append(f"{url} | {exc}")
        if reusable:
            self.assets[key] = old
            self.errors[key] = issues or ["refresh unavailable, reused verified previous result"]
            self.report(f"  Refresh unavailable, using verified cache | {key}")
            return old["files"]
        # An interrupted run may have committed individual files but never
        # reached the manifest. Identify those bytes separately from HTTP.
        path = self.file(key)
        if (
            self.use_cache
            and not source
            and path.is_file()
            and path.stat().st_size <= MAX_FILE
            and (check or checksum)
        ):
            try:
                data = path.read_bytes()
                return accept(data, "disk", urls[0] if urls else None, key)
            except RESOURCE_ERRORS as exc:
                issues.append(f"unregistered file | {exc}")
        self.errors[key] = (
            issues or (self.old_issues.get(key) if self.net.offline else None) or ["unavailable offline"]
        )
        self.report(f"  Unavailable | {key}")
        return {}

    def resolve(self):
        code = self.code
        profile = self.profile
        q = urlencode({"q": f'identifier:"{code}"', "fl": ADS_FIELDS, "rows": 3})
        k = "metadata/ads.json"
        pinned = profile.get("arxiv_id") or profile.get("doi") or profile.get("resources")
        if (
            k in self.old or os.getenv("ADS_DEV_KEY") or os.getenv("ADS_TOKEN")
        ) and self.get(k, ADS + "?" + q, check=lambda b: read_ads(b, code)):
            self.doc = read_ads(self.file(k).read_bytes(), code)
        ids = set()
        for token in self.doc.get("identifier", []):
            m = re.fullmatch(rf"(?:arXiv:|10\.48550/arXiv\.)({AID})(?:v\d+)?", token, re.IGNORECASE)
            if m:
                ids.add(m[1])
        if pinned:
            self.arxiv = profile.get("arxiv_id", "")
            self.version = str(profile.get("version", ""))
            self.doi = profile.get("doi", "")
            if self.arxiv and ids and self.arxiv not in ids:
                raise ValueError("ADS arXiv identity conflicts with the configured publication")
        elif len(ids) == 1:
            self.arxiv = ids.pop()
        elif len(ids) > 1:
            raise ValueError("multiple arXiv records. Specify the intended version in the project file")
        elif m := re.fullmatch(r"\d{4}arXiv(\d{4})(\d{4,5})[A-Za-z.]", code):
            self.arxiv = m[1] + "." + m[2]
        dois = [d for d in self.doc.get("doi", []) if not d.lower().startswith("10.48550/")]
        self.doi = self.doi or next(iter(dois), "")
        if not pinned and not self.arxiv and not self.doi:
            k = "metadata/simbad.json"
            query = urlencode({
                "request": "doQuery", "lang": "adql", "format": "json",
                "query": f"SELECT bibcode, doi, title FROM ref WHERE bibcode = '{code}'",
            })
            urls = [
                f"https://{host}/simbad/sim-tap/sync?{query}"
                for host in ("simbad.cds.unistra.fr", "simbad.cfa.harvard.edu")
            ]
            if not self.get(k, urls, check=lambda b: read_simbad(b, code)):
                if any(n.startswith("source/manual/") for n in self.assets):
                    self.notes.append("No bibliographic match. Using manually supplied tables.")
                    return
                if self.net.offline:
                    raise ValueError(f"Cannot resolve {code} offline. Retry with internet access.")
                raise ValueError(f"Cannot resolve {code}. Check the bibcode or set ADS_TOKEN.")
            self.doc = read_simbad(self.file(k).read_bytes(), code)
            self.doi = self.doc["doi"][0]
        self.title = (self.doc.get("title") or [profile.get("title", "")])[0]
        if not pinned and self.doi and not self.arxiv:
            k = "metadata/identifiers.json"
            url = "https://api.semanticscholar.org/graph/v1/paper/DOI:" + quote(self.doi) + "?fields=externalIds"
            if self.get(k, url, check=lambda b: read_identifiers(b, self.doi)):
                self.arxiv = read_identifiers(self.file(k).read_bytes(), self.doi)
        if self.arxiv:
            if not re.fullmatch(AID, self.arxiv) or (self.version and not self.version.isdigit()):
                raise ValueError("invalid arXiv identifier")
            vid = self.arxiv + ("v" + self.version if self.version else "")
            k = "metadata/arxiv.xml"
            if self.get(
                k,
                "https://export.arxiv.org/api/query?id_list=" + vid,
                check=lambda b: read_atom(b, self.arxiv),
            ):
                actual, doi, title = read_atom(self.file(k).read_bytes(), self.arxiv)
                self.title = self.title or title
                self.doi = self.doi or doi
                if not self.version:
                    self.version = actual.rsplit("v", 1)[1]
                elif actual != vid:
                    self.notes.append(f"Atom reports {actual}. Requested source stays pinned to {vid}.")
        if self.doi and not re.fullmatch(r"10\.\d{4,9}/[^\s?#]+", self.doi):
            raise ValueError("invalid DOI")
        self.derived(
            "metadata.json",
            encode_json(
                {
                    "bibcode": code,
                    "title": self.title,
                    "doi": self.doi,
                    "arxiv_id": self.arxiv,
                    "version": self.version,
                    "ads": "https://ui.adsabs.harvard.edu/abs/" + quote(code),
                }
            ),
        )

    def eprint(self):
        if not self.arxiv:
            self.notes.append("No arXiv identifier resolved.")
            return
        version = "v" + self.version if self.version else "latest"
        vid = self.arxiv + (version if self.version else "")
        k = "source/eprint_" + version
        self.get(k, ["https://arxiv.org/" + route + vid for route in ("e-print/", "src/")], source=True)
        for rel in self.files():
            if rel.startswith(k + "/") and rel.lower().endswith((".tex", ".ltx")):
                self.find_links(text_of(self.file(rel).read_bytes()))

    def files(self):
        return {name: h for item in self.assets.values() for name, h in item["files"].items()}

    def find_links(self, text):
        for u in re.findall(r"""https?://[^\s<>"'{}\\]+""", html.unescape(text)):
            self.links.add(u.rstrip(".,;)"))

    def journal(self):
        if not self.doi:
            return
        doi = self.doi
        if doi.startswith(("10.3847/", "10.1088/")):
            url, name = "https://iopscience.iop.org/article/" + doi, "iop_article_page.html"
        elif doi.startswith("10.1038/"):
            url, name = "https://www.nature.com/articles/" + doi.split("/", 1)[1], "nature.html"
        else:
            url, name = "https://doi.org/" + quote(doi, safe="/"), "article.html"

        def article_ok(data):
            content = unquote(text_of(data)).lower()
            if doi.lower() not in content:
                raise ValueError("article does not contain the expected DOI")

        key = EXT + name
        candidates = defaultdict(list)
        if self.get(key, url, check=article_ok):
            raw = text_of(self.file(key).read_bytes())
            page_url = self.assets[key]["location"] if self.assets[key]["origin"] == "web" else url
            self.find_links(raw)
            for target in article_links(raw, page_url):
                self.links.add(target)
                leaf = unquote(urlsplit(target).path.split("/")[-1])
                if leaf and "/" not in leaf:
                    candidates[leaf].append(target)
        if self.profile.get("iop"):
            extra = iop_links(doi, *self.profile["iop"])
        elif not candidates and doi.startswith("10.3847/"):
            extra = list(self.aas_supplements())
            self.guesses.update(EXT + leaf for leaf, _ in extra)
            if extra:
                self.report("  Trying possible AAS supplement URLs. Their existence is unconfirmed.")
        else:
            extra = ()
        for leaf, link in extra:
            candidates[leaf].append(link)
        for leaf, links in sorted(candidates.items()):
            self.get(EXT + safe_name(leaf), links)

    def aas_supplements(self):
        """Recover standard AAS data links when the journal page has no usable links."""
        journal = self.doi.split("/")[1]
        issn = {
            "2041-8213": "2041-8205", "1538-4357": "0004-637X",
            "1538-4365": "0067-0049", "1538-3881": "0004-6256",
        }.get(journal)
        if not issn:
            return

        def metadata(data):
            record = json.loads(data)["message"]
            if record["DOI"].casefold() != self.doi.casefold():
                raise ValueError("Mismatched Crossref DOI")
            return record

        key = "metadata/crossref.json"
        url = "https://api.crossref.org/works/" + quote(self.doi)
        if not self.get(key, url, check=metadata):
            return
        record = metadata(self.file(key).read_bytes())
        volume = record.get("volume")
        issue = record.get("issue") or record.get("journal-issue", {}).get("issue")
        page = record.get("article-number") or record.get("page") or self.code[13:18].replace(".", "")
        if not (volume and issue and re.fullmatch(r"[A-Za-z]?\d+", str(page))):
            return
        path = f"{issn}/{volume}/{issue}/{page}"
        # Limit speculative requests to early figures/tables when links are unavailable.
        labels = {"f1", "f2", "f3", "t1m", "t2m", "t3m"}
        for name in self.files():
            if name.lower().endswith((".tex", ".ltx")):
                source = text_of(self.file(name).read_bytes())
                for kind in ("figure", "table"):
                    blocks = re.findall(
                        rf"\\begin\{{(?:deluxe)?{kind}\*?\}}(.*?)\\end\{{(?:deluxe)?{kind}\*?\}}",
                        source, re.S,
                    )
                    for i, block in enumerate(blocks[:30], 1):
                        if re.search(r"photometr|light[ -]?curve|machine.readable|data behind", block, re.I):
                            labels.add(f"f{i}" if kind == "figure" else f"t{i}m")
        yield from iop_links(self.doi, path, "1", ",".join(sorted(labels)))

    def zenodo(self, zid):
        url = "https://zenodo.org/api/records/" + zid
        key = EXT + "zenodo_record_" + zid + ".json"

        def check(data):
            record = json.loads(data)
            if str(record.get("id")) != zid or not isinstance(record.get("files"), list):
                raise ValueError("Zenodo record ID or file list missing")

        wanted = {}
        if self.get(key, url, check=check):
            for item in json.loads(self.file(key).read_bytes())["files"]:
                full = item["key"]
                reason = skip_asset(full)
                if not full.lower().endswith(DATA) or (
                    full.lower().endswith(ARCHIVES)
                    and not re.search(r"(?i)phot|light.?curve|\blc\b|tables?", full)
                ):
                    reason = reason or "no table or photometry indication"
                if item.get("size", 0) > MAX_FILE:
                    reason = reason or "size limit"
                if reason:
                    self.skipped[f"zenodo/{zid}/{full}"] = reason
                    continue
                endpoint = item.get("links", {}).get("content") or item.get("links", {}).get("self", "")
                if not endpoint.startswith(url + "/files/") or not endpoint.endswith("/content"):
                    endpoint = url + "/files/" + quote(full, safe="/") + "/content"
                wanted[full] = (endpoint, item.get("checksum"))
        for full, (endpoint, checksum) in wanted.items():
            leaf = safe_name(full).split("/")[-1]
            if leaf in {".DS_Store", "Thumbs.db"}:
                continue
            dest = EXT + leaf
            if dest in self.assets and self.assets[dest]["url"] != endpoint:
                dest = EXT + "zenodo_" + zid + "/" + safe_name(full)
            self.get(dest, endpoint, checksum=checksum)

    def repositories(self):
        # Only follow repository records, not every software or bibliography link.
        records = {
            m[1]
            for u in self.links
            if (m := re.match(r"https?://(?:doi\.org/10\.5281/zenodo\.|zenodo\.org/records?/)(\d+)", u))
        }
        if "zenodo" in self.profile:
            pinned = set(map(str, self.profile.get("zenodo", [])))
            for zid in records - pinned:
                self.skipped["zenodo/" + zid] = "software, model or superseded release"
            records = pinned
        for zid in sorted(records):
            self.zenodo(zid)
        for name, url in self.profile.get("resources", {}).items():
            self.get(safe_name(name), url)

    def make_tables(self):
        for name in sorted(self.files()):
            p = self.file(name)
            if name.startswith("metadata/"):
                continue
            if name.endswith(".tex") and p.name != "aassymbols.tex":
                for line, env, data in tex_tables(p.read_bytes()):
                    target = f"tables/latex/{p.stem}_L{line}.tex"
                    if target in self.derivatives:
                        target = target[:-4] + f"_{len(self.tables)}.tex"
                    self.derived(target, data)
                    self.tables.append((env, name, line, target, ""))
            elif name.endswith(".html"):
                parser = Tables()
                parser.feed(text_of(p.read_bytes()))
                wise = p.name.startswith("wiserep_")
                photometry = []
                for i, (attr, rows) in enumerate(parser.results, 1):
                    if not rows or len(rows) < 2:
                        continue
                    if wise:
                        if "photometry-results-table" in attr:
                            photometry.extend(rows if not photometry else rows[1:])
                        continue
                    target = f"tables/html/{p.stem}_{i:02d}.csv"
                    self.derived(target, csv_bytes(rows))
                    self.tables.append(("HTML", name, i, target, len(rows)))
                if photometry:
                    target = "tables/wiserep_all.csv"
                    self.derived(target, csv_bytes(photometry))
                    self.tables.append(("WISeREP", name, "", target, len(photometry) - 1))
                    credited = [
                        row
                        for row in photometry[1:]
                        if any(b in row for b in (self.code, *self.profile.get("alternate_bibcodes", [])))
                    ]
                    target = "tables/wiserep_credited.csv"
                    self.derived(target, csv_bytes([photometry[0]] + credited))
                    self.tables.append(("WISeREP credited", name, "", target, len(credited)))
            elif "PaxHeader" in p.parts or p.name == "00README.json":
                continue
            elif p.suffix.lower() in DATA and not name.lower().endswith(ARCHIVES):
                self.tables.append(("original", name, "", "", ""))
                if p.suffix.lower() in {".txt", ".mrt", ".dat"} and p.stat().st_size < 16 * 1024**2:
                    with p.open("rb") as f:
                        is_mrt = b"byte-by-byte" in f.read(4096).lower()
                    if is_mrt and (rows := parse_mrt(p.read_bytes())):
                        target = "tables/mrt/" + str(Path(name).relative_to("source")) + ".csv"
                        self.derived(target, csv_bytes(rows))
                        self.tables.append(("MRT", name, "", target, len(rows) - 1))
        self.derived(
            "tables/index.csv",
            csv_bytes(
                [("type", "source_file", "line_or_table", "extracted_file", "row_count")] + self.tables
            ),
        )
        self.derived(
            "metadata/links.txt",
            "".join(
                u + "\n" for u in sorted(self.links) if not re.search(r"\.pdf\b|/pdf/", u, re.IGNORECASE)
            ),
        )

    def run(self):
        self.report(f"Resolving ADS bibcode {self.code}")
        self.resolve()
        if self.title:
            self.report(f"  {self.title}")
        self.report(f"  DOI {self.doi or 'unknown'} | arXiv {self.arxiv or 'unknown'}")
        for label, stage in (
            ("Checking arXiv source and ancillary files", self.eprint),
            ("Checking journal article and supplements", self.journal),
            ("Checking linked data repositories", self.repositories),
            ("Indexing original and extracted tables", self.make_tables),
        ):
            self.report(label)
            try:
                stage()
            except RESOURCE_ERRORS as exc:
                self.errors[stage.__name__] = [f"{type(exc).__name__}: {exc}"]
                self.report(f"  Failed | {exc}")
        if self.old and not any(n.startswith("source/") for n in self.files()):
            self.write(
                self.file("failed_attempt.json"),
                encode_json(
                    {
                        "bibcode": self.code,
                        "started": self.started,
                        "issues": self.errors,
                        "requests": self.requests,
                    }
                ),
            )
            raise RuntimeError("No data retrieved. Kept previous manifest. See failed_attempt.json")
        summary = validate(self)
        self.write(
            self.file("manifest.json"),
            encode_json(
                {
                    "bibcode": self.code,
                    "started": self.started,
                    "finished": now(),
                    "assets": self.assets,
                    "derivatives": self.derivatives,
                    "notes": self.notes,
                    "issues": self.errors,
                    "requests": self.requests,
                    "skipped": self.skipped,
                    "unavailable": [k for k in self.errors if k not in self.assets],
                }
            ),
        )
        return summary


def iop_links(doi, path, rev, labels):
    """Build publisher URLs from journal, volume, issue, article and data labels."""
    prefixes = {
        "2041-8205": "apjl", "0004-637X": "apj", "2515-5172": "rnaas",
        "0067-0049": "apjs", "0004-6256": "aj",
    }
    prefix = prefixes[path.split("/")[0]] + doi.split("/")[-1]
    for label in labels.split(","):
        if re.fullmatch("t[0-9]+", label):
            name = prefix + label + "_ascii.txt"
            yield name, f"https://iopscience.iop.org/{path}/suppdata/{name}?doi={doi}"
        else:
            suffix = label[:-1] + "_mrt.txt" if label.endswith("m") else label
            if re.fullmatch("f[0-9]+", suffix):
                suffix += ".tar.gz"
            name = prefix + suffix
            yield name, f"https://content.cld.iop.org/journals/{path}/revision{rev}/{name}"


def article_links(content, url):
    """Extract actual supplement links only, never chase arbitrary article citations."""
    candidates = re.findall(
        r"""(?:href|data-href|data-toolbar-link)\s*=\s*["']([^"']+)""", content, re.IGNORECASE
    )
    candidates += re.findall(r"""https://content\.cld\.iop\.org/journals/[^"'<> \s]+""", content)
    seen = set()
    for candidate in candidates:
        target = urljoin(url, html.unescape(candidate)).split("#")[0]
        parsed = urlsplit(target)
        host, path = parsed.hostname or "", parsed.path.lower()
        if target in seen or not path.endswith(DATA) or parsed.scheme != "https":
            continue
        iop = (host == "content.cld.iop.org" and path.startswith("/journals/")) or (
            host == "iopscience.iop.org" and "/suppdata/" in path
        )
        springer = host in {
            "static-content.springer-cdn.net",
            "static-content.springer.com",
            "media.springernature.com",
            "link.springer.com",
        } and ("/esm/" in path or "moesm" in path)
        same_site = host == urlsplit(url).hostname and re.search(
            r"supp|data|mediaobject|download|attachment", path
        )
        if not (iop or springer or same_site):
            continue
        seen.add(target)
        yield target


class Tables(HTMLParser):
    """Literal HTML cells in DOM order. Preserve nested tables as separate objects."""

    def __init__(self):
        super().__init__()
        self.stack, self.results = [], []

    def handle_starttag(self, tag, attrs):
        if tag == "table":
            self.stack.append([dict(attrs).get("class", ""), [], None, None])
        elif self.stack:
            t = self.stack[-1]
            if tag == "tr":
                t[2] = []
                t[1].append(t[2])
            elif tag in {"td", "th"} and t[2] is not None:
                t[3] = []
                t[2].append(t[3])
            elif tag == "br" and t[3] is not None:
                t[3].append(" ")

    def handle_data(self, data):
        if self.stack and self.stack[-1][3] is not None:
            self.stack[-1][3].append(data)

    def handle_endtag(self, tag):
        if not self.stack:
            return
        if tag == "table":
            attr, rows, _, _ = self.stack.pop()
            self.results.append((attr, [[" ".join("".join(c).split()) for c in r] for r in rows if r]))
        elif tag in {"td", "th", "tr"}:
            self.stack[-1][3] = None


def tex_tables(raw):
    """Slice original bytes. Do not expand macros, typeset, or alter scientific notation."""
    token = re.compile(
        rb"\\(begin|end)\s*\{((?:table|sidewaystable|deluxetable|splitdeluxetable|longtable|tabularx?|supertabular|threeparttable)\*?)\}"
    )
    stack, offset = [], 0
    for n, line in enumerate(raw.splitlines(keepends=True), 1):
        code = re.split(rb"(?<!\\)%", line, maxsplit=1)[0]
        for m in token.finditer(code):
            env = m[2]
            if m[1] == b"begin":
                stack.append((env, n, offset + m.start()))
            elif stack and stack[-1][0] == env:
                _, first, start = stack.pop()
                if not stack:
                    yield first, env.decode(), raw[start : offset + m.end()] + b"\n"
        offset += len(line)


def parse_mrt(data):
    """Read one AAS fixed-width table, keeping blank fields, flags and printed precision.
    Preserve text outside declared byte ranges rather than silently truncating it.
    """
    parts = re.split(rb"(?m)^-{10,}[ \t\r]*$", data, maxsplit=4)
    if len(parts) < 4 or b"byte-by-byte" not in parts[0].lower():
        return []
    fields = []
    for line in parts[2].splitlines():
        m = re.match(rb"\s*(\d+)(?:\s*-\s*(\d+))?\s+[AIFEaife]\d[\d.]*\s+\S+\s+(\S+)", line)
        if m:
            fields.append((int(m[1]) - 1, int(m[2] or m[1]), text_of(m[3])))
        elif line.strip() and line.strip()[:1].isdigit():
            return []
    labels = [label for _, _, label in fields]
    if not fields or len(set(labels)) != len(labels):
        return []
    rows = [labels]
    for line in parts[-1].splitlines():
        if not line.strip():
            continue
        # Some ancillary files have longer telescope names than the byte specification.
        row = [text_of(line[a:b].strip()) for a, b, _ in fields]
        if line[fields[-1][1] :].strip():
            row[-1] = text_of(line[fields[-1][0] :].strip())
        rows.append(row)
    return rows if len(rows) > 1 else []


def validate(p):
    """Verify the active bytes and the files required by the publication reader."""
    files = p.files()
    damaged = sorted(
        n
        for n, h in {**files, **p.derivatives}.items()
        if not p.file(n).is_file() or file_hash(p.file(n)) != h
    )
    needed = {table["src_file"] for table in p.profile.get("tables", {}).values()}
    missing = sorted(needed - files.keys() - p.derivatives.keys())
    absent = sorted(p.errors.keys() - p.assets.keys())
    status = "verified" if needed else "downloaded"
    if not any(n.startswith("source/") for n in files):
        status = "no_data"
    elif damaged or missing or "make_tables" in p.errors:
        status = "incomplete"
    summary = {
        "bibcode": p.code,
        "status": status,
        "required": len(needed),
        "missing": len(missing),
        "damaged": len(damaged),
        "sources": len(files),
        "tables": len(p.tables),
        "unavailable_count": len(absent),
        "unavailable": " | ".join(absent),
    }
    p.derived(
        "source_checks.json", encode_json({"summary": summary, "missing": missing, "damaged": damaged})
    )
    return summary


def update_summary(project, failures=None):
    """Rebuild the overview from the latest completed individual paper checks."""
    rows = []
    for code in project.papers:
        file = output(project.sources / code / "source_checks.json", project.sources)
        if failures and code in failures:
            rows.append({"bibcode": code, "status": "error", "unavailable": failures[code]})
        elif file.is_file():
            rows.append(json.loads(file.read_bytes())["summary"])
    if rows:
        keys = list(dict.fromkeys(k for r in rows for k in r))
        project.workdir.mkdir(parents=True, exist_ok=True)
        write(
            project.workdir / "source_checks.csv",
            csv_bytes([keys] + [[r.get(k, "") for k in keys] for r in rows]),
            project.workdir,
        )


def main(bibcode=None, *, project, offline=False, refresh=False, use_cache=True):
    """Pass one bibcode, an iterable of bibcodes, or no argument for all configured papers.

    A single bibcode returns its folder. Batch calls return a dict mapping each
    completed bibcode to its folder. Inspect source_checks.json and manifest.json
    for partial coverage. The run refreshes source_checks.csv.
    """
    single = isinstance(bibcode, str)
    codes = [bibcode] if single else list(project.papers if bibcode is None else bibcode)
    net = Network(offline)
    if not codes or (offline and not use_cache):
        raise ValueError("Supply bibcodes or configure papers. Offline replay requires use_cache=True.")
    folders, failures = {}, {}
    for index, code in enumerate(dict.fromkeys(codes), 1):
        print(f"[{index}/{len(codes)}] {code}", flush=True)
        try:
            paper = Paper(
                code, net, use_cache, refresh,
                sources=project.paths().sources, profile=project.papers.get(code),
            )
            s = paper.run()
            print(
                f"  {s['status']} | {s['sources']} files, {s['missing']} required files missing, "
                f"{s['unavailable_count']} unavailable resources",
                flush=True,
            )
            if s["status"] in {"no_data", "incomplete"}:
                raise RuntimeError(f"Missing or invalid inputs. See {paper.root / 'source_checks.json'}")
            folders[code] = paper.root
        except Exception as exc:
            if single:
                update_summary(project, {code: str(exc)})
                raise
            failures[code] = str(exc)
            print(f"  ERROR {exc}", flush=True)
    update_summary(project, failures)
    if single:
        return folders[bibcode]
    if net.dns:
        print("DNS unavailable for " + ", ".join(sorted(net.dns)))
    if failures:
        raise RuntimeError(f"{len(failures)} paper(s) failed: {failures}")
    return folders


def manual_tables(paper):
    """Only include tables deliberately placed in this paper's manual folder."""
    folder = paper.file("source/manual")
    if not folder.is_dir():
        return
    for path in sorted(folder.iterdir()):
        name = path.relative_to(paper.root).as_posix()
        if path.is_symlink() or not path.is_file() or path.name.startswith("."):
            continue
        if path.suffix.lower() not in TEXT_TABLES:
            paper.skipped[name] = "unsupported manual file type"
            continue
        if path.stat().st_size > MAX_FILE:
            paper.skipped[name] = "size limit"
            continue
        data = path.read_bytes()
        validate_body(name, data)
        digest = sha(data)
        paper.assets[name] = {
            "origin": "manual", "bytes": len(data), "sha256": digest, "files": {name: digest},
        }
        paper.report(f"  Using manually supplied table | {name}")


def report_downloads(paper):
    """Separate missing resources from rejected assets and successful fallbacks."""
    files = sum(name.startswith("source/") for name in paper.files())
    paper.report(f"Source files found | {files}    Table index entries | {len(paper.tables)}")
    for note in paper.notes:
        paper.report(f"  {note}")
    skipped = Counter(paper.skipped.values())
    skipped["PDFs in archives"] += sum(len(a.get("skipped_pdfs", [])) for a in paper.assets.values())
    for reason, count in skipped.items():
        if count:
            paper.report(f"  Intentionally skipped {count} | {reason}")
    missing = paper.errors.keys() - paper.assets.keys()
    for key in sorted(missing):
        if key in paper.guesses:
            label = "Unconfirmed supplement URL"
        elif key.startswith("metadata/"):
            label = "Metadata unavailable"
        elif key.startswith("source/"):
            label = "Check manually"
        else:
            label = "Processing error"
        paper.report(f"  {label} | {key}")
        for issue in paper.errors[key]:
            paper.report(f"    {issue}")
        for url in paper.requests.get(key, []):
            if not any(url in issue for issue in paper.errors[key]):
                paper.report(f"    {url}")
    if any(key.startswith("source/") for key in missing) or not paper.tables:
        paper.report(f"  Check the publication at https://ui.adsabs.harvard.edu/abs/{quote(paper.code)}")
        paper.report(f"  Put any missing photometry tables in {paper.root / 'source/manual'} and rerun.")
    if paper.file("manifest.json").exists():
        paper.report(f"  Download manifest | {paper.file('manifest.json')}")


def fetch(code, output_dir, *, folder=None, offline=False, refresh=False, report=quiet):
    """Acquire a single publication without any prior project or table definitions."""
    check_bibcode(code)
    base = Path(output_dir).expanduser().resolve()
    sources = output(base / (folder or code) / "papers", base)
    if sources.is_relative_to(PACKAGE):
        raise ValueError("Choose an output directory outside the installed package")
    paper = Paper(code, Network(offline, report), refresh=refresh, sources=sources)
    if offline:
        report("Offline mode | using local files only")
    try:
        manual_tables(paper)
        summary = paper.run()
    finally:
        report_downloads(paper)
        if paper.net.dns:
            report("  DNS lookup failed for " + ", ".join(sorted(paper.net.dns)))
    if summary["status"] in {"no_data", "incomplete"}:
        raise RuntimeError(f"No usable download for {code}. See {paper.root / 'manifest.json'}")
    return paper
