"""What a table says about the extinction correction of its own magnitudes or fluxes.

Only explicit statements count: the description of the column that was read, a separate dereddened
column, the caption and the table notes. Anything less clear leaves the treatment unknown.
"""

from __future__ import annotations

import re

from .download import text_of

DUST = r"(?:extinction|reddening|dust|absorption)"
CORRECTED = re.compile(
    rf"\bde-?reddened\b|\b{DUST}[- ]corrected\b"
    rf"|\b(?P<un>un)?corrected (?:only )?for\b|\b{DUST} corrections?\b|\bcorrections? for\b"
)
NEGATED = re.compile(
    r"\b(?:not|never|no|without|non)\b(?! only)(?:[ -](?!but\b|and\b|or\b)[\w']+){0,3}[ -]*$"
)
APPLIED = re.compile(
    r"\b(?:has|have|is|are|was|were)(?P<no> not)?(?: been)? (?:applied|made|included)\b"
)
MILKY_WAY = re.compile(r"\b(?:mw|milky[- ]way|galactic|foreground)\b")
# Hosts are often called by their catalog name.
HOST = re.compile(
    r"\bhost\b(?!(?:[- ]galaxy)?[- ](?:contaminat|light|flux|subtract|background|template|emission))"
    r"|\b(?:m|ngc|ic|ugc) ?\d+\b"
)
# The words after "corrected for" end where the method starts.
METHOD = re.compile(
    r"\b(?:using|assuming|with|adopting|following|based|where|which|by|from|via|as)\b|[:;]"
)
EXCEPT = re.compile(
    r"\b(?:but|and|though|although) not\b|\bnot\b|\bexcept\b|\bexcluding\b|\bwithout\b|\bnor\b"
)
# Sentences about something else, or about what could be done.
UNCLEAR = re.compile(
    r"\b(?:absolute|colou?rs?|spectr\w+|models?|templates?|luminosit\w+|bolometric|distance|stars?"
    r"|columns?|parenthes\w+|brackets?|should|must|can|could|may|might|would|will|if|when|whether|unless"
    r"|before|prior|to be|need\w*)\b"
)
BESIDE = re.compile(r"\b(?:apparent|observed|raw|uncorrected|measured|published)\b")
FIELD = re.compile(r"\s*\d+(?:\s*-\s*\d+)?\s+[AIFEaife]\d[\d.]*\s+\S+\s+(\S+)\s*(.*)")


def scopes(text):
    """Corrections named in a phrase."""
    return {key for key, pattern in (("mw", MILKY_WAY), ("host", HOST)) if pattern.search(text)}


def statements(text):
    """Yield (treatment, words) for each explicit statement. The treatment has mw, host or both."""
    text = re.sub(r"\([^()]*(?:\d{4}|et al)[^()]*\)", " ", text)
    for sentence in re.split(r"(?<=[.;?!])\s+", " ".join(text.split())):
        lower = re.sub(r"n['’]t\b", " not", sentence.casefold())
        found = list(CORRECTED.finditer(lower))
        if not found or UNCLEAR.search(lower):
            continue
        if re.search(r"\bneither\b", lower):
            if named := scopes(lower) if not re.search(r"\bbut\b", lower) else None:
                yield dict.fromkeys(named, "no"), sentence.strip()
            continue
        starts = [0, *(m.end() for m in found)]
        ends = [*(m.start() for m in found[1:]), len(lower)]
        for m, start, end in zip(found, starts[:-1], ends, strict=True):
            before, after = lower[start : m.start()], lower[m.end() : end]
            # "Observed and dereddened magnitudes" describes two sets of values.
            if BESIDE.search(lower) and (
                re.search(r"(?:\band|\bor|&|/)(?: \w+){0,2} $", before)
                or re.match(r"[ ,]+(?:and|or)\b", after)
            ):
                continue
            no = bool(NEGATED.search(before) or m["un"])
            clause = re.split(r"[,;]|\b(?:but|and)\b", before)[-1]
            if not no and re.search(r"\b(?:not|never|no|without)\b(?! only)", clause):
                continue
            if m[0].startswith("correction") or m[0].endswith(("correction", "corrections")):
                # A correction that is only mentioned could have been applied or not.
                applied = APPLIED.search(after)
                if not applied and not no:
                    continue
                no = no or bool(applied["no"])
                after = after[: applied.start()] if applied else after
            phrase = after if m[0].endswith("for") else re.match(r"(?:(?: \w+){0,2} for\b.*)?", after)[0]
            phrase = METHOD.split(phrase)[0]
            if m[0].endswith("for") and not re.search(DUST, phrase):
                continue
            left = " ".join(before.replace(",", " , ").split()[-3:]) if not m[0].endswith("for") else ""
            yes_part, *rest = EXCEPT.split(phrase, maxsplit=1)
            named, other = scopes(left + " " + yes_part), scopes(rest[0]) if rest else set()
            result = dict.fromkeys(named or ({"mw", "host"} if no else {"mw"}), "no" if no else "yes")
            result.update(dict.fromkeys(other - named, "yes" if no else "no"))
            only = re.search(r"\bonly\b", f"{m[0]} {phrase}") or re.search(r"(?<!not )\bonly $", before)
            if named == {"mw"} and not no and only:
                result["host"] = "no"
            yield result, sentence.strip()


def combine(found):
    """Merge statements. The treatment is unknown where they disagree."""
    result = {}
    for treatment, _ in found:
        for key, value in treatment.items():
            result[key] = value if result.get(key, value) == value else "unknown"
    return result


def braces(text, command):
    """Arguments of a LaTeX command, which may contain other braces."""
    for m in re.finditer(rf"\\{command}\s*\{{", text):
        depth, end = 1, m.end()
        while depth and end < len(text):
            depth += {"{": 1, "}": -1}.get(text[end], 0) if text[end - 1] != "\\" else 0
            end += 1
        yield text[m.end() : end - 1]


def table_text(data, spec):
    """Column descriptions, and the texts that apply to the whole table with where they are."""
    text = text_of(data)
    if spec["format"] == "tex":
        from .tables import plain_text

        parts = (("caption", "tablecaption"), ("caption", "caption"), ("notes", "tablecomments"))
        return {}, [(place, " ".join(plain_text(s))) for place, key in parts for s in braces(text, key)]
    if spec["format"] != "mrt":
        # Only the comment lines above the header.
        lines = text.splitlines()[: spec.get("skip_rows", 1) - 1]
        return {}, [("comments", " ".join(line.strip("# \t") for line in lines))]
    parts = re.split(r"(?m)^-{10,}[ \t\r]*$", text, maxsplit=4)
    caption = re.search(r"(?ms)^Table:(.*?)(?=^=+\s*$|\Z)", parts[0])
    notes = re.split(r"(?m)^\s*Note\s*\((\w+)\)\s*:?", parts[3]) if len(parts) == 5 else [""]
    notes = dict(zip(notes[1::2], notes[2::2], strict=True)) | {"": notes[0]}
    described, label = {}, None
    for line in parts[2].splitlines():
        if m := FIELD.match(line):
            label = m[1]
            described[label] = m[2]
        elif label and line.strip():
            described[label] += " " + line.strip()
    # A note cited by a column belongs to that column alone.
    cited = set()
    for label, words in described.items():
        for mark in re.findall(r"\((\w+)\)", words):
            if mark in notes:
                cited.add(mark)
                described[label] = described[label].replace(f"({mark})", " ") + " " + notes[mark].strip()
        described[label] = " ".join(described[label].split())
    general = [("caption", caption[1] if caption else "")]
    return described, general + [("notes", words) for mark, words in notes.items() if mark not in cited]


def separate_column(label, words, spec):
    """Corrections of a dereddened magnitude or flux that is given beside the one that was read."""
    text = f"{label} {words}".casefold()
    if (
        label in spec["columns"].values()
        or re.search(r"(?i)^(?:e|sigma)_|err|^abs", label)
        or re.search(r"\berrors?\b|uncertaint|\babsolute\b|colou?r\b|luminosit|\bnot\b", text)
        or not re.search(r"mag|flux", text)
    ):
        return set()
    if "dered" in label.casefold():
        return scopes(text) or {"mw", "host"}
    said = [value for treatment, _ in statements(words) for value in treatment.values()]
    if "yes" in said and re.search(r"dereddened|corrected", text):
        return scopes(text) or {"mw", "host"}
    return set()


def detect(data, spec, header):
    """Return mw_ext, host_ext and the words that decided them. Empty when the table does not say."""
    described, general = table_text(data, spec)
    used = spec["columns"].get("mag") or spec["columns"]["flux"]
    evidence = []
    own = list(statements(described.get(used, "")))
    result = combine(own)
    missing = {"mw", "host"} - result.keys()
    evidence += [f"column {used}: {words}" for _, words in own]
    table = []
    if not own:
        for label in header:
            if named := separate_column(label, described.get(label, ""), spec):
                # A value corrected for the host alone says nothing about the Milky Way.
                keys = {"host"} if named == {"host"} else {"mw", "host"}
                words = described.get(label) or "name of the column"
                table.append((dict.fromkeys(keys, "no"), f"separate column {label}: {words}"))
    table += [(t, f"{place}: {words}") for place, text in general for t, words in statements(text)]
    for key, value in combine(table).items():
        result.setdefault(key, value)
    evidence += [words for treatment, words in table if missing & treatment.keys()]
    if not evidence:
        return {}
    return {
        "mw_ext": result.get("mw", "unknown"),
        "host_ext": result.get("host", "unknown"),
        "extinction_evidence": " | ".join(dict.fromkeys(evidence)),
    }
