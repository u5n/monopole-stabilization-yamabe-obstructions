# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Haozun Huang
"""Read-only, offline verification of the Paper 8B release and its frozen inputs."""
import argparse
import json
import re
import sys
from collections import Counter
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

sys.dont_write_bytecode = True
if not __debug__:
    raise SystemExit("Run without -O. The exact suites use assertions.")
sys.path.insert(0, str(Path(__file__).resolve().parent / "scripts"))

import jsonschema
import pymupdf
import yaml

import package as dist

ROOT = dist.ROOT
PARENT = ROOT.parent
ORCID = "https://orcid.org/0009-0001-3656-0400"
REPO = "https://github.com/u5n/monopole-stabilization-yamabe-obstructions"
AUTHOR = {"given-names": "Haozun", "family-names": "Huang", "orcid": ORCID}
CFF_SHA = "0b8d22140da702d766df318dcff3a91af2f39521298dcf36d76315fd99cc169b"
FROZEN_SHA = "5393b67f7c91f02d675e05a6628ed5cc4df372bfa6a4ac2570ef641b9c373ffc"
INITIAL_SHA = "dccd925cef16fc5e81468ccc9b79ff925e6729d873a902ee450e1053405b333d"
OLD_SHA = "c4cda0f5dd67060182443fabf55c3eaf64662eb8f084880357742bb17bdf6a59"
BUILD_SHA = "dc4f3b65de5f194bf5a3d9e897e8c626180b9ddf774e4476ec36e03161e373dc"
PAGES = 39


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def digest(data):
    return sha256(data).hexdigest()


def txt(name):
    return dist.read(name).decode("utf-8-sig")


def inventory(parent):
    table = {}
    for child in parent.iterdir():
        if child.name in {".git", "paper_8b", "release_8b"}:
            continue
        for path in (child.rglob("*") if child.is_dir() else [child]):
            if path.is_file():
                table[path.relative_to(parent).as_posix()] = digest(path.read_bytes())
    return table


def frozen_inputs(forced):
    present = any((PARENT / x).exists() for x in ("v3_upgrade", "v4_upgrade", "paper_8b"))
    if not forced and not present:
        print("MODE standalone | original workspace absent, no frozen-file claim")
        return False
    original = PARENT / "paper_8b"
    previous = (PARENT / "v4_upgrade/logs/frozen.json").read_bytes()
    require(digest(previous) == OLD_SHA, "Historical 385-file inventory changed")
    old = json.loads(previous)["sha256"]
    actual = inventory(PARENT)
    require(len(old) == 385 and all(actual.get(f) == h for f, h in old.items()),
            "Changed or missing historical file")
    initial = original / ".build/frozen.sha256"
    if initial.exists():
        proof = initial.read_bytes()
        require(digest(proof) == INITIAL_SHA, "Local pre-build inventory changed")
        expected = {s[66:]: s[:64] for s in proof.decode().splitlines()}
        bad = sorted(k for k in actual.keys() | expected.keys() if actual.get(k) != expected.get(k))
        require(not bad, f"Frozen inventory mismatch in {len(bad)} entries")
    canonical = "".join(f"{actual[k]}  {k}\n" for k in sorted(actual)).encode()
    require(len(actual) == 410 and digest(canonical) == FROZEN_SHA,
            "Whole-project inventory differs from the pre-build digest")
    counts = Counter(n.split("/")[0] for n in actual)
    require([counts[n] for n in ("paper", "v2_upgrade", "v3_upgrade", "v4_upgrade", "4-lean")]
            == [233, 32, 36, 25, 17], "Unexpected inventory partition")
    for n in dist.TEX:
        require((original / Path(n).name).read_bytes() == dist.read(n), f"Source mismatch {n}")
    for f, n in [("main.pdf", dist.PDF), ("main.log", "evidence/main.log")]:
        require((original / f).read_bytes() == dist.read(n), f"Paper tree mismatch {f}")
    print("PASS workspace | 410/410 frozen files (385 earlier + 25 further), "
          "including 17 formalization files | TeX, log and PDF mirrors identical")
    return True


def metadata():
    raw = dist.read("scripts/cff-1.2.0.schema.json")
    require(digest(raw) == CFF_SHA, "Unexpected Citation File Format schema")
    schema = json.loads(raw)
    validator = jsonschema.Draft7Validator
    validator.check_schema(schema)
    record = yaml.safe_load(dist.read("CITATION.cff"))
    validator(schema, format_checker=validator.FORMAT_CHECKER).validate(record)
    paper = record["preferred-citation"]
    require(record["cff-version"] == "1.2.0" and record["type"] == "software"
            and record["license"] == "MIT" and record["repository-code"] == REPO,
            "Software citation mismatch")
    require(record["authors"] == paper["authors"] == [AUTHOR] and
            record["version"] == paper["version"] == dist.VERSION, "Author or version mismatch")
    require(paper["title"] == dist.TITLE and paper["filename"] == dist.PDF and
            paper["status"] == "preprint" and paper["pages"] == PAGES and
            paper["license"] == "CC-BY-4.0" and paper["year"] == 2026,
            "Preferred paper citation mismatch")
    require("doi" not in paper and "doi" not in record, "Do not reuse the predecessor DOI")
    license_text = txt("LICENSE")
    for name, label, h in [
        ("MIT", "MIT", "6a0abc31a2105d72a5f569496bc29f81309053cd629e8a464f2afa2c5410a028"),
        ("CC-BY-4.0", "CC-BY-4.0", "d26e56663498f0f17dbcb8a9bd50d344828948be08265f4fc97b4fc612e9be71"),
    ]:
        require("SPDX-License-Identifier: " + label in license_text, "Missing license scope")
        require(digest(dist.read(f"licenses/{name}.txt")) == h, f"{name} terms changed")
    for name in ("README.md", "SUBMISSION_PACK.md"):
        body = txt(name)
        for item in (dist.PDF, dist.ARCHIVE, ORCID, dist.TITLE, "CC BY 4.0", "MIT",
                     "10.5281/zenodo.25509687"):
            require(item in body, f"{item} missing from {name}")
    pack = txt("SUBMISSION_PACK.md")
    abstract = pack.split("<!-- abstract-start -->", 1)[1].split("<!-- abstract-end -->", 1)[0]
    require(60 <= len(abstract.split()) <= 250, "Deposit abstract length")
    require(pack.index(dist.PDF) < pack.index(dist.ARCHIVE), "List the PDF first")
    print("PASS CFF 1.2.0 | full offline schema, author, preprint and version | "
          f"CC BY 4.0 article, MIT code | {len(abstract.split())} abstract words")


def typesetting():
    bad = re.compile(r"(?im)^(?:!|(?:warning|error|fatal):)|\b(?:warning|error):"
                     r"|undefined|missing character|(?:over|under)full\s+\\[hv]box"
                     r"|multiply defined|rerun to get|emergency stop|font shape .* unavailable")
    transcript, log = txt("evidence/tectonic.txt"), txt("evidence/main.log")
    for name, body in (("engine", transcript), ("TeX", log)):
        hit = bad.search(body)
        require(hit is None, f"{name} diagnostics {hit and hit.group()}")
    require(transcript.count("Running TeX ...") == 1 and transcript.count("Rerunning TeX") == 2
            and "Running xdvipdfmx" in transcript and "main.pdf" in transcript
            and "only cached resource files" in transcript, "Missing offline three-pass build")
    require(f"Output written on main.xdv ({PAGES} pages," in log and
            "main.toc" in log and "main.aux" in log, "Incomplete final TeX log")
    source = "\n".join(txt(n) for n in dist.TEX)
    require(not re.search(r"\\(?:hbadness|vbadness|hfuzz|vfuzz|WarningFilter)\b", source),
            "Disabled or hidden typesetting diagnostics")
    require(source.count(r"\begin{major}") == 4, "Expected four main theorems")
    labels = re.findall(r"\\label\{([^}]+)\}", source)
    refs = set(re.findall(r"\\(?:eq)?ref\{([^}]+)\}", source))
    bib = re.findall(r"\\bibitem(?:\[[^\]]+\])?\{([^}]+)\}", source)
    cites = {k for a in re.findall(r"\\cite(?:\[[^\]]+\])?\{([^}]+)\}", source)
             for k in a.split(",")}
    require(len(labels) == len(set(labels)) and refs <= set(labels), "Bad cross-reference")
    require(cites == set(bib) and len(bib) == len(cites), "Citation mismatch")
    require({f"paper/{k}.tex" for k in re.findall(r"\\input\{([^}]+)\}", source)}
            == set(dist.TEX) - {"paper/main.tex"}, "Incomplete source tree")
    print(f"PASS TeX | 3 passes, 0 errors/warnings/box diagnostics | {len(labels)} labels, "
          f"{len(cites)} bibliography entries")


def pdf():
    fonts, urls, anchors = set(), set(), 0
    with pymupdf.open(ROOT / dist.PDF) as doc:
        require(doc.is_pdf and not doc.is_repaired and len(doc) == PAGES and
                doc.metadata["title"] == dist.TITLE and doc.metadata["author"] == "Haozun Huang",
                "PDF structure, metadata or page count")
        names = doc.resolve_names()
        for page in doc:
            t = page.get_text()
            require(len(t) > 900 and "??" not in t and "\ufffd" not in t,
                    f"Check missing text on page {page.number + 1}")
            require(all(x >= 75 and y >= 20 and x2 <= 537 and y2 <= 770
                        for x, y, x2, y2, *_ in page.get_text("words")),
                    f"Text outside margins on page {page.number + 1}")
            fonts.update(f[0] for f in page.get_fonts(full=True))
            for link in page.get_links():
                if "uri" in link:
                    urls.add(link["uri"])
                else:
                    require(0 <= link.get("page", -1) < PAGES and
                            link.get("nameddest", "") in names, "Unresolved internal link")
                    anchors += 1
        require(fonts and all(x > 0 and doc.extract_font(x)[3] for x in fonts),
                "A font program is missing")
        require(anchors > 100 and ORCID in urls and
                sum("github.com/openai/math/blob/" in u for u in urls) == 6
                and "https://doi.org/10.5281/zenodo.25509687" in urls, "PDF references")
        require(len([a for a in doc.get_toc() if a[0] == 1]) == 12, "PDF bookmarks")
    print(f"PASS PDF | {PAGES} pages, {len(fonts)}/{len(fonts)} embedded fonts, "
          f"{anchors} internal links resolved, 6 source-paper links present")


def contents(workspace):
    core = (dist.PDF, *dist.TEX, "evidence/main.log", "evidence/tectonic.txt", "scripts/checks.py")
    require(digest(dist.checksums(core)) == BUILD_SHA, "Sealed article or exact checks changed")
    require(dist.read(dist.MANIFEST) == dist.checksums(dist.PAYLOAD), "Payload hash mismatch")
    if not (ROOT / dist.ARCHIVE).exists():
        require(not workspace and not (ROOT / dist.TOTALS).exists()
                and dist.read(dist.MARKER) == dist.NOTICE, "Missing deposit ZIP")
        print(f"PASS extracted archive | {len(dist.PAYLOAD)} payload hashes, no nested ZIP")
        return
    require(dist.read(dist.TOTALS) == dist.checksums((dist.PDF, dist.ARCHIVE, dist.MANIFEST)),
            "Deposit hashes differ")
    with ZipFile(ROOT / dist.ARCHIVE) as z:
        entries = list(dist.members())
        require(z.namelist() == [n for n, _ in entries] and z.namelist()[0] == dist.PDF,
                "Unexpected member, duplicate or PDF order")
        for info, (name, data) in zip(z.infolist(), entries, strict=True):
            require(info.file_size == len(data) and info.date_time == dist.STAMP and
                    (info.external_attr >> 16) == 0o100644 and z.read(info) == data,
                    f"Bad member {name}")
        print(f"PASS ZIP | PDF first, {len(entries)} members, all CRCs and byte comparisons")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", action="store_true", help="Require the original frozen tree")
    args = parser.parse_args()
    workspace = frozen_inputs(args.workspace)
    contents(workspace)
    metadata()
    typesetting()
    pdf()
    import checks
    checks.run()
    print("PASS release 1.0.0 | " + ("full workspace" if workspace else "standalone"))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        raise SystemExit(f"FAIL {type(exc).__name__} {exc}") from exc
