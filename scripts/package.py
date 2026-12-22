# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Haozun Huang
"""Assemble the two deposit files from a fixed list of public inputs."""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

ROOT = Path(__file__).resolve().parents[1]
TITLE = "Projected Monopole Identities, Vanishing Stabilization Counts, and Critical Yamabe Obstructions on Exotic Four-Manifolds"
BASE = "Monopole-Stabilization-Yamabe-Obstructions-1.0.0"
PDF = BASE + ".pdf"
ARCHIVE = BASE + "-source.zip"
VERSION = "1.0.0"
MANIFEST = "MANIFEST.sha256"
TOTALS = "SHA256SUMS"
TEX = tuple(
    "paper/" + name + ".tex"
    for name in (
        "main", "introduction", "projection", "necks", "balanced", "knots",
        "blowups", "axes", "critical", "examples", "references",
    )
)
PAYLOAD = (
    PDF, *TEX, "README.md", "CITATION.cff", "LICENSE", "licenses/MIT.txt",
    "licenses/CC-BY-4.0.txt", "SUBMISSION_PACK.md", "requirements.txt",
    "verify.py", "scripts/checks.py", "scripts/package.py",
    "scripts/cff-1.2.0.schema.json", "evidence/main.log", "evidence/tectonic.txt",
    ".gitattributes", ".gitignore",
)
MARKER = "EXTRACTED.txt"
NOTICE = (
    b"Extracted source distribution, version 1.0.0.\n"
    b"Run python -B -X utf8 verify.py here for the portable checks.\n"
    b"Run python -B -X utf8 scripts/package.py to re-create the source ZIP.\n"
)
STAMP = (2026, 12, 22, 0, 0, 0)


def read(name):
    path = ROOT / name
    if not path.resolve().is_relative_to(ROOT) or path.is_symlink():
        raise ValueError(f"Unexpected file target for {name}")
    return path.read_bytes()


def checksums(names):
    return "".join(f"{sha256(read(n)).hexdigest()}  {n}\n" for n in names).encode()


def members():
    for name in (*PAYLOAD, MANIFEST):
        yield name, read(name)
    yield MARKER, NOTICE


def build():
    """Write only the manifest, source archive and outer checksums."""
    (ROOT / MANIFEST).write_bytes(checksums(PAYLOAD))
    data = BytesIO()
    with ZipFile(data, mode="w") as z:
        for name, content in members():
            info = ZipInfo(name, date_time=STAMP)
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            z.writestr(info, content, compress_type=ZIP_DEFLATED, compresslevel=9)
    (ROOT / ARCHIVE).write_bytes(data.getvalue())
    (ROOT / TOTALS).write_bytes(checksums((PDF, ARCHIVE, MANIFEST)))
    print(read(TOTALS).decode(), end="")


if __name__ == "__main__":
    build()
