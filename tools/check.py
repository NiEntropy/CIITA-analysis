"""Check repository structure and syntax without reading study data."""
from pathlib import Path
import hashlib
import re

root = Path(__file__).resolve().parents[1]
modules = sorted(path for path in root.glob("[0-9][0-9]_*") if path.is_dir())
scripts = [p for d in modules for p in d.rglob("*") if p.suffix in {".py", ".R", ".sh"}]
counts = {ext: sum(p.suffix == ext for p in scripts) for ext in (".R", ".py", ".sh")}
if len(modules) != 8 or counts != {".R": 42, ".py": 8, ".sh": 1}:
    raise SystemExit(f"Unexpected module or script counts: {len(modules)}, {counts}")
index = (root / "docs/scripts.md").read_text(encoding="utf-8")
for path in scripts:
    relative = path.relative_to(root).as_posix()
    if f"](../{relative})" not in index:
        raise SystemExit(f"Unlisted script: {relative}")
    code = path.read_text(encoding="utf-8")
    if path.suffix == ".py":
        compile(code, relative, "exec")
    if re.search(r"(?i)(?<!\w)[a-z]:[/\\]|/home/|/Users/|[\u3400-\u9fff\u200b\ufeff]", code):
        raise SystemExit(f"Review local path or untranslated text in {relative}")
    for helper in re.findall(r'"(03_ct26_single_cell/helpers/[^"]+\.R)"', code):
        if not (root / helper).is_file():
            raise SystemExit(f"Missing helper: {helper}")
for doc in [root / "README.md", *sorted((root / "docs").glob("*.md"))]:
    for link in re.findall(r"\]\(([^)]+)\)", doc.read_text(encoding="utf-8")):
        if "://" not in link and not (doc.parent / link.split("#")[0]).exists():
            raise SystemExit(f"Broken link in {doc.name}: {link}")
print(f"Found {len(modules)} modules and {len(scripts)} indexed scripts. Python syntax and local links passed.")
manifest = root / "SHA256SUMS"
if manifest.is_file():
    for line in manifest.read_text(encoding="utf-8").splitlines():
        digest, relative = line.split("  ", 1)
        if hashlib.sha256((root / relative).read_bytes()).hexdigest() != digest:
            raise SystemExit(f"Checksum mismatch: {relative}")
    print("Release checksums match.")
