"""Import the exact manuscript-free review artifact; no network or Git writes."""
import argparse
import hashlib
import io
from pathlib import Path, PurePosixPath
import stat
import tempfile
import zipfile

EXPECTED = "43ee7347bd308480bd3a85a0477cc1f3d76bfab91f4cac01ea5178054b7369dc"
ALLOWED = {".py", ".csv", ".json", ".log", ".txt", ".md", ".zip"}
LIMIT = 30_000_000

def digest(data):
    return hashlib.sha256(data).hexdigest()

def safe_name(name):
    p = PurePosixPath(name)
    if (not name or p.is_absolute() or "\\" in name or ":" in name
            or any(part in ("", ".", "..") for part in name.split("/"))):
        raise ValueError("Unsafe archive path: " + name)
    return p

def inspect(data, depth=0):
    if depth > 5:
        raise ValueError("Too many nested archives")
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        infos = z.infolist()
        if sum(i.file_size for i in infos) > LIMIT:
            raise ValueError("Expanded archive too large")
        files = {}
        for info in infos:
            name = info.filename
            if info.is_dir():
                safe_name(name.rstrip("/"))
                continue
            p = safe_name(name)
            mode = info.external_attr >> 16
            if stat.S_ISLNK(mode) or name in files:
                raise ValueError("Symlink or duplicate: " + name)
            if p.name != "SHA256SUMS" and p.suffix.lower() not in ALLOWED:
                raise ValueError("Unexpected file type: " + name)
            if "manuscript" in p.name.lower() or p.suffix.lower() in {".pdf", ".tex", ".patch"}:
                raise ValueError("Manuscript material: " + name)
            files[name] = z.read(info)
    manifest_count = 0
    for name, content in files.items():
        if PurePosixPath(name).name != "SHA256SUMS":
            continue
        parent = PurePosixPath(name).parent
        prefix = "" if str(parent) == "." else str(parent) + "/"
        listed = set()
        for line in content.decode("utf-8").splitlines():
            if not line.strip():
                continue
            expected, rel = line.split(maxsplit=1)
            rel = rel.strip().lstrip("*")
            safe_name(rel)
            key = prefix + rel
            if key in listed or key not in files or digest(files[key]) != expected:
                raise ValueError("Manifest mismatch: " + key)
            listed.add(key)
        actual = {k for k in files if k.startswith(prefix) and k != name}
        if listed != actual:
            raise ValueError("Incomplete manifest: " + name)
        manifest_count += len(listed)
    if depth == 0 and ("SHA256SUMS" not in files or len(files) != 79 or manifest_count != 78):
        raise ValueError("Unexpected outer manifest or file count")
    for name, content in files.items():
        if name.endswith(".zip"):
            inspect(content, depth + 1)
    print(f"Verified depth {depth}: {len(files)} files, {manifest_count} manifest entries")
    return files

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args()
    data = args.archive.read_bytes()
    if digest(data) != EXPECTED:
        raise ValueError("Unexpected archive SHA-256; use the exact owner-supplied file")
    files = inspect(data)
    if args.check_only:
        return
    dest = Path(__file__).resolve().parent / "artifacts"
    if dest.exists():
        raise FileExistsError(dest)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        root = Path(tmp) / "artifacts"
        root.mkdir()
        for name, content in files.items():
            path = root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(content)
        if dest.exists():
            raise FileExistsError(dest)
        root.rename(dest)
    print("Imported to", dest, "-- inspect data permissions before staging; no Git write performed")

if __name__ == "__main__":
    main()
