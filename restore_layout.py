"""Recover a flattened copy of Online Resource 1. Never overwrite a directory."""
from hashlib import sha256
from pathlib import Path
import shutil


def main():
    root = Path(__file__).resolve().parent
    manifest = root / "SHA256SUMS"
    if not manifest.is_file():
        raise SystemExit("Missing SHA256SUMS. Obtain the complete ZIP.")
    dest = root / "restored"
    checked = []
    names = set()
    for line in manifest.read_text(encoding="utf-8").splitlines():
        expected, name = line.split("  ", 1)
        relative = Path(name)
        if (
            relative.is_absolute()
            or ".." in relative.parts
            or "\\" in name
            or ":" in name
            or relative.name in names
            or relative.name == manifest.name
        ):
            raise SystemExit("Ambiguous or unsafe path in manifest.")
        names.add(relative.name)
        source = root / relative.name
        if not source.is_file() or source.is_symlink():
            raise SystemExit(
                f"Missing regular file {source.name}. Obtain the complete ZIP."
            )
        if sha256(source.read_bytes()).hexdigest() != expected:
            raise SystemExit(
                f"Checksum mismatch for {source.name}. Obtain the complete ZIP."
            )
        checked.append((source, relative))
    if dest.exists():
        raise SystemExit("The restored directory already exists. Use a fresh copy.")
    dest.mkdir()
    for source, relative in checked:
        target = dest / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, target)
    shutil.copyfile(manifest, dest / manifest.name)
    print(f"Verified and copied {len(checked)} files to {dest}")


if __name__ == "__main__":
    main()
