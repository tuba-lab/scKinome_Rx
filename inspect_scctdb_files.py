
from pathlib import Path

ROOT = Path.cwd()

keywords = ("scct", "response", "cohort", "metadata")

print("=== Relevant files in data/ and results/ ===")

for folder_name in ("data", "results"):
    folder = ROOT / folder_name

    if not folder.exists():
        continue

    for path in sorted(folder.rglob("*")):
        if path.is_file() and any(
            word in path.name.lower() for word in keywords
        ):
            print(f"{folder_name}: {path.relative_to(ROOT)}")

print("\nFile inventory complete. No files were modified.")
