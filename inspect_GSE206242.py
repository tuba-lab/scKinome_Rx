
import gzip
from pathlib import Path

folder = Path("data/GSE206242_raw")

for file_path in sorted(folder.glob("*.txt.gz")):
    print("\n" + "=" * 70)
    print("FILE:", file_path.name)
    print("=" * 70)

    with gzip.open(file_path, "rt", encoding="utf-8", errors="replace") as f:
        for i, line in enumerate(f):
            print(line.rstrip())
            if i >= 7:
                break
