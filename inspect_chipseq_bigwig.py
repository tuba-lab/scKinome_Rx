
from pathlib import Path
import pybigtools

data_dir = Path("data/chipseq")

files = {
    "Parental": data_dir / "GSM4977487_FC-IBC02_Parental_Vehicle.bw",
    "Resistant": data_dir / "GSM4977492_FC-IBC02_Paclitaxel-Resistant_Vehicle.bw"
}

for group, file_path in files.items():

    print("\n" + "=" * 50)
    print("GROUP:", group)
    print("=" * 50)

    if not file_path.exists():
        print("ERROR: File not found:", file_path)
        continue

    print("File size (MB):", round(file_path.stat().st_size / (1024**2), 2))

    try:
        with pybigtools.open(str(file_path)) as bw:

            chromosomes = bw.chroms()
            information = bw.info()

            print("Number of chromosomes:", len(chromosomes))
            print("First 10 chromosomes:")

            for chrom, length in list(chromosomes.items())[:10]:
                print(chrom, ":", length)

            print("\nBigWig information:")
            print(information)

    except Exception as error:
        print("ERROR:", error)

print("\nBigWig inspection completed.")
