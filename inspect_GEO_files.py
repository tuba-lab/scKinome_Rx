import ssl
import certifi
from urllib.request import Request, urlopen
from html.parser import HTMLParser
from pathlib import Path

class LinkParser(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = []

    def handle_starttag(self, tag, attrs):
        if tag == "a":
            for key, value in attrs:
                if key == "href" and value:
                    self.links.append(value)

# GEO FTP directory locations
datasets = {
    "GSE163361": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE163nnn/GSE163361/",
    "GSE163397": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE163nnn/GSE163397/",
    "GSE163836": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE163nnn/GSE163836/",
    "GSE213870": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE213nnn/GSE213870/"
}

output_dir = Path("results")
output_dir.mkdir(exist_ok=True)

report = []

for accession, base_url in datasets.items():
    print(f"\n{'=' * 55}")
    print(f"DATASET: {accession}")
    print("=" * 55)

    report.append(f"\nDATASET: {accession}")

    for folder in ["suppl/", "matrix/"]:
        url = base_url + folder
        print(f"\nChecking {folder}")

        try:
            request = Request(
                url,
                headers={"User-Agent": "Mozilla/5.0"}
            )

            with urlopen(request, timeout=30) as response:
                html = response.read().decode("utf-8", errors="replace")

            parser = LinkParser()
            parser.feed(html)

            files = [
                link for link in parser.links
                if not link.startswith("?")
                and link not in ["../", "/"]
                and not link.startswith("/")
            ]

            if files:
                for filename in files:
                    print("  ", filename)
                    report.append(f"{folder} {filename}")
            else:
                print("  No files listed.")
                report.append(f"{folder} No files listed.")

        except Exception as error:
            message = f"Could not access {folder}: {error}"
            print(" ", message)
            report.append(f"{folder} {message}")

report_path = output_dir / "GEO_file_inventory.txt"
report_path.write_text("\n".join(report), encoding="utf-8")

print("\nInventory complete.")
print("Report saved to:", report_path)
