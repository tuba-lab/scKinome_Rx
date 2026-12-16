import os
import urllib.request
import truststore

truststore.inject_into_ssl()

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")

os.makedirs(DATA_DIR, exist_ok=True)

URL = (
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
    "?acc=GPL13607&targ=self&view=full&form=text"
)

OUTPUT_FILE = os.path.join(DATA_DIR, "GPL13607_platform_full.txt")

print("=" * 60)
print("GPL13607 GEO PLATFORM DOWNLOAD")
print("=" * 60)

try:
    request = urllib.request.Request(
        URL,
        headers={"User-Agent": "scKinome_Rx research project"}
    )

    print("\nConnecting to NCBI GEO...")

    with urllib.request.urlopen(request, timeout=120) as response:
        content = response.read()

    with open(OUTPUT_FILE, "wb") as f:
        f.write(content)

    print("\nDownload completed!")

    print(f"File size: {len(content):,} bytes")
    print(f"Saved to: {OUTPUT_FILE}")

    print("\n" + "=" * 60)
    print("DOWNLOAD SUCCESSFUL")
    print("=" * 60)

except Exception as error:
    print("\nDOWNLOAD FAILED")
    print(f"Error: {error}")
