
import gzip
import requests
import pandas as pd
from pathlib import Path

url = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/"
    "GSE164nnn/GSE164458/soft/"
    "GSE164458_family.soft.gz"
)

out_dir = Path("results")
out_dir.mkdir(exist_ok=True)

print("Downloading GEO sample metadata...")

response = requests.get(url, timeout=120)
response.raise_for_status()

text = gzip.decompress(response.content).decode(
    "utf-8", errors="replace"
)

records = []
current = None

for line in text.splitlines():
    if line.startswith("^SAMPLE"):
        if current:
            records.append(current)
        current = {
            "geo_sample": line.split("=", 1)[1].strip()
        }

    elif current and line.startswith("!Sample_title"):
        current["title"] = line.split("=", 1)[1].strip()

    elif current and line.startswith("!Sample_characteristics_ch1"):
        value = line.split("=", 1)[1].strip()
        if ":" in value:
            key, val = value.split(":", 1)
            current[key.strip()] = val.strip()

if current:
    records.append(current)

df = pd.DataFrame(records)
output = out_dir / "GSE164458_clinical_metadata.csv"
df.to_csv(output, index=False)

print("Samples extracted:", len(df))
print("Metadata columns:", df.columns.tolist())

for column in [
    "pathologic_complete_response",
    "residual_cancer_burden_class",
    "planned_arm_code",
]:
    if column in df.columns:
        print(f"\n{column} counts:")
        print(df[column].value_counts(dropna=False))

print(f"\nSaved to: {output}")

