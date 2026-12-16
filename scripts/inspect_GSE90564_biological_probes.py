
import pandas as pd

file_path = "results/GSE90564_probe_annotation.csv"
df = pd.read_csv(file_path)

# Separate biological/non-control features
biological = df[df["ControlType"] == 0].copy()

print("\nBIOLOGICAL FEATURE SUMMARY")
print("=" * 55)

print("Total non-control features:", len(biological))
print("Unique ProbeNames:", biological["ProbeName"].nunique())
print("Unique SystematicNames:", biological["SystematicName"].nunique())

# Check repeated ProbeNames among non-control features
duplicates = biological[
    biological["ProbeName"].duplicated(keep=False)
]

print("\nDUPLICATE PROBENAMES AMONG NON-CONTROL FEATURES")
print("=" * 55)

print("Features involved in duplicates:", len(duplicates))
print("Distinct duplicated ProbeNames:",
      duplicates["ProbeName"].nunique())

print("\nExamples:")
print(
    duplicates[
        ["FeatureNum", "ProbeName", "SystematicName"]
    ].head(25).to_string(index=False)
)

# Check repeated systematic names
systematic_duplicates = biological[
    biological["SystematicName"].duplicated(keep=False)
]

print("\nREPEATED SYSTEMATIC NAMES")
print("=" * 55)

print("Features involved:", len(systematic_duplicates))
print("Distinct repeated SystematicNames:",
      systematic_duplicates["SystematicName"].nunique())

print("\nInspection completed.")
