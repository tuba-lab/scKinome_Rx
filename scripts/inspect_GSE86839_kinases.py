
import pandas as pd

file = "data/GPL16686_Gemma_annotation.tsv.txt"

df = pd.read_csv(file, sep="\t", comment="#", dtype=str)

targets = ["CDK4", "CDK6", "DUSP1", "DUSP4", "FOS", "JUN"]

df["GeneSymbols"] = df["GeneSymbols"].fillna("")

for gene in targets:
    matches = df[
        df["GeneSymbols"].str.split(",").apply(
            lambda symbols: gene in [s.strip() for s in symbols]
        )
    ]

    print(f"\n{gene}: {len(matches)} probe(s)")

    if not matches.empty:
        print(matches[["ElementName", "GeneSymbols", "GeneNames"]].to_string(index=False))
