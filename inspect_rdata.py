import pyreadr

file_path = r"C:\Users\SAMSUNG\Downloads\GSE131984_SUM159_10X_JQ1-Pal-Tax.Rdata.gz"

result = pyreadr.read_r(file_path)

print("Objects found:", result.keys())

for name, obj in result.items():
    print("\nObject:", name)
    print("Shape:", obj.shape)
    print(obj.head())