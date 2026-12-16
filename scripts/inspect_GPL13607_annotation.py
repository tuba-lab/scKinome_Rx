
file_path = "data/GPL13607_platform_full.txt"

with open(file_path, "r", encoding="utf-8", errors="replace") as f:
    lines = f.readlines()

print("\nGPL13607 PLATFORM FILE")
print("=" * 60)

print("Total lines:", len(lines))

print("\nFIRST 30 NON-EMPTY LINES")
print("=" * 60)

count = 0

for line in lines:
    if line.strip():
        print(line.rstrip())
        count += 1

    if count == 30:
        break
