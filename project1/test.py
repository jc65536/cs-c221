import csv

train_path = "project_1/train.tsv"
test_path = "project_1/test.tsv"

# List to hold the data (each inner list/dictionary will be a row)
data = []

all_proteins: set[str] = set()

with open("project_1/sequences.fasta") as f:
    for row in f:
        if row.startswith("> "):
            all_proteins.add(row.removeprefix("> ").rstrip())

train_proteins: set[str] = set()
test_proteins: set[str] = set()

# Open the file and use the csv.reader
with open(train_path) as tsvfile:
    # Use csv.reader for basic row-by-row reading
    # The key is to set the 'delimiter' argument to '\t' (tab)
    tsv_reader = csv.reader(tsvfile, delimiter="\t")
    
    # Optionally read the header row
    header = next(tsv_reader)
    print(f"Header: {header}")
    
    # Read the rest of the rows
    for row in tsv_reader:
        train_proteins.add(row[0].split("_")[0])

# Open the file and use the csv.reader
with open(test_path) as tsvfile:
    # Use csv.reader for basic row-by-row reading
    # The key is to set the 'delimiter' argument to '\t' (tab)
    tsv_reader = csv.reader(tsvfile, delimiter="\t")
    
    # Optionally read the header row
    header = next(tsv_reader)
    print(f"Header: {header}")
    
    # Read the rest of the rows
    for row in tsv_reader:
        test_proteins.add(row[0].split("_")[0])

# print(test_proteins - train_proteins)
print((train_proteins | test_proteins) - all_proteins)
