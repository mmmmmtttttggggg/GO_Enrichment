import re

pattern = re.compile(r'GCGC[ACGT]{2}GCGC', re.IGNORECASE)
input_fa = "promoter_sequences.fa"
output_genes = "nrf1_genes.txt"

genes = set()
geneNow = None
numbers = 0

# read fasta
with open(input_fa) as f:
    for line in f:
        line = line.strip()
        if line.startswith(">"):
            # geneNow = line.split("|")[1].split("::")[0]
            try:
                geneNow = line.split("|")[1].split("::")[0]
            except IndexError:
                geneNow = None
        else:
            if geneNow and pattern.search(line):
                # print(geneNow)
                genes.add(geneNow)
                numbers += 1

with open(output_genes, "w") as out:
    # out.write("\n".join(genes))
    for g in sorted(genes):
        out.write(g + "\n")


# print(genes)
print(f"Found {len(genes)} unique genes with NRF1 motif")
print(f"Total hits: {count}")