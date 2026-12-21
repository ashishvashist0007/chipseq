
#!/usr/bin/env python3

import re
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# --------------------------------------------------
# 1. INPUT FILES
# --------------------------------------------------

BASE = Path(".")

SITES = BASE / "factorXsites-gained.hg38.bed"
UP_FILE = BASE / "differential.upset.hg38.txt"
DOWN_FILE = BASE / "differential.dwnset.hg38.txt"
CONSTANT_FILE = BASE / "constantset.hg38.txt"
GTF = BASE / "gencode.v49.annotation.gtf"

OUT = BASE / "results"
OUT.mkdir(exist_ok=True)

# Analysis parameters
MAX_DISTANCE = 10000
STEP = 100
N_PERMUTATIONS = 100
RANDOM_SEED = 42

# --------------------------------------------------
# 2. READ ENSEMBL GENE LISTS
# --------------------------------------------------

def read_gene_list(filename):
    genes = set()

    with open(filename) as f:
        for line in f:
            line = line.strip()

            if not line or line.startswith("#"):
                continue

            # Extract Ensembl gene ID
            match = re.search(r"ENSG\d+", line)

            if match:
                genes.add(match.group(0))

    return genes


up_genes = read_gene_list(UP_FILE)
down_genes = read_gene_list(DOWN_FILE)
constant_genes = read_gene_list(CONSTANT_FILE)

print("Upregulated genes:", len(up_genes))
print("Downregulated genes:", len(down_genes))
print("Constant genes:", len(constant_genes))

# --------------------------------------------------
# 3. EXTRACT GENE TSS POSITIONS FROM GTF
# --------------------------------------------------

gene_records = {}

with open(GTF) as f:
    for line in f:

        if line.startswith("#"):
            continue

        fields = line.rstrip().split("\t")

        if len(fields) != 9 or fields[2] != "gene":
            continue

        chrom = fields[0]
        start = int(fields[3])
        end = int(fields[4])
        strand = fields[6]
        attributes = fields[8]

        match = re.search(r'gene_id "([^"]+)"', attributes)

        if not match:
            continue

        gene_id = match.group(1).split(".")[0]

        # Convert GTF coordinates to BED coordinates.
        # BED is 0-based, half-open.
        if strand == "+":
            tss = start - 1
        else:
            tss = end - 1

        gene_records[gene_id] = [
            chrom, tss, tss + 1, gene_id, 0, strand
        ]

print("Genes in GTF:", len(gene_records))

# --------------------------------------------------
# 4. CREATE TSS BED FILE
# --------------------------------------------------

tss_bed = OUT / "all_gene_TSS.hg38.bed"

with open(tss_bed, "w") as f:
    for gene_id, record in gene_records.items():
        f.write("\t".join(map(str, record)) + "\n")

# --------------------------------------------------
# 5. SORT GAINED BINDING SITES
# --------------------------------------------------

sites_sorted = OUT / "gained_sites.sorted.bed"
tss_sorted = OUT / "all_gene_TSS.sorted.bed"

subprocess.run(
    f"bedtools sort -i {SITES} > {sites_sorted}",
    shell=True, check=True
)

subprocess.run(
    f"bedtools sort -i {tss_bed} > {tss_sorted}",
    shell=True, check=True
)

# --------------------------------------------------
# 6. FIND NEAREST GAINED SITE TO EACH GENE TSS
# --------------------------------------------------

closest_file = OUT / "nearest_site_per_gene.tsv"

subprocess.run(
    f"bedtools closest -a {tss_sorted} "
    f"-b {sites_sorted} -d -t first > {closest_file}",
    shell=True, check=True
)

# Output columns:
# A: 6 columns (gene TSS)
# B: 3 columns (gained site)
# Last column: distance

closest = pd.read_csv(
    closest_file, sep="\t", header=None
)

distances = {}

for _, row in closest.iterrows():

    gene_id = str(row.iloc[3])
    distance = int(row.iloc[-1])

    # -1 indicates no site on the same chromosome
    if distance >= 0:
        distances[gene_id] = distance

print("Genes with a nearby gained site:", len(distances))

# Save gene-level distances
distance_table = pd.DataFrame({
    "gene_id": list(distances.keys()),
    "distance_to_nearest_site_bp": list(distances.values())
})

distance_table.to_csv(
    OUT / "gene_TSS_distances.tsv",
    sep="\t", index=False
)

# --------------------------------------------------
# 7. PREPARE GENE GROUPS
# --------------------------------------------------

groups = {
    "Upregulated": up_genes,
    "Downregulated": down_genes,
    "Unchanged": constant_genes
}

# Retain genes present in the GTF
groups = {
    name: genes.intersection(gene_records)
    for name, genes in groups.items()
}

# Genes without a same-chromosome gained site are
# assigned infinite distance.
all_gene_ids = set(gene_records)

def get_group_distances(genes):
    return np.array([
        distances.get(gene, np.inf)
        for gene in genes
    ])

for name, genes in groups.items():
    print(name, "annotated genes:", len(genes))

# --------------------------------------------------
# 8. CUMULATIVE TSS-PROXIMITY CURVES
# --------------------------------------------------

distance_range = np.arange(
    0, MAX_DISTANCE + STEP, STEP
)

plt.figure(figsize=(8, 6))

for name, genes in groups.items():

    gene_distances = get_group_distances(genes)

    if len(gene_distances) == 0:
        continue

    percentages = [
        100 * np.mean(gene_distances <= d)
        for d in distance_range
    ]

    plt.plot(
        distance_range / 1000,
        percentages,
        linewidth=2,
        label=name
    )

# --------------------------------------------------
# 9. RANDOM GENE-SET PERMUTATIONS
# --------------------------------------------------

# Approximate background: genes in the GTF that
# are not present in any of the three supplied lists.
# This is not a substitute for an experimentally
# defined set of randomly expressed genes.

used_genes = set().union(*groups.values())
background = list(all_gene_ids - used_genes)

rng = np.random.default_rng(RANDOM_SEED)

random_curves = []

for i in range(N_PERMUTATIONS):

    n = len(groups["Upregulated"])

    if len(background) < n or n == 0:
        break

    random_genes = rng.choice(
        background, size=n, replace=False
    )

    random_distances = get_group_distances(random_genes)

    curve = [
        100 * np.mean(random_distances <= d)
        for d in distance_range
    ]

    random_curves.append(curve)

if random_curves:

    random_curves = np.array(random_curves)

    mean_curve = np.mean(random_curves, axis=0)
    sd_curve = np.std(random_curves, axis=0)

    plt.plot(
        distance_range / 1000,
        mean_curve,
        linestyle="--",
        linewidth=2,
        label="Random gene sets"
    )

    plt.fill_between(
        distance_range / 1000,
        mean_curve - sd_curve,
        mean_curve + sd_curve,
        alpha=0.2
    )

    pd.DataFrame({
        "distance_kb": distance_range / 1000,
        "random_mean_percent": mean_curve,
        "random_sd_percent": sd_curve
    }).to_csv(
        OUT / "random_permutation_summary.tsv",
        sep="\t", index=False
    )

# --------------------------------------------------
# 10. FINAL PLOT
# --------------------------------------------------

plt.xlabel("Distance from TSS (kb)", fontsize=12)
plt.ylabel(
    "Genes with ≥1 gained binding site (%)",
    fontsize=12
)

plt.title(
    "Gained Factor X binding sites near gene TSSs"
)

plt.xlim(0, MAX_DISTANCE / 1000)
plt.ylim(bottom=0)

plt.legend(frameon=False)
plt.tight_layout()

plt.savefig(
    OUT / "Task4_cumulative_TSS_proximity.png",
    dpi=300
)

plt.savefig(
    OUT / "Task4_cumulative_TSS_proximity.pdf"
)

plt.close()

print("\nTask 4 analysis completed.")
print("Results saved in:", OUT)
