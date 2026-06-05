process COVERAGE {

    publishDir "${params.outdir}/coverage", mode: 'copy'

    input:
    tuple val(acc), path(bam)

    output:
    path "coverage_main_contig.pdf"
    path "coverage_histogram.pdf"
    path "coverage_stats.txt"

    script:
    """
    set -euo pipefail

    # Generate depth
    samtools depth ${bam} > depth.txt

    python - << 'EOF'
import matplotlib.pyplot as plt
from collections import defaultdict

depth = defaultdict(list)

# -----------------------------
# READ DEPTH FILE
# -----------------------------
with open("depth.txt") as f:
    for line in f:
        ref, pos, cov = line.split()
        depth[ref].append(int(cov))

# -----------------------------
# SELECT MAIN CONTIG
# -----------------------------
main_contig = max(depth, key=lambda x: len(depth[x]))

cov = depth[main_contig]
pos = list(range(1, len(cov) + 1))

# -----------------------------
# PLOT 1: COVERAGE CURVE
# -----------------------------
plt.figure()
plt.plot(pos, cov)
plt.xlabel("Position")
plt.ylabel("Coverage")
plt.title(f"Coverage: {main_contig}")
plt.tight_layout()
plt.savefig("coverage_main_contig.pdf")

# -----------------------------
# PLOT 2: HISTOGRAM
# -----------------------------
all_cov = [c for values in depth.values() for c in values]

plt.figure()
plt.hist(all_cov, bins=50)
plt.xlabel("Coverage")
plt.ylabel("Frequency")
plt.title("Coverage Distribution")
plt.tight_layout()
plt.savefig("coverage_histogram.pdf")

# -----------------------------
# STATS
# -----------------------------
mean_cov = sum(all_cov) / len(all_cov)
max_cov = max(all_cov)
min_cov = min(all_cov)

with open("coverage_stats.txt", "w") as out:
    out.write(f"Main contig: {main_contig}\\n")
    out.write(f"Mean coverage: {mean_cov:.2f}\\n")
    out.write(f"Min coverage: {min_cov}\\n")
    out.write(f"Max coverage: {max_cov}\\n")

EOF
    """
    stub:
    """
    touch coverage_main_contig.pdf coverage_histogram.pdf coverage_stats.txt
    """
}
