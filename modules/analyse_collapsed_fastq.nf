/*
 * Extract the DNA sequence and frequency from the raw reads
 */

process ANALYSE_COLLAPSED_FASTQ {

    tag "${sample_id}"

    publishDir(
        "${params.outputs}/analysed_collapsed_fastq",
        mode: 'copy'
    )

    input:
    tuple val(sample_id), path(collapsed_fasta)

    output:
    tuple val(sample_id), path("*.tsv"), emit: tsv

    script:
    """
    awk '
    BEGIN {
        OFS="\\t";
        print "sample_id","seq_id","sequence","count"
    }
    /^>/ {
        header=\$0
        gsub(">", "", header)
        split(header, a, "-")
        seq_id = "${sample_id}_" a[1]
        count = a[2]
        getline seq
        print "${sample_id}", seq_id, seq, count
    }
    ' ${collapsed_fasta} > ${sample_id}.collapsed.tsv
    """
}

process MERGE_COLLAPSED_FASTQ {

    tag "merge_collapsed"

    publishDir(
        "${params.outputs}/collapsed_analysis",
        mode: 'copy'
    )

    input:
    path collapsed_files

    output:
    path "merged.collapsed.tsv", emit: merged
    path "sequence_counts_matrix.tsv", emit: matrix

    script:
    """
    python3 << 'EOF'

import pandas as pd
import glob
import os

# Get all input files
files = glob.glob("*.collapsed.tsv")

dfs = []

for f in files:
    df = pd.read_csv(f, sep="\\t")
    
    # Extract sample name from filename
    sample_name = os.path.basename(f).replace(".collapsed.tsv", "")
    
    df["sample"] = sample_name
    
    dfs.append(df)

# -------------------------------
# 1. MERGED LONG FORMAT
# -------------------------------
merged = pd.concat(dfs, ignore_index=True)
merged.to_csv("merged.collapsed.tsv", sep="\\t", index=False)

# -------------------------------
# 2. WIDE MATRIX (sequence x sample)
# -------------------------------
matrix = (
    merged
    .pivot_table(
        index="sequence",
        columns="sample",
        values="count",
        aggfunc="sum",
        fill_value=0
    )
    .reset_index()
)

matrix.to_csv("sequence_counts_matrix.tsv", sep="\\t", index=False)

EOF
    """
}

process ANALYSE_SEQUENCE_MATRIX {

    tag "sequence_matrix_sum"

    publishDir(
        "${params.outputs}/collapsed_analysis",
        mode: 'copy'
    )

    input:
    path matrix_tsv

    output:
    path "sequence_counts_matrix_analysed.tsv"

    script:
    """
    python3 << 'EOF'
import pandas as pd

# Load matrix
df = pd.read_csv("${matrix_tsv}", sep="\\t")

# First column = sequence
counts = df.iloc[:, 1:]

# Ensure numeric
counts = counts.apply(pd.to_numeric)

# Add calculation columns
df["sum"] = counts.sum(axis=1)
df["mean"] = counts.mean(axis=1)
df["std"] = counts.std(axis=1)
df["cv"] = df["std"] / df["mean"]
df["max_sample"] = counts.idxmax(axis=1)


# Save
df.to_csv("sequence_counts_matrix_analysed.tsv", sep="\\t", index=False)
EOF
    """
}

process PLOT_UNIQUE_SEQUENCES {

    tag "plot_unique_sequences"

    publishDir(
        "${params.outputs}/collapsed_analysis",
        mode: 'copy'
    )

    input:
    path matrix_tsv
    path sample_sheet

    output:
    path "figure1_total_unique_reads_per_sample.png"

    script:
    """
    python3 << 'EOF'
import pandas as pd
import matplotlib.pyplot as plt

# Load data
matrix = pd.read_csv("${matrix_tsv}", sep="\\t")
samplesheet = pd.read_csv("${sample_sheet}")

# Compute unique sequences
counts = matrix.set_index("sequence")
unique_counts = (counts > 0).sum(axis=0).reset_index()
unique_counts.columns = ["sample", "unique_sequences"]

# Merge with metadata
df_plot = unique_counts.merge(
    samplesheet[["sample_id", "expt_id", "bin_id", "Sorted_Events"]],
    left_on="sample",
    right_on="sample_id",
    how="left"
)

import matplotlib.cm as cm

# Get unique experiments
experiments = df_plot["expt_id"].unique()

color_map = {
    "expt-01": "#EE7733",
    "expt-02": "#CC3311",
    "expt-03": "#EE3377"
}

# Clean Sorted_Events (handle N/A)
df_plot["Sorted_Events"] = pd.to_numeric(df_plot["Sorted_Events"], errors="coerce")

# Sort by bin_id 
df_plot = df_plot.sort_values("bin_id")

# Plot
plt.figure()

# Map x positions
x = range(len(df_plot))

# Colour by experiment
groups = df_plot.groupby("expt_id")

for exp in experiments:
    subset = df_plot[df_plot["expt_id"] == exp]
    
    idx = subset.index

    plt.scatter(
        idx,
        subset["unique_sequences"],
        marker="_",
        s=500,
        color=color_map[exp],
        label=exp
    )

# Sorted events (grey reference markers)
plt.scatter(
    range(len(df_plot)),
    df_plot["Sorted_Events"],
    marker="_",
    s=500,
    color="#BBBBBB",
    label="Sorted Events"
)

# Annotate unique sequence counts
for i, row in df_plot.iterrows():
    plt.text(
        i,
        row["unique_sequences"],
        int(row["unique_sequences"]),
        ha='center',
        va='bottom',
        fontsize=8
    )

# Axes
plt.xticks(x, df_plot["bin_id"], rotation=45)
plt.xlabel("Bin ID", fontweight="bold")
plt.ylabel("Count", fontweight="bold")

plt.legend(title="Experiment")

plt.tight_layout()
plt.savefig("figure1_total_unique_reads_per_sample.png")

EOF
    """
}

process PLOT_READ_DISTRIBUTION {

    tag "plot_read_distribution"

    publishDir(
        "${params.outputs}/collapsed_analysis",
        mode: 'copy'
    )

    input:
    path matrix_tsv
    path sample_sheet

    output:
    path "figure2_read_distribution.png"

    script:
    """
    python3 << 'EOF'
import pandas as pd
import matplotlib.pyplot as plt

# -----------------------------
# Load data
# -----------------------------
df = pd.read_csv("${matrix_tsv}", sep="\\t")
samplesheet = pd.read_csv("${sample_sheet}")

# -----------------------------
# Convert to long format
# -----------------------------
long = df.melt(id_vars="sequence", var_name="sample", value_name="count")

# Ensure numeric
long["count"] = pd.to_numeric(long["count"], errors="coerce").fillna(0)

# -----------------------------
# Merge metadata EARLY
# -----------------------------
long = long.merge(
    samplesheet[["sample_id", "bin_id"]],
    left_on="sample",
    right_on="sample_id",
    how="left"
)

# -----------------------------
# Remove zero counts
# -----------------------------
long = long[long["count"] > 0].copy()

# -----------------------------
# Rank sequences within sample
# -----------------------------
long["rank"] = long.groupby("sample")["count"]\
    .rank(ascending=False, method="first")

# -----------------------------
# Colour function
# -----------------------------
def get_color(bin_id):

    if pd.isna(bin_id):
        return "black"

    if bin_id in ["BF", "U"]:
        return "#BBBBBB"

    R_colors = {
        "R1": "#F7CBD9",
        "R2": "#F2A3BB",
        "R3": "#EC7C9C",
        "R4": "#E65586",
        "R5": "#DF2E70",
        "R6": "#D41F66",
        "R7": "#C7155C",
        "R8": "#EE3377",
    }

    G_colors = {
        "G1": "#C0E9E5",
        "G2": "#9EDDD7",
        "G3": "#7BD1C9",
        "G4": "#59C5BB",
        "G5": "#3BB8AD",
        "G6": "#1EAB9F",
        "G7": "#009E91",
        "G8": "#009988",
    }

    if bin_id in R_colors:
        return R_colors[bin_id]
    if bin_id in G_colors:
        return G_colors[bin_id]

    return "black"

# -----------------------------
# Plot
# -----------------------------
plt.figure(figsize=(6, 4))

seen = set()

for sample, subset in long.groupby("sample"):

    subset = subset.sort_values("rank")

    # Optional Downsampling: If subset has > 50,000 points, take every 10th or 50th point. - added 12.05.2026 due to memory limit issues
    # It looks identical on a log scale but drops memory usage by 90%+.
    if len(subset) > 50000:
        subset = subset.iloc[::10] 

    bin_id = subset["bin_id"].dropna().iloc[0] if not subset["bin_id"].dropna().empty else "unknown"
    color = get_color(bin_id)

    label = bin_id if bin_id not in seen else None
    seen.add(bin_id)

    # USE plt.plot instead of plt.scatter (drastically lower memory footprint)
    plt.plot(
        subset["rank"],
        subset["count"],
        marker='o',
        markersize=2,
        linestyle='none',
        color=color,
        alpha=0.8,
        label=label
    )

    #plt.scatter(
    #    subset["rank"],
    #    subset["count"],
    #    s=10,
    #    color=color,
    #    alpha=0.8,
    #    label=label
    #)

# -----------------------------
# Styling
# -----------------------------
plt.xlabel("Sequence rank (highest → lowest)", fontweight="bold")
plt.ylabel("Read count", fontweight="bold")

plt.yscale("log")

plt.legend(title="Bin ID", bbox_to_anchor=(1.05, 1), loc="upper left")

plt.tight_layout()

plt.savefig("figure2_read_distribution.png", dpi=300)

EOF
    """
}