import os
import glob
import subprocess
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


bin_size = 100
threshold = 0.5



fasta_files = glob.glob("*.fa") + glob.glob("*.fasta") + glob.glob("*.faa")

if not fasta_files:
    raise FileNotFoundError("No FASTA files found in the current directory.")

print(f"Found FASTA files: {fasta_files}")


for fasta in fasta_files:
    base = os.path.splitext(fasta)[0]
    output_csv = f"{base}_metapredict_output.csv"
    combined_figure = f"{base}_disorder_plot.png"

    print(f"\n=== Processing {fasta} ===")

    
    print(f"Running metapredict on {fasta} ...")
    subprocess.run(
        ["metapredict-predict-disorder", "-o", output_csv, fasta],
        check=True
    )
    print(f"Metapredict output saved to: {output_csv}")

    
    records = []
    with open(output_csv) as f:
        for line in f:
            parts = line.strip().split(',')

            uniprot = parts[0].strip()
            seq = parts[1].strip()
            scores = [float(x) for x in parts[2:]]

            records.append((uniprot, seq, scores))

    df = pd.DataFrame(records, columns=["uniprotID", "sequence", "scores"])

    # Compute mean predicted disorder per protein
    df["mean_disorder"] = df["scores"].apply(lambda x: np.mean(x))
    df["length"] = df["sequence"].apply(len)

    # Assign length bins
    df["length_bin"] = ((df["length"] - 1) // bin_size) * bin_size + 1
    df["length_bin_label"] = (
        df["length_bin"].astype(str) + "-" +
        (df["length_bin"] + bin_size - 1).astype(str)
    )

    bin_labels = []
    bin_mean_lists = []
    bin_sizes = []

    for bin_label, subdf in df.groupby("length_bin_label"):
        bin_labels.append(bin_label)
        vals = subdf["mean_disorder"].values
        bin_mean_lists.append(vals)
        bin_sizes.append(len(vals))

    
    fig, axes = plt.subplots(
        2, 1,
        figsize=(max(10, len(bin_labels) * 1.5), 10),
        gridspec_kw={'height_ratios': [1, 2]}
    )

    # Histogram
    axes[0].hist(
        df["mean_disorder"],
        bins=30,
        density=True,
        histtype="step",
        linewidth=2
    )
    axes[0].set_xlabel("Mean Predicted Disorder per Protein")
    axes[0].set_ylabel("Density")
    axes[0].set_title(f"Histogram of Mean Disorder: {base}")

    # Violin plot
    v = axes[1].violinplot(
        bin_mean_lists,
        showmeans=True,
        showmedians=True,
        showextrema=True
    )

    if 'cmeans' in v:
        v['cmeans'].set_color('red')
        v['cmeans'].set_linewidth(2)
    if 'cmedians' in v:
        v['cmedians'].set_color('black')
        v['cmedians'].set_linewidth(2)

    x_ticks = np.arange(1, len(bin_labels) + 1)
    x_labels = [f"{label}\n(n={n})" for label, n in zip(bin_labels, bin_sizes)]
    axes[1].set_xticks(x_ticks)
    axes[1].set_xticklabels(x_labels, rotation=45, ha='right')
    axes[1].set_ylabel("Mean Predicted Disorder (0–1)")
    axes[1].set_title(f"Disorder by Length Bins: {base}")

    plt.tight_layout()
    plt.savefig(combined_figure, dpi=300)
    plt.close()

    print(f"Saved figure: {combined_figure}")

print("\n=== All FASTA files processed successfully! ===")
