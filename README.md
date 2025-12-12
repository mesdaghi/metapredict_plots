# metapredict_plots
A Python workflow that runs MetaPredict on all FASTA files in a directory, generates disorder score CSVs, and creates per-file histogram and violin-plot visualisations.
# MetaPredict Batch Processing Pipeline

This repository contains a Python script that automates the processing
of all FASTA files in the current working directory using
**MetaPredict**, followed by generation of disorder score visualizations
for each file.

## Features

-   Automatically detects all FASTA files (`.fa`, `.fasta`, `.faa`) in
    the working directory.
-   Runs `metapredict-predict-disorder` on each FASTA file.
-   Saves per-file disorder score CSV outputs.
-   Computes:
    -   Predicted disorder scores
    -   Mean disorder per protein
    -   Length binning by user-defined bin size
-   Generates per-file disorder visualizations:
    -   Histogram of mean predicted disorder
    -   Violin plot of disorder relative to protein length bins

## Requirements

Install the necessary Python packages:

``` bash
pip install pandas numpy matplotlib
```

Install **MetaPredict**:

``` bash
pip install metapredict
```

Ensure that `metapredict-predict-disorder` is in your PATH.

## Usage

Place all FASTA files in the same directory as the script.

Run the script:

``` bash
python run_metapredict_batch.py
```

The script will:

1.  Process each FASTA file using MetaPredict.
2.  Generate:
    -   `{filename}_metapredict_output.csv`
    -   `{filename}_disorder_plot.png`

## Output Structure

    .
    ├── example.fasta
    ├── example_metapredict_output.csv
    ├── example_disorder_plot.png
    └── run_metapredict_batch.py

## Customization

Modify the following section of the script to adjust settings:

``` python
bin_size = 100
threshold = 0.5
```

## Citation

If you use MetaPredict in your research, please cite:

Jones DT., Cozzetto D. "MetaPSICOV: Combining coevolution methods for
protein contact prediction." *Bioinformatics*, 2015.

## License

MIT License.

