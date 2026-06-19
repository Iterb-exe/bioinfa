# bio_tester

This repository contains utilities for testing genetic programs.

## dna_tester.py

`dna_tester.py` runs another Python script against XML files and measures its
performance and accuracy. For every XML input it executes the provided program
multiple times, prints individual results and, at the end, prints average error
percentage and runtime for each file.

Use `--show` to display a three line visualisation of differences between the
expected DNA string and the program output.

Usage:

```bash
python dna_tester.py genetic.py --dir data/ap --runs 3
```

The tester looks for XML files in the specified directory. For each file it:

1. Parses the `dna` attribute from the root `<dna>` element.
2. Executes the target program multiple times and measures runtime.
3. Compares the program's first line of output to the expected DNA sequence
   using the Levenshtein distance.

The script reports the average runtime and average Levenshtein distance for each
input file.

## bio_downloader.py

`bio_downloader.py` downloads XML test instances from:

`https://www.cs.put.poznan.pl/pwawrzyniak/bio/bio.php`

Supported arguments:

- `--folder`: target directory
- `-r`: number of repetitions per generated test
- `-n`: sequence length
- `-k`: probe length
- `-m`: mode shortcut
   - `a`: Alternating Chip
   - `b`: Binary Chip
   - `p`: Position SBH
   - `r`: Repetition SBH
- `-t`: error type
   - `p`: positive error (`sqpep`)
   - `n`: negative error (`sqnep`)
- `-e`: error value (percent)
- `-a`: changed attribute in iteration (`n`, `k`, or `e`)
- `-s`: change step
- `-i`: number of iteration steps
- `--showDNA`: optional, adds `showDNA=1`

Generated files are named:

`bio_<mode><error_type>_n<n_value>_k<k_value>_e<e_value>_i<repetition>.xml`

Example:

```bash
python bio_downloader.py --folder data/rp -r 2 -n 100 -k 8 -m r -t p -e 10 -a e -s 2 -i 3
```

This creates 6 files:

- `bio_rp_n100_k8_e10_i1.xml`
- `bio_rp_n100_k8_e10_i2.xml`
- `bio_rp_n100_k8_e12_i1.xml`
- `bio_rp_n100_k8_e12_i2.xml`
- `bio_rp_n100_k8_e14_i1.xml`
- `bio_rp_n100_k8_e14_i2.xml`
