# Input data

The sequencing data belong to the University of Southampton and are not
included in this repository. To run the analysis, place these files in the
project folder:

| File | Description |
|---|---|
| `metadata.csv` | One row per sample (columns below) |
| FASTQ files | Paired-end reads; paths given in `metadata.csv` |
| `classifiers/SILVA_SSU_r138_2_2024.RData` | DECIPHER IdTaxa training set for SILVA SSU r138.2, from the DECIPHER website (Downloads > Training Sets) |

## `metadata.csv` columns

| Column | Description |
|---|---|
| `sample` | Sample ID |
| `fwd_path`, `rev_path` | Paths to the forward and reverse FASTQ files |
| `Site` | `Woodmills`, `Cobden-Bridge`, `Northam-Bridge`, `Nature-Reserve`, `Itchen-Bridge` or `Empress-Dock` |
| `date` | Sampling date |
| `date_short` | `Jul-24`, `Nov-24`, `Jan-25`, `Aug-25`, `Nov-25` or `Feb-26` |
| `season` | `summer`, `autumn` or `winter` |
| `salinity` | Salinity (PSU) |
| `temperature_degC` | Water temperature (°C) |
| `nitrite_uM` | Nitrite (µM) |
| `nitrite_plus_nitrate_uM` | Nitrite + nitrate (µM) |
| `phosphate_uM` | Phosphate (µM) |
| `silicate_uM` | Silicate (µM) |
