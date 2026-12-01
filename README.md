# MetaboFIMS

A cross-platform R Shiny application for automated and untargeted processing of **Flow Injection Mass Spectrometry (FIMS/FIA)** data.

## ⬇️ [Download the latest version here](https://github.com/MainzMetabolomicsLab/MetaboFIMS/tree/main/Demo%20Data)

You only need **one file** to get started: [`MetaboFIMS SHINY.R`](https://github.com/MainzMetabolomicsLab/MetaboFIMS/blob/main/Demo%20Data/MetaboFIMS%20SHINY.R). Open it on GitHub and click **Download raw file** (download icon, top right). The built-in setup wizard downloads everything else.

---

## Table of Contents

- [Quick Start](#quick-start)
- [Features](#features)
- [Requirements](#requirements)
- [Installation](#installation)
- [Setup Wizard](#setup-wizard)
- [Updates](#updates)
- [Usage](#usage)
- [Processing Workflow](#processing-workflow)
- [Output & File Explorer](#output--file-explorer)
- [Configuration](#configuration)
- [Pipeline Script Interface](#pipeline-script-interface)
- [Troubleshooting](#troubleshooting)
- [Working Folder Structure](#working-folder-structure)
- [License](#license)

---

## Quick Start

1. Create a new, empty folder. This will be your **working folder**.
2. Download [`MetaboFIMS SHINY.R`](https://github.com/MainzMetabolomicsLab/MetaboFIMS/blob/main/Demo%20Data/MetaboFIMS%20SHINY.R) into this folder.
3. Open the file in RStudio and click **Run App**. Missing packages are installed automatically.
4. In the **Setup** dialog, select **Download the Demo Data from GitHub** and click **Continue** (about 1.1 GB).
5. Click **Run pipeline**, then **Start**.

---

## Features

- **Setup wizard** that detects existing files, downloads the demo data from GitHub and fills in all paths
- **Update check** for the app, the pipeline script and the HMDB annotation CSV
- **Positive / Negative ion mode** switching with automatic directory update
- **Polarity auto-detection** from raw file names (`pos`, `neg`, etc.)
- **HMDB filtering** by biospecimen and origin
- **Background process execution**: the pipeline runs in a separate R process, keeping the UI responsive
- **Live console log** with timestamps, scrollable output and downloadable log file
- **One output folder per run**, including a `run_parameters.yml` file for reproducibility
- **File explorer** with CSV preview inside the app
- **Save / load YAML config files** for reproducible runs
- **Input validation** with a confirmation dialog and estimated runtime before each run
- **Stop button** to terminate a running pipeline at any time

---

## Requirements

### System

| Item | Minimum |
|---|---|
| R | ≥ 4.3 |
| IDE | RStudio (recommended; required for the automatic restart after app updates) |
| OS | Windows 10+, macOS 12+, Linux (Ubuntu 20.04+) |
| RAM | 8 GB (16 GB+ recommended for large datasets) |
| Disk space | About 1.1 GB for the demo data, plus space for your results |
| Internet | Needed for package installation, demo data download and update checks |
| Input files | `.mzML` or `.mzXML` **profile mode** MS1 FI-MS data |

If packages have to be compiled, you may also need [Rtools](https://cran.r-project.org/bin/windows/Rtools/) (Windows), the Xcode Command Line Tools (macOS) or additional system libraries (Linux).

### R packages

The app installs missing packages automatically on first launch.

**Bioconductor:**
`MSnbase`, `Rdisop`, `BiocParallel`, `Spectra`, `S4Vectors`, `mzR`

**CRAN:**
`BiocManager`, `shiny`, `shinyFiles`, `DT`, `callr`, `yaml`, `ps`, `digest`, `rlang`, `jsonlite`, `data.table`, `dplyr`, `tidyverse`, `ggplot2`, `stringr`, `signal`, `R.utils`, `webchem`, `stringdist`

---

## Installation

### Option A: Single file (recommended)

1. Download [`MetaboFIMS SHINY.R`](https://github.com/MainzMetabolomicsLab/MetaboFIMS/blob/main/Demo%20Data/MetaboFIMS%20SHINY.R) into a new folder. Keep the file name unchanged, as the update check relies on it.
2. Open the file in RStudio and click **Run App**, or run the following from within that folder:
   ```r
   install.packages("shiny")   # only needed if Shiny is not installed yet
   shiny::runApp("MetaboFIMS SHINY.R")
   ```
3. Alternatively, launch from the terminal (Shiny must already be installed):
   ```bash
   cd path/to/your/working-folder
   Rscript -e "shiny::runApp('MetaboFIMS SHINY.R', launch.browser = TRUE)"
   ```

On first launch, installing the packages may take several minutes.

### Option B: Clone or download the whole repository

```bash
git clone https://github.com/MainzMetabolomicsLab/MetaboFIMS.git
cd "MetaboFIMS/Demo Data"
```

Alternatively, click **Code → Download ZIP** on the [repository page](https://github.com/MainzMetabolomicsLab/MetaboFIMS) and extract the archive. Then start `MetaboFIMS SHINY.R` from the `Demo Data` folder. In the setup dialog, choose **Download only what is missing from the Demo Data** to keep the existing files and fill in the paths automatically.

---

## Setup Wizard

The folder the app is started from is the **working folder**. The setup dialog opens whenever one of the four required paths is missing or invalid, for example on first start or if `paths.yml` was created on a different operating system. You can reopen it at any time with **Run setup wizard**.

The dialog shows which files already exist in the working folder and offers the following options:

| Option | What it does |
|---|---|
| **Set the paths manually** (preselected) | Choose all paths with the built-in file browser |
| **Download only what is missing** | Downloads missing demo files and keeps existing files unchanged (only offered if something already exists) |
| **Download the Demo Data** / **Download all Demo Data again** | Downloads all demo files and **replaces existing files with the same name**, including your own changes to them |

The download includes the pipeline script (`MetaboFIMS.R`), the HMDB annotation CSV (`HMDB.CSV`) and positive and negative mode example files (NIST samples and processing blanks).

The paths are stored in `paths.yml` in the working folder. In manual mode they are saved automatically as soon as all four are valid. Use **Save paths as default** to store later changes.

---

## Updates

**Check for updates** compares your local files with the versions in the [`Demo Data`](https://github.com/MainzMetabolomicsLab/MetaboFIMS/tree/main/Demo%20Data) folder on GitHub, using file hashes and version numbers:

- Pipeline script (`MetaboFIMS.R`)
- Shiny app (`MetaboFIMS SHINY.R`)
- HMDB annotation CSV

The check also runs automatically at app start once all paths are set. You can switch this off with **Check for updates automatically at app start**.

Nothing is updated without your confirmation. Select the files to be replaced and click **Update selected**, or click **Keep my versions**.

> **Important:** Updating overwrites your local changes. This also applies if the **R Script** field points to your own modified or renamed pipeline script: updating the pipeline replaces that file with the GitHub version of `MetaboFIMS.R`. Back up customised scripts or keep your versions.

An app update takes effect after a restart. In RStudio, **Restart now** does this for you.

### Optional: GitHub token

GitHub limits anonymous API requests to 60 per hour and IP address. If you reach this limit, add a personal access token to your `~/.Renviron` file and restart R:

```
GITHUB_PAT=your_token_here
```

---

## Usage

### 1. Select the ionization mode

Use the **Positive / Negative** radio buttons at the top of the sidebar. When you switch modes, the app changes to the matching folders if they exist (for example `processing` ↔ `processing_neg`). It also tries to detect the polarity from your raw file names when the raw files directory is set.

### 2. Check the file paths

| Field | Description |
|---|---|
| **R Script** | Processing pipeline script (`MetaboFIMS.R`) |
| **Processing data directory** | Parent folder for the results of each run (`data_dir`) |
| **Raw files directory** | Folder containing your `.mzML` / `.mzXML` files |
| **HMDB annotation CSV** | HMDB metabolite database used for annotation |
| **Output folder name** | Optional; if left empty, a `YYYY-MM-DD_HH-MM-SS` folder is created |

Use the **Browse** buttons to navigate your file system.

### 3. Select the HMDB subset

Tick the **HMDB biospecimen** and **HMDB origin** values to be used for annotation. The options are read from the selected CSV, and all are ticked by default. At least one value per group is required.

### 4. Set the processing parameters

| Parameter | Default | Description |
|---|---|---|
| `rt_min` / `rt_max` | 5 / 25 | Retention time window (seconds) for 1D spectra accumulation |
| `mz_min_limit` / `mz_max_limit` | 70 / 1000 | Mass range (m/z) limits |
| Export 1D spectra as `.mzML` | off | Export accumulated, smoothed and centroided spectra |
| Apply smoothing | on | Savitzky–Golay smoothing before centroiding |
| Smoothing window (n) | 7 | Window size (odd integer) |
| Smoothing polynomial (p) | 2 | Polynomial degree |
| Intensity threshold | 5000 | Minimum apex intensity for peak detection |
| PPM tolerance | 20 | Mass tolerance for grouping peaks across samples and integrating features |
| PPM tolerance (annotation) | 10 | Mass tolerance for m/z annotation against HMDB |

### 5. Run the pipeline

Click **Run pipeline**. A confirmation dialog shows the number of raw files, an estimated runtime and the output folder. Click **Start** to launch the background process and follow it in the **Live Console / Log** panel.

### 6. Stop the pipeline

Click **Stop pipeline** to terminate the background process. The app is then ready for the next run.

---

## Processing Workflow

The bundled pipeline script performs the following steps:

1. **Spectra accumulation:** MS1 scans within the RT window are summed on a common m/z grid (0.0005 Da spacing).
2. **Smoothing** (optional): Savitzky–Golay filter.
3. **Centroiding:** Peak apexes are detected and refined per sample, then grouped across samples.
4. **Feature matrix:** Each feature is integrated in every sample.
5. **Isotope and adduct assignment:** ¹³C isotope grouping and neutral mass calculation (positive: [M+H]⁺, [M+Na]⁺, [M+K]⁺; negative: [M−H]⁻, [M+Cl]⁻, [M+HCOO]⁻).
6. **Formula prediction:** Rdisop (CHNOPS, neutral masses up to 1000 Da) with filters inspired by the Seven Golden Rules.
7. **Annotation:** Features are matched against the selected HMDB subset by molecular formula and by m/z.

---

## Output & File Explorer

Each run writes its results to `<processing data directory>/<output folder name or date_time>/`. Choosing an existing folder name may overwrite files in it.

| File | Content |
|---|---|
| `run_parameters.yml` | Run status, settings, samples, versions, file checksums and R session info |
| `feature_matrix_df_isotope.csv` | Feature matrix with neutral masses and isotope groups |
| `molecular_data.csv` | All formula candidates with scores and filter results |
| `feature_matrix_with_molecular_info.csv` | Feature matrix with the selected molecular formulas |
| `feature_matrix_with_formula_annotations.csv` | Feature matrix with formula-based HMDB annotations |
| `feature_matrix_with_formula_and_mz_annotations.csv` | All features with formula- and m/z-based annotations |
| `feature_matrix_with_formula_and_mz_annotations_filtered.csv` | Annotated features only |
| `feature_matrix_metabo.csv` | MetaboAnalyst-style table (samples in rows) |
| `feature_matrix_transposed_with_metadata.csv` | Features in rows, with class, injection index and batch rows |

Sample classes are assigned from the file names: `processing` (processing blank), `Blank`, `QC`, `NIST` and `Conditioning`. All other files are labelled `Sample`.

If spectra export is enabled, the `.mzML` files are written to `accumulated_mzML/`, `accumulated_smoothed_mzML/` and `centroided_mzML/` inside the processing data directory.

> **Note:** The accumulated spectra are cached as `resampled_data.rds` in the raw files directory and reused in later runs. **Delete this file** after changing `rt_min`, `rt_max`, the mass range or the raw files.

### Data Directory Explorer

- Set the directory manually or use the **Browse** button. After a run, the explorer switches to the output folder.
- Click **Refresh file list** to update the view.
- Click **Open output folder** to open it in your system file manager.
- Click a `.csv` file in the table to preview it in the app.

Log files are written to the `logs/` subfolder of the working folder, named by date (e.g. `logs/2026-01-31_fia_run_log.txt`). Use **Download log** to save the log of the current session.

---

## Configuration

### Saving a config

1. Enter a name in the **Config name** field (optional).
2. Click **Save config**.

A `.yml` file is written to the working folder. The path to the R script is not part of the config.

### Loading a config

Use **Load config (.yml)** and select a previously saved file. The settings are filled in automatically.

Config files are plain YAML and can be edited by hand:

```yaml
Ionization_method: Positive
data_dir: /path/to/working-folder/processing
data_dir_raw_files: /path/to/working-folder/processing/raw_mzML
file_path: /path/to/working-folder/HMDB.CSV
output_folder_name: ''
hmdb_biospecimen:        # use values that occur in your HMDB CSV
- Blood
hmdb_origin:
- Endogenous
- Food
EXPORT_SPECTRA: false
apply_smoothing: true
smoothing_n: 7
smoothing_p: 2
intensity_threshold: 5000
ppm_tolerance: 20
ppm_tolerance_annotation: 10
rt_min: 5
rt_max: 25
mz_min_limit: 70
mz_max_limit: 1000
```

---

## Pipeline Script Interface

The app sources the pipeline script in a **clean environment** and injects the settings as variables, which the script can use directly by name:

```r
# Settings
Ionization_method        # "Positive" or "Negative"
rt_min; rt_max           # numeric
mz_min_limit; mz_max_limit
apply_smoothing          # logical
smoothing_n; smoothing_p # numeric
intensity_threshold      # numeric
ppm_tolerance            # numeric
ppm_tolerance_annotation # numeric
EXPORT_SPECTRA           # logical
hmdb_biospecimen         # character vector
hmdb_origin              # character vector

# Paths
data_dir                 # processing data directory
data_dir_raw_files       # raw files directory
file_path                # HMDB CSV
output_folder_name       # name entered in the app (may be empty)
output_dir               # output folder of this run
output_subdirs           # named list of subfolders (currently empty)
mzml_export_dir          # target folder for exported mzML spectra

# Provenance
pipeline_script_path
pipeline_version; app_version; hmdb_version
```

### Custom HMDB CSV

A custom annotation file needs these columns:

`HMDB_ID`, `NAME`, `Biospecimen`, `Origin`, `SMILES`, `CHEMICAL_FORMULA`, `M.H`, `M.Na`, `M.K`, `M..H`, `M.HCOO`, `M.Cl`

Multiple values in `Biospecimen` or `Origin` can be separated by `;`, `,`, `|` or `/`.

---

## Troubleshooting

**App won't start / package errors**
Check the R console for the package that failed to install. Make sure your R and Bioconductor versions match and that the required build tools are installed (see [Requirements](#requirements)).

**The setup dialog appears at every start**
At least one of the four paths is missing or invalid. Check the status message above the path fields, then click **Save paths as default**.

**Demo data download or update check fails**
Check your internet connection. If the GitHub API limit is reached, wait until the time shown in the message or add a [GitHub token](#optional-github-token).

**Changed settings have no effect on the results**
Delete `resampled_data.rds` in the raw files directory and run the pipeline again.

**The app reports "completed" but results are missing**
This message appears whenever the background process ends, even after an error. Search the log for `Error` and check that `run_status` in `run_parameters.yml` is `completed`.

**No mzML files detected**
The raw files directory must directly contain files with a `.mzML` or `.mzXML` extension (case-insensitive).

**HMDB options are missing**
The CSV needs the columns `Biospecimen` and `Origin`.

**Pipeline appears to hang**
Check the Live Console for the last output line. Some steps, such as formula prediction, can take a while. If the process is stuck, click **Stop pipeline** and test the script outside the app.

**Progress bar does not move**
The bar is driven by `PROGRESS: i/N` lines from the pipeline script. Without them, it only shows a rough estimate. Follow the Live Console instead.

**Automatic restart not available**
Restarting after an app update requires RStudio and a recent version of the `rstudioapi` package. Otherwise, stop the app and start it again manually.

---

## Working Folder Structure

After the demo data download:

```
working-folder/
├── MetaboFIMS SHINY.R        # Shiny application
├── MetaboFIMS.R              # Processing pipeline
├── HMDB.CSV                  # HMDB annotation database
├── processing/               # Positive mode
│   ├── raw_mzML/             # Raw files
│   └── <output folders>/     # One per run
├── processing_neg/           # Negative mode
│   ├── raw_mzML/
│   └── <output folders>/
├── logs/                     # Daily run logs
├── paths.yml                 # Saved paths (created by the app)
├── app_settings.yml          # App settings (created when changed)
└── <config name>.yml         # Saved configs (optional)
```

To process your own data, place the files in a `raw_mzML` folder (or any other folder) and select it as the raw files directory.

---

## License

MIT License.
