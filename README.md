## MZmine-like MS Data Processing Pipeline (Nextflow)

This pipeline processes LC–MS (.mzML) files, extracts features, summarizes data, and creates plots.

---

Requirements:

* Nextflow (v22.10 or later)
* Java (v17 or later)
* Python 3 (with pandas, numpy, matplotlib)
* MZmine 4.8.0 (Linux portable)

---

Install MZmine 4.8.0 :

1. Go to [https://github.com/mzmine/mzmine/releases/download/v4.8.0/mzmine_Linux_portable-4.8.0.zip]
2. Download and unzip MZmine 4.8.0


---

Setup:

1. Keep all files (main.nf, nextflow.config, batch_config.json, data folder, readme.txt) in one folder.
2. Add your .mzML files to the "data" folder.

---

Run:

1. Open a terminal in this folder.
2. Type:
   nextflow run main.nf

---

Results:
results/
features/   - feature CSV files
summary/    - summary table
plots/      - images (.png)

---


