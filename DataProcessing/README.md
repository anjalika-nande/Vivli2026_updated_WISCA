# Data processing pipeline
This folder contains all the files used to clean and explore the raw ATLAS data, and creates country specific output files that will be used as inputs to the inference pipeline. The scripts used for data processing are in the 'Code' folder and the main pipeline is as follows:

## Workflow

```text
raw_ATLAS_data_process_script.R
│
├── Input: raw ATLAS data
│   └── Raw ATLAS data are not included in this repository because of file size
│
├── Basic cleaning and exploration
│   └── Performs initial data cleaning and exploratory checks
│
├── Restriction to years and countries of interest
│   └── Output: blood_ATLAS_subset_2021-2024.csv
│


subset_ATLAS_data_process_script.R
│
├── Input: blood_ATLAS_subset_2021-2024.csv
│
├── Restriction to adult isolates
│
├── Classification of antibiotic susceptibility
│   └── Applies EUCAST breakpoints to each isolate
│
└── Output: blood_ATLAS_subset_adult_2021-2024_EUCAST.csv


Country-specific processing scripts
│
├── india_ATLAS_data_process_script.R
├── thailand_ATLAS_data_process_script.R
├── ...
│
├── Input: blood_ATLAS_subset_adult_2021-2024_EUCAST.csv
│
└── Generate country-specific files required for inference
