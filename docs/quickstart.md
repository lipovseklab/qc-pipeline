# Quickstart

The commands below set up the pipeline and run it on the bundled test data. You need Linux (or WSL 2), Java 17 or
later, Apptainer, and internet access. Each step is explained in [Install](install.md) and [First run](first-run.md).

```bash
# 1. Install Nextflow, in a folder on your PATH (here ~/bin)
mkdir -p ~/bin && cd ~/bin
curl -s https://get.nextflow.io | bash
export PATH=$HOME/bin:$PATH            # also add this line to ~/.bashrc
nextflow -version                      # must be 25.10 or later

# 2. Make the pipeline folder, and download a release of the pipeline into it. It holds the setup script
mkdir -p ~/scstages && cd ~/scstages
curl -L https://github.com/lipovseklab/scstages/archive/refs/tags/v2.0.0.tar.gz | tar xz

# 3. Get the images and the resource files, into the pipeline folder (about 4.5 GB)
#    The folder scstages-2.0.0 is named after the release: change it for another release
#    The script also writes ~/scstages/scstages.yaml, which tells every run where they are
~/scstages/scstages-2.0.0/bin/helpers/setup.sh --species mouse --dest ~/scstages

# 4. Run the pipeline on the test data, in a test folder
mkdir -p ~/scstages/test && cd ~/scstages/test
nextflow run lipovseklab/scstages -r v2.0.0 -profile test,local -params-file ~/scstages/scstages.yaml
#    Done when it ends without an error (echo $? prints 0). The QC report is results_test/qc/reports/qc_report.html
```

The result:

```text
~/scstages/                 one folder for the pipeline (the --dest of the setup)
├── scstages-2.0.0/         the release: the setup scripts (step 2)
├── containers/             the images (step 3)
├── resources/              the resource files (step 3)
├── scstages.yaml           where the images and the resource files are (step 3)
├── setup.log               what the setup script printed (step 3)
└── test/                   the test run (First run)
```

Replace `v2.0.0` with the newest release on the [tags page](https://github.com/lipovseklab/scstages/tags). The folder
name has no `v`. On a cluster, see [Running on a cluster](hpc.md) first.

## Your own data

You need three files. [Your data](your-data.md) explains each one. Put them in a folder for your project. It can be
anywhere, for example:

```text
~/my-project/               your project folder: run the pipeline from here
├── data/
│   └── my_dataset_raw.h5ad the input AnnData
├── samplesheet.csv         names the AnnData and its columns
├── params.yaml             your settings
└── results/                written by the run
```

The samplesheet (`samplesheet.csv`) names your AnnData and its columns:

```csv
name,adata,batch,sample,replicate,gene_symbols
my_dataset,data/my_dataset_raw.h5ad,plate,sample,animal,
```

The params file (`params.yaml`) holds your settings. Copy the first two lines from `~/scstages/scstages.yaml`:

```yaml
container_dir: /home/<you>/scstages/containers   # from scstages.yaml
resources_dir: /home/<you>/scstages/resources    # from scstages.yaml

input: samplesheet.csv
outdir: results
species: mouse
```

Run it from the project folder:

```bash
cd ~/my-project
nextflow run lipovseklab/scstages -r v2.0.0 -profile local -params-file params.yaml
```
