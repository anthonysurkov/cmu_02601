# Suggestion of manual design principles: ASR
Please refer to purpose.pdf in the main repository for scientific context.

## Environment setup:
Begin by cloning the repository.
ssh:
```bash
git clone git@github.com:anthonysurkov/cmu_02601.git
```

## Environment setup: Conda
[Install](Install) Conda, then open a terminal in the repository root, where
`env.yml` and `config.yaml` are located. Create and activate the environment
named in [env.yml](env.yml).

```bash
conda env create -f env.yml
conda activate bglb
git lfs pull
```

## Environment setup: Python env
With Python 3.11 preinstalled, run this from the repository root:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m src.main
git lfs pull
```
We discourage this method due to the manual installation of MAFFT/IQ-TREE it
requires.

## Run the analysis
With the environment active, run the following from the repository root.

```bash
python -m src.main
```

The default run uses the bundled wild-type sequence (`ref/bglb.fasta`),
homologs (`ref/homologs.fasta`), assay data (`data/bglb.csv`), and fitted
regressor (`data/model_output/mlp.joblib`). It uses the substitution model
`LG+I+G4` for ancestral sequence reconstruction (ASR).

When predictions are needed and ESM-2 weights are missing locally, the
program downloads them from Hugging Face. Allow time for the download and
the thousands of predictions in a fresh scan. The program saves each result
to `data/cache/dms.sqlite3` as it finishes. If interrupted, rerun the same
command to resume.

## TmProt fine-tuning entrypoint
If using your own data, run the following command to fine tune the TmProt model
with your data before running the project:

`python -m src.tmprot_handle <path/to/fasta> <path/to/CSV>`

This code assumes the same format of data as given in ref/bglb.fasta and
data/bglb.csv

## Other arguments

To select a different substitution model explicitly, pass its IQ-TREE name.
To have ModelFinder select the model, enable regeneration.

```bash
python -m src.main --asr-model LG
python -m src.main --regen-asr-model True
```

ModelFinder writes its intermediate files and report to `modelfinder_out/`.
Before changing the model or homologs, move any existing `ref/bglb_asr.*` files
to a backup directory so IQ-TREE computes ASR for the new inputs.

The CLI treats nonempty values for either Boolean option as true, including
`False`. Omit `--regen-asr-model` to keep ModelFinder off. To use the NCBI
BLAST path, call the Python entry point directly. It reuses a matching XML
response in `data/blast/` or queries NCBI when the cache is empty.

```bash
python -c 'from src.main import main; main(use_cached_homologs=False)'
```

Run `python -m src.main --help` to see the CLI options.
