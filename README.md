# 02601 CMU: Semester Project
### Proposal:
https://docs.google.com/document/d/1CBZraYHg-huKTE3e-L1dlmMjN-Q35B27imOgkhhG3mA/edit?usp=sharing
Anthony Surkov, Anushka Shome, Gauri Chasia, Vaishnavi Venuturimilli

All prerequisites are in requirements.txt:
`python -m venv .venv`
`source .venv/bin/activate`
`pip install -r requirements.txt`

Run project from installation directory: `python3 -m src.main`

If using your own data, run the following command to fine tune the TmProt model with your data before running the project: 

`python -m src.tmprot_handle <path/to/fasta> <path/to/CSV>` 

This code assumes the same format of data as given in ref/bglb.fasta and data/bglb.csv

## Style Guide:
- 80 chars/line (put `set colorcolumn=81` in .vimrc). Wrap longer signatures and calls with parentehses.
- Use `snake_case` for functions, variables, parameters; `PascalCase` for classes; and `UPPER_SNAKED_CASE` for constants.
- Start function names with an action if possible: `get_features`, `filter`, `plot`, etc. Prefix internal helpers with `_` (e.g. `_get_uid`)
- Use double quotes for strings.
- Group imports by Python natives, third party software, and in-house files with one line of indentation in between each.
- Maintain 2 lines of indentation before and after class definitions, and after imports.
- Use pathlib (Path) for file references. Refer to paths.py and config.yaml for roots (e.g. `from .paths import DATA_DIR`)
- Always typehint function definitions with modern type syntax (i.e., `str | None` instead of `Optional[str]`)
- Where applicable, provide in-line documentation for expected data sizes. For example, if manipulating a tensor, comment `#30x20x2` or however big it is, and track it throughout the function.

## Project management:

### Basics
(0) Basic infrastructure (Anthony - OK 1.1)
- References (e.g. canonical protein reference), caching, path management

### Project components
(1a) fine-tuning of TmProt on BglB Tm data (Anushka - OK 1.0)
- Inputs: Tm data from Bglb CSV
- Output: model weights for thermostability estimation + function to evaluate on a given sequence

(1b) Deep mutational scanning via (1a)'s model (Anthony - OK 1.0)
- Inputs: str of canonical BglB enzyme sequence
- Outputs: dict[int, str] of all mutation positions and new amino acids that are predicted to increase thermostability

(2) BLAST API wrapper (Gauri - OK 1.0)
- Inputs: str of canonical BglB enzyme sequence
- Outputs: list[str] of homologous BglB enzyme sequences

(3a) IQ-TREE ModelFinder wrapper (Gauri - OK 1.0)
- Inputs: list[str] of homologous BglB enzyme sequences
- Outputs: (type unknown) amino-acid substitution model for use with ASR

(3b) ASR (Anushka - OK 1.0)
- Inputs: list[str] of homologous BglB enzyme sequences, amino-acid substitution model
- Outputs: list[Node | str] of extant and ancestral BglB enzyme sequences (flattened from tree)

(4) Alignment (Anthony - OK 1.0)
- Takes: list[str] of extant and ancestral BglB enzyme sequences
- Outputs: list[str] of aligned sequences, list[float] of agreement between residues across aligned sequences

(4a) Alignment decision algorithm (Vaishnavi - OK 1.0)
- Takes: list[str] of aligned sequences, list[float] of agreement between residues across aligned sequences
- Outputs: dict[int, str] of all positions strongly conserved in ASR (residue agreement within some parameter theta)

(5) Final decision algorithm (Vaishnavi - OK 1.0)
- Takes: dict[int, str] of all mutation positions and amino acids, dict[int, str] of conserved positions
- Outputs: dict[int, str] of cross-referenced mutations thought to be viable for both thermostability and ASR

(6) Evaluation suite: mean efficiency shift, theoretical restriction of sequence space (Gauri / Anthony - OK 1.0)
- Takes: pd.DataFrame of BglB data, aligned ancestral sequences, columnar agreements
- Outputs: dict[float, tuple[float, float, int]] mapping each tau to the mean efficiency shift, retained fraction, and retained sequence count

(7) Plotting modules (Anushka / Anthony - OK 1.1)
- Takes: scan results from (6)
- Outputs: plots of their distributions (pareto frontiers)

### Archived
These modules were suspended because of model collapse, owing to insufficiently deep data. They are preserved here for documentation purposes.

Feature modules (Anthony - OK 1.0)
- Takes: Downloaded CSV from D2D database OR proposed mutations from (5)
- Outputs: Feature cache of ProtBERT descriptors per protein sequence provided

D2D BglB database truth-modules (Anthony - OK 1.0)
- Takes: Feature cache from (6)
- Outputs: normalized torch.utils.data.Dataset objects for model training, canonical train/test splits

Training & eval modules (Vaishnavi - OK 1.0)
- Takes: torch.utils.data.Dataset objects
- Outputs: XGBoost (or other) models (.pt)


# References
1. Carlin DA, Hapig-Ward S, Chan BW, Damrau N, Riley M, Caster RW, et al. Thermal stability and kinetic constants for 129 variants of a family 1 glycoside hydrolase reveal that enzyme activity and stability can be separately designed. PLOS ONE. 2017 May 22;12(5). doi:10.1371/journal.pone.0176255.
