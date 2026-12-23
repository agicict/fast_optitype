# Reference Data Directory (`data/`)

To respect the **IPD-IMGT/HLA Database (CC BY-ND 4.0)** redistribution terms and avoid
committing large binary indices (`dna_index.bin` ~61 MB, `rna_index.bin` ~32 MB) into
Git history, reference files are **not** stored in this repository.

Run the setup helper once after cloning to fetch the official **OptiType 1.3.1**
reference files from [FRED-2/OptiType](https://github.com/FRED-2/OptiType/tree/v1.3.1/data)
and build the local binary indices (~5 seconds):

```bash
make all
make setup-data
```

Or in an offline environment where you already have the `fred2/optitype` Docker image
or a local OptiType 1.3.1 `data/` folder:

```bash
python3 scripts/setup_reference.py --from-docker fred2/optitype --data-dir data
# or:
python3 scripts/setup_reference.py --from-dir /path/to/OptiType/data --data-dir data
```

When building the Docker image (`docker build -t fast-optitype .`), `Dockerfile`
automatically runs `scripts/setup_reference.py` during the builder stage if `data/`
does not already contain the pre-built `.bin` indices.
