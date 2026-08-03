# PGA2

PGA2 is a cross-platform Python implementation of PGA v2 for reference-based plastid genome annotation. It keeps BLAST+ as the search engine while moving input parsing, hit filtering, inverted-repeat detection, feature reconstruction, GenBank writing, and semantic comparison into Python.

Target directories may contain FASTA files or GenBank files. FASTA targets are annotated as new records. GenBank targets are reannotated: PGA2 retains their meaningful record metadata and source qualifiers while replacing their old feature tables with the new annotation.

The command-line interface is built with Click and Rich. It has one direct command surface, `pga2 [OPTIONS]`; the older `pga2 annotate` prefix remains accepted for compatibility.

## Requirements

- Python 3.12 or newer
- [uv](https://docs.astral.sh/uv/)
- BLAST+ executables: `makeblastdb`, `blastn`, and `tblastn`

PGA2 is not tied to the BLAST binaries stored in this repository. Install BLAST+ using the package manager or distribution appropriate for your operating system. The files under `validation/blast` are Windows validation assets only; they are not a runtime requirement for other platforms.

## Install

```bash
uv sync
uv run pga2 --help
```

The project uses a flat `src` module layout and installs the `pga2` command. `uv sync` creates the development environment from `pyproject.toml` and `uv.lock`.

## BLAST Configuration

PGA2 resolves each executable independently in this order:

1. A dedicated environment variable (`PGA2_MAKEBLASTDB`, `PGA2_BLASTN`, or `PGA2_TBLASTN`)
2. The matching standard variable (`MAKEBLASTDB`, `BLASTN`, or `TBLASTN`)
3. A directory supplied with `--blast-dir`
4. `PATH`

If no executable can be found, PGA2 stops before annotation and reports the missing tools together with the configuration options to use.

Using an existing BLAST+ installation through `PATH`:

```bash
export PATH="/opt/ncbi-blast/bin:$PATH"
uv run pga2 -r reference -t target --preflight
```

```powershell
$env:Path = "C:\Program Files\NCBI\blast-2.17.0+\bin;$env:Path"
uv run pga2 -r reference -t target --preflight
```

```powershell
uv run pga2 `
  -r reference `
  -t target `
  --blast-dir "C:\Program Files\NCBI\blast-2.17.0+\bin"
```

The directory form accepts both Windows `.exe` names and POSIX extensionless names.

## Run

Validate inputs without running BLAST:

```bash
uv run pga2 -r validation/angiosperms/reference -t validation/angiosperms/target --preflight
```

Annotate targets:

```bash
uv run pga2 \
  -r reference \
  -t target \
  -o results
```

For compatibility with earlier development builds, the optional `annotate` prefix is accepted but unnecessary:

```bash
uv run pga2 annotate -r reference -t target -o results
```

Rich output includes a preflight summary, query-group counts, progress status, completion summary, and actionable errors. An existing output directory is replaced atomically after a successful run, with a visible warning before annotation begins.

## Options

| Option | Default | Meaning |
| --- | --- | --- |
| `-r`, `--reference` | required | Reference GenBank directory |
| `-t`, `--target` | required | Target FASTA or GenBank directory |
| `-i`, `--ir` | `1000` | Minimum inverted-repeat length |
| `-p`, `--pidentity` | `40` | Legacy protein identity setting |
| `-l`, `--link` | `Y` | Link `rps12` exons |
| `-d`, `--redundancy` | `N` | Retain redundant or pseudogene CDS candidates |
| `-q`, `--qcoverage` | `0.5,2.0` | Query-coverage range |
| `-o`, `--out` | `gb` | Output directory |
| `-f`, `--form` | `circular` | Genome topology |
| `-w`, `--warning` | `warning` | Warning-log prefix |
| `--blast-dir` | automatic | BLAST+ directory |
| `--preflight` | off | Validate and summarize inputs only |

For strict PGA v2 compatibility, `--pidentity` retains the historical behavior of the Perl script: its supplied value is accepted but the effective threshold remains 40 because the legacy implementation reads a different option key.

## Validation

The checked-in `validation` data contains Rosa, gymnosperm, BLAST, and Perl compatibility assets. The Perl oracle is optional and can be supplied by the system environment:

```powershell
$env:PGA2_PERL_EXE = "C:\path\to\perl.exe"
```

Run the Python test suite and lint:

```bash
uv run pytest -q
uv run ruff check src tests validation/edge_cases/build.py
```

Run a Perl/Python semantic comparison:

```bash
uv run python tests/parity_runner.py \
  --reference validation/angiosperms/reference \
  --target validation/angiosperms/target \
  --matrix
```

The parity runner is also implemented with Click and Rich. Use `--interactions` for targeted option combinations.

Rare-boundary fixtures are maintained under `validation/edge_cases`:

```bash
uv run python validation/edge_cases/build.py
uv run python tests/parity_runner.py \
  --reference validation/edge_cases/origin_rotation/reference \
  --target validation/edge_cases/origin_rotation/target
```

## Project Layout

```text
src/          Flat production modules
tests/        Unit, integration, and parity tests
validation/   Real-data fixtures, BLAST assets, and Perl oracle
```

## License

PGA2 retains the GPL-3.0 license and credits the PGA v2.0 implementation by Xiao-Jian Qu.
