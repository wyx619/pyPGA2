# pyPGA2

pyPGA2 is a cross-platform Python implementation of PGA v2 for reference-based plastid genome annotation. It uses BLAST+ for similarity searches and implements input parsing, hit filtering, inverted-repeat detection, feature reconstruction, GenBank writing, and Perl/Python semantic comparison in Python.

The installed command is `pga2`.

## Install

Requirements:

- Python 3.12 or newer
- [uv](https://docs.astral.sh/uv/)
- BLAST+ executables: `makeblastdb`, `blastn`, and `tblastn`

```bash
uv sync
uv run pga2 --help
```

For an installed release, install the distribution with your preferred Python
package manager and run the `pga2` command directly:

```bash
uv tool install pyPGA2
pga2 --help
```

BLAST+ is not bundled with pyPGA2. Install it for your operating system, then either expose its executables through `PATH` or provide their directory with `--blast-dir`.

## Reference Choice

`-r` accepts either a directory of reference GenBank files or one of two bundled aliases. Each alias selects one concrete plastome reference; neither is a general database of all plants in that group.

| `-r` value | Bundled file | Organism | Accession | Length |
| --- | --- | --- | --- | --- |
| `ang` | `src/reference/angiosperms/Amborella_trichopoda.gb` | *Amborella trichopoda* | AJ506156.2 | 162,686 bp |
| `gym` | `src/reference/gymnosperms/Zamia_furfuracea.gb` | *Zamia furfuracea* | JX416857.1 | 164,953 bp |

Use a custom reference directory whenever a taxonomically closer plastome is available:

```bash
uv run pga2 -r path/to/reference_genbank -t path/to/targets
```

The aliases are useful starting points when running from this project source tree:

```bash
uv run pga2 -r ang -t targets
uv run pga2 -r gym -t targets
```

## Target Input

`-t` accepts a directory containing FASTA or GenBank files. Extensions are case-insensitive.

| Input | Processing |
| --- | --- |
| FASTA (`.fa`, `.fas`, `.fasta`, `.fsa`) | One target per file. For compatibility with PGA v2, a multi-record FASTA uses its final record. |
| GenBank (`.gb`, `.gbf`, `.gbk`, `.genbank`) | Every record is reannotated independently. Its sequence, meaningful record metadata, and `source` qualifiers are retained; its old feature table is replaced. |

For GenBank reannotation, pyPGA2 transfers non-empty description, accession/version, keywords, source, organism, taxonomy, references, comments, database links, and source qualifiers. The new output topology is always controlled by `--form`.

## BLAST Configuration

Executables are resolved independently in this order:

1. `--blast-dir`
2. `PATH`

For example:

```bash
export PATH="/opt/ncbi-blast/bin:$PATH"
uv run pga2 -r ang -t targets --preflight
```

```powershell
$env:Path = "C:\Program Files\NCBI\blast-2.17.0+\bin;$env:Path"
uv run pga2 -r ang -t targets --preflight
```

```powershell
uv run pga2 -r ang -t targets --blast-dir "C:\Program Files\NCBI\blast-2.17.0+\bin"
```

`--blast-dir` accepts both Windows `.exe` names and POSIX extensionless executable names.

## Run

Validate reference, targets, and BLAST discovery without running searches:

```bash
uv run pga2 -r ang -t targets --preflight
```

Annotate and write GenBank results:

```bash
uv run pga2 -r ang -t targets -o results
```

An existing output directory is announced in the Rich terminal UI, then replaced atomically only after all target records complete successfully. A failed run leaves the old output untouched.

`pga2 annotate ...` remains accepted for compatibility, but `annotate` is unnecessary.

## Options

| Option | Default | Meaning |
| --- | --- | --- |
| `-r`, `--reference` | required | Reference GenBank directory, `ang`, or `gym` |
| `-t`, `--target` | required | Target FASTA or GenBank directory |
| `-i`, `--ir` | `1000` | Minimum inverted-repeat length in bp |
| `-p`, `--pidentity` | `40` | Legacy TBLASTN protein identity setting |
| `-l`, `--link` | `Y` | Link `rps12` exons |
| `-d`, `--redundancy` | `N` | Retain redundant or pseudogene CDS candidates |
| `-q`, `--qcoverage` | `0.5,2.0` | Query-coverage warning and filtering range |
| `-o`, `--out` | `gb` | Output directory |
| `-f`, `--form` | `circular` | Output topology |
| `-w`, `--warning` | `warning` | Warning-log prefix |
| `--blast-dir` | automatic | BLAST+ directory |
| `--preflight` | off | Validate and summarize without BLAST searches |

For PGA v2 compatibility, `--pidentity` accepts a value but the effective threshold remains the Perl implementation's historical value of 40.

## Development Validation

```bash
uv run pytest -q
uv run ruff check src tests
```

The optional Perl/Python parity runner compares GenBank semantics and warning logs using reference and target directories supplied by the caller:

```bash
uv run python tests/parity_runner.py --reference reference --target targets --matrix
```

Set `PGA2_PERL_EXE` to select a system Perl executable when it is not available on `PATH`.

## Layout

```text
src/          Production modules and bundled reference GenBank records
tests/        Self-contained unit and integration tests
validation/   Optional local BLAST, Perl, and comparison assets
```

## License

pyPGA2 retains the GPL-3.0 license and credits the PGA v2.0 implementation by Xiao-Jian Qu.
