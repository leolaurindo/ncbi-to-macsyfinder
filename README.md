<div align="center">

# ncbi-to-macsy

### A pipeline from NCBI assemblies to MacSyFinder system matrices
</div>

Download NCBI assemblies for a species from their ftp servers, run [MacSyFinder](https://github.com/gem-pasteur/macsyfinder) per genome, and emit a clean “strain × system” matrix from the best-scoring MacSyFinder solutions.

The goal here is reliable known-system screening. You get consistent assemblies, uniform MacSyFinder runs, and a tidy matrix for downstream analysis and plotting.

It leverages asynchronicity and parallelism to speed up downloads and MacSyFinder runs, while being frugal with RAM and CPU.

---

## Install and set up
Requirements: Python 3.12+, `macsyfinder` + `hmmer` on `PATH`, and optionally `prodigal` if you want genomic-to-protein fallback when proteins are missing.

### Recommended (everything inside an env)
1) Create/activate an env (pick one):
   - Conda/mamba: `mamba create -n ncbi-macsy python=3.12 && mamba activate ncbi-macsy`
   - uv venv: `uv venv .venv && source .venv/bin/activate`
2) Install native tools into that env (keeps system clean):
   - Conda/mamba: `mamba install -y hmmer prodigal macsyfinder`
   - From source into venv: build hmmer/prodigal with `--prefix=$VIRTUAL_ENV`; `pip install macsyfinder`
3) Install this package in the env: `pip install .` (or `pip install -e .[test]` for dev/tests).
4) Install a MacSyFinder model (default TXSScan): `msf_data install TXSScan`.
   - You can check available models with `msf_data available`. Make sure to activate your env if you installed macsyfinder there.
5) Run `ncbi-macsy --help` to verify.

### uv
- Run directly with deps resolved on the fly: `uv run --extra test ncbi-macsy -- --help`
- Or build a venv then install: `uv venv .venv && source .venv/bin/activate && uv pip install -e .[test]`
- Activate the `venv` and install native tools into it (see above).

### System packages (optional)
- `sudo apt-get install -y hmmer prodigal` installs system-wide (affects all envs). Prefer env-local installs above if you want isolation.

### Windows / WSL2
`HMMER` and `prodigal` are Linux-native. On Windows, use WSL2 (Windows Subsystem for Linux) to run this pipeline inside a Linux environment.

1) In PowerShell (admin): `wsl --install` (installs WSL2 + Ubuntu); reboot if prompted.
2) Open the Ubuntu app (usually `wsl` in start menu) and create your Linux user.
3) Inside Ubuntu, create an env (conda/mamba or `uv venv .venv && source .venv/bin/activate`).
4) Inside that env, install deps: `mamba install hmmer prodigal macsyfinder` (or build/install into the venv), then `pip install .` (or `uv pip install -e .[test]`), then `msf_data install TXSScan`.
   - You can check available models with `msf_data available`. Make sure to activate your env if you installed macsyfinder there.
5) Run `ncbi-macsy ...` from the Ubuntu shell (not PowerShell/CMD).

---

## Quick start

Run on `Escherichia coli`  with a small cap to sanity-check the setup:

```sh
ncbi-macsy run "Escherichia coli" \
  --max-assemblies 10 \
  --download-concurrency 4 \
  --macsyfinder-jobs 4 \
  --macsyfinder-model TXSScan \
  --component-matrix \
  --log-file \
```

This will:
- resolve the taxon, pull RefSeq + GenBank summaries, keep only `latest`, and prefer RefSeq when paired;
- download proteins (and genomic FASTA if `--proteins-only` is not set);
- run MacSyFinder (default `TXSScan`, db type `ordered_replicon`);
- write outputs under `data/escherichia_coli/` (see below).

Inspect the matrices:
```sh
column -t data/escherichia_coli/macsyfinder/run_*/systems_matrix.tsv | head

column -t data/escherichia_coli/macsyfinder/run_*/systems_components_matrix.tsv | head
```

Re-run later on more genomes by dropping `--max-assemblies` or increasing it.

---

## Outputs (layout)
```
data/
└── escherichia_coli/               # species slugified
    ├── metadata/
    │   └── assemblies.tsv        # assemblies kept (latest-only, RefSeq preferred)
    ├── genomes/                  # downloaded FASTA files
    ├── macsyfinder/
    │   └── run_YYYYMMDD_HHMMSS/
    │       ├── per_genome/               # MacSyFinder outputs per assembly
    │       ├── all_systems.tsv           # raw aggregation for inspection
    │       ├── all_best_solutions.tsv    # aggregated best solutions (per-genome)
    │       ├── systems_matrix.tsv        # final matrix (mandatory-only counts)
    │       ├── systems_components_matrix.tsv # optional, with --component-matrix
    │       └── systems_completeness.tsv  # per-system hit counts (mandatory/accessory)
    └── strains_summary.tsv        # accession, organism, source_db, file_path
```

- `systems_matrix.tsv`: `assembly_accession`, names, then one column per system (e.g., `Flagellum`, `T1SS`, …); values are counts of distinct `sys_id` in `best_solution.tsv` where `hit_status == "mandatory"`.
- `systems_components_matrix.tsv` (if `--component-matrix` is set): columns are `<system>_<gene_name>` (e.g., `T6SSi_tssB`), values are counts of distinct `sys_id` with mandatory or accessory hits for that component.
- `systems_completeness.tsv`: `assembly_accession`, `system`, `sys_id`, `mandatory_hits`, `accessory_hits` (useful to see partial systems).
- `all_systems.tsv` and `all_best_solutions.tsv`: raw aggregates for manual inspection or custom scoring.
- Logs: `logs/<timestamp>_<species>.log` if `--log-file` is set.

### Matrix outputs explained
- `systems_matrix.tsv`: one column per system; each cell is how many distinct `sys_id` for that system have at least one **mandatory** hit in `best_solution.tsv` for that assembly (0 = not detected).
- `systems_components_matrix.tsv` (with `--component-matrix`): one column per system component (`<system>_<gene_name>`); each cell is how many distinct `sys_id` include **mandatory or accessory** hits for that component in that assembly (0 = component not detected).
- Both matrices start with `assembly_accession`, `organism_name`, and `infraspecific_name` so you can join back to metadata easily.

---

## Pipeline flow and design choices
- Taxon resolution: use NCBI Entrez to resolve the species name.
- Assembly selection: fetch RefSeq + GenBank summaries; keep only `latest`; prefer RefSeq when paired with GenBank. Use `--refseq-only` to match RefSeq only, or `--genbank-only` to force GenBank only.
- Downloads: async HTTP fetches with retries/backoff; controlled by `--download-concurrency`.
- Inputs: prefer protein FASTA. If `--proteins-only` is off and proteins are missing, genomic FASTA is used only to derive proteins via Prodigal (if available); otherwise the assembly is skipped.
- MacSyFinder runs: default model `TXSScan`, db type `ordered_replicon` (override with `--macsyfinder-db-type`); pass extra flags with `--macsyfinder-extra`.
- Concurrency: downloads (`--download-concurrency`) and MacSyFinder runs (`--macsyfinder-jobs`) are separate knobs.
- Reuse: `--reuse-macsy-run <path>` regenerates matrix/completeness from an existing run without re-running MacSyFinder.
- Download-only: `--download-only` stops after fetching genomes/metadata, useful if you want to run MacSyFinder manually.

---

## Concurrency and parallelism
- Downloads are concurrent HTTP fetches (async) controlled by `--download-concurrency` (defaults to 4).
- Per-genome MacSyFinder runs are parallel processes launched from a thread pool, controlled by `--macsyfinder-jobs` (defaults to 1).
- Tune the two knobs independently to match your network bandwidth and CPU budget.

## Performance tuning
- Downloads (`--download-concurrency`): raise if you have bandwidth and NCBI allows it (API key helps); lower on slow or rate-limited networks. Values around 4–8 are often safe.
- MacSyFinder jobs (`--macsyfinder-jobs`): set to the number of CPU cores you want to use; each job is one MacSyFinder process. Start low (1–4) and increase if the machine is dedicated.
- Max assemblies (`--max-assemblies`): cap this for dry runs to avoid long downloads and heavy MacSyFinder workloads.
- API key (`--api-key`): supply one to raise NCBI E-utilities rate limits when resolving taxa.

---

## CLI reference
```bash
ncbi-macsy run "Species name" [options]
```

| Flag | Description |
| ---- | ----------- |
| `--output PATH` | Base output directory (default `data/`). |
| `--macsyfinder-model NAME` | Model to run (default `TXSScan`). |
| `--macsyfinder-binary PATH` | MacSyFinder executable (default `macsyfinder`). |
| `--macsyfinder-db-type VALUE` | MacSyFinder db type (default `ordered_replicon`; use `unordered` for contig sets). |
| `--macsyfinder-jobs N` | Parallel per-genome MacSyFinder runs (default 1). |
| `--macsyfinder-extra ...` | Extra args forwarded to MacSyFinder (repeatable). |
| `--max-assemblies N` | Limit number of assemblies to download (0 = all). |
| `--refseq-only` | Skip GenBank; use RefSeq only. |
| `--genbank-only` | Skip RefSeq; use GenBank only. |
| `--download-concurrency N` | Parallel downloads (default 4). |
| `--api-key KEY` | Optional NCBI API key for higher rate limits. |
| `--log-file` | Save logs to `logs/<timestamp>_<species>.log`. |
| `--prodigal-binary PATH` | Prodigal executable (used only when protein FASTA is missing). Needed only if the executable isn't discoverable as `prodigal` on PATH|
| `--reuse-macsy-run PATH` | Reuse an existing `macsyfinder/run_*` directory; regenerate matrix/completeness only. |
| `--proteins-only` | Download protein FASTA only (skip genomic and Prodigal fallback). |
| `--download-only` | Stop after downloads/metadata; skip MacSyFinder. |
| `--component-matrix` | Also write a component-level matrix (`systems_components_matrix.tsv`). |

Other models:
```bash
ncbi-macsy run "Sulfolobus solfataricus" \
  --macsyfinder-model Archaeal-T4P \
  --macsyfinder-extra "--db-type" \
  --macsyfinder-extra unordered \
  --max-assemblies 5
```

Note on annotation: MacSyFinder needs proteins. This pipeline does not run a gene-caller. If an assembly lacks protein FASTA (and you disallow genomic fallback), it is skipped.
