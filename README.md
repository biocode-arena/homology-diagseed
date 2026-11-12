# DiagSeed

DiagSeed searches protein databases with spaced seeds, diagonal filtering, and local alignment.

| Fact | Value |
| --- | --- |
| Category | homology |
| Built by | GPT-Rosalind 5.5 (xhigh) |
| Source | C++; 661 lines of code |

Rank 18 of 26 in the homology Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 6.6 | 21.9 |
| Quality | 8.3 | 25.1 |
| Speed | 16.5 | 38.5 |

## How it works

![DiagSeed, homology, 12 stages: Encode query proteins; Choose spaced seed patterns; Add shorter seed patterns; Encode and index query seeds; Scan targets for seed matches; Filter ungapped segments; Select candidate diagonals; Align candidate windows; Score surviving alignments; Merge and cap query hits; Insert a fallback hit; Sort and write ranked hits](docs/flow.svg)

*Figure 1. How DiagSeed works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot. ◆ step uses a method outside the reference library (figure 2).*

It indexes query spaced seeds in exact and reduced amino-acid alphabets and streams database proteins through the index.
Seed hits are grouped by query and diagonal bin, filtered with ungapped BLOSUM62 scores, and extended by affine-gap Smith-Waterman alignment in a window around the selected diagonal.
The default build ranks hits using transformed alignment scores, seed and ungapped-score bonuses, and a target-length penalty; output is capped at 4,000 unique targets per query.

## Design compared with established tools

![DiagSeed ranks 18 of 26 in homology (Combined 6.6, SOTA baseline 21.9). It uses 8 ontology methods; 1 are outside the reference library (1 published in field).](docs/ontology.svg)

*Figure 2. DiagSeed beside the established homology tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to DiagSeed. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for homology.

### Run it on your own data

You need two protein FASTA files: the sequences to search with, and the database to search in.
Work in the directory that holds them, and clone this repository into it.
The steps below prepare the input files that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads two files:

| File | Content |
| --- | --- |
| `queries.faa` | The query proteins as FASTA text, not compressed. Each header line holds only the sequence id, and each id occurs once. |
| `db.faa` | The database proteins in the same format. |

No separate indexing step exists: the tool takes the database as FASTA text and builds its index in each run.
The benchmark searches ranged from about 15,000 proteins against themselves to about 6,400 queries against 30 million proteins.
If the headers of your sequences carry a description after the id, remove it from both files:

```bash
sed '/^>/ s/[[:space:]].*//' my_queries.fasta > queries.faa
sed '/^>/ s/[[:space:]].*//' my_database.fasta > db.faa
```

Build the tool once:

```bash
(cd homology-diagseed/tool && bash build.sh)
```

Run the tool with four arguments: the queries, the database, the output file and the number of threads.

```bash
bash homology-diagseed/tool/run.sh queries.faa db.faa hits.tsv 8
```

`hits.tsv` has four tab-separated columns: query id, target id, E-value and bit score.
The hits of one query form one block, sorted from the highest bit score down.
The tool reports at most 4,000 hits for each query.
To keep the best hit of each query:

```bash
awk '!seen[$1]++' hits.tsv > best_hits.tsv
```

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `7f86fe566f35c2c643008d1deff4374ff0bcb7b8e7713626180dc43521732559`.
Catalog key: `homology/agent/gpt-rosalind-5.5-xhigh-cpu-20260909`.

Code overlap with established packages: 1.5%.


## License

See [LICENSE](LICENSE).
