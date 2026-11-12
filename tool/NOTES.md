# Protein search notes

## Algorithm

The submitted program is `run.sh`, which invokes a C++17/OpenMP searcher built by
`build.sh`.

The search is a seed/filter/extend pipeline:

- all query sequences are loaded and encoded into a 20-letter amino-acid
  alphabet;
- each query is indexed with spaced seed masks: six weight-5 masks over the
  exact alphabet and six weight-6 masks over a conservative 12-class reduced
  alphabet, with two additional weight-4 exact masks on small databases;
- seed buckets present more than 512 times in the query set are ignored as
  uninformative low-complexity words;
- the database FASTA is streamed in chunks and processed with OpenMP over the
  target sequences;
- each target seed lookup adds a hit to a `(query, diagonal-bin)` cluster;
- clusters with at least two seeds are rescored by an ungapped BLOSUM62 scan on
  the implied diagonal;
- passing query/target pairs are extended in a target window around the best
  diagonal with affine-gap Smith-Waterman dynamic programming using BLOSUM62,
  gap-open 11, and gap-extend 1;
- candidate hits are ranked by a bit-score-like transform of the alignment
  score with small seed support and long-target corrections;
- only each query's best 4,000 unique target ids are written, in non-increasing
  score order, as `query<TAB>target<TAB>evalue<TAB>bitscore`.

The implementation uses only CPU threads.  The fourth `run.sh` argument is
passed to OpenMP and no GPU code is used.

## Commands run

```sh
./search/build.sh
./search/run.sh /tmp/nbb-25728210/20260909T004225550890_homology_codex_agent/dev/mini/queries.faa /tmp/nbb-25728210/20260909T004225550890_homology_codex_agent/dev/mini/db.faa /tmp/dev_hits_final.tsv 8
PYTHONPATH=/tmp/nbb-25728210/20260909T004225550890_homology_codex_agent python3 - <<'PY'
from pathlib import Path
from score import score_run
print(score_run(
    Path('/tmp/nbb-25728210/20260909T004225550890_homology_codex_agent/dev/mini'),
    Path('/tmp/dev_hits_final.tsv'),
    Path('/tmp/nbb-25728210/20260909T004225550890_homology_codex_agent/dev/mini'),
    4.73,
))
PY
```
