# Design card: diagseed (homology)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| mmseqs-gpu | 0.455 | 0.500 |
| diamond-ultra | 0.622 | 0.833 |
| mmseqs | 0.457 | 0.583 |
| mmseqs-s75 | 0.553 | 0.750 |
| last | 0.500 | 0.500 |
| diamond-fast | 0.585 | 0.750 |
| blastp | 0.385 | 0.500 |

diamond-ultra explains the largest share of this tool's components alone (0.833).

## Outside the library

RUS is 0.167: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 7 unmapped items as explained gives RUS 0.125; counting them as unexplained gives 0.521.

The reference tools score 0.000 to 0.312 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: mmseqs-gpu 0.083, diamond-ultra 0.000, mmseqs 0.000, mmseqs-s75 0.000, last 0.250, diamond-fast 0.000, blastp 0.312. Each reference is scored against the other 6 references and this tool against all 7, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.167, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| statistics | `statistics/uncalibrated_scores/score_threshold_without_significance/unlisted` | published_in_field | DHR ranks by inner-product similarity and reports no E-value in the text read, the Lambda paper notes that SANS lacks E-value statistics, and Kaiju cuts by match length and a score threshold. | search.cpp:557-557; search.cpp:596-605; search.cpp:473-473; search.cpp:638-638 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| index | An inverted table of exact full- and reduced-alphabet spaced query words supplies query-position postings while database words are scanned. | No method fits literally: query_word_table requires neighbourhood words, which the extraction explicitly says are absent; database_word_table indexes the other side, and double_indexing requires tables on both sides. The word_tables family fits, but unlisted cannot remove a requirement of the method. This index controls seed-based candidate examination rather than merely accelerating an otherwise unchanged exhaustive comparison. |
| prefilter | Query-word buckets with excessive occurrence counts are discarded before database lookup. | No family/method fits frequency-based suppression of seed buckets: this neither changes the residue alphabet nor extends frequent seeds, samples positions by a listed rule, or ranks sequences by summed word matches. The mapped choice is bucket suppression, not its numeric cutoff. |
| prefilter | A target is rejected entirely when its number of retrieved posting occurrences exceeds a limit, including repeated occurrences of existing bins. | No family/method fits whole-target rejection for excessive seed-occurrence load; this is neither ranked candidate selection nor a maximum on distinct diagonal keys, and it changes which targets can receive alignment. |
| prefilter | A target is rejected unless matches occupy multiple distinct query/diagonal-bin keys across the target. | No method fits the target-wide distinct-bin occupancy gate: two_hit_same_diagonal instead requires two hits on one exact diagonal, while this gate can reject a target whose many hits all occupy one bin. It is separate from the per-bin occurrence requirement. |
| prefilter | Seed matches are grouped by query and coarse diagonal bin, and bins with enough occurrences nominate their rounded mean diagonal for ungapped scoring. | No method fits literally: two_hit_same_diagonal requires an identical diagonal, but a bin can combine different diagonals and repeated matches from different patterns. Diagonal_region_scoring requires gap-free runs and combination of consistent non-overlapping runs; kmer_score_sum_ranking ignores diagonals. |
| gapped_alignment | An affine-gap local recurrence computes every cell of the rectangle formed by the full query and a seed-selected target interval, returning the largest cell score. | The matrix_dp family fits, but no method fits the search domain literally: full_matrix_dp specifies the whole query-target matrix whereas this computes only a cropped target interval; banded_local_dp restricts cells to a diagonal band whereas this fills the entire rectangle. It also has no gapped X-drop stopping. Its recurrence is Smith-Waterman-Gotoh-like, but that variant cannot override the parent method's whole-matrix requirement. |
| scoring_system | The final ranking score combines a linear transform of the raw alignment score with seed-count and ungapped-score rewards and a penalty for target length exceeding query length. | No family/method fits this hand-written composite ranking score: it is not the fixed substitution matrix with gap costs, a profile, a composition correction or a learned score. The statistics component describes uncalibrated use of this score, not its construction. |

Slots in which the mapping found no component: index, gapped_alignment.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 175 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 ab7e79d3de0d.
- Reference library: homology_sota_v1 (mmseqs-gpu, diamond-ultra, mmseqs, mmseqs-s75, last, diamond-fast, blastp).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
