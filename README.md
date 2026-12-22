[![GloBI Review by Elton](../../actions/workflows/review.yml/badge.svg)](../../actions/workflows/review.yml)

# Fungal endophytes of *Araucaria araucana* in Chile

This repository makes host-fungus records for the monkey puzzle tree, *Araucaria araucana*, available
through Global Biotic Interactions (GloBI, https://www.globalbioticinteractions.org). It is a worked
example for Question 1 of the MicrobeNet^Net 2027 plant-microbe interactions program: what do we know
about plant-microbe interactions, and where?

## What the records are

Needles, branches and roots of 79 trees in 9 stands (2 in the Coastal Range, 7 in the Andes) were
collected in January 2018, surface-sterilized (Captan, 70% ethanol, 1% sodium hypochlorite, sterile
water) and sequenced for the fungal ITS1 region (Alarcón et al. 2020; NCBI BioProject PRJNA517193).
Amplicon sequence variants (ASVs) and their UNITE taxonomy come from the population genomics study
of the same trees (Castro-Nallar, under review at Trees, Forests and People; archive at https://github.com/ecastron/araucaria-araucana-popgen, tag v1.2.4,
doi:10.5281/zenodo.24357836).

Each row of `interactions.tsv` is one fungal ASV detected in one compartment of one tree:
*fungus* `hasHost` *Araucaria araucana* (RO_0002454), with the compartment as host body part, the
tree's coordinates and altitude, and the SRA runs behind the record.

| Compartment | Records | ASVs | Families | Trees |
|---|---|---|---|---|
| Branch | 1,891 | 340 | 81 | 78 |
| Needle | 1,130 | 225 | 65 | 76 |
| Root | 711 | 204 | 50 | 21 |
| **All** | **3,732** | **579** | **105** | **79** |

## From reads to ASVs

Primer read-through was removed with cutadapt. ASVs were inferred with DADA2 from forward reads
only (no truncation, because ITS1 length varies among fungi; minimum length 50, maxEE 2, truncQ 2),
and chimeras were removed by consensus. Taxonomy was assigned with the DADA2 naive Bayesian
classifier (default 50% bootstrap) against the UNITE general release, dynamic, 19 February 2025.
The scripts are `cluster/dada2_its_r1.R` and `cluster/revision/export_asv_table.R` in the
population genomics repository. Species names from a short ITS1 read at this bootstrap level are
best read as hypotheses; genus and family are the more reliable ranks.

## How a detection becomes a record

Sequence data show presence, not interaction. We used `hasHost` rather than `coOccursWith` because
the tissue was surface-sterilized before extraction, so the fungi were inside the plant. Three filters
decide which detections count:

1. **Within a library, against index cross-talk.** An ASV counts only with at least 2 reads and at
   least 0.1% of the library's reads.
2. **The tree is the unit.** Libraries from the same tree and compartment (for example, a healthy
   and a diseased branch) are merged, so a record is one fungus on one tree.
3. **Repeatability.** For needles and branches, the ASV must occur in at least 2 trees of the same
   stand and compartment. For roots, it must occur in at least 2 root trees anywhere in the range,
   because stands hold only 1 to 4 root trees.

ASVs that UNITE assigns only to kingdom Fungi are dropped. Other records carry the lowest assigned
rank (`sourceTaxonRank`): 2,241 to species, 712 to genus, and 779 to family or above.

The repeatability threshold drives the record count:

| Trees required | Records | ASVs | Families | Genera |
|---|---|---|---|---|
| 1 (no repeatability filter) | 8,395 | 3,035 | 233 | 498 |
| 2 (used here) | 3,732 | 579 | 105 | 176 |
| 3 | 2,278 | 246 | 67 | 91 |

The evidence behind each row is kept in extra columns (`asvReadsInTree`, `asvShareOfTreeReads`,
`treesWithAsvInStand`, `treesSampledInStand`, `treesWithAsvRangewide`, `standsWithAsvRangewide`,
`sraRunAccessions`), so users can apply stricter rules. A filter of this kind measures how
repeatable a detection is, not how close the partnership is: widespread fungi pass it easily.

## Rebuilding the table

```
Rscript scripts/build_interactions.R
```

The script downloads the released inputs into `inputs/`, applies the filters, checks the output and
writes `interactions.tsv` and the tables in `summary/`. It needs R with `dplyr`, `tidyr`, `readr`
and `purrr`.

## Citation

Please cite both the data release and the study of the same trees:

Alarcón, J., Márquez, S., Teunisse, G., Mendoza, C., Meneses, C., Baldini, A., Parra, P., Zamora, P.,
Boehmwald, F., & Castro-Nallar, E. (2020). Sequences of endophytic fungal and bacterial communities
from *Araucaria araucana* in the Coastal and Andes mountain ranges, Chile. Microbiology Resource
Announcements, 9, e00544-20. https://doi.org/10.1128/MRA.00544-20

Castro-Nallar, E. (under review). Population history and adaptive divergence in *Araucaria araucana*. Trees, Forests and People. Code and data: https://doi.org/10.5281/zenodo.24357836

## License

CC BY 4.0.
