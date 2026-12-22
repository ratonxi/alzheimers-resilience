# Count-file exception

22 December 2026 UTC, after the [initial plan](PLAN.md) and before producing any scores or target estimates. The first parser stopped while reading the public count matrix. One of its 61,544 gene rows, ENSG00000145362.21, contains empty strings in all 18 count fields. We checked every field. The other 61,543 rows have nonnegative integer counts.

Use all 61,543 measured rows in each depth calculation. Omit the unmeasured row from the numerator if applicable. Retain every measured zero. The reader checks for exactly this exception on the pinned version and fails on other missing counts. We cannot recover the missing values from this matrix. Any effect on library-size normalization remains unknown.

## Symbol coverage

The second reader stopped on the annotation check before any scores or target changes were computed. The UCSC GENCODE v44 table gives five distinct stable IDs for each of HSPA1A and HSPA1B. The [planned](PLAN.md) one-to-one rule therefore omits both context markers and 17 signature names. VGF and SCG2 each have one ID. The row with fully missing counts maps to ANK2, outside this panel.

Keep the primary analysis on the strict UCSC mapping. For an additional sensitivity analysis, use the same release's comprehensive chromosome GTF from GENCODE. Require uniqueness there and in the matrix. Recalculate the original panel from the common annotated IDs and check whether all original estimates can be recovered. Separately report coverage, the score on the GTF mapping and any of the two context genes uniquely recoverable on this scope. Do not select among duplicate IDs by expression. This annotation sensitivity check was added after examining mapping coverage.
