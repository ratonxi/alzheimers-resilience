# Count-file exception

22 December 2026 UTC, after the [initial plan](PLAN.md) and before producing any scores or target estimates. The first parser stopped while reading the public count matrix. One of its 61,544 gene rows, ENSG00000145362.21, contains empty strings in all 18 count fields. We checked every field. The other 61,543 rows have nonnegative integer counts.

Use all 61,543 measured rows in each depth calculation. Omit the unmeasured row from the numerator if applicable. Retain every measured zero. The reader checks for exactly this exception on the pinned version and fails on other missing counts. We cannot recover the missing values from this matrix. Any effect on library-size normalization remains unknown.
