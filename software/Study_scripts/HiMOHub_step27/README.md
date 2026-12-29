# Final program names and cellular landscape

[landscape/catalog.tsv](landscape/catalog.tsv) gives the ordered 85-program dictionary. The historical `PF036` label was revised to **CHI3L2-associated response** with short name **CHI3L2 response**. Gene membership is unchanged. Join by `signature` across versions.

The supplied Step 8 lineage key, Step 10 cluster scores and coverage, Step 13 plate index, disease recurrence, bulk replication and pan-program tables, and the aggregate 258-cluster key in `portal/derived` are sufficient to redraw the landscape. Use the [Step 13 environment](../HiMOHub_step13/README.md), including licensed Arial. In a writable copy of `software/Study_scripts` run the following commands.

```bash
source HiMOHub_step27/env.sh
python -B HiMOHub_step27/landscape/map.py
```

The script refreshes the catalogue and aggregate tables, then exports `release/Program_landscape.pdf`, PNG and XLSX. It checks the 23,031,807-profile denominator, weights subtype means by measured counts and orders programs using hierarchical clustering of standardized lineage scores. The standalone [program verification](../HiMOHub_step13/README.md) needs no plotting system or fonts.
