# Screening and source assignments

Run in a working copy of this directory with the Python environment in [Step 9](../HiMOHub_step9/README.md). The historical Chinese registration fields and codes in `blueprint/audit/route.tsv` are join keys. Preserve their encoding and order.

1. Run `python -B screen_donor_coverage.py` with the Phase 1 disease table and Step 8 release. It verifies the selection mask against `analysis_rows.npy` before checking donors, count availability and case or reference status. The lineage and cluster screens supply candidate projects to [specimen.py](../HiMOHub_step9/discovery/specimen.py).
2. Run `python -B blueprint/audit/coverage.py` for the historical project, bulk and single-cell audits. This requires the Phase 1 registration and QC tables, Phase 3 final database and registries, Steps 3–4 inventories, Step 5 contrasts, Step 6 control labels, Step 7 therapy models and Step 8 analysis views. The registration audit and the donor screen have different denominators. Step 10 uses the resulting `sc.tsv` and `projects.tsv` to define excluded sources.
3. For paired analyses use `check_ibdverse_pairs.py`, `gland_pairs.py`, `immune_pairs.py` and `multiome_pairs.py` with the indexed study files. Set `HIMO_OBJECTS` to the local object directory if needed. The IBDome branch uses `ibdome_pairs.py`, `ibdome_pilot.py` and `ibdome_serum.py` in that order. The IBDverse pilot uses `ibdverse_program.py` then `ibdverse_sensitivity.py`. The pilots use earlier gene panels and remain exploratory.
4. `blueprint/checks/check_pilots.py` reconstructs the gingival candidates and therapy checks from the methylation and Step 7 therapy inputs.

A donor match alone does not establish specimen identity or visit timing. Clinical and specimen files are external inputs. Historical planning workbooks and release packaging are excluded.
