# Screening and source assignments

Run in a working copy of this directory with the Python environment in [Program discovery](../program_discovery/README.md). The historical Chinese registration fields and codes in `blueprint/audit/route.tsv` are join keys. Preserve their encoding and order.

1. Run `python -B screen_donor_coverage.py` with the registry disease table and reference release. It verifies the selection mask against `analysis_rows.npy` before checking donors, count availability and case or reference status. The lineage and cluster screens supply candidate projects to [specimen.py](../program_discovery/discovery/specimen.py).
2. Run `python -B blueprint/audit/coverage.py` for the historical project, bulk and single-cell audits. This requires the registry registration and QC tables, study harmonization database and registries, assay comparisons inventories, bulk comparison contrasts, program transfer control labels, cohort inventory therapy models and reference atlas analysis views. The registration audit and the donor screen have different denominators. family matching uses the resulting `sc.tsv` and `projects.tsv` to define excluded sources.
3. For paired analyses use `check_ibdverse_pairs.py`, `gland_pairs.py`, `immune_pairs.py` and `multiome_pairs.py` with the indexed study files. Set `HIMO_OBJECTS` to the local object directory if needed. The IBDome branch uses `ibdome_pairs.py`, `ibdome_pilot.py` and `ibdome_serum.py` in that order. The IBDverse pilot uses `ibdverse_program.py` then `ibdverse_sensitivity.py`. The pilots use earlier gene panels and remain exploratory.
4. `blueprint/checks/check_pilots.py` reconstructs the gingival candidates and therapy checks from the methylation and cohort inventory therapy inputs.

A donor match alone does not establish specimen identity or visit timing. Clinical and specimen files are external inputs. Historical planning workbooks and release packaging are excluded.
