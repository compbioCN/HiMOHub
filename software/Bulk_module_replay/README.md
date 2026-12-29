# Bulk modules and atlas programs

Run python replay.py in the extracted directory with Python 3, NumPy, pandas and SciPy (with false_discovery_control). No network access is required. This script reconstructs the directional replication and conditional overlap tests from aggregate inputs. It does not rebuild clinical designs or gene modules from individual measurements.

The background table records the 1,500 genes considered in each training contrast. The weights table lists the module cores. The programs table lists the consensus genes in Supplementary Table 2. The effects table gives cohort-specific case effects and two-sided P values for each scoring scheme. Source blocks are separated within each disease and compartment. Different comparisons may use overlapping study sources and controls. Each test family is defined in Supplementary Methods. The ALL and trimmed overlaps use the original core and the core without its first-ranked gene, respectively.
