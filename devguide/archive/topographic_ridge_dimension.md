---
summary: The two catalogue entries for ridge gave a crest line the dimensions of a convex patch.
issue: https://git.uibcdf.org/MolI/topomt/issues/177
status: resolved
opened: 2026-12-05
closed: 2026-12-05
severity: low
verification: measured
area: [topography, registry]
guard: tests/test_reading_topography.py::test_ridge_line_and_regional_crest_have_distinct_catalogue_dimensions
normative:
blocked_by: []
supersedes: []
---

# Catalogue dimension of a ridge

Constructing `BaseFeature(feature_type='ridge')` returned `('convexity', 2)` because the later entry overwrote the boundary mapping. The accepted [native catalogue](../DFND/feature_catalog.md) distinguishes the crest line from the regional crest patch. The regression exercises both public constructions. Detector availability and the dry graph are independent of this classification.

The unique boundary entry now yields dimension 1 for `ridge`. The regional `ridge_cap` remains convex and has dimension 2. Both cases passed the public construction test.
