# Power centers and planar signs on the same mesh

31 December 2026 · [TopoMT #198](https://git.uibcdf.org/MolI/topomt/issues/198#issuecomment-23344)
· [Owner selection](truxy_owner_receiving_2026_12_31.md)

**Decision.** Keep #13 in isolated BenchLab runs. Review the compact
center delivery in [T-Ruxy #19](https://git.uibcdf.org/MolI/truxy/issues/19)
first. The [planar sign change](https://git.uibcdf.org/MolI/truxy/issues/16)
stays separate. This review accepts the archived equivalence for the
specified inputs. A default or packaging change needs a fresh full-path
measurement with preparation and trusted reload.

## What TopoMT independently verified

The [receiver](../../devtools/benchlab/truxy_factor_review.py) verifies
the fixed supplier manifest and reads the JSON files without loading
any supplier extension. The [receipt](../evidence/truxy_factor_review_2026_12_31.json)
binds each of the 32 measured runs to a same-input, same-mesh control.
Seven cuts include separated gates at 0.140, 0.141 and 0.142 nm,
2PK4 at 0.14, 0.15 and 0.16 nm, and 5CNA at 0.14 nm. Every alternative
matches the full comparison record at its cut, including the requests
in order. At 5CNA, #13 processes the expected 289 edges, 561 triangles
and 8 tetrahedra via the wide route. With #19 only 6,956 of 51,985
rows require complete coordinates.

At 0.14 nm, all three cases also match TopoMT's earlier
[SciPy/Qhull molecular controls](truxy_cpu_public_readback_2026_12_30.md)
on the input, 14 normalized fields, dry rows in native order, registry
order, public IDs by support and source atom membership. There are
0, 8,056 and 93,028 dry rows respectively. The molecular constructor
selects atoms and applies the radius model. The array constructor records
supplied sites and radii. Rebuilding both substrate keys from the same
prepared atoms reproduces each result key with its own configuration.
The supplier records omit the source occurrence hash. The comparison
keeps the full result key within each route and leaves cross-route
occurrence identity untested.

## Cost reported by the supplier

The times below are medians of **two** observations on 5CNA, one worker,
SciPy mesh already built, TopoMT `e7756dbd`. The paired order was reversed
on the second observation. Peak RSS is the process high-water mark.
Adjacent arms share a process, so the peaks do not isolate allocation
cost. The instrumented profile is excluded.

| Fixed #13 plus | Strict query (s) | Through public projection (s) | Peak RSS (KiB) |
| --- | ---: | ---: | ---: |
| Baseline | 33.91 | 36.56 | 1,489,866 |
| #19 | 31.48 | 34.02 | 1,476,162 |
| #16 | 33.86 | 36.62 | 1,500,830 |
| #19 and #16 | 29.38 | 32.01 | 1,484,748 |

The #19 arm finished earlier in both pairs. #16 alone gave one shorter
and one longer run. Check each change independently with fresh processes
and a saved result before interpreting the combined measurement.

## Reproduction on Ixtlilton

The T-Ruxy team owns the shared trial pending reception or review on
15 January 2027. The [offline tests](../../devtools/tests/test_truxy_factor_review.py)
need only the committed records. To repeat the independent check, use
the prepared local 5CNA source and `MolI_dev@3.14` with one numerical thread.

```bash
study=/fast_data_2/MolI/topomt/local_data/benchlab/truxy-factor-2026-12-31
python -m devtools.benchlab.truxy_factor_review "$study" |
    cmp - devguide/evidence/truxy_factor_review_2026_12_31.json
```
