# Power centers and planar signs on the same mesh

31 December 2026 · [TopoMT #198](https://git.uibcdf.org/MolI/topomt/issues/198#issuecomment-23344)
· [Owner selection](truxy_owner_receiving_2026_12_31.md)

**Decision.** Keep #13 in isolated BenchLab runs. Review the compact
center delivery in [T-Ruxy #19](https://git.uibcdf.org/MolI/truxy/issues/19)
first. The [planar sign change](https://git.uibcdf.org/MolI/truxy/issues/16)
stays separate. The [fresh replay](#fresh-process-replay) qualifies both
options independently in isolated experiments at 0.14 nm. A default or
packaging change needs repeatable whole-query benefit, an installable
candidate and the supported environment checks.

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

## Fresh process replay

The [nine independent runs](../evidence/truxy_factor_replay_2026_12_31.json)
use TopoMT `2323e312`, SciPy/Qhull and a single worker. Each process
uses copies of the pinned receiver and binaries, selected by digest
before any trial import. The probe is 0.14 nm. The [driver](../../devtools/benchlab/truxy_factor_replay.py)
checks the complete result against the archived control, including
all 14 normalized fields, request order, public registration, atom
membership and ordered dry rows. It also checks the raw DFND result,
public records, contextual spatial supports and parent links after
one trusted local pickle round trip. The
[input occurrence ID](../../topomt/topography/input_context.py)
is generated anew in each process. Compare this identity within
its own capture and reload.

For 5CNA the 858 wide supports and 93,028 ordered dry rows matched
in all three runs. Only #19 requested the compact bridge. It returned
6,956 full coordinates from 51,985 rows. The other two runs loaded
only their respective clipper. No provider defaults changed.

| Arm | Input (s) | Mesh (s) | Strict (s) | Projection (s) | Save and reload (s) | Sum of phases (s) | Peak KiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| #13 | 1.07 | 7.64 | 28.79 | 1.90 | 4.98 | 44.39 | 2,244,460 |
| #13 + #19 | 1.17 | 7.91 | 27.44 | 2.82 | 4.58 | 43.92 | 2,229,068 |
| #13 + #16 | 1.06 | 7.63 | 27.34 | 2.03 | 4.82 | 42.88 | 2,254,260 |

The sum includes native loading (under 0.002 s). Input includes
selection and radii. Mesh includes the network constructor. The
strict phase includes tracing of support requests and dry rows.
RSS includes verification and the reloaded object. The phase sum
excludes interpreter startup, staging and verification. In the same
column order by arm, 2PK4 took 4.41, 4.38 and 4.28 s, with 8,056
ordered dry rows in each run. The tied six-site control stayed
separate with no dry rows. Its phase sums were 0.80, 0.75 and 0.76 s.

**One observation per arm and case** supports correctness on these
cuts. For 5CNA the 1.35 s reduction in the strict phase under #19
shrinks to 0.43 s through projection. Earlier #16 results varied in
sign. Keep both experiments opt-in. Repeat in balanced order before
choosing a faster route. The combined and affine variants have no
fresh TopoMT timing here.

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

Use a fresh interpreter for each trial. The local replay uses the
three neighboring folders `truxy-owner-candidate-2026-12-31`,
`truxy-centers-receiving-2026-12-31` and
`truxy-cross-receiving-2026-12-31` from the same handoff.
Limit numerical threads to one, set `PYTHONHASHSEED=0` and use the
shared-host preflight before the first run. The measurements above
used Linux, Python 3.14.10, CPU 12 at idle priority, a 4.5 GiB address
space cap and 175 s per process. The fresh run order was #13, #19,
#16 for the small control and 5CNA, with #19 first on 2PK4.

```bash
python -m devtools.benchlab.truxy_factor_replay "$study/.." separated_gates 13
python -m devtools.benchlab.truxy_factor_replay "$study/.." separated_gates 13+19
python -m devtools.benchlab.truxy_factor_replay "$study/.." separated_gates 13+16
```

Repeat separately for `2pk4` and `5cna`. Compare the result hashes,
mesh, dry rows and native route counts. Each run checks its own
reload. Times and capture IDs vary.
