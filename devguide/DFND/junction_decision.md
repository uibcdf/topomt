# Accept a bounded junction result from the registered panel

21 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179) ·
[BenchLab comparison](../../docs/content/benchlab/synthetic/branched_tube_y/junction_decision.md).

The [frozen protocol](../../docs/content/benchlab/synthetic/branched_tube_y/junction_decision_protocol.md)
compares the existing captures by one ordered set of decisions. The
[selector](../../devtools/benchlab/junction_decision.py) admits a point
only when a checked candidate from the same method has direct
three-arm incidence and contains that point. It prioritizes deep then
shallow wall fits, followed by turning routes at the lower then higher
chord budget. It keeps every distinct cut in the selected method that
contains the point and satisfies the incidence gate. It tests the
common parts with the union of the admitted blocked portals in place.
The construction point is used to score the chosen locations and the
retained cuts.

The [replay](../../devtools/benchlab/junction_decision_study.py) matches
model, result, wet and dry capture identities and independent
certificates before reusing geometry. It runs fresh wall approach
checks on the north dogleg and the larger west dogleg, and calculates
volumes for the two Y captures in the verified shared arrangements.
It reruns the strict graph on the four-mouth and two-mouth controls.
The paired volumes and section interventions are independently checked
records with the same physical captures. This panel was already
studied when the rule was frozen. Its qualification is scoped to
these captures and the declared physical tests.

## Acceptance and remaining scope

| Decision | Result | Scope |
| --- | --- | --- |
| Localize and delimit a single junction with three original exterior mouths | Accepted on five captures | All pass their independent location thresholds and all retained cuts have correct arm incidence. Each has one connected common extent. Multiple admissible boundaries remain. |
| Distinguish one degree-four crossing from two degree-three junctions | Accepted for native topology and support on the matched pair | The first valid detour-band width recovers the reference arms and the linked pair retains the connector. Whole-region spatial assignment disagrees with the clipped physical roles by 4.169 Å³ on the crossing and 3.671 Å³ on the paired case at the selected widths. The inferred physical extents remain unresolved. |
| Distinguish a blind attachment from a returning bypass with only two exterior mouths | Accepted on the stated interventions | The single blind attachment is graph-supported. The returning bypass passes after the supplied main-route section is blocked. Automatic extent and localization of both return roots remain open. |
| Abstain on the matched two-mouth bend | Accepted | The exterior-fork rule preserves the original two mouths without assigning a three-mouth junction. |

The five three-mouth captures support a bounded result on an existing
parent with the verified arm destinations, the connected common volume
and a declared family of boundaries. This is the scope available to
the stage 6 review. The two unresolved spatial tasks in #179 are
physical cuts for multiple junctions and localization and delimitation
of interior branch roots. They can reuse the existing paired and
side-arm fixtures. Typed registration of a separate subordinate
feature remains part of the public relation review under #37 and #38.

## Reproduce the panel

Use `MolI_dev@3.14`, SciPy/Qhull and one worker per process. Write
the six replay files to a disposable directory. These certificate paths
are already managed in the shared BenchLab area.

```bash
D=/fast_data_2/MolI/topomt/local_data/benchlab
run=devtools.benchlab.junction_decision_study
scratch=$(mktemp -d)
python -m "$run" y235 "$scratch/y235.json.gz" \
    --certificate "$D/boundary-alternatives-2026-12-21/branched_tube_y_2_35_certificate.json"
python -m "$run" y240 "$scratch/y240.json.gz" \
    --certificate "$D/catalog-topology-2026-12-05/branched_tube_y/2_4/certificate.json"
python -m "$run" dogleg "$scratch/dogleg.json.gz" \
    --certificate "$D/corridor-core-2026-12-21/dogleg.certificate.json"
python -m "$run" north_dogleg "$scratch/north_dogleg.json.gz" \
    --certificate "$D/turning-routes-2026-12-21/north_dogleg.proof.json"
python -m "$run" dogleg_larger "$scratch/dogleg_larger.json.gz" \
    --certificate "$D/turning-routes-2026-12-21/dogleg_larger.proof.json"
python -m "$run" controls "$scratch/controls.json.gz"
python -m "$run" panel junction_decision_v1.json.gz --replays "$scratch"
```

Add `--backend rust` to the six capture commands with the local clipping
companion available. Both captures use the SciPy/Qhull triangulation.
The two assembled panel archives are byte-identical. The Rust clipping
companion used here has SHA-256
`98845a5d6b683b3c969d9353f1141c8fb5bcce01e2d10bc9d90d6704264db3c2`.
The two Y volume replays take roughly 157–165 s per
capture and about 323,000 KiB peak RSS. The three dogleg replays take
5–10 s each and the other five controls share one 4 s run on Ixtlilton.
The complete suite and Python-version matrix remain in the regular
validation checkpoint.

The [panel archive](../../docs/content/benchlab/synthetic/branched_tube_y/junction_decision_v1.json.gz)
has SHA-256 `3f461fe9a32b8c5463c276cbc72cd9d16e89eb7ffe82a01288cc1b12283c5926`.

The [spatial follow-up](inferred_junction_boundaries.md) resolves the
paired and crossing extents at stated cut offsets. This panel retains
its original graph-only measurements of those two cases.
