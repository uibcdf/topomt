# Which parts accompany the measured course?

The [witnessed chain](sections.md) followed the cleft course
across the cuts. The additional cut left a clear slice of the
cleft prism unassigned. That slice still connects across the
section to the measured course. The new comparison follows the
connected free patch of the whole transverse section at several
positions in each interval.

## Find the part beyond the artificial cut

At each station, select the free section patch that contains
the measured course. Find which parts of the finite partition
intersect that patch. Each positive-area intersection has a
free witness inside its assigned sector. Check the witnesses
against all atoms. Sections can reach across a subdivision of
the arm even when the course stays on the other side.

This experiment uses the original four-plane and refined
six-plane layouts at 1.25 Å. In each longitudinal slab we
compare two station sets. The first has three stations at
fractions 1/16, 1/2 and 15/16. The second has four at
fractions 1/8, 3/8, 5/8 and 7/8.

For each set we first record every part seen in any of its
sections. The stricter rule adds only parts seen in all sampled
sections of their slab. We then follow only the verified
portals between eligible parts and retain the support connected
to the original course. The measured course itself has
independent all-atom route evidence.

## The cleft prism is recovered at both sampling scales

The transverse section below contains the course station and a
free witness on each side of the artificial cut. Both witnesses
belong to the same connected free patch. The original chain
missed the hatched slice in the six-plane layout.

```{figure} transverse_support.png
:alt: Transverse view of the narrow arm at minus 11.67 Å. A dashed vertical cut crosses the clear reference rectangle. The previously omitted slice is hatched on its right. The station on the course and the two free part witnesses lie within the same connected section.

The grey area is excluded to the probe center. The outlined
rectangle is the independently verified cleft prism at this
station. The cut divides it into two pieces without an obstacle
across the section.
```

| Support rule | Cleft prism, four planes (%) | Cleft prism, six planes (%) | Far end included in the groove (Å³) |
| --- | ---: | ---: | ---: |
| Witnessed course | 100.00 | 90.74 | 0 in both layouts |
| A part appears in at least one sampled section | 100.00 | 100.00 | 19.17 in three of the four trials |
| A part appears at every sampled section of its slab | 100.00 | 100.00 | 0 in all four trials |

The last rule gives the same volume totals in both layouts
and with both station sets. The cleft accounts for 21.02% of the
parent and the groove for 55.84%. The selected volumes are
disjoint and 23.14% of the parent stays outside them. The groove
recovers 86.67% of its reference prism in all trials. The rest
extends past the longitudinal end of its measured run.

The near-elbow section can reach the far end of the narrow arm.
That distant part is absent at the later groove stations, so the
stricter test keeps it outside the groove. Requiring repeated
section membership also recovers the clear side of the cleft
that the course never enters directly. The recovered prism and
the rejected far end give two independent controls for the next
geometry. The observed agreement applies to these finite
samples and volume partitions.

## Reproduce the comparison

The experiment uses the strict Python partition kernel with
SciPy/Qhull and one worker. It preserves the captured wet and
dry graphs and reproduces the previous coarse sector volumes
and opening incidence. The receipts include the exact
stations, patch witnesses, selected parts and probe-center
volumes.

- {download}`Four-plane transverse support <transverse_coarse_v1.json.gz>`
- {download}`Six-plane transverse support <transverse_refined_v1.json.gz>`

```bash
python -m devtools.benchlab.bent_trench_transverse_support "$out/transverse_coarse_v1.json.gz"
python -m devtools.benchlab.bent_trench_transverse_support "$out/transverse_refined_v1.json.gz" --layout refined
python -m devtools.benchlab.plot_bent_trench_transverse_support \
    "$out/transverse_refined_v1.json.gz" "$out/transverse_support.png"
```

```{toctree}
:hidden:

extent
```
