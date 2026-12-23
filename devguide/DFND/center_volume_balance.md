# Center volume by access to the exterior

**Step 2b · 17 December 2026 · [#37](https://git.uibcdf.org/MolI/topomt/issues/37),
[#178](https://git.uibcdf.org/MolI/topomt/issues/178) and
[#194](https://git.uibcdf.org/MolI/topomt/issues/194).** Starting commit
`dd9812ae`. Follow the [two physical balances](wet_feature_delivery.md#2b-measure-the-selected-support)
with a fixed atomic model, selection and center hull.

## Acceptance protocol

Use strict `shared_faces` results. Integrate each local free region once,
before applying any size filter. Require positive outward intervals of
width at most 1e-12 nm³ on positive results after binary64 conversion.
Require exact zero for a verified empty class. A wider interval retains
its bounds without an estimate. Require every balance residual against
the independent controls to include zero within 1e-12 nm³ total width.
Do not interpret an unresolved measurement as a pass.

* Replay all seven [archived cuts](../../docs/content/benchlab/synthetic/shell_with_opening/artifacts/access_volumes_v1/curve.json)
  of the opened shell, SHA-256
  `51cf02151f55f1a6da60a8d8d513a71feb3c1083d97ae2553874b0aa9722fc72`.
  Match fit, ocean and enclosed volumes separately. Each full-hull
  result must also overlap the sum of both fixed half-hull values.
  Replay the validator volume receipts at 1.4, 3.0 and 5.0 Å.
  Recover the escape path at 2.00 Å and the 218 covering leaves on
  128 hull facets at 2.02 Å. Retain the
  [continuous lower bound](feature_and_motif_development_plan.md#enclosed-volume-across-probe-radii)
  above 9.82 Å³ through 2.99 Å.
* For the closed shell replay the validator controls at 0.05, 0.20,
  1.40 and 5.00 Å. Require one component with 13 physical exits at
  the first probe, then one enclosed component at the next two,
  then no fit. Use the original model at each radius. Do not exchange
  the archived ball radius for the slightly different molecular radius.
* In the [molecular selection](notebook_laboratory_checkpoint.md#two-shells-and-a-reporting-filter)
  at 1.4 Å check the independent topology on the received radii.
  Bound any volume change from the ball model by the sum of the
  changes of complete expanded spheres. Compare the registered
  result with the same query at a reporting cutoff of 23 carriers.
  Test the exact cutoff, a renamed feature, both network backends,
  non-default unit settings, attribution and inconsistent records on
  small controls. Keep each component's identity, region IDs, physical
  opening IDs and reason for suppression.
* Check a mixed five-atom system independently. At four alternating
  corners of the cube with coordinates ±1 nm add a fifth site at
  $(-3,-3,-3)$ nm opposite $(1,1,1)$. Use atomic radius $19/16$ nm
  and probe $1/2$ nm. Expect a sealed regular tetrahedron and a
  second component with one exit. Check the sum against the validator
  on the entire hull. Also exercise both split carriers of the gates.
* On the [regular tetrahedron](feature_wall_areas.md#additional-moving-wall-protocol)
  extend the wall balance to 1.20, 1.35, 1.36, 1.40, 1.50, 1.54,
  1.55 and 1.70 Å. Compare expanded-sphere area to an independent
  angular construction at each occupied sample. Require overlap and
  1e-12 nm² maximum width. Compare the loss of total fit volume across
  each successive pair to the analytic integral, including both the
  loss of ocean access and loss of fit. Use the actual binary inputs.

Run serially on one low-priority CPU with one numerical thread,
4 GiB address space, 120 CPU seconds and 135 elapsed seconds per
process. Split costly controls into independent invocations. Stop
for review if a scientific discrepancy appears.

## Reading a live result

Call `topo.get_center_volume_balance()` on the original captured
`shared_faces` result. The [reader](../../topomt/dfnd/volume_balance.py)
checks ownership of regions, hull passages and openings against the
native wet records. The opening ID and the external link ID use
different namespaces. Match external link keys by component and keep
the physical opening IDs in the result. Count no exterior volume
outside the atomic-center hull itself.

A tetrahedron can have siblings belonging to several components.
Visit each wet tetrahedron once, resolve all its local regions by
[exact power-cell integration](feature_center_volume.md#implementation-and-arithmetic)
and sum the unrounded bounds. `fit` uses all regions. `ocean` sums
each component with at least one opening. `enclosed` sums the rest.
The three totals share the same inputs, so their arithmetic agreement
alone is insufficient to validate the method. Compare them with the
external checks below.

Components retain their keys, region IDs and physical opening IDs
whether registered or hidden. The reader returns the current
`feature_id` after a rename. A component with fewer distinct carrier
tetrahedra than `min_size` records `below_min_size`. An eligible
component with no current registry entry records `unregistered`.
The latter includes a user removing a parent after the query.
An empty registry with no retained graph cannot supply a balance.
This readout leaves the original registry and detection policy intact.
The [example](../../docs/content/user/reading_topography.md#how-much-space-can-the-probe-reach-from-outside)
and [tests](../../tests/test_center_volume_balance.py) cover the cutoff,
two owners of a single carrier, a mixed open and enclosed system and
the four unregistered exits of the regular tetrahedron.

The [well volume partition](../../docs/content/benchlab/synthetic/matched_well_collar/volume_partition.md)
combines these one-radius public readouts with the checked radius
tree. Each result retains a fixed starting feature and uses the
volumes of its descendants. An unrelated void that remains at a
larger radius contributes nothing to a selected void that has lost
fit.

## Shell results

All eleven ball profiles passed the [replay tests](../../tests/test_shell_volume_balance.py).
The following table uses Å for radius and Å³ for all volumes. The
seven opened-shell points reproduce the [existing curves](../../docs/content/benchlab/synthetic/shell_with_opening/access_volumes.ipynb).
Those study cuts classify access before intersecting with each fixed
half-hull. The runtime measurement uses the complete hull only.

| Shell | Probe | Physical openings | Fit | Ocean | Enclosed |
| --- | ---: | ---: | ---: | ---: | ---: |
| Closed | 0.05 | 13 | 391.781717 | 391.781717 | 0 |
| Closed | 0.20 | 0 | 343.932389 | 0 | 343.932389 |
| Closed | 1.40 | 0 | 113.003533 | 0 | 113.003533 |
| Closed | 5.00 | 0 | 0 | 0 | 0 |
| With opening | 1.40 | 1 | 119.933998 | 119.933998 | 0 |
| With opening | 1.80 | 1 | 74.912511 | 74.912511 | 0 |
| With opening | 2.00 | 1 | 57.530760 | 57.530760 | 0 |
| With opening | 2.02 | 0 | 55.975469 | 0 | 55.975469 |
| With opening | 3.00 | 0 | 9.828430 | 0 | 9.828430 |
| With opening | 4.00 | 0 | 0.071580 | 0 | 0.071580 |
| With opening | 5.00 | 0 | 0 | 0 | 0 |

The independent validator receipts cover all four closed-shell
profiles and 1.40, 3.00 and 5.00 Å in the opened shell. At the
additional four probes we checked the archived study integrals
and the two half-hulls. These integrals and the reader both rely
on power geometry. The path and the hull cover give separate
access evidence. The closure threshold remains bracketed between
2.00 and 2.02 Å. All 218 leaves of the 128-facet cover pass at
2.02 Å. Monotone loss of free space and the volume receipt at
3.00 Å give more than 9.82 Å³ enclosed throughout 2.02–2.99 Å.
The continuum statement uses that proof, independently of the plot.

The three molecular runs at 1.40 Å also pass. Retain the original
72 or 66 source positions with parent indices 0–71 or 6–71 and
the molecular carbon radius. Recheck the exact topology on this
model. Since the expanded balls grow slightly from the archived
model, the sum of their complete volume increases gives a conservative
upper bound on lost free space. The residuals agree within this
bound and the protocol width. On the opened shell 22 carriers retain
the pocket at cutoff 22 and hide it at 23 without removing its
contribution to the ocean volume.

## Wall integral through enclosure

The [analytic test](../../tests/test_feature_moving_wall.py) uses
the full-precision regular tetrahedron from the [earlier study](feature_wall_areas.md#additional-moving-wall-protocol).
Let $d$ be half the edge, $s$ the expanded radius and $b=\arctan(1/\sqrt2)$
half the internal dihedral angle. This continuation starts at $s>d$.
Partition the spherical sector at each vertex into six symmetric
wedges. Choose a nearest edge as polar axis. In one wedge the azimuth
$\phi$ ranges from the adjacent face at zero to $b$. Equating the
direction cosines for two neighboring edges gives the limiting polar
angle $\alpha$ with $\cot\alpha=\sqrt3\cos\phi$. Along the sphere,
the edge bisector imposes the upper direction cosine $d/s$. Write

$$
c(\phi)=\frac{\sqrt3\cos\phi}{\sqrt{1+3\cos^2\phi}},\qquad
F(\phi)=\arcsin\left(\frac{\sqrt3}{2}\sin\phi\right).
$$

Then $F'=c$ and $F(b)=\pi/6$. The integral of the positive part of
$d/s-c(\phi)$ starts at $a=\arctan y$, where
$y^2=\min(1/2,\max(0,3s^2/d^2-4))$. The lower limit first moves
when three adjacent expanded spheres meet. The interval disappears
when $a=b$. Summing all 24 wedges gives

$$
W(s)=24\left[ds(b-a)-s^2(\pi/6-F(a))\right].
$$

A continuous primitive across both transitions is

$$
J(s)=24\left[\frac{ds^2}{2}(b-a)
-\frac{s^3}{3}(\pi/6-F(a))
+\frac{d^3}{6}(a+y/3)\right].
$$

In the moving interval $c(a)=d/s$ and
$s^2=d^2(1+\sec^2 a/3)$. Thus the derivative of the last term
cancels both moving-limit terms. Outside that interval $a$ is
constant. The test evaluates $F(a)$ using
$\tan^2 F(a)=3y^2/(4+y^2)$ and independent rational intervals.
No numerical quadrature or extrapolation across sealing is needed.

| Probe (Å) | Fit (Å³) | Wall (Å²) | Access |
| ---: | ---: | ---: | --- |
| 1.20 | 0.918451 | 7.835901 | Four exits |
| 1.35 | 0.136783 | 2.492091 | Four exits |
| 1.36 | 0.113742 | 2.115751 | Enclosed |
| 1.40 | 0.050841 | 1.130165 | Enclosed |
| 1.50 | 0.001372 | 0.091752 | Enclosed |
| 1.54 | 0.000002412 | 0.001300 | Enclosed |
| 1.55 and 1.70 | 0 | 0 | No fit |

The four site areas and their sum matched at every occupied probe.
All eight remaining-volume residuals and seven successive losses
against $J$ contain zero within widths below $1.36\times10^{-19}$
nm³. The wall vanishes after the final loss of fit. This analytic
result is specific to the ideal symmetric geometry. The rounded
PDB measurements in the [earlier wall table](feature_wall_areas.md#results)
belong to their own model.

## Cost and reproduction

On 17 December 2026, we timed one first call to
`topo.get_center_volume_balance()` on each of two already captured
1.4 Å results. Build the Python graph with `native_result` from
`devtools.benchlab.probe_access_volumes` and wrap it with
`_topography_from_dfnd_result` before starting the clock. Both
models come from the original validator retry in the shell tests.
We used Python 3.14.10 in `MolI_dev@3.14` on one low-priority
Xeon E5-2630 v4 CPU on Ixtlilton.

| Ball model | Profile | Local regions | Elapsed time (s) |
| --- | ---: | ---: | ---: |
| `shell_with_opening` | 0 | 22 | 14.093 |
| `closed_shell` | 2 | 15 | 14.487 |

The single process took 31.22 s including setup and peaked at
151060 KiB RSS. The integration runs on demand in Python even
when the graph was built in Rust. These two observations give a
cost for these controls only. They do not estimate protein
throughput or the cost of building the graph.

With the local Rust companion built offline and available to the
source checkout, the following six serial groups passed 4, 8, 3,
19, 36 and 18 tests respectively (88 total).

```bash
python -m pytest --noconftest --receptor=llm tests/test_shell_volume_balance.py -k 'closed_shell and not molecular'
python -m pytest --noconftest --receptor=llm tests/test_shell_volume_balance.py -k 'opened_shell_curve or interval_has'
python -m pytest --noconftest --receptor=llm tests/test_shell_volume_balance.py -k molecular
python -m pytest --noconftest --receptor=llm tests/test_center_volume_balance.py tests/test_feature_moving_wall.py tests/test_reading_topography.py
python -m pytest --noconftest --receptor=llm tests/test_dfnd_documentation.py tests/test_probe_access_volumes.py tests/test_feature_depth_profile.py
python -m pytest --noconftest --receptor=llm tests/test_comparative_findings.py tests/test_reporting_protocol.py tests/test_public_projection_audit.py
```

The local checks also include targeted mypy, Ruff, the two offline
registers and a serial Sphinx HTML build with warnings as errors and
notebook execution disabled. Full-suite, installed-package and
platform qualification remain for the regular validation checkpoint.
