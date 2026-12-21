# Infer roots and delimit a side arm on a straight through corridor

21 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179) ·
[BenchLab](../../docs/content/benchlab/synthetic/channel_with_blind_side_arm/inferred_roots.md).

The [registered protocol](../../docs/content/benchlab/synthetic/channel_with_blind_side_arm/inferred_roots_protocol.md)
uses the two original mouths of the strict parent. A checked main
segment must continue along both deepest wall-centered approach
directions. The native wet witnesses then select the direction of
largest lateral excursion among hull normals perpendicular to this
axis. An excursion below two probe radii supplies no side candidate.
Freeze the direction and sample between one probe radius and half
the observed lateral excursion at half-probe steps.

On a sampled section, require each candidate aperture to lie in the
parent channel. Check a clearance segment from its section centroid
to the main segment. Reproduce the connected patches with the
independent rational section checker. A candidate partition must
leave one through piece with both original mouths and one mouthless
piece holding all farthest witnesses. The blocked portals of each
selected patch must connect those same two pieces. The sum of the
positive patch areas determines the contenders. Retain every
candidate whose interval can attain the minimum. The
[implementation](../../devtools/benchlab/inferred_side_roots.py)
freezes the result before evaluating the independent construction.

## Acceptance on the five controls

The left blind root, the two returning roots and the right root
after filling the left gate all coincide exactly with their
independent coordinates. The two-gate result certifies a connection
across either aperture to the same side piece and the same through
piece. The separate winding proof remains the evidence for a
noncontractible loop about its specified axis. On the fully blocked
control the original channel has no side excursion and the distal
position remains in a separate registered void. The matched bend
gives unresolved main-axis evidence and no side-root proposal.

At one probe radius the aperture centroid fails the projected
segment check. At 1.5, 2 and 2.5 radii the valid sections preserve
the respective attachment counts. The sampled minimum is the last
sample, 2.34375 Å from the main axis. The per-gate area there is
0.427011 Å² and the total is 0.854022 Å² in the returning channel.
These bounds order the measured candidates. An absolute minimum
across unsampled sections or other lateral directions remains
unresolved.

Re-measure the selected cut and the registered plane together.
The inferred one-gate piece contains the 7.497882 Å³ reference
piece plus 0.065117 Å³. The inferred two-gate piece contains the
10.127361 Å³ reference piece plus 0.130233 Å³. Preserve the other
admitted apertures and the reason for rejecting the closest sample.
This is a volume for the side arm and a checked section for each
root at a specified scale. Transfer to curved main corridors or an
unresolved hull direction remains open.

## Replay

Use `MolI_dev@3.14` and one worker per capture. For example

```bash
python -m devtools.benchlab.inferred_side_roots blind blind.json.gz
python -m devtools.benchlab.inferred_side_roots rejoined rejoined.json.gz
```

The other case names are `blind_left_blocked`,
`rejoined_left_blocked` and `bend`. The command builds the full-hull
certificate from the atomic fixture, verifies its identity with
the original side-arm reference and rechecks the new sections.
Use `--certificate PATH` to reuse that exact evidence and
`--backend rust` to replay with the local clipping companion.

The certificates for the four gate states rebuild in 23–25 s
each. With those certificates the three positive replays took
14–16 s each on Ixtlilton, and the two controls took 6–8 s.
Peak RSS stayed below 186,000 KiB for the replays. Strict Python
and Rust produced byte-identical archives on all five inputs
using their shared SciPy/Qhull triangulation. The Rust companion
SHA-256 was
`98845a5d6b683b3c969d9353f1141c8fb5bcce01e2d10bc9d90d6704264db3c2`.
The complete test suite and support matrix remain with the regular
validation checkpoint.

| Replay | SHA-256 |
| --- | --- |
| [Blind](../../docs/content/benchlab/synthetic/channel_with_blind_side_arm/inferred_roots_v1.json.gz) | `7908848439b52cb26c15fc0f401da21407188aec7eee30775c5915769f2bc0ca` |
| [Both gates filled](../../docs/content/benchlab/synthetic/channel_with_blind_side_arm/inferred_roots_closed_v1.json.gz) | `548560db914a1c67f5299c28c5bce91d6b67bba84e23709d580b7840ba60383e` |
| [Returning](../../docs/content/benchlab/synthetic/channel_with_rejoining_side_arm/inferred_roots_v1.json.gz) | `a14d69a5fae9520a7926f2fdc1777901f5dc1f89a953b43875176656ac0feb2e` |
| [Left gate filled](../../docs/content/benchlab/synthetic/channel_with_rejoining_side_arm/inferred_roots_left_closed_v1.json.gz) | `759b242c61da161968a13b1950f96eff785fb0286ef0f8213f5c03abd90d2bfc` |
| [Matched bend](../../docs/content/benchlab/synthetic/matched_lattice_bend/inferred_side_roots_v1.json.gz) | `262eab4c57d0efdd85532eb5099f8a5def5e2d182ce399b0cc7facad21204c59` |
