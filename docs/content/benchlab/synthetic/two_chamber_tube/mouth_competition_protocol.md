# Which opening closes first?

Keep the [registered search](adaptive_throat_protocol.md) unchanged.
Change only the four left terminal radii of the early
[moving throat](moving_throat.md) tube. The {download}`input <mouth_competition_v1.json>`
gives the offsets relative to the interior large ring. The largest
radius closes its plane first. At each ring plane the farthest point
from the nearest corner is the center. With corner offset $s=3/8$ nm,
the center passes a probe of radius $r$ past balls of radius $R$
exactly when $(R+r)^2 < 2s^2$. Require strict clearance throughout.

## Predictions before replay

Start at 0.215 nm. Keep the strict Python backend, one worker and the
same mesh within each sweep. Supply the graph search with the starting
query alone. Keep its interval tolerance of 2⁻²⁰ nm. Require one
connected component with two mouths at the lower endpoint in every case.

| Left radius minus interior radius (nm) | First event | Expected regions / openings at upper endpoint | Assign sides? |
| ---: | --- | ---: | --- |
| +2⁻¹⁰ | Left mouth closes | 1 / 1 | No |
| −2⁻¹⁰ | Interior closes | 2 / 2 | Yes |
| 0 | Both close together | 2 / 1 | No |
| −2⁻²⁵ | Interior closes just before the left mouth | 2 / 1 | No |

For the last pair of events, the fixed bisection grid starting at
0.215 and 0.430 nm jumps over the interval of separation with both
mouths open. Check a point inside it at 0.2178301 nm **only after**
the search. A missing mouth at the sampled upper endpoint does not
establish which event happened first.

## Acceptance

Check both endpoints independently, including abstentions. Require
the bracket to contain the first analytic threshold by exact squared
comparisons. Locate the five axial landmarks, every wet-region witness
and every hull patch witness with the all-atom reference. Require a
bijection of region owners and of openings with matching incidence.
The right mouth must remain open. Verify survival of both room centers
and their connectivity across the interior plane. At 0.220 nm require
two regions and one open end in all four cases. This later check cannot
change a selected probe or restore a missing label.

Accept a selected probe only in the resolved two-mouth split. Check
its surviving carrier sides against the construction plane and record
any losses separately. For any other outcome retain the probe history
and the unresolved status with no assignment or cut. Record the
fingerprints of the protocol, models, search and query results. Discuss
a discrepancy before changing the estimator or any public behaviour.
