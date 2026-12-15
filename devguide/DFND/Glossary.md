# Delaunay Flow Network Decomposition (DFND): Glossary

A quick reference for the terminology used in the DFND module.

## Components, motifs and features

A **component** is a connected part of a native network. It has graph membership and a spatial representation. A **motif** describes substructure on that component. An admitted **topographic feature** has an ID in the public registry. DFND can promote regional findings and selected boundaries. Some candidates remain native observations. See the [object model](object_model.md) and [feature map](../../docs/content/user/feature_hierarchy_doc.md).

## Graph elements

*   **Carrier tetrahedron:** a mesh cell defined by four source atoms.
*   **Node and edge:** the local-capacity graph joins admitted tetrahedra through qualifying shared faces. The shared-face graph joins connected free regions through their common free face patches. One cell can support several nodes.

*   **OCEAN / Root (-1):** The virtual exterior node of the DFND graph. It
    represents the infinite solvent region outside the convex hull and is wet
    by definition. It is not a Delaunay tetrahedron, has no finite geometry,
    has no `R_residence`, has no volume, and cannot be `COAST`.

## Tetrahedron States

The capacity and gate tests below describe `local_capacity`. Under
`shared_faces` use the connected free regions and patches of each
full-dimensional carrier. A flat row has no volume. The [strict contract](strict_contact_contract.md)
defines the following terms for that model.

* **Coast** is a carrier with one to three admitted original faces,
  independent of which regions own the openings on those faces.
* **Shore** is a positive-area wet–dry polygon. The `positive_area`
  dry policy reports each one, including blocked pieces across different
  diagonals. The wet neighbor can be sealed.
* **Beach** is the part of a shore reached by the sphere from a specified
  incident region. **Past-beach** is the part of a component's swept volume
  inside dry cells. These are physical measurement targets. The historical
  local labels below have different predicates.

*   **Dry tetrahedron:**
    *   A tetrahedron where the probe cannot fit as a resident sphere.
    *   Condition: `R_residence < R_probe`.
    *   It can still be useful as contact or lining metadata if one of its faces is permeable.

*   **Wet tetrahedron:**
    *   A tetrahedron where the probe can fit.
    *   Baseline condition: `R_residence >= R_probe`.
    *   Wet tetrahedra connected through permeable faces form the primary wet-flow graph.

*   **OCEAN:**
    *   The virtual exterior/root node used as the outside reference.
    *   It is wet by definition because the probe is assumed to fit freely in the infinite exterior.
    *   A finite wet tetrahedron connects to `OCEAN` only through a boundary or hull face that is permeable to the selected probe.
    *   Boundary faces are finite faces of finite tetrahedra whose Delaunay neighbor is `-1`; the `-1` marker is a hull/exterior signal, not a real tetrahedron.

*   **OPEN:**
    *   A finite tetrahedron whose finite faces are all permeable.
    *   This is a local permeability label, independent of wet/dry habitability.

*   **COAST:**
    *   A finite **tetrahedron** with mixed local permeability. **`coast` is a tet
        class, never a face** — the wet-dry *faces* are `shore`/`beach` (see Face States).
    *   Working condition: the tetrahedron has at least one permeable finite face and at least one non-permeable finite face.
    *   `wet_coast` is a wet tetrahedron on a partially blocked boundary.
    *   `dry_coast` is a nonresident carrier with mixed gate permeability in the local-capacity model. It can contribute to the past-beach proxy.

*   **SEALED:**
    *   A finite tetrahedron whose finite faces are all non-permeable.
    *   This is a local permeability label, independent of wet/dry habitability.

*   **non-coast:**
    *   A derived complement only: `open` or `sealed`. It should not be used as a primary DFND label.

## Face States

*   **Permeable face:**
    *   A face whose gate can be crossed by the probe.
    *   Condition: `R_gate >= R_probe`.

*   **Non-permeable face:**
    *   A face whose gate blocks the probe.
    *   Condition: `R_gate < R_probe`.

Faces should be called permeable or non-permeable. Wet and dry are reserved for tetrahedra and volumetric regions.

*   **Shore face:**
    *   A blocked wet–bank incidence in the local-capacity model (`coast_faces[kind='shore']`). Physical enclosure needs separate evidence.

*   **Beach face:**
    *   An admitted wet–bank incidence in the local-capacity model (`coast_faces[kind='beach']`). The [past-beach proxy](metrics_contract.md) contributes to `volume_solvent_accessible`. Strict centre passage and swept volume require separate checks.

The exclusive incidence labels in this section apply to `local_capacity`.

## Geometric Metrics

*   **`R_probe`:** The radius of the solvent probe, with 1.4 Å as the water-probe default.
*   **`R_gate` (Face Permeability):** The radius of the largest sphere that can pass through a triangular face.
*   **`R_residence` (Tetrahedron Habitability):** The radius of the largest sphere that fits inside a tetrahedron without overlapping atoms.
*   **`R_alpha` (Alpha Radius):** The radius of the orthogonal sphere of a tetrahedron. It may be retained as diagnostic metadata, but it is not the primary physical habitability criterion.

## Graph and Structural Features

*   **DFN:** The Delaunay Flow Network. It is the probe-specific network. Its nodes and incidences follow the selected local-capacity or shared-face policy.
*   **External link:** A connected cluster of permeable boundary or hull contacts linking one finite transit component to `OCEAN`. It is a DFN primitive.
*   **Mouth:** A geometric descriptor that can be derived from an `external_link`. It is not the primitive used for primary DFN feature classification.
*   **Wet component:** A connected component obtained after removing `OCEAN` and its incident edges from the DFN. Its nodes follow the selected query policy. The raw field is `wet_components`. Each carries a `family`.
*   **Feature:** A registered finding with method-specific source evidence, for example a pocket or a mouth.
*   **Component family** (`family`): the classification of a wet component. A resident component with **zero walls** (`n_wall_faces == 0`) is `percolating` (enclosure override, checked first); otherwise it is classified by `n_external_links` × `has_residence`:
    *   `void` — zero `external_links`, at least one resident node.
    *   `pocket` — exactly one `external_link`, at least one resident node (with walls).
    *   `channel` — two or more `external_links`, at least one resident node. The raw family `channel` maps to the public `Channel` feature; a biological tunnel/pore label needs further path/morphology evidence. (Until 2026-06 this family was named `multi_external_link`.)
    *   `surface_concavity` — exactly one `external_link`, no resident nodes (a one-mouth non-resident contact/dent, not simply a shallow pocket).
    *   `nonresident_passage` — two or more `external_links`, no resident nodes; provisional raw label, not a biological channel by default.
    *   `degenerate_subprobe` — zero `external_links`, no resident nodes; raw/filter label, not a void.
    *   `percolating` — resident with `n_wall_faces == 0` (all boundary carrier faces admitted). Promoted to a `Percolating` with `shape_type=neutral`; no compatibility `Mouth` child. Physical patches/paths have their own availability and support.
*   **n_wall_faces:** Number of non-permeable boundary faces of a component (boundary toward `OCEAN` or another component). `n_wall_faces == 0` means every boundary carrier face passes the native predicate; it is the criterion for the `percolating` enclosure override.
*   **neutral (shape_type):** Feature `shape_type` that is neither concave, convex nor mixed — the native zero-wall resident interpretation. Currently only the `Percolating` feature; it does not assert a fully free physical boundary.
*   **Has open interior:** Component descriptor indicating that at least one resident node is `wet_open`; not a family discriminator.
*   **Dry component:** A connected component of dry tetrahedra connected through non-permeable faces (family `dry_bank`). A raw dry-graph object, not automatically a public feature.
*   **Dry interface:** A contact record between a dry component and wet components, external links, `OCEAN`, or the hull/exterior context.
*   **Dry depth:** Unweighted graph distance from dry-interface boundary nodes into a dry component. It describes topographic dry burial, not Euclidean depth or mechanical rigidity.
*   **Dry motif:** A candidate descriptor derived from dry components and dry interfaces, such as a dry core, protrusion, ridge, rim, wall, separator, or lining region.
*   **Rim:** A dry/interface motif around or bordering an exterior opening. It is distinct from a mouth, which is derived from an `external_link`.
*   **Core:** A future convexity feature or dry motif associated with deeply buried dry topology. It should not be assumed to be simply the largest dry component.
*   **Protrusion:** A future convexity feature or dry motif associated with dry topology exposed to `OCEAN` and projecting into accessible exterior space.

*   **Transit connector:** A non-resident tetrahedron with at least two permeable contacts. It connects movement components but does not contribute resident volume.
*   **Terminal contact:** A non-resident tetrahedron with exactly one permeable contact. It can be touched from one side but does not provide through-transit.
*   **Residence region:** Resident-node content inside one transit component.
