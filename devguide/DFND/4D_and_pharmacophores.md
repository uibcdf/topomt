# Delaunay Flow Network Decomposition (DFND): 4D Topography and Dynamic Pharmacophores

This document details the vision for extending DFND to the temporal dimension
(Molecular Dynamics) and integrating it with pharmacophore modeling.

The DFND-native dynamic topology model is described in more detail in
[`dynamic_topology.md`](dynamic_topology.md). This document keeps the broader
4D and pharmacophore-oriented perspective. The pharmacophore examples below
are research proposals. Their interpretation requires a matched feature and
independent chemical evidence.

## 1. Following a topographic feature in time

A tetrahedron has four source atoms and a triangular face has three. Their
atom identities survive molecular motion, while Delaunay flips can change
which tetrahedra exist. A single tetrahedron may contain two disconnected
passages. The strict DFN retains each region and its incident free face
patches. Track the feature using these supports and the lining atoms. Record
an ambiguous match, a split or a merge when the evidence calls for it.
[Identity across frames](dynamic_topology.md#shared-face-connectivity-and-trajectory-cost)

For a segment with established correspondence, a frame-by-support array is
a convenient view for comparing volume, clearance or access. Keep the sample
times, units and a validity mask. A missing carrier or an unresolved feature
has no measured clearance. A track can end while the atoms remain present.

## 2. Pocket breathing and association between sites

A chamber may retain its interior volume while its throat closes to a specified
probe. Follow the interior and its connection to the exterior in each frame.
A gate at a second site can open at the same time even if the sites have no
shared atoms or interior path. This is a testable association. Global domain
motion is one possible explanation. Identifying a functional allosteric pathway
requires independent structural or perturbation evidence tied to function.
[Two-site test and comparative methods](dynamic_topology.md#association-between-distant-features)

The fraction of equally weighted, jointly observed frames in which two anchors
are connected summarizes instantaneous access over those observations. Report
the denominator and the unresolved frames. A physical passage through moving
gates can also depend on their opening order.
[Time-ordered passage](dynamic_topology.md#passage-through-two-gates-in-time-order)

## 3. Semantic 4D Analysis

By injecting chemical information (Residue ID, Polarity) into the topological graph, the analysis becomes semantic.

### 3.1. Mechanism of Closure
We can explain *why* a pocket closes:
*   *Example:* "The pocket volume drops not because the whole cavity collapses, but because the **Entry Tetrahedron** (defined by hydrophilic residues Arg/Asp) becomes `dry`, while the **Hydrophobic Interior** remains `wet`."
*   This distinguishes "Occlusion" (gate closure) from "Collapse" (volume loss).

### 3.2. Water Tracking Validation
We can cross-reference the theoretical `wet` volume with explicit water occupancy from the MD simulation.
*   *Discrepancy:* If a region is theoretically `wet` (geometric void) but has low water density, it indicates an **Entropic or Hydrophobic Exclusion** effect that geometry alone misses. This highlights "Dry Pockets" potentially favorable for high-affinity lipophilic ligands.

---

## 4. Dynamic Pharmacophores (Dyn-Pharmacophores)

Dynamic pharmacophores should be treated as a downstream semantic overlay on
top of the dynamic DFND graph, not as the foundation of the tracking model.
The core tracking units are tetrahedra, faces, gates, external links, pockets, voids,
and channels.

One proposed use is to associate a free region near the wall with the atoms
that line it in each frame.

### 4.1. The Idea: Nodes as Pharmacophoric Anchors
A tetrahedron locates a candidate region. The atom contacts of the particular
region provide the support for a proposed pharmacophoric label.

*   **Interaction Points (`COAST`):** If a `COAST` node touches a specific atom type:
    *   Touches Lys (Nζ) $\to$ **H-Bond Donor / Positive Charge**.
    *   Touches Backbone Carbonyl $\to$ **H-Bond Acceptor**.
*   **Volume Constraints (`wet`):**
    *   Surrounded by Leu/Val $\to$ **Hydrophobic Volume**.

### 4.2. Consensus Dynamic Pharmacophore
For frames with a resolved regional correspondence, the proposal has three steps.

1.  **Persistence Filter:** Identify nodes that remain Topologically Stable (`wet` or `COAST`) for $> X\%$ of the simulation time.
2.  **Feature Stability:** Among persistent nodes, select those that **Chemically Stable** (consistently present the same pharmacophoric feature, e.g., "Always Hydrophobic").
    *   Record the observed lifetime, cadence and missing samples before interpreting a transient point. A functional hotspot needs additional evidence.
3.  **3D Model Generation:**
    *   Cluster centroids of stable `wet` nodes define the **Ligand Volume**.
    *   Stable `COAST` nodes define the **Interaction Points** (vectors/arrows).
    *   **Result:** A 3D pharmacophore model (spheres and vectors) directly exportable to VS tools like **RDKit**, **Pharmer**, or **LigandScout**.

### 4.3. A local molecular frame

Matched lining atoms provide a local frame for comparing candidate interaction
points on a moving domain. Retain the atom mapping and any uncertainty when
the pocket splits, merges or changes support. A comparison with a spatial
grid should give the grid method the same domain-alignment information.
