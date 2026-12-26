Public result operations
========================

For native wet regions, see the :doc:`component analysis API </content/dfnd/component_analysis>`.

For selections of measured cells, patches, segments or sites, see
:doc:`comparing a feature with a spatial reference </content/user/feature_extent>`.

Use the :doc:`worked tube example </content/user/reading_topography>` for a complete query and the :doc:`feature map </content/user/feature_hierarchy_doc>` for the catalogue.

For an explicit interface declaration and positive-area registration,
see :ref:`register a projected interface <register-a-projected-interface>`.

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - Operation
     - Result
   * - ``tpm.get_topography(system, method=..., ...)``
     - A Topography for the selected system, method and frame. The default method is Pocketeer. DFND accepts a probe radius with units and a connectivity policy.
   * - ``topography.info()``
     - Counts by type, shape and catalogue dimension.
   * - ``topography.get_features(by='type', value='channel')``
     - A set of matching objects. Lookup also supports shape, dimensionality and ID.
   * - ``topography[feature_id]``
     - The registered feature with that ID in this result.
   * - ``topography.children_of(feature_id)``, ``topography.parents_of(feature_id)``
     - Related objects. Pass ``as_feature_ids=True`` for IDs.
   * - ``topography.connect_features(child, parent)``
     - Register a supported point or boundary relation.
   * - ``topography.get_feature_spatial_support(feature_id)``
     - Immutable support reference at the captured input, mesh and query, or an explicit reason why a reference is unavailable. Strict DFND regions and mouth openings carry distinct support kinds.
   * - ``topography.register_axial_chambers(feature_id)``
     - Register two certified chamber regions within a matched-ring DFND channel and return their IDs.
   * - ``topography.get_part_of_relations(feature_id)``
     - Read certified chamber-to-channel containment, including the original Mouth, portal and clipped volume evidence.
   * - ``topography.evaluate_feature_chamber(feature_id, center, window_alternatives)``
     - Evaluate supplied chamber windows and compare the common, possible and disputed extents in the same captured Channel. Use ``include_volumes=True`` for numerical bounds.
   * - ``topography.get_feature_depth_profile(feature_id)``
     - Nearest exterior opening depth in interior crossings for strict DFND pockets, channels, voids and percolating features. Includes local regions, all deepest ties and opening supports. Enclosed depth is undefined.
   * - ``topography.get_feature_face_contacts(feature_id)``
     - Common polygons incident on a strict DFND parent's carriers, the parent's passages and any associated mouth IDs.
   * - ``topography.get_feature_local_beaches(feature_id)``
     - Probe-body reach on wet–dry polygons by incident region of a strict DFND parent. Select a polygon or region with ``piece_id`` or ``region_id``. Includes strict placements, certified exclusions and unresolved cases.
   * - ``topography.register_wet_wall_contact(feature_id, piece_id=..., region_id=...)``
     - Save a certified positive-area disk on the shore, with the incident wet region and dry bank.
   * - ``topography.get_wet_wall_contacts(feature_id)``
     - Read the saved wet-wall relations of a feature.
   * - ``topography.get_feature_shore_reach(feature_id)``
     - Reach from the entire strict DFND parent. Retains local results, checks other tetrahedra for additional placements and tests for a common patch. Use ``piece_id`` for one shore.
   * - ``topography.get_feature_shore_areas(feature_id, piece_id=pid)``
     - Area bounds for one shore, its local and remote coverage, their union and overlap. Use an area quantity for the optional full interval width ``max_width``.
   * - ``topography.get_feature_shore_coverage(feature_id)``
     - Area bounds for all shores of a strict DFND parent and each individual polygon. Includes the area exclusive to each group. Use ``refine_depth`` to revisit uncertain reach.
   * - ``topography.get_feature_dry_sweep(feature_id, tetrahedron_id=tid)``
     - Volume swept by a strict DFND parent's probe body inside one dry cell, even without a shared shore. Each incident shore distinguishes local and remote contributions. Use a volume quantity for ``max_width``.
   * - ``topography.get_feature_past_beach_volume(feature_id)``
     - Sweep over all dry cells for one strict DFND parent. Includes subtotals by shore incidence, per-cell reach decisions and the precision of the sum. Set ``max_steps=0`` for a coarse survey.
   * - ``topography.get_swept_volume(feature_ids)``
     - Probe-body union inside the hull for one or more strict DFND parents. Includes wet and dry subtotals, exclusive and shared volumes, and bounds for every solid cell.
   * - ``topography.get_feature_opening_areas(feature_id)``
     - Free probe-center area on the hull for a strict DFND parent, each physical opening and its connected face patches. Includes openings without a registered mouth.
   * - ``topography.get_feature_wall_areas(feature_id)``
     - Curved probe-center wall and corresponding atomic contact area of a strict DFND parent or registered axial chamber. Includes bounds, contributions by source atom and local region, and the original carrier indices.
   * - ``topography.get_feature_atom_contacts(feature_id)``
     - Source indices for support, wall patches and limiting contacts of a strict DFND parent or registered axial chamber. Includes points and curves of zero area, plus one representative probe center and point on the atom per contact region.
   * - ``topography.get_boundary_passage(side_a, side_b, by='atom')``
     - Passage inside the finite hull between two groups of source atoms or free patches. Returns common owners and the openings of all components touching either side.
   * - ``topography.get_point_passage(start, end)``
     - Fewest crossings between two probe centers in a strict DFND result. Optionally block internal crossings with ``blocked_patch_ids`` or ``blocked_seam_ids`` and inspect the surviving route and openings reachable from each end.
   * - ``topography.get_probe_access_profile(position, probe_radii=radii)``
     - Fit, reachable openings and bounds on escape at a fixed position in a strict DFND result. Omit the radii to inspect only the captured probe.
   * - ``topography.get_center_volume_balance()``
     - Total probe-center volume in the strict DFND hull, partitioned by exterior access. Includes contributions hidden by the reporting filter and current feature IDs where available.
   * - ``topography.get_feature_center_volume(feature_id)``
     - Probe-center volume of a strict DFND parent inside the atomic-center hull. Returns bounds for the feature and its individual regions, including separate contributions from shared tetrahedra.
   * - ``topography.get_feature_center_volume(feature_id, include_centroid=True)``
     - Also return the volume centroid, bounds, membership in the requested feature and a separate free probe position.
   * - ``topography.get_feature_axial_throat(feature_id)``
     - Clearance minimum and extent on a verified straight chord between two physical openings of a strict DFND parent. Reports why the motif is unavailable when the chord is blocked or the endpoints cannot be assigned.
   * - ``topography.get_feature_route_clearance(feature_id, route)``
     - All-atom bound on the probe radius along a supplied polyline, with candidate limiting atoms and positions. Use explicit length units in the captured frame.
   * - ``topography.get_feature_section_exits(feature_id, sections, terminal_sides=None)``
     - Check four straight transverse directions to the finite hull at each station. Returns the actual exit patches and opening IDs and their roles for an optional terminal pair.
   * - ``topography.get_feature_section_access(feature_id, position, normal, slab_limits=None, include_boundary=False)``
     - Find the connected piece containing a station in a plane or slab. Returns original openings and access to the virtual caps. Request ``include_boundary=True`` on a slab to measure its curved wall by atom and read its neighbouring dry banks.
   * - ``topography.get_feature_route_access(feature_id, route, intervals=None, include_boundary=False)``
     - Check a supplied polyline and compare access to physical openings in transverse slabs along it. Returns access, arc-length bounds and optional wall and dry-bank measures for each interval.
   * - ``topography.get_feature_junction_candidates(feature_id)``
     - Graph hypotheses on strict parents with three or four physical openings. Returns candidate supports, terminal arms, corridors and ambiguity between different topologies.
   * - ``topography.evaluate_feature_junction(feature_id, center, alternatives)``
     - Evaluate named triples of physical cuts around a supplied center on a strict three-opening Channel. Returns direct arm incidence, common and alternative extents, and explicit unavailable or unresolved support. Use ``include_volumes=True`` to bound the spatial volumes.
   * - ``topography.get_feature_channel_motifs(feature_id)``
     - Infer motifs on a strict Channel, including junctions, linked forks and side arms, with physical support and optional volumes.
   * - ``topography.get_feature_depth_motifs(feature_id, depth_cut_hops=None)``
     - Read connected depth maxima, saddle passes and crossing support. An optional integer cut gives connected groups at or above that depth.
   * - ``topography.get_feature_capacity_motifs(feature_id, probe_radii)``
     - Follow clipped support within one captured parent through larger probe radii. Returns sampled capacity bounds, first joins, exterior access and finite witness routes.
   * - ``topography.get_feature_surface_passes(feature_id, wall_atom_indices)``
     - Check a designated coplanar wall for its first joining passes. Returns wall support and a separate finite interior route, with a conservative separation test for detached banks.
   * - ``topography.get_feature_section_partition(feature_id, position, normal)``
     - Block the free planar patch containing an interior station and check which pieces and original openings remain connected. Request bounded per-region volume contributions with ``include_volumes=True``.
   * - ``topography.get_feature_joint_partition(feature_id, sections)``
     - Block several free planar patches together. Returns connected pieces, preserved openings and their separating portal fragments. Request bounded per-region volume contributions with ``include_volumes=True``.
   * - ``topography.dfnd.get_face_contacts()``
     - Full strict DFND subdivision with original faces, solid cells, dry contacts, blocked support, physical openings and passages for every owner.
   * - ``topography.declare_interface(selection_a, selection_b)``
     - Declare two disjoint captured molecular participants. Inspect the immutable endpoints with ``get_interface_association(association_id)``. Remove a declaration with ``remove_interface_association(association_id)`` after removing its registered patches.
   * - ``topography.evaluate_projected_interface(association_id, normal=..., maximum_gap=..., subfootprints=...)``
     - Evaluate two parallel participant footprints in a strict DFND capture. Supply an explicit normal or Cartesian axis. Optional subfootprint selections define a union of convex parts for each participant.
   * - ``topography.register_projected_interface(association_id, normal=..., maximum_gap=..., subfootprints=...)``
     - Explicitly register an admitted projected patch as an Interface. Read the saved measurement with ``get_feature_interface_patch(feature_id)``.
   * - ``topography.get_interface_realization(feature_id)`` or ``topography.get_interface_realizations(association_id)``
     - Read typed relations from registered Interfaces to their captured participant associations, with the admitted patch evidence.
   * - ``patch.get_footprint_topology()``
     - Read the exact closed and segment-connected components and hole count of a positive-area projected union.
   * - ``patch.get_footprint_boundaries()``
     - Recover oriented boundary walks and individual planar holes with islands and exact squared areas.
   * - ``topography.evaluate_dry_relief(atom_indices, axis=..., hypotheses=...)``
     - Measure a supplied group on captured dry DFND carriers and optionally compare two subset hypotheses. Other parts of the mesh can be wet.
   * - ``topography.discover_dry_reliefs(axis=...)``
     - Read candidate raised groups and their local dry support along a positive Cartesian axis. The report retains competing subsets and any intersections between measured groups.
   * - ``assessment.compare_extent(other_assessment)``
     - Measure the exact intersection and symmetric difference of two qualified dry volumes in their stored coordinates.
   * - ``discovery.compare_candidates(other_discovery)``
     - Link measured relief candidates from the same captured query by positive volume intersection.
   * - ``topography.register_dry_relief(atom_indices, axis=..., hypotheses=...)``
     - Register a qualified Protrusion. Read its captured volume, carriers and hypotheses with ``get_feature_dry_relief(feature_id)``.
   * - ``topography.get_channel_mouth_profile(channel_id)``
     - Interior hops and first-exit probability from every region to each registered mouth of a DFND channel found using ``shared_faces``. Evaluated on demand.
   * - ``tpm.io.load_CASTp(dir_path=...)``
     - Read saved CASTp features, their source records and supplied measurements.

See :doc:`Identifying a feature </content/user/id_index>` and :doc:`Reading the evidence </content/user/interpreting_results>` for the scope of identifiers, source measurements and empty results.
