# Thin-shell geometric construction and periodicity propagation {#mesh_thin_shell_geometry_and_periodicity}

**Date:** 2026-12-17
**Purpose:** Describe how `ThinShellFactory` builds the thin-shell virtual domain geometrically (protoshell → surface → extruded layers) and how periodicity links are propagated from the original seam nodes to the extruded layer nodes — including the points that the extruded periodic nodes need **not** lie on the periodic plane and that a buffer keeps one free potential jump over the period.
**Module:** src/mesh (geometry/periodicity); implemented in `src/fem/kernel/cl_ThinShellFactory.cpp` (namespace `mesh`)
**Status:** §1 to §4 were checked against the source by Codex on 2026-06-16; their line numbers have moved since. §5 and §6 describe the code as of 2026-12-17.

---

## 1. Protoshell

A **protoshell** describes a thin shell before it is given thickness. It carries:
- `mSideSetIDs` — the sidesets whose facets form the shell **surface**, and
- `mThicknesses` — the per-layer thicknesses (from `input.conf`).

`ThinShellFactory::create( Protoshell* )` (`cl_ThinShellFactory.cpp:103`) turns a protoshell into the extruded virtual domain.

## 2. The surface node set S

Let **S** be the set of all nodes on the protoshell surfaces. It is obtained from the facets on the protoshell's sidesets:
`collect_sidesets()` (`:435`) → `collect_facets()` (`:458`) → `collect_nodes()` (`:512`).

## 3. Periodic-plane intersection P and the terminals

Conceptually, for a periodic plane **A**, the relevant nodes are the intersection **P = A ∩ S** — the surface nodes that lie on the periodic plane. **Operationally** the code does not intersect geometrically: it identifies **P** as the subset of collected surface nodes **S** that already carry periodic partners (`is_periodic()`), selected in `create_nodes_on_layers()` (`cl_ThinShellFactory.cpp:1125-1136`). Those partners come from the source/target periodic-plane pairing done earlier on the original mesh.

The **terminal curves** are *separate* Protoshell geometry (`Protoshell::terminal_curves()`), attached from mesh curves touching the thin-shell sidesets (`cl_MaxwellFactory.cpp:2582-2609`). In a periodic-seam case the terminals may *contain* nodes of P, but P is **not defined from** the terminal curves.

*Nuance (cohomology):* for cohomology generation, the thin-shell side nodes are **duplicated** and the slave-side elements relinked (`cl_CutFactory.cpp:1600-1808`), creating a **degenerate, zero-width hole** — the **slit** the protoshell sits in; terminal loops are closed with the duplicate segments (`:2049-2189`). The P that `ThinShellFactory` uses for the periodic links holds only the **original / master-side** nodes (`reset_node_indices()` asserts master nodes are non-duplicates, `cl_ThinShellFactory.cpp:396-400`; `collect_nodes()` returns `mMasterNodes`, `:537-540`).

## 4. Extrusion: S → L

To build the virtual volume, the surface S is **extruded**:
1. Compute the surface **normals** at the nodes via the element-specific `process_nodes_*()` routines selected in `create()` (`cl_ThinShellFactory.cpp:126-146`; definitions at `:555` line2, `:648` line3, `:720` tri3, `:827` tri6). *(`compute_binomial_vectors()` at `:1966` is a side-curve helper and is **not** part of the extrusion path.)*
2. Step **layer-wise along the normal**, using the thicknesses from the protoshell (`compute_distances()`, `:984`), creating the layered thin-shell node set **L** (`create_nodes_on_layers()`, `:1022`). The per-node step is literally `tX += tD * normal` (`:1081-1097`).

To navigate the node sets cleanly, the node indices of S are **temporarily overwritten to be contiguous** (`reset_node_indices()`, `:393`), and the **same** local indices are reused in each layer-wise subset of L.

**Thermal integration.** The layers are extruded along the node normals, so their elements (`QUAD4TS`, `PENTA6TS`) are not arbitrary quadrilaterals or prisms. For straight layer elements, the scalar branch of `Calculator::dV_ts()` therefore treats the Jacobian determinant as constant: it uses the value at the first integration point for every point, also in mass matrices. The shape functions are still evaluated at every point. This is exact on a flat shell. On a curved shell, the error decreases as the layer becomes thin relative to the radius. At a crease between flat facets, the error does not vanish as the layer becomes thinner; several facets around the crease reduce it because they make each angle smaller. The magnetic equation uses the area element of the mid-surface multiplied by the layer thickness instead.

## 5. Periodicity propagation: P ⊂ S ⇒ Q ⊂ L

Because **P ⊆ S**, the extruded set L contains a corresponding subset **Q**: the extrusions of the P nodes on all layers. `create_nodes_on_layers()` pairs each layer node `tC ∈ Q` with `tD = tNodes( tA->periodic()->index() )` and saves the pair (`Periodicity::add_node_pair_to_backup`). The surface pair decides which layer node is the master. `tC` is the master if `tA` carries flag 4.

**The surface nodes must have their partners when the shells are built.** The last `Mesh::unfinalize` in `CutFactory::run` clears the partner pointers and empties the node lists. Only the saved pairs survive. `MaxwellFactory::create_thinshells` therefore calls `Periodicity::link_node_pairs()` before `ThinShellFactory::flag_periodic_nodes()`. Without that call P is empty. No layer node is paired, and the inner layers of the shell are free at the period planes. It calls `link_node_pairs()` a second time before its own `Mesh::unfinalize`. This lets `Mesh::unfinalize` also clear the partners of the new layer nodes. `find_autopins()` must not see them.

**Where a tape continues.** The partner of a surface node must be a surface node of the same shell, on the same face. Two cases are refused at setup with a message that names the remedy:

| Case | Message | Remedy in the deck |
|---|---|---|
| The partner is on the other face of the shell | "The layers of a thin shell are upside down on one period plane" | change the sign of all sideset IDs of the tape at one of the two nodes that the message names |
| The partner belongs to a shell of another `thinshell` section | "continues over the period in another thin shell" | name the sidesets of both tapes in one `thinshell` section |

The second case occurs when the period is shorter than the pitch of a cable, so that each tape continues in its neighbour.

**Q need not lie on the periodic plane A.** The extrusion steps along the shell normal `n`. Where the tape crosses A at a right angle, `n` is in A and Q is on the plane. On a twisted or tilted tape `n` is not in A. A layer node `q ∈ Q` is off the plane by its distance from the surface times the component of `n` along the plane normal. Q is periodic **by inherited link**, not by position.

For that reason the seam facets of the layers are never selected by geometry. `flag_periodic_nodes()` and `flag_layer_nodes()` mark the P and Q nodes with flags 4 and 5. `create_periodic_sideset()` builds hidden `DomainType::Periodic` wrapper facets from the lateral faces whose nodes are all flagged. `PeriodicityFactory::select_sidesets()` skips these sidesets, even where they happen to be on the plane. `PeriodicityFactory::append_thin_shell_facets()` pairs them. A facet's key is the sorted list of its four corner IDs on the master plane. A facet on the slave plane uses the IDs of the partners. Three cases are refused: a facet whose corners do not all descend from surface nodes of one plane, a key that occurs twice on one plane, and facets on one plane that have no facet with the same key on the other.

## 6. Consequence for edges and for the buffer potential

**Edges.** The wrapper facets own no edge container. `PeriodicityFactory::collect_edges()` therefore asks the master element, `master()->get_edges_of_facet( index_on_master() )`. For a lateral face of a `PENTA6TS` (facets 0 to 2), this returns the two edges of that face that lie in the layer surfaces. The reduced thin-shell edge model has no edge through the thickness. `match_edges()` pairs the edges by the originals of their end nodes and turns the slave edge where the directions differ. Edges along a cut trace follow rules of their own in `match_edges()`. Only conductor layers carry edge unknowns (see `src/fem/maxwell/doc/thin_shell_virtual_domains.md`), so only their pairs become constraints.

**Buffer nodes.** A buffer layer carries a scalar potential φ on its nodes. Tying φ(B) = φ(A) for every pair on the cap of a buffer would force the jump of φ over the period to zero. That jump is a result of the solve and is not zero in general: on a one-turn CORC model it is −25.2 A at 0.2 s, and the tie to zero raised the loss from 1.4·10⁻¹² W to 1.4·10⁻² W. `Periodicity::set_entity_dependencies()` therefore leaves one pair (A₀, B₀) free on each connected cap. It gives every other slave node B of that cap three sources:

    φ(B) = φ(A) + φ(B₀) − φ(A₀)

A cap is a connected set of master-plane nodes of buffer elements (`Periodicity::collect_buffer_caps()`), so a tape whose crossings are not connected on the plane has one free pair for each of them. All other nodes follow the rule for air nodes: the slave takes its master as its one source with weight one, or the sources of the master if the master is hanging.

**Rim of a buffer.** The step D = φ_up − φ_low across a buffer drives the current that crosses it. The difference in D between the two long edges of a tape is a net current along the tape that no layer carries, so no resistance opposes it. With a free D at the rims, a constant current of 1 A in a copper/buffer/copper tape left the metal within milliseconds and the voltage decayed to zero. `mesh::close_buffer_rims()` therefore ties each upper node at a rim to the lowest node of its group of consecutive buffers, with weight one. This follows Alves et al. 2022a, Section II.B, who exclude the lateral nodes from the duplication.

- **What counts as a rim:** a long edge of the tape, also on a symmetry plane, where the normal field vanishes. Inside the tape D stays free. Terminal curves and period planes are not rims.
- **Antisymmetry plane:** the normal field, and therefore D, is not zero there, so D stays free. A tape with an edge on such a plane cannot carry an imposed current. `MaxwellFactory::check_buffer_edges()` stops setup if a current or voltage is imposed through one of that tape's curves. It prints a warning if the deck feeds current through bulk terminals, because the setup does not know which tapes that current reaches.
- **Record in the mesh:** the rim search stores what it reads in the mesh, and the mesh file keeps this record (`thinshells/rims`). `Mesh::rim_planes()` lists each one-sided sideset that holds a boundary edge of a tape with a buffer. Each sideset has a `mesh::RimEdge`: tied on a symmetry plane, open on any other plane, or periodic on a period plane. If a sideset holds terminal curves and no other boundary edge of a tape, it is recorded as a terminal plane. `Mesh::rim_curves()` lists the terminal curves of all tapes and marks the curves of a tape with a buffer and an open long edge. A curve belongs to the shell of its first sideset. If an edge of the curve has both ends on an open tape in another shell, the curve is marked for that shell too. `check_buffer_edges()` runs on every setup, for both fresh and loaded meshes. It compares each recorded plane kind with `mesh::rim_edge()` for the sideset's present type, and compares the marked curves with the boundary conditions of the run. A terminal plane may have any present type except the type of a symmetry plane, because a fresh build would refuse the curve there. It does not compare the deck text: a sideset not named in the deck keeps the type in the file, and if two declarations name the same sideset, the last one counts.
- **Ties and terminals in the mesh file:** the file also stores `Mesh::buffer_rim_tag()` (`thinshells/rim_tag`). This fingerprint covers the ids of the buffer blocks, every buffer node with one source together with that source and its weight, and the abstract nodes in their order. It is zero only when there are no buffer layers. The file stores `Mesh::terminal_record()`, the build terminals in conductor order (`nodes/terminals`). A loaded mesh is refused if the deck gives its buffer layers another type or if the recomputed fingerprint differs from the stored one. If a tape with a buffer has an open long edge, a loaded mesh is also refused if the run terminals differ from the record. `IWG_Maxwell::set_currents` gives the k-th current of the run to the k-th conductor of the build, so the marked curves show which tape is driven only when the terminals match. Without an open long edge, the terminals are not compared. If a tape with a buffer has an open long edge, a current or voltage imposed through a curve that is not a terminal curve of a tape is also refused, on a fresh or loaded mesh: the cut of that curve may enclose the tape with the open edge.
- **Mesh file named in the deck:** `MaxwellFactory::read_mesh` refuses a `.bfm` with a buffer layer if its configuration tag differs from the deck's tag. Without a buffer layer, the same difference gives a warning. The cache is rebuilt in that case, so it needs no such rule.
- **What the checks do not cover:** a mesh file edited by hand. The fingerprint catches removed ties, changed weights, and a changed order of the abstract nodes. But the plane and curve records are stored in the same file and can be edited with it.
- **Terminal curve on a symmetry plane:** No current crosses a symmetry plane, so a tape has no terminal there. The rim search removes terminal curve edges before it reads the planes. Such a curve would therefore remove the ties along the plane. `ThinShellFactory::collect_buffer_rims()` stops setup and names the curve and sideset.
- **Rims over the period:** `close_buffer_rims()` skips periodic slave nodes because each node takes its step from its master. This is safe only if the master is also a rim node. `check_rims_over_period()` runs before the ties are set and stops setup if one node of a periodic pair is a rim node and the other is not. This can happen when a symmetry plane is declared on only part of one side of the mesh.
- **Terminal curve inside the mesh:** A terminal of a tape with a buffer layer lies on the mesh's outer boundary. A declared curve along a long edge inside the mesh would remove the ties along that edge, even if no boundary condition uses the curve. `collect_buffer_rims()` checks each boundary edge of a declared curve against the facets of one-sided sidesets that have a type. If an edge is in none of them, setup stops and names the curve. Side curves are not used for this check: `CurveFactory::select_edges()` tests the end nodes, so it misses a long edge of one element when both ends lie on the outer boundary.
- **Layer kind on a loaded mesh:** The configuration tag holds a layer material's name, not its definition. So the loaded branch of `MaxwellFactory::create_thinshells()` compares each layer block's type with the material's current type. It stops if a layer meshed as a conductor now has a material without resistivity, or the reverse. This check applies to every tape. If the deck gives a layer block another type, `check_buffer_edges()` handles it.
- **Rim without edge coating:** The tie closes the buffer, but it does not insulate the rim. At both ends of a rim edge, the buffer's two faces have equal potentials. The current lost through the rim face by conductors below the buffer is then gained by those above. Nothing ties this shared value to the air's value at the rim. In 3-D, a rim without a wall therefore connects the two sides with no resistance. In a steady run that feeds 1 A into the lower face of an uncoated tape and takes it from the upper face (`tape_between_leads_tet4`), the voltage was that of the two leads alone, 19.20 µV. With a 10 µm wall, it was 19.92 µV with free outer edges and 21.20 µV with tied outer edges. To insulate a bare rim, the buffer's value there would need to follow the air's value up to one constant per rim, with one of these constants free per tape. This is not implemented. In 2-D, a tape has two rim nodes, and the tie already enforces that condition.
- **What it neglects:** the flux through the buffer at the edge itself, equivalent to a current of t·B/μ₀ per edge. For a 0.2 µm buffer this is 0.16 A per tesla.

**Temperature.** The node sources of a Maxwell mesh are written for φ. After the magnetic field is built, `MaxwellFactory::create_postprocessors()` keeps only those sources that lie in an air, buffer or ferro block. The thermal field therefore does not read the node sources for the period. The thermal weak form opts in through `IWG::ties_nodes_over_period()`. `DofData::tie_node_dofs_over_period()` walks the paired lists `Periodicity::master_nodes()` and `slave_nodes()`. The temperature on a slave node gets the temperature on its master as its one source, with weight one. This covers the nodes of every layer of a thin shell, including the buffer. A temperature has no jump. It also covers the nodes of a bulk conductor and their twins on the conductor-air interface. A node that is its own partner is skipped. Setup stops if only one node in a pair carries a temperature. It also stops if the master's temperature itself depends on other unknowns. If a periodic mesh has no table of node pairs, setup stops; delete the processed mesh and run again. The magnetic field is not affected. `IWG::ties_nodes_over_period()` is false for every other weak form.

**Files written before the layers were tied.**

| File | What is wrong in it | What happens |
|---|---|---|
| mesh cache in the run directory | possibly layers that are free at the period planes | rebuilt: its stamp lacks the line `periodic.thinshell = tied` |
| `.bfm` named in the deck | the same | refused if the file holds thin shells and the period comes with the file or from the deck; rebuild it from the `.msh` |
| `memdump.hdf5` | possibly an edge history with the wrong sign on the slave edges that the tie turns | refused; delete it or set `restart : false` |
| mesh cache, `.bfm` or `memdump.hdf5` of a tape with a buffer | possibly a free step at the rims | the cache is rebuilt; the `.bfm` and the dump are refused |
| mesh cache or `.bfm` of a tape with a buffer, used with a deck that gives a recorded plane another kind or drives a tape with an open long edge | ties at nodes other than the ones needed by the deck | refused by `check_buffer_edges()`; delete the cache or name the `.msh` |
| mesh cache or `.bfm` of a tape with a buffer, built when a terminal curve lay on a plane that the present deck makes a symmetry plane | a free step along the symmetry plane | refused by `check_buffer_edges()`; delete the cache or name the `.msh` |
| mesh cache or `.bfm` of a tape with a buffer and an open long edge, used with terminals different from the build | a current on the tape with the open edge | refused by `check_buffer_edges()`; delete the cache or name the `.msh` |
| `.bfm` whose buffer layers get another type from the deck, or whose tied rim nodes have changed | ties that do not fit the layers | refused; rebuild the file from the `.msh` |
| `.bfm` of a tape with a buffer, named in a deck whose mesh settings differ from the build | ties that fit the build, not the deck | refused by `read_mesh`; rebuild the file from the `.msh` |
| mesh cache or `.bfm`, used after the material of a layer changed from a conductor to an insulator or back | layer elements of the wrong kind | refused by `create_thinshells`; delete the file |
| `memdump.hdf5` of a coupled run | a temperature history saved while the slave nodes were free | refused because the dump lacks `periodic_temperature`; delete it or set `restart : false` |

The cache stamp carries the line for every deck with a `layers` section and a `periodic` block. A dump is marked for every periodic mesh with thin shells, even where no tape reaches a period plane.

**Not covered.** The temperature tie reaches the nodes paired by the periodicity. A thermal node on a period plane without a partner stays free. A gauge that fixes the temperature on a slave node pins its master instead (`Bearing` forwards it). Two gauges with different values on the two nodes of a pair overwrite one another without a message. The standalone constructor `ThermalFactory( file, Mesh * )` on a mesh that carries the buffer sources of the magnetic field stops at setup. A buffer whose nodes all lie on the two period planes (a tape one element long) has no node left for its gauge pin. It is refused.

---

## See Also

- [periodicity.md](periodicity.md) — periodic master/slave pairing and rebuild
- `src/fem/maxwell/doc/thin_shell_virtual_domains.md` — virtual domains and the edges-iff-conductor rule
- `src/fem/maxwell/doc/thin_shell_facet_orientation.md` — facet master/slave orientation
