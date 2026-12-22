MPI
-----

Mesher can use MPI to regularize the input rasters in parallel,
and to do the regridding of the parameter rasters to the triangles. Mesher can also do a type of parallel mesh
generation. A few considerations about this are described below.


Mesher will invoke the MPI processes itself
++++++++++++++++++++++++++++++++++++++++++++++++

The main mesher application is single process and mesher will invoke the MPI sub-tasks itself. By default,
MPI Spawn will be used. This is only supported with OpenMPI and assumes that mesher is running in a context where
it makes sense to spawn MPI ranks (e.g., HPC job).  In constrained HPC context, it may be better to have the main
mesher process running in a small job and spawn MPI sub-jobs in dedicated jobs. This is where ``MPI_exec_str`` is used.
``MPI_exec_str`` can be a job submission script. Using the MPI spawn can sometimes not work, so setting
``MPI_exec_str=f'mpirun -n {MPI_nworkers} python '`` may be preferred.

For tile generation and each merge stage, Mesher uses at most one MPI rank per
pending task with MPI spawn or a command beginning with ``mpirun -n N`` or
``mpiexec -np N``. The configured N must match ``MPI_nworkers``. A restart
with 14 pending pairs and a 4,000-rank allocation launches 14 ranks. Mesher
prints the actual launch size before each stage. Other command layouts and
site wrappers can supply a literal ``{nworkers}`` token to opt into resizing.
Use a plain Python string for that token, or ``{{nworkers}}`` in an f-string.
Wrappers with an internal fixed world size still use ``MPI_nworkers``.

MPI mesh generation
+++++++++++++++++++

Set ``mpi_mesh=True`` to generate overlapping tiles in parallel. Cavity
remeshing is the default and only supported merge method. It replaces
artificial tile seams while preserving validated triangles away from repairs.
The former shared-edge algorithm, its boundary densification and snap merge,
and its export-time triangle splitter have been retired.

Remove ``mpi_shared_edge_spacing``, ``mpi_shared_edge_constraints`` and
``mpi_merge_snap_tol`` from old MPI configurations. An explicit
``mpi_merge_method="shared"`` fails with a migration message; omit it or set
``"remesh"``. Old shared-edge intermediates cannot be reused: generate fresh
tiles with ``reuse_mesh=False``. Keep older results in a separate output
directory if needed.

Export verifies the final merge's cached neighbours or rebuilds them from
the stitched mesh. Both paths reject hanging nodes and coincident boundary
vertices before sampling elevations or parameters. Triangle count, connectivity
and XY coordinates stay fixed.

Mesher groups vertices by DEM block within each batch and restores the original
vertex order after reading. Missing samples still use the surrounding 3 by 3
pixels. If any heights remain missing, Mesher visits only faces with missing
heights in their original order, so each repaired vertex can supply the next face.

Progress and diagnostic output
++++++++++++++++++++++++++++++

The default ``mesher_debug=False`` shows compact progress for tile generation
and each merge stage. The tile grid summary gives the total number of merge
stages. Each merge line shows the current stage (counting from 1), the total,
and the axis being merged. A terminal updates one line with a bar, completed tasks
and elapsed time. Redirected output (including PBS logs) uses plain start/end
lines and a heartbeat every 30 seconds, even if no task has finished recently::

   MPI tiles: 37/96 | elapsed 00:12:30
   MPI merge stage 1/7 (columns): 16/48 | elapsed 00:00:30

One MPI rank processes each pair. When a stage launches just one pair,
including after a resume, its heartbeat also shows the worker's current
operation. During seam repair the worker reports the disk-interface attempt
and active face count. During a cavity solve, both attempt counters stay visible.
When a disk check triggered the retry, the line also includes the number of
edges still unmatched after that check. The counter reaches 1/1 once it publishes
the checkpoint::

   MPI merge stage 10/13 (rows): 0/1 | elapsed 00:24:15 | solving seam, attempt 2/12 (221,990 active faces)
   MPI merge stage 10/13 (rows): 0/1 | elapsed 00:25:00 | seam attempt 2/12 (unmatched disk edges at last check = 31) | solving cavity, attempt 1/12 (219,000 retained of 221,990 local faces)

For an 8-row by 12-column grid, the 7 stages comprise 4 column stages and
3 row stages. Intermediate filenames count from zero, so the first stage
writes files containing ``_mpi_stage0_``.

Task counts advance only after workers write their mesh and completion metadata.
Empty tiles count as completed tasks. A percentage of completed tasks is not
a time estimate: tile costs vary, and later merges can be much larger. A
failed stage is labelled ``failed`` and retains its actual completed count.

Set this in the configuration to restore detailed worker output::

   mesher_debug = True

This prints rejected candidates, cavity growth, preserved work, clipping
extensions, per-merge timings and backend heartbeats, and enables the existing
C++ debug output. Debug mode uses plain progress lines to avoid overwriting
diagnostic messages. The separate ``verbose`` option does not control these
MPI diagnostics.

Recoverable patch rejections are quiet by default. Fatal exceptions and their
reproduction-folder paths are always reported. Failed backend attempts keep
their inputs, quality reports and complete ``backend.log`` in either mode;
successful temporary backend directories are removed as before. Merge metadata
still records per-attempt timings, rejection reasons and preservation counts.

Progress uses a private temporary directory on the same shared working
filesystem as MPI task arguments. Each worker writes one small completion
marker per task; the parent reads the directory once per second. It makes no
scheduler queries and introduces no MPI barriers or MPI calls from threads.
Markers and task arguments are removed when the stage ends; backend diagnostic
folders are separate and remain available after failed attempts. Both
``MPI_exec_str`` and ``MPI.COMM_SELF.Spawn`` use the same progress display.

Local cavity remeshing
++++++++++++++++++++++

Rebuild ``meshercxx`` after updating the source; this mode uses a new C++ domain
meshing entry point. Install the updated Python dependencies (including Shapely
>= 2). In the configuration, set:
::

   mpi_mesh = True
   mpi_merge_method = "remesh"
   reuse_mesh = False
   lloyd_itr = 0

Use a projected working CRS with area and length units consistent with
``min_area``/``max_area``. Start in a separate output directory to retain older
results. A shared-boundary NPZ cannot be reused as a remesh result. Subsequent
``reuse_mesh=True`` runs may reuse a completed remesh result to regenerate
parameters; changing geometry criteria requires fresh tiles.

When pending tiles outnumber MPI ranks, each rank starts with one tile. Rank
zero also meshes a tile while its main thread assigns the next pending tile
to each available worker. Both ``MPI_exec_str`` and ``MPI.COMM_SELF.Spawn`` use
the same queue. Tile IDs, checkpoint names and merge order stay fixed even
when a different rank finishes a tile after a restart. With a single rank or
at most one tile per rank, Mesher skips the queue.

Each tile is meshed with a halo. Only connected portions of that halo which
intersect the tile core with positive area are meshed. A core with no domain
area produces an empty tile, even when its halo catches a boundary fragment.
This avoids unnecessary angle failures where a simplified/buffered boundary
clips the halo into an acute triangle. The global domain remains unchanged;
the owning tiles and subsequent merges cover those fragments. Point or line
contact does not count as ownership, and no small-area cutoff is applied.
Owned fragments still have to satisfy all shape requirements.

An owned component can also have an acute corner created by the rectangular
cut. Refinement cannot remove an input angle below the shape bound. At such
corners, extend the clipping window locally with a small polygonal disk so its
new edge meets the physical boundary at a wider angle. Intersect that enlarged
window with the unchanged physical domain. This preserves all owned core area,
holes and physical corners; it does not trim slivers or relax angle checks.
The disk radius is bounded by half the halo/band width and a quarter of either
incident edge length. At most four geometry passes are made before the normal
strict backend checks. Logs report the number of extensions and added halo area.

Intermediate merge groups use the same local extension where their core box
would recreate an acute cut. Their rectangular ownership boxes stay unchanged.
These temporary halo triangles are subject to normal whole-triangle ownership
at the next merge. The final group covers the complete physical domain, so no
artificial outer cuts or extra halo area remain. This clipping correction is
Python-only; it does not need a further C++ rebuild after the preserved-work
backend has been installed.

At a merge, only whole triangles inside each tile's nonoverlapping core and
outside the removal band are retained. The
cavity is the intended polygonal domain **minus the coverage of those retained
triangles**. It is not a rectangle filled over existing triangles, and triangles
are never selected by centroid ownership. This set difference is central to
preventing overlapping strips at joins.

CGAL remeshes the cavity from its boundary and the original physical constraints,
using the same raster, categorical, weighting, area and shape criteria as normal
meshing. Old seam vertices inside the cavity are discarded. Domain marking
classifies connected regions separated by constrained edges. The region touching
infinity is always outside; bounded regions are classified using their largest
face. This avoids misclassifying an almost-collinear exterior triangle when its
centroid rounds onto the wrong side of a staircase boundary, while preserving
holes, disconnected components and regions enclosed by physical constraints.
The refinement queue uses a strict ordering: largest area violations first,
then the smallest minimum angle once the area bound is met. Intersecting
constraint lines are noded before insertion. This preserves the domain supplied
to the MPI stage; it does not repair upstream domain preprocessing choices.

Raster tolerance failures request mandatory CGAL refinement, like maximum-area
failures. An ordinary shape-refinement request can be dropped near protected
acute constraint clusters; using that status for raster error previously let
refinement finish while the final check still found raster violations. Weighted
failures are also preserved in CGAL's cached quality record. At or below
``min_area``, a well-shaped triangle is accepted before any raster sampling;
numeric, categorical and weighted criteria cannot force further refinement.
Shape quality is still required at every area. Above ``min_area``, the existing
numeric/categorical comparisons remain in force. These criteria are shared with
serial meshing, so both paths receive the correction.

The retained interface is a contract: every internal edge must have an exact
matching edge on the other side. CGAL's constraint hierarchy tracks each retained
edge by ID and returns its ordered subdivisions. When an edge splits,
``meshercxx`` first triangulates the affected parent boundaries in one batch,
without inserting additional points. Children must preserve the parent footprint
and pass the same quality criteria. Multiple split sides and multiple inserted
points are handled together; coordinates are never moved or welded.

If subdivision fails quality, remove the affected parents and adjacent patch
triangles plus one neighbouring ring. Keep validated generated triangles and
unaffected original triangles outside this region, and mesh only the missing
coverage on the next attempt. Later repairs operate on this working mesh.
Unchanged triangles keep their quality result within this merge, under the same
raster inputs/settings; there is no persistent quality cache between runs.
A patch whose own final quality check failed is rejected in full.

If the assembled candidate still has unmatched internal edges after subdivision,
recovery selects faces from that candidate and its adjacency, including generated
faces and subdivision children. Those face numbers cannot be looked up in the
older retained-face array. The affected faces plus one neighbouring ring are
removed, the remainder is validated, and the next attempt fills only the missing
coverage. Unaffected original and generated triangles remain available for reuse.

Promotion is transactional: validate subdivision footprints and prescribed
boundaries, then check the retained remainder before changing the private working
state. Incomplete working states are never published. Fully validated backend
patches receive one full coverage/overlap check, followed by exact interface and
hanging-node checks at assembly. Unresolved quality failures touching retained
interfaces still grow the local cavity, with depth capped at four rings for the
production backend. Other recoverable failures widen the band. The final
component recovery remains a last resort. Rows and columns use the same kernel;
later merges can repair earlier seams at four-tile intersections.

Before invoking CGAL, the merge checks retained interface vertices against all
constraint segments and constraint vertices against retained interface segments.
A nonincident point closer than the coordinate-roundoff tolerance can form a
valid GEOS polygon but an unresolved slit for CGAL's inexact constructions.
Such a candidate raises ``PatchPrecisionError`` and selects the implicated
retained owners for the existing local growth path. Exact incidences and
resolved gaps are left alone. This tolerance only selects whole triangles for
removal; it never snaps vertices, fills physical holes or relaxes acceptance
criteria. The physical domain and constraints stay unchanged.

A short segment can also occur in a large, otherwise well-shaped cavity.
When its midpoint rounds to an endpoint, the merge looks for incident faces
on both the local and disk-backed boundaries. Releasing those faces rebuilds
the cavity from the enclosing domain. Each pass must release a whole face,
and disk expansion observes the active-face budget.

Before refinement the native backend checks the in-domain angle between
successive constrained rays, including at stream junctions. Subdividing the
rays cannot increase this angle. A failure report identifies the corner,
the two rays and their retained interface IDs. If both rays lie on the
original physical perimeter or prescribed streams, widening the seam cannot
satisfy the shape criterion. Mesher reports the location and angle.

When a failed parent triangle recurs after a partial repair, the worker grows
the cavity around its owners in the previous working mesh. This prevents
successive incomplete patches from reintroducing the same failed parent.

Optimized CMake builds retain CGAL structural assertions (``CGAL_DEBUG``).
This prevents refinement from continuing with invalid handles after a failed
invariant: the patch entry point catches the exception and writes diagnostics.
This native safeguard requires rebuilding ``meshercxx``. Actual backend signal
termination remains fatal and is not treated as a recoverable geometry failure.

Local growth can keep exposing another edge that refinement splits. If a retry
is still needed before the final allowed attempt, all retained components with
a retained/cavity interface are absorbed into that last patch. This removes
every artificial interface rather than spending the last attempt on another
finite ring expansion. Complete disconnected regions bounded only by the
physical perimeter are preserved. Debug output reports ``Final interface recovery``
and the number of removed and retained faces. This can remesh most or all of the
current merge group and increase time and memory use. The same vertex budget,
raster/shape criteria, coverage and topology checks still apply. A budget
failure stops immediately; it never triggers a larger recovery patch.

Physical perimeter edges are classified using a roundoff-sized band around the
domain boundary. The **entire edge** must lie in that band; touching the boundary
at an endpoint is insufficient. This handles refined points on sloping physical
edges at large projected coordinates without incorrectly demanding a neighbour
outside the domain. Internal edges still require exact vertex/edge matching;
no coordinates are changed. The same classification applies to hole boundaries.

Before acceptance, validation checks numeric degeneracy, indexed topology,
positive-area overlaps (triangle area versus union area), symmetric difference
against the exact cavity, physical constraints, interface pairing and hanging
boundary nodes. Area comparisons allow scale-dependent floating-point roundoff.
The C++ backend re-evaluates its criteria on every output face. A candidate with
unresolved quality failures is rejected, including at sharp physical constraints
where those criteria cannot be met. The retry and vertex budgets make failures
explicit; there is no silent fallback to the shared-edge algorithm.

Mesher reads the boundary edges in batches, keeping the retained face on
the left when constructing the footprint. This distinguishes holes from
retained islands even when triangles have mixed winding. The patch solver
receives the original interface directions and face IDs.

With Shapely 2.1 and GEOS 3.12 or newer, Mesher can use a faster polygon
union after GEOS verifies that triangles form a non-overlapping coverage
with matching edges. The result must pass the area and cavity checks above.
Older installations and failed checks use the general polygon union.

Backend or validation failures retain a ``cavity-*`` directory whose path is
reported in the exception. It contains ``domain.json``, ``constraints.json``,
``invocation.json`` (the command, working directory, tile/merge identity and core bounds),
``interfaces.json`` and the complete ``backend.log`` for that backend invocation.
Python merge/retry messages and tracebacks remain in the MPI job's stdout/stderr
(or the scheduler job log). Output from different ranks can be interleaved;
match the tile/merge label and ``invocation.json`` before associating a cavity
folder with a later traceback. When refinement fails while splitting a
constrained edge, ``mesh.json.edge.json`` records its endpoints.
For a precision rejection, ``precision.json`` records interface IDs and the
coordinate tolerance, and ``backend.log`` explicitly says the backend was not
started. The same reproduction inputs are retained for inspection.
Subdivision failures preserve a ``repair-*`` directory with parent boundaries,
invocation and log. ``mesh.json.stats.json`` records backend counters on both
success and ordinary failure. Successful calls remove their temporary
directory. Failed-attempt directories can be deleted after diagnosis. The log
is streamed to disk rather than accumulated in the MPI worker's memory.
When final quality checks fail, ``mesh.json.quality.json`` records each rejected
triangle's coordinates, area, minimum angle, constrained edges and failure reason
(area, angle or raster criterion), with counts by reason. No candidate mesh is
written. ``Remesh candidate rejected`` reports a failed attempt; it is not a
terminal merge failure unless recovery is exhausted, a vertex budget is hit, or
the backend is terminated by a signal. Signal termination stops retries immediately.
Merge logs identify the tile/group and report the local neighbour-ring depth and
number of retained faces removed. The final rejected attempt does not announce
or perform growth that would never be retried. Attempt and vertex limits remain
hard limits. The final interface recovery resolves the moving artificial
boundary, but physical constraints, quality requirements or resource limits can
still prevent a valid result.

The vertex-budget error reports the limit, current/input vertex counts and
refinement steps. It is distinct from a GDAL allocation or read error. Inspect
the log and boundary detail before increasing ``mpi_remesh_max_vertices``.
Triangle raster sampling clips windows against all four raster edges and
rejects failed reads before using their data. Disjoint windows supply no raster
samples; this does not extend DEM coverage or make out-of-domain geometry valid
for the final elevation export.

Only validated results are written. Metadata records attempts, original triangles
retained, generated triangles reused, successfully subdivided parents, generated
patch triangle count, local repair count and ``interface_recovery``.
``candidate_interface_faces`` counts affected faces recovered from assembled
candidates; the per-attempt count also appears in debug ``Preserving patch work`` output.
``boundary_halo_area`` records temporary area outside an intermediate group's
core; it is zero for the completed whole-domain merge. Per-attempt
records include cavity area, preserved work and rejection reason. Timings cover
preparation, backend execution, refinement, raster evaluation, validation,
local repair, stitching and I/O. Backend/refinement/raster timings are nested;
local repair time includes its backend and validation. They must not all be added
as independent phases. Backend progress/heartbeats are printed about every ten
seconds while waiting; counters measure work, not a convergence percentage.
Parameters are extracted after geometry is finalized. The distributed MPI
smoother has been removed because it did not preserve the checked constraints
and criteria. Remove ``mpi_lloyd_boundary_tol`` and any nonzero
``mpi_global_lloyd`` from MPI configurations; ``mpi_global_lloyd=0`` remains a
compatibility no-op. Serial Lloyd smoothing is still available via ``lloyd_itr``.

For disk-backed merges, ``input_neighbour_seconds`` includes loading cached
topology or building it for both parents. Each new archive saves the
neighbour table that was already checked during publication, together with
the open edge slots and total area. For a mesh with 32-bit face indices
this costs approximately 12 bytes per face plus 8 bytes per open edge.
The geometry member sizes and CRCs identify the parent generation. Legacy
parents stay readable. Their first use rebuilds the table and saves it
alongside the pending pair's retry state.

On a retry, the coordinator removes disk edges belonging to newly active
faces and adds the edges just exposed on the disk side. Subtracting the
transferred area lets it check the polygonized disk perimeter without
reading every interior triangle again. A discrepancy triggers an independent
area sum. The joined mesh still receives a full topology check before
publication. The merge report separates time in disk coverage, cavity
solves, interface checks, joining and final validation.

The last few stages may have just one long seam remaining. When
``mpi_cavity_workers`` gives that pair more than one rank, the coordinator
can divide a large connected repair between existing boundary vertices.
This avoids introducing a new vertex in a retained triangle just to divide
the work. A proposed cut that crosses a hole or touches the boundary along
its length is skipped. Both workers receive identical stream crossings
on the cut. Between crossings, Mesher spaces the initial points using
the side length of an equilateral triangle at the configured maximum area.
If native refinement adds other points, only pieces missing
those points need to run again. Persistent disagreement removes the cut
locally. Validated pieces remain available for restart.

Disjoint repair regions can use the same team. Components sharing an
editable neighbourhood stay together. The coordinator translates each
worker's native edge subdivisions back to the original retained edge IDs
before accepting a join. It still checks coverage, stream connectivity
and the final disk interface. In ``attempt_stats``, ``parallel_retained_pieces``
counts the accepted pieces of a split repair, ``retained_parallel_ranks``
records the peak number of ranks assigned work and ``piece_solves`` includes
retries. Use ``retained_parallel_seconds`` for wall time. The native timings
sum the work across ranks, which can exceed wall time.

The optional geometric band and fixed-vertex repair can be tested
individually. Changing either selects a separate partial-retry cache
for the pending pair. Already
completed checkpoints continue to be reusable with ``mesher --resume CONFIG.py``.

Pairwise merges keep unaffected interiors on disk. Before the last seam
attempt, the worker checks both input tiles for remaining artificial cuts,
including edges that matched the previous candidate. It loads cut-connected
faces that fit within ``mpi_remesh_max_active_faces``, counting the cached mesh
and its pending expansion against that limit. Disconnected interiors stay on
disk. The worker publishes the merged archive after verifying the interface
edges and the joined mesh topology.

Validation tests
~~~~~~~~~~~~~~~

Build the C++ binary, then run:
::

   PYTHONPATH=src:tests MESHER_TEST_EXE=/absolute/path/to/meshercxx \
       python -m unittest discover -s tests -v

The C++ tests cover overlapping tiles, a shifted seam on sloping terrain, rugged
terrain, holes, disconnected components, crossing physical constraints, a
four-tile junction, retry exhaustion and the vertex budget. Buffered boundary
tests reproduce both unowned three-vertex fragments and owned five-vertex acute
cuts, including at large projected coordinates. A complete tile/group merge
checks that local halo extensions preserve the domain and disappear from the
final result; actual acute physical corners still fail quality. With OpenMPI
available, a four- and six-rank tile/merge/export tests run as well, including a rectangular
grid with an odd number of columns. Without
``MESHER_TEST_EXE``, C++ integration tests are explicitly skipped.

The supplied 463-vertex ``stage0_r3_c1`` cavity is also a regression fixture.
It reproduces the reported angle failures without raster inputs, verifies that
recovery selects all three retained tips near the group boundary, and checks a
controlled local replacement with complete coverage and no overlap. This tests
the rejection/recovery path; a rejected candidate alone does not mean the MPI
run failed. Replaying the entire production retry also requires its retained
triangle connectivity and raster inputs.

The exact 287-vertex ``stage0_r2_c1`` cavity from the 96-rank run is committed
with its 283 retained interfaces. A raster-free replay reproduces the two
reported angle failures (10.2814 and 4.72944 degrees). Recovery selects the two
interfaces incident to a retained tip 10.298 m above the lower group boundary.
A controlled tip removal yields a patch with zero coverage error and no overlap
with the remaining retained footprint. A separate complete merge with that tip
and controlled surrounding connectivity finishes in two attempts, preserves an
unrelated original triangle, and keeps the 5,000 m band unchanged. Small faces
still must satisfy the shape criterion even below ``min_area``.

These files belong to ``stage0_r2_c1``, not the separate 17-vertex
``stage0_r0_c0`` input reported with a CGAL ``n == zone.fh`` assertion. That
17-vertex geometry and its invocation have not been supplied, so this regression
does not establish a fix for that assertion. It remains a backend error, never
an accepted mesh. A candidate rejection followed by successful local recovery
is expected; a terminal traceback or exhausted retries indicates failure.

The exact 288-vertex ``stage0_r5_c2`` input from ``cavity-55lyskn1`` is committed
as ``tests/fixtures/retained_near_touch_cavity.geojson``. Without rasters it
reproduces a release-build segfault in CGAL 6.0.1's edge refinement: a retained
tip is approximately 1.7e-10 metres from the sloping outer boundary. Preflight
selects its two incident interfaces before starting C++. A controlled removal
of that tip exposes three ordinary angle failures; removing those retained
tips then produces a strictly checked patch with complete coverage and no
overlap with the remaining retained footprint. A separate complete merge
test uses the same near-touch triangle and confirms that local recovery keeps
an unrelated original triangle and does not widen the band. A direct native
replay bypasses preflight to check that optimized builds report failure without
a signal. These regressions do not require production rasters, but do not
replay the complete production MPI run or its original retained connectivity.

The C++ raster sampling and refinement-queue ordering regressions can also be built with
``cmake -S . -B build -DBUILD_TESTING=ON`` and ``cmake --build build``; run them
with ``ctest --test-dir build --output-on-failure``. They cover partial/disjoint
windows, rotated geotransforms, large coordinates, valid zeros, NoData,
failed source reads and the ordering requirements of CGAL's refinement queue.
The Python integration suite includes a reduced production staircase boundary
that previously refined exterior faces until the vertex budget was exhausted.
It also covers local recovery from angle failures near a retained protrusion,
preservation of unrelated retained faces, and rejection of the same geometry
when the protrusion is a physical domain boundary that cannot be removed.
Further regressions cover repeatedly subdivided interfaces, growth stopping at
existing cavities, and CGAL-refined sloping physical edges at large projected
coordinates. Genuine gaps and subdivided internal edges remain rejected.
With a short attempt limit, a moving-interface regression requires the final
component recovery and preserves an unchanged disconnected island. A real CGAL
regression forces interface subdivision and verifies recovery while preserving
a physical hole and stream constraint. Budget failures and invalid replacement
coverage still fail without modifying the inputs.
A seven-vertex production-cavity reduction with a synthetic elevation anomaly
checks that raster refinement is not dropped at protected constraint clusters,
in both weighted and unweighted modes. C++ tests check mandatory numeric and
categorical refinement, cached weighted results, disabled numeric rasters and
the minimum-area stop. An unreadable raster regression verifies that triangles
at or below the stopping threshold perform no raster reads, in both weighting
modes and for numeric/categorical inputs. Above the threshold, read errors still
fail explicitly; small triangles with poor angles remain rejected.

Resuming an interrupted MPI run
+++++++++++++++++++++++++++++++

Mesher checkpoints every completed tile and pairwise merge automatically. After
a wall-time limit or merge failure, leave the intermediate directory in place.
Once the old workers have stopped, use the same configuration and output path
with ``mpi_mesh=True`` and ``reuse_mesh=False``::

   mesher --resume config.py

The restart reuses the prepared DEM, domain, constraints and parameter rasters.
For each stage it reports how many outputs it can reuse and schedules the rest.
If 31 of 32 pairs finished, only the outstanding pair needs to run at that stage
when its siblings and their inputs are intact. A replaced tile or merge
invalidates its dependent merges. An unfinished individual merge starts over.
Mesh preparation, parameterization and export run after the final merge.

The checkpoint records the tile grid, geometry criteria, input paths and local
file sizes and modification times. Keep these inputs in place. You can change
the worker count and remesh resource limits while keeping the recorded grid.
Each worker publishes its NPZ before its completion metadata. Resume inspects
the metadata, archive directory and array headers without loading all the
triangles. This check is intended for interrupted writes. It does not scan
the archive payload for storage corruption.

For an interrupted cavity-remesh run created **before checkpoint support**,
keep its original inputs, tolerances, tile layout and band width. Use this
command once to adopt the existing intermediates::

   mesher --resume-legacy config.py

Legacy metadata records tile bounds and face counts but cannot verify the
original DEM or tolerances. Adoption checks the grid against the surviving
tile markers and trusts the supplied configuration for that first restart.
Subsequent restarts use ``--resume``. Running without either flag with
``reuse_mesh=False`` starts a fresh mesh and clears the intermediate directory.

Recovering an earlier MPI run
++++++++++++++++++++++++++++

If the previous run's intermediate directory and final stitched ``.npz`` are
still present, set the following in the original configuration and run Mesher:
::

   mpi_mesh = True
   reuse_mesh = True

Keep the original DEM/output paths. New runs record their grid and final mesh
filename in ``<base_name>_mpi_layout.json``; reuse reads that completed layout
even if ``MPI_nworkers`` has changed. For older runs without this manifest,
keep the original ``MPI_nworkers`` so the saved stitched file can be located. Only a completed cavity-remesh run with matching metadata
is eligible. Mesher skips tile triangulation, validates the loaded topology,
and regenerates the exported mesh and face parameters. The stored
stitched NPZ is not modified. This workflow requires the original raster inputs
and configuration; it cannot recover a complete model from the ``.mesh`` alone.
Normal exported outputs are regenerated, so retain copies of any results you
need to keep. ``meshaudit --rebuild-neighbours`` remains a neighbour-only tool
and will refuse a mesh containing hanging nodes.

Preservation regressions cover multiple split sides, large coordinates, the
minimum-area stop, raster failures above that stop, poor-angle children, unchanged
patch interiors across retries, rollback after a later failure, invalid child
coverage and backend signal termination. A native-backend regression also
creates a controlled gap after accepted subdivision, reproducing candidate face
numbers larger than the old retained-face array. It checks local recovery,
unchanged triangles, complete coverage/topology and rollback on a later budget
failure.

To compare the merge strategies on the same two parents, run from the Mesher
checkout with the usual site MPI launcher and Python environment. Use a new
shared directory for each invocation. A three-rank synthetic run generates
separate parents at 20 m and 30 m with a stream crossing the tile boundary::

   mpirun -n 3 python tests/benchmark_disk_pair.py --synthetic \
       --backend /path/to/meshercxx --work-dir /shared/synthetic-seam-comparison

To isolate a long connected repair, compare serial and parallel repair with
the same cached parent topology. This example makes a 409.6 km seam with
irregular triangle edges, two crossing streams and a flat DEM. The 49,152
released faces give four initial pieces. The test measures wall time from
opening the prepared pair through publication and reports output angles
and areas. It excludes MPI launch and fixture creation::

   mpirun -n 4 python tests/benchmark_disk_pair.py --long-seam 4096 \
       --target-faces 12288 --modes topology parallel \
       --backend /path/to/meshercxx --work-dir /shared/long-seam

To compare a specific late pair, use the original prepared inputs and the
two parent archives in their production order. For FABDEM stage 11, row 1,
column 0, for example::

   d="$HOME/snowcast_domain/snowcastv7/mesher_config/FABDEM"
   mpirun -n 3 python tests/benchmark_disk_pair.py \
       --plan "$d/FABDEM_mpi_checkpoint.json" \
       --left "$d/FABDEM_mpi_stage9_r1_c0.npz" --right "$d/FABDEM_mpi_stage9_r1_c1.npz" \
       --backend /path/to/meshercxx --work-dir /shared/fabdem-stage11-comparison \
       --modes baseline topology retained geometry fixed combined

Each mode writes a JSON report with wall time, memory samples, work counts
and the merge's phase timings. For an interrupted pair, add
``--resume-from "$d/FABDEM_mpi_stage10_r1_c0"`` and start with
``--modes baseline topology``. Use the production executable and original
attempt and resource limits so the partial checkpoint matches. A cold run
compares the selected modes from the same starting geometry. Keep the parents
generated at the requested tolerance since the merge preserves triangles
outside the seam.

The geometric selector reduced regenerated patch triangles from 273 to 83
at 20 m and from 137 to 96 at 30 m in the crossing-stream fixture. At
30 m the smaller patch took an extra inner cavity attempt and increased
elapsed time. This is why the experimental switches default to off.

To isolate the disk coverage cost, run
``PYTHONPATH=src python tests/benchmark_disk_frontier.py``.
On a 1.28-million-face grid, eight expansions of 256 faces took a median
of 1.76 seconds with complete scans and 0.92 seconds with incremental
updates across three runs. Each step produced identical edge owners and
coverage. Building the topology summary took another 0.13 seconds once.
These measurements exclude native refinement and final archive publication.

A reproducible synthetic benchmark compares two tile workers followed by one
pairwise merge with a historical implementation and a serial whole-domain patch
reference (not the complete serial CLI preprocessing/export pipeline):
::

   git show 23b9658:src/mesher/mesher_utls/mpi_remesh.py > /tmp/baseline_mpi_remesh.py
   PYTHONPATH=src python tests/benchmark_mpi_preservation.py \
       --backend /path/to/new/meshercxx \
       --baseline-backend /path/to/old/meshercxx \
       --baseline-module /tmp/baseline_mpi_remesh.py \
       --size 1200 --output /tmp/preservation-benchmark.json

Results include wall/CPU time, sampled Linux process-tree PSS, triangle counts
and repeated cavity work. This is a local regression benchmark, not evidence of
cluster scaling or production TVC speedup. Real DEM/Hansen inputs and retained
tile arrays are still needed for that comparison.

One local run (CGAL 6.0.1, GDAL 3.10.3, identical 1200 x 600 synthetic domain,
maximum area 8, minimum area 0.25, elevation tolerance 1) produced:

.. list-table:: Synthetic preservation benchmark
   :header-rows: 1

   * - Method
     - Generation wall time
     - Merge wall time
     - Merge attempts
     - Generated patch triangles
   * - Previous implementation (23b9658)
     - 38.77 s
     - 35.50 s
     - 11
     - 357,077
   * - Preserved work
     - 6.46 s
     - 3.36 s
     - 4
     - 926
   * - Serial whole-domain patch reference
     - 5.67 s
     - N/A
     - N/A
     - N/A

The preserved-work merge retained 135,687 of the initial 135,735 retained
triangles and reused 967 generated triangles in its final result. It subdivided
38 parents and did not use broad recovery. Generation was about six times faster
than the previous MPI strategy, while the serial reference remained faster in
this case. The final meshes have approximately 137,000 triangles and all pass
independent coverage/topology checks. Raw CPU, sampled process-tree PSS and
per-attempt measurements are in ``mpi-preservation-benchmark.json``. Timing is
machine-dependent and is not a production performance guarantee.
