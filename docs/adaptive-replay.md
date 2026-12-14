# Adaptive planet replay

The standalone native restart test runs an uninterrupted reference, an archive writer and a reader in separate processes. The writer compares every boundary it visits with the reference before saving. The reader starts with a new run identity, rebuilds derived data, compares the restored sample and advances from it. The comparison uses the bits of each physical scalar on the same platform and build. The evidence files are temporary test data with native representations. The [planet archive](planet-archive.md) defines the durable representation.

## Production planet

The real-planet run uses the production graph with seed 42, 43 and each supported initial resolution. Its independent reference includes Deep Time steps 0 through 16 and the Day Time transition. It saves and resumes steps 0, 5 and 16 and the first Day Time boundary. The 200-region seed 42 case also checkpoints after 37 exact intervals of 1/128 s and continues to one second. A separate seed 43 run at 800 initial regions sets the mixing amplitude to zero and checks that every boundary keeps the initial count. At 800 initial regions with the default amplitude, seed 42 must already have added owners by step 5.

The test compares the full S01 inventory and ordered layer links, every spatial index entry and the layout, material and phase properties, gravity field sources and mechanics, exact clock, and the surface reference. Every boundary probes point ownership and material at XYZ (−2 496 000, 1 872 000, 2 340 000) m and its antipode. After division, the first point moves to the centroid of the last added tetrahedron. The reader probes the two sites in reverse order when it restores a boundary. At step 5 on the 800-region case with added owners, each location also uses the production inspector query at the point and on 100 km and 500 km half-width neighborhoods. Run identities and original configuration metadata are checked independently. The changed-seed checkpoint verifies that seed provenance alone does not regenerate the material of an existing run.

## Affine control

The affine test reuses the tetrahedron pair from the S09e second-half repair geometry. It places the interface at XYZ (64, −32, 16) m and adds a detached copy of the upper tetrahedron two metres away in X. The physical inputs are prescribed test data. Relative to the local interface at height zero, the upper tetrahedron has height 2 m and volume 1/3 m³. Its energy density is `300 + 12(z − 1/2)` J/m³. The first constituent density is `6 + 6(z − 1/2)` kg/m³. The Y component of momentum density is `8(z − 1/2)` kg/(m² s). The second constituent is uniform. The clipped tip with `z ≥ 1 m` is a translated half-scale tetrahedron.

| Observable | Whole upper tetrahedron | Clipped tip |
| --- | ---: | ---: |
| Occupied volume in m³ | 1/3 | 1/24 |
| Energy in J | 100 | 12.875 |
| Mass of the varying constituent in kg | 2 | 7/16 |
| Linear momentum in kg·m/s | (0, 0, 0) | (0, 1/4, 0) |
| Angular momentum in kg·m²/s about the local origin | (−2/5, 0, −1/15) | (−13/40, 0, 7/240) |

The centroid uses barycentric means of 1/4. The angular integral uses barycentric second moments of 1/10 for a squared coordinate and 1/20 for distinct coordinates, as in Powell and Abel (2015), equations 3.2 and 3.3. The 10⁻¹¹ absolute tolerances cover the rounded child inventories and their physical integrals for this well-conditioned metre-scale control. Cross-process comparisons still require identical bits. The tip must keep its 318 J/m³ maximum and its 315 J/m³ interior probe. The exact interface section retains area 1/2 m² at Z = 16 m and a vacuum interval separates the detached body. [Source and credits](credits.md#geometry-and-numerical-methods)

The first one-second root interval divides the near sender and the detached body, increasing the total count from 3 to 5. The writer archives the confirmed sample with the independent transfer coefficient. The reader rebuilds point and contact candidates from the tetrahedra and proposes division of both the receiver and the detached tip in the next one-second interval. The receiver splits through the shared face and each child receives energy through a distinct contact. The two divisions produce 7 regions. The prescribed contact rate is the difference of the two energy-density traces divided by the saved scale of 54 J/m³ per unit of J/(m² s). The face traces are 294 and 240 J/m³, so the real transfer is 1/2 J. Using the full upper tetrahedron mean of 300 J/m³ would instead give 5/9 J. The control checks the resulting 99.5 and 40.5 J inventories, 0.25 J transferred to each receiver child, constituent and momentum integrals, and retained detached detail. This is a replay sensitivity control using the S09e executive and contact transfer path. Its programmed coefficient describes no material law.

The three processes use one, two and four workers. The reader reverses graph evaluation order on multi-item batches, reverses spatial visits and submits the two refinement proposals and the two transfer proposals in reverse order. Separate event experiments exercise an in-flight energy obligation across the Deep Time and Day Time boundary.

## Running

From the repository root on the same production CPU build used for the rest of the checks.

```sh
xmake -P @app build -j 2 derivean-planet-restart-tests
python3 @engine/test/planet-restart/verify.py .out/engine/derivean-planet-restart-tests
```

Add `--affine-only` for the separated body control or `--seed 42 --refinement 1` for the seed 42 and 800-region production case. Use `--seed 43 --refinement 1 --mixing quiet` for the quiet planet alone. On Windows, use the test binary's `.exe` path. Each subprocess has a ten-minute timeout. Slots and evidence live under a temporary directory beside the binary and are removed after the program exits.
