# Adaptive sample execution checks

The [S09e checks](../@engine/test/spatial-accuracy/adaptive/AdaptiveChecks.cpp) run the S02 plan through S03 with prescribed law inputs and an ordinary S09d matter view. They use the separate spatial accuracy executable. The [refinement policy](refinement-requests.md), [material restriction](material-refinement.md) and [contact settlement](refinement-flux.md) define the production contracts.

## Control geometry and independent answers

The lane starts at planet-frame XYZ `(64, −32, 16) m`. Three unit cubes fill local X from 0 to 3 m. An independent cube fills 3.25 to 4.25 m. All cubes fill local Y and Z from 0 to 1 m and use six tetrahedra each. Each owner carries 1 kg of the first component, 2 kg of the second, and 100 J of internal energy. The first cube also carries a 12 J/m⁴ energy density gradient along X, with zero integral of its affine correction on each initial owner. Total occupation is 4 m³, the gap has zero occupation, and the total inventory is 24 kg, 48 kg and 2,400 J with zero momentum.

The imposed 2 J/(m²·s) transfer crosses the face at local X = 1 m. Its area is 1 m² independently of the partition. Two accepted one-second substeps therefore leave 596 J in the first cube and 604 J in the second. An absolute tolerance of 10⁻¹⁰ J covers rounding of stored and integrated child energies. The control checks the exact clock increment, material revision and replay separately from that physical tolerance.

The law inputs supply a closed energy density bound below 650 J/m³. The moving stimulus supplies a separate bound of 0.125 W above its 0.0625 W activity threshold. The test attributes the stimulus to internal evolution or inflow at different visits. These are prescribed signals for the control. The accuracy box has a reach of 0.375 m and the control asks for maximum owner volume of 0.125 m³. An initial tetrahedron has volume 1/6 m³ and its two children have volume 1/12 m³ each.

## Rollback, replay and neighboring reads

The same two-second sample runs with temporal subdivision first and with material restriction first. The replay compares the exact field and geometry bits, index, clock and continuation with one worker, three workers, reversed ready-batch order and partial work allowances. A following step reuses the retained fields and applies the same contact calculation. The subinterval entry check verifies that an invalid child root leaves the current lease intact.

A private refinement precedes both an evaluation-budget failure and a prescribed transfer failure. A newer attempt also commits a different partition between completion and collection of an older batch. Each failed or superseded attempt must leave the authoritative sample intact. An omitted incoming-signal bound must produce a rejection. Two equal requests must fit the measured single-request work and state caps and commit the same bits. Lowering either cap by one unit must roll back a private repair. Two requests that claim equivalence with different costs must be rejected.

A read centered at local X = 1.5 m uses either a 0.375 m or a 0.875 m reach. Only the wider box touches the changed owners on the first metre. The check requires execution of the coarse proposal at the contact for 1 J and reevaluation from the refined support for 2 J. The accepted ledger must transfer exactly 2 J. A fresh calculation that rebuilds the refined spatial index must commit the same bits. The flux law also declares a box centered at local X = 3 m with a 1.25 m reach. A single read of that box locates both facing surfaces and contains 2.25 m³ of occupied material. A prescribed transfer between the two facing owners has no common contact through the 0.25 m gap. Each body bordering that gap still holds 600 J after the step.

## Substep controls

A spatial request is valid only from 1 to 2 s. A transfer across a 0.5 m² triangular face deposits 1 J in the upper tetrahedron during the first second. The tetrahedron has volume 1/3 m³, and the deposited energy has zero Z moment. These constraints determine the affine increment `(8 − 10 Z) J/m³` before the spatial repair. The final density at Z = 0.125 m must be 306.75 J/m³ for either request rank. The executive on `f616c2f6` gave 311 J/m³ when space ranked first. On `5f330b82` both rankings gave 306.75 J/m³.

A separate run applies transfers in both substeps. The test pauses after the first private result and measures the material and index payloads with the platform's storage functions. During second-substep settlement the base, first result, next matter and point arrays coexist. Their storage gives a lower bound using the platform's own type sizes. The executive must refuse a cap one byte below that bound and retain the original publication. On `f616c2f6` on macOS arm64, a cap of 2,863 B still committed while at least 2,864 B were live. The executive reported 2,456 B. On `5f330b82` the same cap rejected the second substep and preserved the original publication. The unrestricted run reported a peak of 3,096 B.

For admission, cap work at the cost of publishing the unchanged two-owner partition. The control supplies one or nine optional requests whose individual work estimates already exceed that cap. Their accuracy boxes are distinct and intersect occupied support. A request costing one work unit must also defer once publication has reserved the full cap. Every request must be recorded as deferred. The exact clock advances by one second, and the committed material and continuation must match the sample submitted with an empty request list. The work and evaluation counters must also match. Reversing the nine requests must give the same ordered deferrals. On `c1ffc12e`, one optional request used one unit before deferral and blocked publication at the five-unit cap. On `24313732`, all variants committed at the five-unit cap with the same work and evaluation counts as bare publication.

A zero work estimate still needs a unit for the refinement action. With all work reserved for publication, the selector must report this before testing intersections. A separate control reserves ten units for publication and one mandatory contact update. A 2 W/m² flux across 0.5 m² for one second leaves 99 J on the donor and 101 J on the receiver. Its optional accuracy box is vacuum with one broad-phase candidate. With the optional request, the work count and committed result must match those of the contact update alone. On `24313732`, the zero estimate reached owner search. In the contact case the vacuum intersection test consumed one unit and prevented publication. On `22ec7273`, the zero estimate was deferred before owner search and the contact case committed at ten units with 99 J and 101 J. Nine one-unit requests also gave the same ordered deferrals in both submission orders at the five-unit publication cap. A three-second control with two known cuts and a cap of 22 work units first submits the optional vacuum request in the first substep, while the second cut remains reserved from the parent interval. Estimates of zero and one work unit are both deferred in that substep, including when two laws request the same cut times, and the sample commits with 97 J on the donor and 103 J on the receiver.

## Reproduction and costs

Run from the repository root.

```sh
(cd @app && xmake f -m release -y && xmake build -j 2 derivean-spatial-accuracy-tests)
.out/engine/derivean-spatial-accuracy-tests
```

The `S09e passage` line reports owner count, retained field and index storage, copied field payload, graph evaluations, reader invalidations and peak candidate bytes tracked by the executive. The active site visits local X intervals starting at 0, 1, 2, 1 and 0 m, then repeats the same route. Each first visit to a station adds six volumes. The last two visits and the second trip should add zero. The detached cube and the 0.25 m gap bound the region that can change under this stimulus.

The `S09e quiet step` line reports the median of seven serial steps from each fixed snapshot. It compares the original 24 owners with the retained partition at the same physical input, after removing the stimulus. Use the evaluation and byte counts to compare builds. Wall time varies with host load. Candidate bytes cover the simultaneous material and index payloads and tracked work storage. This measure omits allocator overhead and temporary exact-arithmetic allocations.

## Release measurement on macOS arm64

On `24313732`, the first trip changed the owner count from 24 to 42 and retained field plus index storage from 8,224 to 11,472 bytes. The second trip stayed at 42 owners and 11,472 bytes.

| Measure | First trip | Repeat trip |
| --- | ---: | ---: |
| Copied field payload | 52,480 B | 38,680 B |
| Graph evaluations | 21 | 15 |
| Invalidated reader slots | 3 | 0 |
| Peak accounted candidate memory | 33,408 B | 22,944 B |

The quiet step took a median of 1.52 ms on the coarse snapshot and 2.96 ms with the retained partition. Both did three graph evaluations. Copied field payload rose from 4,376 to 7,736 bytes. A focused executable running the complete adaptive group finished in 0.41 s elapsed with a maximum resident set of 4,325,376 bytes measured by macOS `/usr/bin/time -lp`. The process figure includes the executable and all adaptive controls.

The original executive from `10bcee3c` with settlement from `92adb629` refused publication for two equal candidates at the single-request budget of 486 work units. Revision `48f5fdcc` accepted both forms with the same work and identical committed state.
