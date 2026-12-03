// Cohesive P1 thin-sheet membrane assembly (sequential shear + step-invariant bulk, fused row
// build), mixed-precision GMG-PCG solve with lazy V-cycle reuse and Eisenstat-Walker tolerance
// scaling, and delta-only cached-strain force-residual evaluation (984 lines).
#include "sphere/fn/LidMomentumInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/service/Workers.hpp"
#include "petrology/constant/Crust.hpp"
#include "profile/fn/StepProfile.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace derivean::sim {

void LidMomentumWorkspaceDeleter::operator()(LidMomentumWorkspace* ws) const noexcept {
    delete ws;
}

LidMomentumWorkspacePtr makeLidMomentumWorkspace() {
    return LidMomentumWorkspacePtr(new LidMomentumWorkspace());
}

namespace {

constexpr int LidParallelCells = 2048;

struct DrivingForce {
    TangentVector rhs, speed;
};

void validateFields(const grid::IcoGrid& grid, std::span<const double> lengthSquared,
                    std::span<const geometry::Vec3> target, std::span<const geometry::Vec3> velocity,
                    std::span<const LidColumnStress> columnStress, std::span<const geometry::Vec3> slabPull,
                    const LidMomentumGeometry* geometry, std::span<const double> basalDragScale = {}) {
    if (target.size() != size_t(grid.cells) || velocity.size() != target.size() || lengthSquared.size() != target.size()
        || (!columnStress.empty() && columnStress.size() != target.size())
        || (!slabPull.empty() && slabPull.size() != target.size())
        || (!basalDragScale.empty() && basalDragScale.size() != target.size())
        || (geometry && geometry->grid != &grid))
        throw std::invalid_argument("lid momentum fields do not match the grid");
    for (double length : lengthSquared)
        if (!(length >= 0.0) || !std::isfinite(length)) throw std::invalid_argument("invalid squared lid screening length");
    for (const auto& [potential, bulkLengthSquared] : columnStress)
        if (!std::isfinite(potential) || !std::isfinite(bulkLengthSquared) || bulkLengthSquared < 0.0)
            throw std::invalid_argument("invalid lid column stress");
    for (double scale : basalDragScale)
        if (!(scale > 0.0) || !std::isfinite(scale)) throw std::invalid_argument("invalid basal drag scale");
}

inline double membraneProduct(double weight, double bulkWeight, PlanarStrain a, PlanarStrain b) {
    const double traceProduct = (a.xx + a.yy) * (b.xx + b.yy);
    return weight * (a.xx * b.xx + a.yy * b.yy + 2.0 * a.xy * b.xy + traceProduct)
         + bulkWeight * traceProduct;
}

DrivingForce drivingForce(const TangentFrame& frame, double dragArea, double inverseArea, bool closed, geometry::Vec3 target,
                          const geometry::Vec3* pressure, const geometry::Vec3* slabPull) {
    const auto basal = closed ? frame.coordinates(target) : TangentVector{};
    auto rhs = basal * dragArea;
    if (pressure) rhs = rhs + frame.coordinates(*pressure);
    if (closed && slabPull) rhs = rhs + frame.coordinates(*slabPull) * (astronomy::JulianYear / petrology::BasalDrag);
    return {rhs, pressure || slabPull ? rhs * inverseArea : basal * (dragArea * inverseArea)};
}

double forceToleranceSquared(double peakForcingSquared) {
    return std::max(1.0e-12, 1.0e-6 * peakForcingSquared);
}

int solvePcg(const LidMomentumGeometry& geometry, LidMomentumWorkspace& ws,
             std::span<const TangentVector> rhs, std::span<const double> invArea,
             double toleranceSquared, double tolScale, bool rebuildMg, core::Workers* workers) {
    const grid::IcoGrid& grid = *geometry.grid;
    const int n = grid.cells;
    const size_t blocks = size_t(lidBlockCount(n));
    ws.partialScalar.resize(blocks);
    ws.applied.resize(size_t(n));
    ws.residual.resize(size_t(n));
    ws.direction.resize(size_t(n));
    ws.preconditioned.resize(size_t(n));

    auto& velocity = ws.tangentVelocity;
    auto& applied = ws.applied;
    auto& residual = ws.residual;
    auto& direction = ws.direction;
    auto& preconditioned = ws.preconditioned;
    auto& partial = ws.partialScalar;

    core::Workers* cgWorkers = n >= LidParallelCells ? workers : nullptr;

    profile::StepProfile* prof = profile::activeProfile();
    profile::ScopedTimer solveTimer(prof ? &prof->lidSolveUs : nullptr);
    if (prof) prof->lidSolves.fetch_add(1, std::memory_order_relaxed);

    const LidRow* __restrict rowPtr = ws.rows.data();
    const auto* __restrict nbrPtr = geometry.multigrid.levelNbr.back().data();
    const TangentVector* __restrict rhsPtr = rhs.data();
    const double* __restrict invAreaPtr = invArea.data();
    TangentVector* __restrict velPtr = velocity.data();
    TangentVector* __restrict appPtr = applied.data();
    TangentVector* __restrict resPtr = residual.data();
    TangentVector* __restrict dirPtr = direction.data();
    TangentVector* __restrict prePtr = preconditioned.data();
    const ColBlock2x2F32* __restrict invDiagF32Ptr = ws.invDiagF32.data();

    const auto reduceSum = [&] {
        double sum = 0.0;
        for (double v : partial) sum += v;
        return sum;
    };
    const auto reduceMax = [&] {
        double peak = 0.0;
        for (double v : partial) peak = std::max(peak, v);
        return peak;
    };

    if (rebuildMg) ws.mgReady = false;
    bool mgBuiltThisSolve = ws.mgReady && ws.mgGrid == &grid;
    ws.residualExact = true;

    bool initialResDone = false;
    if (!mgBuiltThisSolve) {
        // Check initial residual before paying Galerkin coarsening when already converged.
        forLidBlocks(n, cgWorkers, [&](int block, int first, int last) {
            double peak = 0.0;
            int i = first;
            for (; i + 2 <= last; i += 2) {
                TangentVector v0, v1;
                applyLidRow2(rowPtr[i], rowPtr[i + 1], nbrPtr[i], nbrPtr[i + 1], velPtr, i, i + 1, v0, v1);
                const TangentVector r0 = rhsPtr[i] - v0;
                const TangentVector r1 = rhsPtr[i + 1] - v1;
                resPtr[i] = r0;
                resPtr[i + 1] = r1;
                const double ia0 = invAreaPtr[i], ia1 = invAreaPtr[i + 1];
                const double sq0 = dot(r0, r0) * ia0 * ia0;
                const double sq1 = dot(r1, r1) * ia1 * ia1;
                peak = std::isfinite(sq0) ? std::max(peak, sq0) : std::numeric_limits<double>::infinity();
                peak = std::isfinite(sq1) ? std::max(peak, sq1) : std::numeric_limits<double>::infinity();
            }
            for (; i < last; ++i) {
                const TangentVector r = rhsPtr[i] - applyLidRow(rowPtr[i], nbrPtr[i], velPtr, i);
                resPtr[i] = r;
                const double invA = invAreaPtr[i];
                const double resSq = dot(r, r) * invA * invA;
                peak = std::isfinite(resSq) ? std::max(peak, resSq) : std::numeric_limits<double>::infinity();
            }
            partial[size_t(block)] = peak;
        });
        if (reduceMax() <= toleranceSquared) return 0;
        if (prof) prof->mgRebuilds.fetch_add(1, std::memory_order_relaxed);
        setupLidMultigrid(geometry.multigrid, ws.rows, ws.edgeBlocks, ws.mg, workers);
        ws.mgReady = true;
        ws.mgGrid = &grid;
        mgBuiltThisSolve = true;
        initialResDone = true;
    }

    const bool hasMgFineLevel = geometry.multigrid.topLevel() >= 1;
    const bool loopFuse = hasMgFineLevel
        && ws.mg.levels.size() == size_t(geometry.multigrid.topLevel()) + 1
        && ws.mg.levels.back().b.size() >= size_t(n)
        && ws.mg.levels.back().u.size() >= size_t(n)
        && ws.mg.levels.back().tmp.size() >= size_t(n);
    const bool fineSingleSmooth = lidUseSingleFineSmooth(n);
    const float fineStep1Omega = fineSingleSmooth ? LidSingleStepOmega : LidChebOmega1;
    TangentVectorF32* __restrict mgBPtr = loopFuse ? ws.mg.levels.back().b.data() : nullptr;
    TangentVectorF32* __restrict mgStep1Ptr = loopFuse
        ? (fineSingleSmooth ? ws.mg.levels.back().u.data() : ws.mg.levels.back().tmp.data())
        : nullptr;

    // Shared scalars broadcast by tid=0 between team barriers.
    double sharedMaxSq = 0.0;
    double sharedWork = 0.0;
    double sharedPreDot = 0.0;
    double sharedRz = 0.0;
    double sharedStep = 0.0;
    double sharedBeta = 0.0;
    int sharedIters = 0;
    int sharedAction = 0; // 0 = continue, 1 = done, 2 = restart-continue, 3 = error
    const char* sharedError = nullptr;

    auto runSolverBody = [&](int tid, int teamSize, core::Workers::TeamBarrier& barrier) {
        auto applyTeam = [&](const TangentVector* __restrict uPtr) {
            forLidBlocksTeam(n, tid, teamSize, [&](int block, int first, int last) {
                double q = 0.0;
                int i = first;
                for (; i + 2 <= last; i += 2) {
                    TangentVector v0, v1;
                    applyLidRow2(rowPtr[i], rowPtr[i + 1], nbrPtr[i], nbrPtr[i + 1], uPtr, i, i + 1, v0, v1);
                    appPtr[i] = v0;
                    appPtr[i + 1] = v1;
                    q += dot(uPtr[i], v0);
                    q += dot(uPtr[i + 1], v1);
                }
                for (; i < last; ++i) {
                    const TangentVector value = applyLidRow(rowPtr[i], nbrPtr[i], uPtr, i);
                    appPtr[i] = value;
                    q += dot(uPtr[i], value);
                }
                partial[size_t(block)] = q;
            });
            barrier.sync(teamSize);
            if (tid == 0) sharedWork = reduceSum();
            barrier.sync(teamSize);
        };

        auto applyAndResidualTeam = [&](bool fuseStep1) {
            forLidBlocksTeam(n, tid, teamSize, [&](int block, int first, int last) {
                double peak = 0.0;
                int i = first;
                for (; i + 2 <= last; i += 2) {
                    TangentVector v0, v1;
                    applyLidRow2(rowPtr[i], rowPtr[i + 1], nbrPtr[i], nbrPtr[i + 1], velPtr, i, i + 1, v0, v1);
                    const TangentVector r0 = rhsPtr[i] - v0;
                    const TangentVector r1 = rhsPtr[i + 1] - v1;
                    resPtr[i] = r0;
                    resPtr[i + 1] = r1;
                    if (fuseStep1) {
                        const TangentVectorF32 b0{float(r0.x), float(r0.y)};
                        const TangentVectorF32 b1{float(r1.x), float(r1.y)};
                        mgBPtr[i] = b0;
                        mgBPtr[i + 1] = b1;
                        mgStep1Ptr[i] = invDiagF32Ptr[i].apply(b0) * fineStep1Omega;
                        mgStep1Ptr[i + 1] = invDiagF32Ptr[i + 1].apply(b1) * fineStep1Omega;
                    }
                    const double ia0 = invAreaPtr[i], ia1 = invAreaPtr[i + 1];
                    const double sq0 = dot(r0, r0) * ia0 * ia0;
                    const double sq1 = dot(r1, r1) * ia1 * ia1;
                    peak = std::isfinite(sq0) ? std::max(peak, sq0) : std::numeric_limits<double>::infinity();
                    peak = std::isfinite(sq1) ? std::max(peak, sq1) : std::numeric_limits<double>::infinity();
                }
                for (; i < last; ++i) {
                    const TangentVector r = rhsPtr[i] - applyLidRow(rowPtr[i], nbrPtr[i], velPtr, i);
                    resPtr[i] = r;
                    if (fuseStep1) {
                        const TangentVectorF32 bi{float(r.x), float(r.y)};
                        mgBPtr[i] = bi;
                        mgStep1Ptr[i] = invDiagF32Ptr[i].apply(bi) * fineStep1Omega;
                    }
                    const double invA = invAreaPtr[i];
                    const double resSq = dot(r, r) * invA * invA;
                    peak = std::isfinite(resSq) ? std::max(peak, resSq) : std::numeric_limits<double>::infinity();
                }
                partial[size_t(block)] = peak;
            });
            barrier.sync(teamSize);
            if (tid == 0) sharedMaxSq = reduceMax();
            barrier.sync(teamSize);
        };

        auto preconditionTeam = [&](std::span<const TangentVector> r, std::span<TangentVector> z, bool preStep1Ready) {
            applyLidMultigridVcycleTeam(geometry.multigrid, ws.rows4F32, ws.invDiagF32, ws.mg,
                                        r, z, tid, teamSize, barrier, sharedPreDot, preStep1Ready);
            if (!(sharedPreDot > 0.0) || !std::isfinite(sharedPreDot)) {
                const TangentVector* __restrict rIn = r.data();
                TangentVector* __restrict zOut = z.data();
                forLidBlocksTeam(n, tid, teamSize, [&](int block, int first, int last) {
                    double q = 0.0;
                    for (int i = first; i < last; ++i) {
                        const ColBlock2x2& d = rowPtr[i].diag;
                        const Block2x2 invD = invertBlock({d.c0x, d.c1x, d.c0y, d.c1y});
                        const TangentVector zi = invD.apply(rIn[i]);
                        zOut[i] = zi;
                        q += dot(rIn[i], zi);
                    }
                    partial[size_t(block)] = q;
                });
                barrier.sync(teamSize);
                if (tid == 0) sharedPreDot = reduceSum();
                barrier.sync(teamSize);
            }
        };

        if (!initialResDone) {
            applyAndResidualTeam(loopFuse);
            if (sharedMaxSq <= toleranceSquared) return;
        }
        preconditionTeam(residual, direction, !initialResDone && loopFuse);
        if (tid == 0) {
            sharedRz = sharedPreDot;
            if (!std::isfinite(sharedRz) || !(sharedRz > 0.0)) {
                sharedError = "lid membrane preconditioner returned non-positive or non-finite dot product";
                sharedAction = 3;
            }
        }
        barrier.sync(teamSize);
        if (sharedAction == 3) return;

        constexpr int MaxIterations = 4096;
        for (int iteration = 0; iteration < MaxIterations; ++iteration) {
            if (tid == 0) {
                ++sharedIters;
                if (prof) prof->lidCgIters.fetch_add(1, std::memory_order_relaxed);
            }
            applyTeam(dirPtr);
            if (tid == 0) {
                sharedStep = sharedRz / sharedWork;
                const bool bad = !(sharedStep > 0.0) || !std::isfinite(sharedStep)
                              || !(sharedWork > 0.0) || !std::isfinite(sharedWork);
                sharedAction = bad ? 3 : 0;
            }
            barrier.sync(teamSize);
            if (sharedAction == 3) {
                applyAndResidualTeam(loopFuse);
                if (sharedMaxSq <= toleranceSquared) return;
                if (tid == 0) sharedError = "lid membrane lost positive conjugate-gradient descent";
                return;
            }

            const double step = sharedStep;
            forLidBlocksTeam(n, tid, teamSize, [&](int block, int first, int last) {
                double peak = 0.0;
                for (int i = first; i < last; ++i) {
                    velPtr[i] = velPtr[i] + dirPtr[i] * step;
                    const auto r = resPtr[i] - appPtr[i] * step;
                    resPtr[i] = r;
                    if (loopFuse) {
                        const TangentVectorF32 bi{float(r.x), float(r.y)};
                        mgBPtr[i] = bi;
                        mgStep1Ptr[i] = invDiagF32Ptr[i].apply(bi) * fineStep1Omega;
                    }
                    const double invA = invAreaPtr[i];
                    const double resSq = dot(r, r) * invA * invA;
                    peak = std::isfinite(resSq) ? std::max(peak, resSq) : std::numeric_limits<double>::infinity();
                }
                partial[size_t(block)] = peak;
            });
            barrier.sync(teamSize);
            if (tid == 0) {
                sharedMaxSq = reduceMax();
                if (sharedMaxSq <= toleranceSquared) {
                    if (tolScale > 1.0 && sharedIters < 8) {
                        ws.residualExact = false;
                        sharedAction = 1;
                    } else {
                        sharedAction = 2;
                    }
                } else {
                    sharedAction = 0;
                }
            }
            barrier.sync(teamSize);
            if (sharedAction == 1) return;
            if (sharedAction == 2) {
                applyAndResidualTeam(loopFuse);
                if (tid == 0) ws.residualExact = true;
                if (sharedMaxSq <= toleranceSquared) return;
                preconditionTeam(residual, direction, loopFuse);
                if (tid == 0) {
                    sharedRz = sharedPreDot;
                    sharedAction = 0;
                }
                barrier.sync(teamSize);
                continue;
            }

            preconditionTeam(residual, preconditioned, loopFuse);
            if (tid == 0) {
                sharedBeta = sharedPreDot / sharedRz;
                sharedRz = sharedPreDot;
            }
            barrier.sync(teamSize);
            const double beta = sharedBeta;
            forLidBlocksTeam(n, tid, teamSize, [&](int, int first, int last) {
                for (int i = first; i < last; ++i)
                    dirPtr[i] = prePtr[i] + dirPtr[i] * beta;
            });
            barrier.sync(teamSize);
        }

        applyAndResidualTeam(false);
        if (tid == 0 && sharedMaxSq > toleranceSquared)
            sharedError = "lid membrane did not converge to the force tolerance";
    };

    if (cgWorkers) {
        // Cap spin-barrier persistent team at 8 threads: balances authoritative L5's 20 blocks
        // while leaving OS/compositor headroom on desktop P-cores to avoid barrier preemption convoys.
        const int maxP = std::min(8, int(cgWorkers->threads()) + 1);
        cgWorkers->runTeam(maxP, runSolverBody);
    } else {
        core::Workers::TeamBarrier local;
        runSolverBody(0, 1, local);
    }
    if (sharedError) throw std::runtime_error(sharedError);
    return sharedIters;
}

} // namespace

const LidMomentumForcing& prepareLidMomentumForcing(const grid::IcoGrid& grid, std::span<const double> lidThickness,
                                                    std::span<const geometry::Vec3> target,
                                                    std::span<const LidColumnStress> columnStress,
                                                    std::span<const geometry::Vec3> slabPull,
                                                    const LidMomentumGeometry& geometry,
                                                    std::span<const double> basalDragScale, core::Workers* workers,
                                                    LidMomentumWorkspace& ws,
                                                    std::span<const double> passiveDragScale,
                                                    std::span<const double> triCompliance) {
    const int cells = grid.cells;
    if (!passiveDragScale.empty() && passiveDragScale.size() != size_t(cells))
        throw std::invalid_argument("passive drag scale does not match the grid");
    for (double p : passiveDragScale)
        if (!(p >= 0.0) || !std::isfinite(p)) throw std::invalid_argument("invalid passive drag scale");
    const size_t triCount = grid.triangles.size();
    if (!triCompliance.empty() && triCompliance.size() != triCount)
        throw std::invalid_argument("triangle compliance does not match the grid");

    core::Workers* workPool = cells >= LidParallelCells ? workers : nullptr;
    ws.assembledGrid = nullptr;
    auto& f = ws.forcing;
    f.grid = &grid;
    f.triBulkWeight.resize(triCount);
    f.triPressureForce.resize(triCount);
    f.triCompliance.resize(triCount);
    f.triActive.resize(triCount);
    const bool hasCompliance = !triCompliance.empty();
    const bool hasColumn = !columnStress.empty();
    forLidBlocks(int(triCount), workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            f.triCompliance[size_t(i)] = hasCompliance ? std::clamp(triCompliance[size_t(i)], 1.0e-4, 1.0) : 1.0;
            const auto [a, b, c] = grid.triangles[size_t(i)].v;
            if (lidThickness[size_t(a)] <= 0.0 || lidThickness[size_t(b)] <= 0.0 || lidThickness[size_t(c)] <= 0.0) {
                f.triActive[size_t(i)] = 0;
                f.triBulkWeight[size_t(i)] = 0.0;
                f.triPressureForce[size_t(i)] = {};
                continue;
            }
            f.triActive[size_t(i)] = 1;
            if (hasColumn) {
                const auto& grad = geometry.triGrad[size_t(i)];
                const auto [potentialA, bulkA] = columnStress[size_t(a)];
                const auto [potentialB, bulkB] = columnStress[size_t(b)];
                const auto [potentialC, bulkC] = columnStress[size_t(c)];
                const TangentVector gradient = grad.gradB * (potentialB - potentialA)
                                              + grad.gradC * (potentialC - potentialA);
                const double area = 0.5 * geometry.triTwiceArea[size_t(i)];
                f.triPressureForce[size_t(i)] = geometry.triPlane[size_t(i)].vector(gradient) * (-area / 3.0);
                // Reuss (1929) harmonic (series-compliance) bulk averaging matches harmonicTriLength
                // shear so damaged fault rows relax bulk stiffness without hitting the Voigt 3:1
                // floor or locking P1 triangles (Hughes 2000 §4.2, credits/planet.md). Across steep
                // crustal-thickness cliffs bordering thin/bare-mantle cells (bulk -> 0 while |grad G|
                // is large), preserve backward-Euler GPE stabilization via the cliff-weighted P1
                // mean restoring stiffness so bare neighbors cannot zero implicit GPE stability.
                const double hBulk = harmonicTriLength(bulkA, bulkB, bulkC);
                const double maxPot = std::max({potentialA, potentialB, potentialC});
                const double minPot = std::min({potentialA, potentialB, potentialC});
                const double potScale = std::max({std::abs(potentialA), std::abs(potentialB), std::abs(potentialC)});
                const double cliffShare = potScale > 0.0 ? std::clamp((maxPot - minPot) / potScale, 0.0, 1.0) : 0.0;
                const double meanBulk = (bulkA + bulkB + bulkC) * (1.0 / 3.0);
                const double triBulk = std::max(hBulk, cliffShare * meanBulk);
                f.triBulkWeight[size_t(i)] = area * triBulk;
            } else {
                f.triPressureForce[size_t(i)] = {};
                f.triBulkWeight[size_t(i)] = 0.0;
            }
        }
    });

    // Precompute step-invariant bulk edge blocks once per geological step.
    const size_t edgeCount = grid.edges.size();
    f.edgeBulk.resize(edgeCount);
    if (hasColumn) {
        forLidBlocks(int(edgeCount), workPool, [&](int, int first, int last) {
            for (int i = first; i < last; ++i) {
                const auto [triA, triB] = geometry.edgeTris[size_t(i)];
                const EdgeBulkBlocks& eb = geometry.edgeBulk[size_t(i)];
                const double bA = f.triBulkWeight[size_t(triA)];
                const double bB = f.triBulkWeight[size_t(triB)];
                f.edgeBulk[size_t(i)] = {
                    bA * eb.bulkA.xx + bB * eb.bulkB.xx,
                    bA * eb.bulkA.xy + bB * eb.bulkB.xy,
                    bA * eb.bulkA.yx + bB * eb.bulkB.yx,
                    bA * eb.bulkA.yy + bB * eb.bulkB.yy
                };
            }
        });
    } else {
        std::fill(f.edgeBulk.begin(), f.edgeBulk.end(), Block2x2{});
    }

    f.dragArea.resize(size_t(cells));
    f.invArea.resize(size_t(cells));
    f.rhs.resize(size_t(cells));
    f.cellCoupled.resize(size_t(cells));
    f.diagBase.resize(size_t(cells));
    ws.peakSquared.assign(size_t(lidBlockCount(cells)), 0.0);
    forLidBlocks(cells, workPool, [&](int block, int first, int last) {
        double peak = 0.0;
        for (int i = first; i < last; ++i) {
            const double area = grid.area[size_t(i)];
            const double basalDrag = basalDragScale.empty() ? 1.0 : basalDragScale[size_t(i)];
            const double passiveDrag = passiveDragScale.empty() ? 0.0 : passiveDragScale[size_t(i)];
            const double basalDragArea = area * basalDrag;
            const double totalDragArea = area * (basalDrag + passiveDrag);
            const double inverseArea = 1.0 / area;
            geometry::Vec3 pressureForce{};
            double dxx = totalDragArea, dxy = 0.0, dyy = totalDragArea;
            uint8_t coupled = 0;
            const auto& faces = geometry.cellFaces[size_t(i)];
            const auto& dBulk = geometry.cellDiagBulk[size_t(i)];
            const uint8_t deg = grid.degree[size_t(i)];
            for (int side = 0; side < deg; ++side) {
                const int triIdx = faces[side].face;
                if (!f.triActive[size_t(triIdx)]) continue;
                coupled = 1;
                if (hasColumn) {
                    pressureForce = pressureForce + f.triPressureForce[size_t(triIdx)];
                    const double bw = f.triBulkWeight[size_t(triIdx)];
                    dxx += bw * dBulk[side].xx;
                    dxy += bw * dBulk[side].xy;
                    dyy += bw * dBulk[side].yy;
                }
            }
            const auto [rhs, forcing] = drivingForce(geometry.frame[size_t(i)], basalDragArea, inverseArea,
                lidThickness[size_t(i)] > 0.0, target[size_t(i)],
                hasColumn ? &pressureForce : nullptr, slabPull.empty() ? nullptr : &slabPull[size_t(i)]);
            f.dragArea[size_t(i)] = totalDragArea;
            f.invArea[size_t(i)] = inverseArea;
            f.rhs[size_t(i)] = rhs;
            f.cellCoupled[size_t(i)] = coupled;
            f.diagBase[size_t(i)] = {dxx, dxy, dxy, dyy};
            peak = std::max(peak, dot(forcing, forcing));
        }
        ws.peakSquared[size_t(block)] = peak;
    });
    f.toleranceSquared = forceToleranceSquared(*std::max_element(ws.peakSquared.begin(), ws.peakSquared.end()));
    return f;
}

void solveLidMomentumPrepared(const grid::IcoGrid& grid, std::span<const double> lengthSquared,
                              std::span<geometry::Vec3> velocity, core::Workers* workers, std::span<LidStrain> strain,
                              const LidMomentumGeometry& geometry, const LidMomentumForcing& forcing,
                              LidMomentumWorkspace& ws, const LidSolveOptions& options) {
    const int cells = grid.cells;
    if (cells == 0) return;
    const auto& frames = geometry.frame;
    core::Workers* asmWorkers = cells >= LidParallelCells ? workers : nullptr;

    profile::StepProfile* prof = profile::activeProfile();
    {
        profile::ScopedTimer asmTimer(prof ? &prof->lidAssembleUs : nullptr);
        const size_t triCount = grid.triangles.size();
        const size_t edgeCount = grid.edges.size();
        const size_t row4Groups = size_t((cells + 3) / 4);
        const bool canDeltaAsm = options.reuseTangentVelocity
            && ws.assembledGrid == &grid
            && &forcing == &ws.forcing
            && ws.assembledLenSq.size() == size_t(cells)
            && ws.invLengthSquared.size() == size_t(cells)
            && ws.triangles.size() == triCount
            && ws.edgeBlocks.size() == edgeCount
            && ws.rows.size() == size_t(cells)
            && ws.rows4F32.size() == row4Groups
            && ws.invDiagF32.size() == size_t(cells);

        ws.assembledLenSq.resize(size_t(cells));
        ws.invLengthSquared.resize(size_t(cells));
        if (canDeltaAsm) ws.cellChanged.resize(size_t(cells));
        const double* __restrict lenSqPtr = lengthSquared.data();
        double* __restrict asmLenPtr = ws.assembledLenSq.data();
        double* __restrict invLenPtr = ws.invLengthSquared.data();
        uint8_t* __restrict cellChangedPtr = canDeltaAsm ? ws.cellChanged.data() : nullptr;
        if (canDeltaAsm) {
            forLidBlocks(cells, asmWorkers, [&](int, int first, int last) {
                for (int i = first; i < last; ++i) {
                    const double lNew = lenSqPtr[i];
                    if (lNew == asmLenPtr[i]) {
                        cellChangedPtr[i] = 0;
                    } else {
                        cellChangedPtr[i] = 1;
                        asmLenPtr[i] = lNew;
                        invLenPtr[i] = lNew > 0.0 ? 1.0 / lNew : 0.0;
                    }
                }
            });
        } else {
            forLidBlocks(cells, asmWorkers, [&](int, int first, int last) {
                for (int i = first; i < last; ++i) {
                    const double lNew = lenSqPtr[i];
                    asmLenPtr[i] = lNew;
                    invLenPtr[i] = lNew > 0.0 ? 1.0 / lNew : 0.0;
                }
            });
        }

        ws.triangles.resize(triCount);
        if (canDeltaAsm) ws.triChanged.resize(triCount);
        const auto* __restrict triVertsPtr = geometry.triVerts.data();
        forLidBlocks(int(triCount), asmWorkers, [&](int, int first, int last) {
            for (int i = first; i < last; ++i) {
                if (!forcing.triActive[size_t(i)]) {
                    if (canDeltaAsm) {
                        const bool changed = ws.triangles[size_t(i)].weight != 0.0 || ws.triangles[size_t(i)].scaledLen != 0.0;
                        ws.triChanged[size_t(i)] = changed ? 1 : 0;
                        if (!changed) continue;
                    }
                    ws.triangles[size_t(i)] = {};
                    continue;
                }
                const auto [a, b, c] = triVertsPtr[i];
                if (canDeltaAsm && !cellChangedPtr[a] && !cellChangedPtr[b] && !cellChangedPtr[c]) {
                    ws.triChanged[size_t(i)] = 0;
                    continue;
                }
                const double scaledLen = harmonicTriLengthFromInv(invLenPtr[a], invLenPtr[b], invLenPtr[c])
                                       * forcing.triCompliance[size_t(i)];
                const double wNew = geometry.triTwiceArea[size_t(i)] * scaledLen;
                if (canDeltaAsm) {
                    const bool changed = (wNew != ws.triangles[size_t(i)].weight)
                                      || (scaledLen != ws.triangles[size_t(i)].scaledLen);
                    ws.triChanged[size_t(i)] = changed ? 1 : 0;
                    if (!changed) continue;
                }
                ws.triangles[size_t(i)] = {wNew, scaledLen};
            }
        });

        // Sequential edge-shear assembly: unchanged rigid-plate edges only touch 8 B edgeTris.
        ws.edgeBlocks.resize(edgeCount);
        const auto* __restrict edgeTrisPtr = geometry.edgeTris.data();
        const EdgeShearBlocks* __restrict edgeShearPtr = geometry.edgeShear.data();
        const Block2x2* __restrict edgeBulkPtr = forcing.edgeBulk.data();
        const TriangleStress* __restrict triPtr = ws.triangles.data();
        const uint8_t* __restrict triChangedPtr = canDeltaAsm ? ws.triChanged.data() : nullptr;
        forLidBlocks(int(edgeCount), asmWorkers, [&](int, int first, int last) {
            for (int i = first; i < last; ++i) {
                const auto [triA, triB] = edgeTrisPtr[i];
                if (canDeltaAsm && !triChangedPtr[size_t(triA)] && !triChangedPtr[size_t(triB)]) continue;
                const EdgeShearBlocks& es = edgeShearPtr[size_t(i)];
                const double wA = triPtr[size_t(triA)].weight;
                const double wB = triPtr[size_t(triB)].weight;
                const Block2x2& bk = edgeBulkPtr[size_t(i)];
                ws.edgeBlocks[size_t(i)] = {
                    bk.xx + wA * es.shearA.xx + wB * es.shearB.xx,
                    bk.xy + wA * es.shearA.xy + wB * es.shearB.xy,
                    bk.yx + wA * es.shearA.yx + wB * es.shearB.yx,
                    bk.yy + wA * es.shearA.yy + wB * es.shearB.yy
                };
            }
        });

        // Fused cell assembly: keep ws.rows, AoSoA-4 ws.rows4F32, and ws.invDiagF32 in sync,
        // skipping unchanged rigid plate interior cells when none of their incident triangles changed
        // (every incident edge shares its 2 triangles with vertex i, so anyFaceChanged is exact).
        ws.rows.resize(size_t(cells));
        ws.rows4F32.resize(row4Groups);
        if (!canDeltaAsm && row4Groups > 0 && (cells & 3) != 0) ws.rows4F32.back() = {};
        ws.invDiagF32.resize(size_t(cells));
        const bool reuseVel = options.reuseTangentVelocity && ws.tangentVelocity.size() == size_t(cells);
        ws.tangentVelocity.resize(size_t(cells));
        const Block2x2* __restrict edgeBlocksPtr = ws.edgeBlocks.data();
        const auto* __restrict cellFaceIdxPtr = geometry.cellFaceIdx.data();
        forLidBlocks(cells, asmWorkers, [&](int, int first, int last) {
            for (int i = first; i < last; ++i) {
                const auto& faceIdx = cellFaceIdxPtr[i];
                const uint8_t deg = grid.degree[size_t(i)];
                bool anyChanged = !canDeltaAsm;
                if (!anyChanged) {
                    for (int side = 0; side < deg; ++side) {
                        if (triChangedPtr[size_t(faceIdx[side])]) { anyChanged = true; break; }
                    }
                }
                if (anyChanged) {
                    const Block2x2& base = forcing.diagBase[size_t(i)];
                    double dxx = base.xx, dxy = base.xy, dyy = base.yy;
                    const auto& dShear = geometry.cellDiagShear[size_t(i)];
                    for (int side = 0; side < deg; ++side) {
                        const double w = triPtr[size_t(faceIdx[side])].weight;
                        dxx += w * dShear[side].xx;
                        dxy += w * dShear[side].xy;
                        dyy += w * dShear[side].yy;
                    }
                    const Block2x2 diagonal{dxx, dxy, dxy, dyy};
                    LidRow& row = ws.rows[size_t(i)];
                    LidRow4F32& grp = ws.rows4F32[size_t(i >> 2)];
                    const int lane = i & 3;
                    row.diag = ColBlock2x2::fromNormal(diagonal);
                    writeLidRow4Tap(grp, 0, lane, ColBlock2x2F32::fromNormal(diagonal));
                    ws.invDiagF32[size_t(i)] = invertBlockToColF32(diagonal);
                    const auto& nbrs = grid.neighbors[size_t(i)];
                    const auto& cEdges = grid.cellEdges[size_t(i)];
                    for (int k = 0; k < deg; ++k) {
                        const int j = nbrs[k];
                        const Block2x2& e = edgeBlocksPtr[size_t(cEdges[k])];
                        if (i < j) {
                            row.off[size_t(k)] = ColBlock2x2::fromNormal(e);
                            writeLidRow4Tap(grp, k + 1, lane, ColBlock2x2F32::fromNormal(e));
                        } else {
                            row.off[size_t(k)] = ColBlock2x2::fromTransposed(e);
                            writeLidRow4Tap(grp, k + 1, lane, ColBlock2x2F32::fromTransposed(e));
                        }
                    }
                    for (int k = deg; k < 6; ++k) {
                        row.off[size_t(k)] = {};
                        zeroLidRow4Tap(grp, k + 1, lane);
                    }
                }

                if (!forcing.cellCoupled[size_t(i)])
                    ws.tangentVelocity[size_t(i)] = forcing.rhs[size_t(i)] * (1.0 / forcing.dragArea[size_t(i)]);
                else if (!reuseVel)
                    ws.tangentVelocity[size_t(i)] = frames[size_t(i)].coordinates(velocity[size_t(i)]);
            }
        });
        ws.assembledGrid = &grid;
    }

    const double scale = std::max(1.0, options.tolScale);
    const int cgIters = solvePcg(geometry, ws, forcing.rhs, forcing.invArea,
                                 forcing.toleranceSquared * scale * scale, scale,
                                 options.rebuildPreconditioner, workers);
    if (options.cgItersOut) *options.cgItersOut = cgIters;
    if (options.writeBackVelocity) {
        forLidBlocks(cells, asmWorkers, [&](int, int first, int last) {
            for (int i = first; i < last; ++i)
                velocity[size_t(i)] = frames[size_t(i)].vector(ws.tangentVelocity[size_t(i)]);
        });
    }
    if (!strain.empty()) {
        profile::ScopedTimer strainTimer(prof ? &prof->lidStrainUs : nullptr);
        recoverLidMomentumStrain(grid, geometry, ws.triangles, ws.tangentVelocity, strain,
                                 ws.triStrain, ws.squared, ws.squaredNoShear, workers,
                                 ws.invLengthSquared, options.recoverShear);
    } else {
        ws.triStrain.clear();
    }
}

double lidMomentumForceErrorPrepared(const grid::IcoGrid& grid, std::span<const double> lengthSquared,
                                     std::span<const geometry::Vec3> velocity, core::Workers* workers,
                                     const LidMomentumGeometry& geometry, const LidMomentumForcing& forcing,
                                     LidMomentumWorkspace& ws, bool reuseCachedState) {
    if (grid.cells == 0) return 0.0;
    profile::StepProfile* prof = profile::activeProfile();
    profile::ScopedTimer errTimer(prof ? &prof->lidForceErrUs : nullptr);
    const size_t triCount = grid.triangles.size();
    core::Workers* workPool = grid.cells >= LidParallelCells ? workers : nullptr;
    const bool canDelta = reuseCachedState
        && ws.tangentVelocity.size() == size_t(grid.cells)
        && ws.residual.size() == size_t(grid.cells)
        && ws.triStrain.size() == triCount
        && ws.triangles.size() == triCount;

    if (canDelta) {
        // Exact delta residual: r_new = r_old - (A_new - A_old) u_k.
        // Cell-change mask skips 75-85% of reciprocal & harmonic-mean divisions in rigid plate interiors.
        const bool canReuseAsm = ws.assembledGrid == &grid
            && &forcing == &ws.forcing
            && ws.assembledLenSq.size() == size_t(grid.cells)
            && ws.invLengthSquared.size() == size_t(grid.cells);
        ws.evalInvLenSq.resize(size_t(grid.cells));
        if (canReuseAsm) ws.cellChanged.resize(size_t(grid.cells));
        const double* __restrict lenSqPtr = lengthSquared.data();
        const double* __restrict asmLenPtr = canReuseAsm ? ws.assembledLenSq.data() : nullptr;
        const double* __restrict asmInvPtr = canReuseAsm ? ws.invLengthSquared.data() : nullptr;
        double* __restrict evalInvPtr = ws.evalInvLenSq.data();
        uint8_t* __restrict cellChangedPtr = canReuseAsm ? ws.cellChanged.data() : nullptr;
        if (canReuseAsm) {
            forLidBlocks(grid.cells, workPool, [&](int, int first, int last) {
                for (int i = first; i < last; ++i) {
                    const double lNew = lenSqPtr[i];
                    if (lNew == asmLenPtr[i]) {
                        cellChangedPtr[i] = 0;
                        evalInvPtr[i] = asmInvPtr[i];
                    } else {
                        cellChangedPtr[i] = 1;
                        evalInvPtr[i] = lNew > 0.0 ? 1.0 / lNew : 0.0;
                    }
                }
            });
        } else {
            forLidBlocks(grid.cells, workPool, [&](int, int first, int last) {
                for (int i = first; i < last; ++i)
                    evalInvPtr[i] = lenSqPtr[i] > 0.0 ? 1.0 / lenSqPtr[i] : 0.0;
            });
        }
        ws.triDeltaStress.resize(triCount);
        ws.triChanged.resize(triCount);
        const auto* __restrict triVertsPtr = geometry.triVerts.data();
        forLidBlocks(int(triCount), workPool, [&](int, int first, int last) {
            for (int i = first; i < last; ++i) {
                if (!forcing.triActive[size_t(i)]) { ws.triChanged[size_t(i)] = 0; continue; }
                const auto [a, b, c] = triVertsPtr[i];
                if (canReuseAsm && !cellChangedPtr[a] && !cellChangedPtr[b] && !cellChangedPtr[c]) {
                    ws.triChanged[size_t(i)] = 0;
                    continue;
                }
                const double scaledLen = harmonicTriLengthFromInv(evalInvPtr[a], evalInvPtr[b], evalInvPtr[c])
                                       * forcing.triCompliance[size_t(i)];
                const double wNew = geometry.triTwiceArea[size_t(i)] * scaledLen;
                const double dw = wNew - ws.triangles[size_t(i)].weight;
                if (dw == 0.0) {
                    ws.triChanged[size_t(i)] = 0;
                    continue;
                }
                ws.triChanged[size_t(i)] = 1;
                const PlanarStrain eps = ws.triStrain[size_t(i)];
                ws.triDeltaStress[size_t(i)] = {
                    dw * (2.0 * eps.xx + eps.yy),
                    dw * (eps.xx + 2.0 * eps.yy),
                    2.0 * (dw * eps.xy)
                };
            }
        });

        const auto evalDeltaResidual = [&] {
            ws.partialScalar.assign(size_t(lidBlockCount(grid.cells)), 0.0);
            const auto* __restrict cellFaceIdxPtr = geometry.cellFaceIdx.data();
            const auto* __restrict cellBasisPtr = geometry.cellTriBasis.data();
            const PlanarStrain* __restrict deltaStressPtr = ws.triDeltaStress.data();
            const uint8_t* __restrict triChgPtr = ws.triChanged.data();
            forLidBlocks(grid.cells, workPool, [&](int block, int first, int last) {
                double maxResSq = 0.0;
                for (int i = first; i < last; ++i) {
                    TangentVector residual = ws.residual[size_t(i)];
                    const auto& faceIdx = cellFaceIdxPtr[i];
                    const auto& cBasis = cellBasisPtr[size_t(i)];
                    const uint8_t deg = grid.degree[size_t(i)];
                    for (int side = 0; side < deg; ++side) {
                        const int face = faceIdx[side];
                        if (!triChgPtr[size_t(face)]) continue;
                        const PlanarStrain& s = deltaStressPtr[size_t(face)];
                        const auto& [x, y] = cBasis[side];
                        residual.x -= s.xx * x.xx + s.yy * x.yy + s.xy * x.xy;
                        residual.y -= s.xx * y.xx + s.yy * y.yy + s.xy * y.xy;
                    }
                    const double invA = forcing.invArea[size_t(i)];
                    const double resSq = dot(residual, residual) * invA * invA;
                    if (!std::isfinite(resSq)) maxResSq = std::numeric_limits<double>::infinity();
                    else maxResSq = std::max(maxResSq, resSq);
                }
                ws.partialScalar[size_t(block)] = maxResSq;
            });
            double maxResSq = 0.0;
            for (double v : ws.partialScalar) maxResSq = std::max(maxResSq, v);
            return maxResSq;
        };
        double maxResSq = evalDeltaResidual();
        // If an inexact inner pass skipped PCG restart() and appears to meet tolerance, refresh
        // ws.residual = rhs - A_old * u exactly before certifying convergence.
        if (!ws.residualExact && maxResSq <= forcing.toleranceSquared && ws.rows.size() == size_t(grid.cells)) {
            const LidRow* __restrict rowPtr = ws.rows.data();
            const auto* __restrict nbrPtr = geometry.multigrid.levelNbr.back().data();
            const TangentVector* __restrict uPtr = ws.tangentVelocity.data();
            const TangentVector* __restrict rhsPtr = forcing.rhs.data();
            TangentVector* __restrict resPtr = ws.residual.data();
            forLidBlocks(grid.cells, workPool, [&](int, int first, int last) {
                int i = first;
                for (; i + 2 <= last; i += 2) {
                    TangentVector v0, v1;
                    applyLidRow2(rowPtr[i], rowPtr[i + 1], nbrPtr[i], nbrPtr[i + 1], uPtr, i, i + 1, v0, v1);
                    resPtr[i] = rhsPtr[i] - v0;
                    resPtr[i + 1] = rhsPtr[i + 1] - v1;
                }
                for (; i < last; ++i)
                    resPtr[i] = rhsPtr[i] - applyLidRow(rowPtr[i], nbrPtr[i], uPtr, i);
            });
            ws.residualExact = true;
            maxResSq = evalDeltaResidual();
        }
        return std::sqrt(maxResSq / forcing.toleranceSquared);
    }

    // Standalone direct residual evaluation (used by uncached tests & verification helpers).
    ws.assembledGrid = nullptr;
    ws.tangentVelocity.resize(velocity.size());
    forLidBlocks(grid.cells, workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i)
            ws.tangentVelocity[size_t(i)] = geometry.frame[size_t(i)].coordinates(velocity[size_t(i)]);
    });
    ws.triStrain.resize(triCount);
    ws.triangles.resize(triCount);
    forLidBlocks(int(triCount), workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            if (!forcing.triActive[size_t(i)]) { ws.triangles[size_t(i)] = {}; continue; }
            const auto [a, b, c] = geometry.triVerts[size_t(i)];
            const double scaledLen = harmonicTriLength(lengthSquared[size_t(a)], lengthSquared[size_t(b)], lengthSquared[size_t(c)])
                                   * forcing.triCompliance[size_t(i)];
            ws.triangles[size_t(i)] = {geometry.triTwiceArea[size_t(i)] * scaledLen, scaledLen};
            ws.triStrain[size_t(i)] = computeFaceStrain(geometry.triVerts[size_t(i)], geometry.triBasis[size_t(i)], ws.tangentVelocity);
        }
    });

    ws.partialScalar.assign(size_t(lidBlockCount(grid.cells)), 0.0);
    forLidBlocks(grid.cells, workPool, [&](int block, int first, int last) {
        double maxResSq = 0.0;
        for (int i = first; i < last; ++i) {
            auto applied = ws.tangentVelocity[size_t(i)] * forcing.dragArea[size_t(i)];
            const auto& cellFaces = geometry.cellFaces[size_t(i)];
            for (int side = 0; side < grid.degree[size_t(i)]; ++side) {
                const int face = cellFaces[side].face;
                if (!forcing.triActive[size_t(face)]) continue;
                const double w = ws.triangles[size_t(face)].weight;
                const double bw = forcing.triBulkWeight[size_t(face)];
                const auto& strain = ws.triStrain[size_t(face)];
                const auto& [x, y] = geometry.triBasis[size_t(face)].basis[cellFaces[side].localVert];
                applied = applied + TangentVector{membraneProduct(w, bw, x, strain), membraneProduct(w, bw, y, strain)};
            }
            const auto residual = forcing.rhs[size_t(i)] - applied;
            const double invA = forcing.invArea[size_t(i)];
            const double resSq = dot(residual, residual) * invA * invA;
            if (!std::isfinite(resSq)) maxResSq = std::numeric_limits<double>::infinity();
            else maxResSq = std::max(maxResSq, resSq);
        }
        ws.partialScalar[size_t(block)] = maxResSq;
    });
    double maxResSq = 0.0;
    for (double v : ws.partialScalar) maxResSq = std::max(maxResSq, v);
    return std::sqrt(maxResSq / forcing.toleranceSquared);
}

void saveLidBestTangentVelocity(LidMomentumWorkspace& ws, core::Workers* workers) {
    const int n = int(ws.tangentVelocity.size());
    ws.bestTangentVelocity.resize(size_t(n));
    core::Workers* workPool = n >= LidParallelCells ? workers : nullptr;
    forLidBlocks(n, workPool, [&](int, int first, int last) {
        std::copy(ws.tangentVelocity.begin() + first, ws.tangentVelocity.begin() + last,
                  ws.bestTangentVelocity.begin() + first);
    });
}

void saveLidBestPicardState(LidMomentumWorkspace& ws, std::span<const LidStrain> rates,
                            std::vector<LidStrain>& bestRates, std::span<const double> lengths,
                            std::vector<double>& bestLengths, core::Workers* workers) {
    const int n = int(ws.tangentVelocity.size());
    ws.bestTangentVelocity.resize(size_t(n));
    bestRates.resize(size_t(n));
    bestLengths.resize(size_t(n));
    core::Workers* workPool = n >= LidParallelCells ? workers : nullptr;
    forLidBlocks(n, workPool, [&](int, int first, int last) {
        std::copy(ws.tangentVelocity.begin() + first, ws.tangentVelocity.begin() + last,
                  ws.bestTangentVelocity.begin() + first);
        std::copy(rates.begin() + first, rates.begin() + last, bestRates.begin() + first);
        std::copy(lengths.begin() + first, lengths.begin() + last, bestLengths.begin() + first);
    });
}

void restoreLidBestTangentVelocity(LidMomentumWorkspace& ws) {
    ws.tangentVelocity.swap(ws.bestTangentVelocity);
    ws.triStrain.clear();
}

void projectLidVelocity(const grid::IcoGrid& grid, const LidMomentumGeometry& geometry,
                        const LidMomentumWorkspace& ws, std::span<geometry::Vec3> velocity, core::Workers* workers) {
    core::Workers* workPool = grid.cells >= LidParallelCells ? workers : nullptr;
    forLidBlocks(grid.cells, workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i)
            velocity[size_t(i)] = geometry.frame[size_t(i)].vector(ws.tangentVelocity[size_t(i)]);
    });
}

void solveLidMomentum(const grid::IcoGrid& grid, std::span<const double> lengthSquared,
                      std::span<const geometry::Vec3> target, std::span<geometry::Vec3> velocity, core::Workers* workers,
                      std::span<LidStrain> strain, std::span<const LidColumnStress> columnStress,
                      std::span<const geometry::Vec3> slabPull, const LidMomentumGeometry* prepared,
                      std::span<const double> basalDragScale) {
    if (!strain.empty() && strain.size() != target.size())
        throw std::invalid_argument("lid momentum fields do not match the grid");
    validateFields(grid, lengthSquared, target, velocity, columnStress, slabPull, prepared, basalDragScale);
    if (grid.cells == 0) return;
    const auto tempGeom = prepared ? std::shared_ptr<const LidMomentumGeometry>{} : prepareLidMomentumGeometry(grid, workers);
    const auto& geometry = prepared ? *prepared : *tempGeom;
    LidMomentumWorkspace ws;
    const auto& forcing = prepareLidMomentumForcing(grid, lengthSquared, target, columnStress, slabPull,
                                                    geometry, basalDragScale, workers, ws);
    solveLidMomentumPrepared(grid, lengthSquared, velocity, workers, strain, geometry, forcing, ws);
}

double lidMomentumForceError(const grid::IcoGrid& grid, std::span<const double> lengthSquared,
                             std::span<const geometry::Vec3> target, std::span<const geometry::Vec3> velocity, core::Workers* workers,
                             std::span<const LidColumnStress> columnStress, std::span<const geometry::Vec3> slabPull,
                             const LidMomentumGeometry& geometry, std::span<const double> basalDragScale) {
    validateFields(grid, lengthSquared, target, velocity, columnStress, slabPull, &geometry, basalDragScale);
    if (grid.cells == 0) return 0.0;
    LidMomentumWorkspace ws;
    const auto& forcing = prepareLidMomentumForcing(grid, lengthSquared, target, columnStress, slabPull,
                                                    geometry, basalDragScale, workers, ws);
    return lidMomentumForceErrorPrepared(grid, lengthSquared, velocity, workers, geometry, forcing, ws);
}

} // namespace derivean::sim
