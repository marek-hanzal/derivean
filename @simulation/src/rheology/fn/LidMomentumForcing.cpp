// Step-invariant P1 membrane forcing assembly (GPE pressure gradients, Reuss harmonic bulk
// weights, basal/passive drag, slab pull RHS, and force tolerance).
#include "rheology/fn/LidMomentumInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "petrology/constant/Crust.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace derivean::rheology {
namespace {

struct DrivingForce {
    TangentVector rhs, speed;
};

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

} // namespace derivean::rheology
