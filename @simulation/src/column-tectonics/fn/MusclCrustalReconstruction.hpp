#pragma once

#include "column-tectonics/schema/CellAdvectionGradients.hpp"
#include "column-tectonics/schema/CellAdvectionScalars.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnTectonics {

// Second-order unstructured finite-volume TVD MUSCL reconstruction on VoronoiSphereGrid using exact Green-Gauss
// surface gradients and the edge-wise unstructured TVD ratio of Darwish & Moukalled (2003, Eq. 20) with van Leer's
// (1977) Monotonized Central (MC) and Roe's (1986) Superbee flux limiters:
//   Delta_+ = q_D - q_U,   Delta_- = 2 * (grad q_U . d_UD) - Delta_+,   r = Delta_- / Delta_+
//   psi_MC(r) = max(0, min(2r, (1 + r)/2, 2)),   q_face = q_U + 0.5 * psi_MC(r) * Delta_+
// Because 0 <= 0.5 * psi(r) <= 1, q_face stays strictly bounded inside [min(q_U, q_D), max(q_U, q_D)] (strict
// positivity & TVD stability for CFL <= 0.5) while sharpening steep continent-ocean coastlines.
struct CrustalScalarGradients {
    std::vector<core::Vector3Double> basaltGradientPerMeter;
    std::vector<core::Vector3Double> felsicGradientPerMeter;
    std::vector<core::Vector3Double> keelGradientPerMeter;
    std::vector<core::Vector3Double> fabricGradientPerMeter;
    std::vector<core::Vector3Double> damageGradientPerMeter;

    void resize(std::uint32_t cellCount) {
        if (basaltGradientPerMeter.size() != cellCount) {
            basaltGradientPerMeter.resize(cellCount);
            felsicGradientPerMeter.resize(cellCount);
            keelGradientPerMeter.resize(cellCount);
            fabricGradientPerMeter.resize(cellCount);
            damageGradientPerMeter.resize(cellCount);
        }
    }

    // Evaluates tangent-projected Green-Gauss gradients for one column purely from CompactColumnGridGeometry into
    // contiguous packed scalar and gradient records (zero 160 B VoronoiSphereEdge lookups; fixed 6-slot unroll).
    static inline void computeSingleCellFusedPacked(
        std::size_t cellIndex, const world::voronoiSphere::VoronoiSphereGrid& grid,
        const planetColumns::CompactColumnGridGeometry& compactGeometry, std::span<const double> basaltMeters,
        std::span<const double> felsicMeters, std::span<const double> keelMeters,
        std::span<const double> edgeRiftOpeningFactor, std::span<const double> lithosphereFabric,
        std::span<const double> brittleDamage, CellAdvectionScalars& scalarsOut,
        CellAdvectionGradients& gradientsOut) noexcept {
        const double selfBasalt = basaltMeters[cellIndex];
        const double selfFelsic = felsicMeters[cellIndex];
        const double selfKeel = keelMeters[cellIndex];
        const bool hasFabric = !lithosphereFabric.empty();
        const double selfFabric = hasFabric ? lithosphereFabric[cellIndex] : 0.0;
        const bool hasDamage = !brittleDamage.empty();
        const double selfDamage = hasDamage ? brittleDamage[cellIndex] : 0.0;
        scalarsOut = CellAdvectionScalars{
            .basaltThicknessMeters = selfBasalt,
            .felsicThicknessMeters = selfFelsic,
            .cratonicKeelThicknessMeters = selfKeel,
            .lithosphereFabric = selfFabric,
            .brittleDamage = selfDamage,
        };
        const double inverseArea = 1.0 / std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const std::size_t baseSlot = cellIndex * 6U;
        const std::uint32_t* neighborPointer = compactGeometry.cellIncidentNeighbors.data() + baseSlot;
        const core::Vector3Double* tangentPointer = compactGeometry.cellGradientHalfLengthTangents.data() + baseSlot;
        const bool hasRiftOpening = !edgeRiftOpeningFactor.empty();
        const auto& incidentEdges = grid.cellIncidentEdgeIndices[cellIndex];
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];

        double basaltGradientX = 0.0;
        double basaltGradientY = 0.0;
        double basaltGradientZ = 0.0;
        double felsicGradientX = 0.0;
        double felsicGradientY = 0.0;
        double felsicGradientZ = 0.0;
        double keelGradientX = 0.0;
        double keelGradientY = 0.0;
        double keelGradientZ = 0.0;
        double fabricGradientX = 0.0;
        double fabricGradientY = 0.0;
        double fabricGradientZ = 0.0;
        double damageGradientX = 0.0;
        double damageGradientY = 0.0;
        double damageGradientZ = 0.0;

        const double* const basaltPointer = basaltMeters.data();
        const double* const felsicPointer = felsicMeters.data();
        const double* const keelPointer = keelMeters.data();
        const double* const fabricPointer = hasFabric ? lithosphereFabric.data() : nullptr;
        const double* const damagePointer = hasDamage ? brittleDamage.data() : nullptr;
        const double* const riftPointer = hasRiftOpening ? edgeRiftOpeningFactor.data() : nullptr;

        for (std::uint8_t slot = 0U; slot < 6U; ++slot) {
            const std::uint32_t neighborIndex = neighborPointer[slot];
            const auto& halfLengthTangent = tangentPointer[slot];
            const double riftRetention = (riftPointer != nullptr && slot < neighborCount)
                                             ? std::clamp(1.0 - riftPointer[incidentEdges[slot]], 0.0, 1.0)
                                             : 1.0;
            const double basaltDifference = basaltPointer[neighborIndex] - selfBasalt;
            const double felsicDifference = (riftRetention * felsicPointer[neighborIndex]) - selfFelsic;
            const double keelDifference = (riftRetention * keelPointer[neighborIndex]) - selfKeel;
            basaltGradientX += halfLengthTangent.coordinateX * basaltDifference;
            basaltGradientY += halfLengthTangent.coordinateY * basaltDifference;
            basaltGradientZ += halfLengthTangent.coordinateZ * basaltDifference;
            felsicGradientX += halfLengthTangent.coordinateX * felsicDifference;
            felsicGradientY += halfLengthTangent.coordinateY * felsicDifference;
            felsicGradientZ += halfLengthTangent.coordinateZ * felsicDifference;
            keelGradientX += halfLengthTangent.coordinateX * keelDifference;
            keelGradientY += halfLengthTangent.coordinateY * keelDifference;
            keelGradientZ += halfLengthTangent.coordinateZ * keelDifference;
            if (fabricPointer != nullptr) {
                const double fabricDifference = fabricPointer[neighborIndex] - selfFabric;
                fabricGradientX += halfLengthTangent.coordinateX * fabricDifference;
                fabricGradientY += halfLengthTangent.coordinateY * fabricDifference;
                fabricGradientZ += halfLengthTangent.coordinateZ * fabricDifference;
            }
            if (damagePointer != nullptr) {
                const double damageDifference = (riftRetention * damagePointer[neighborIndex]) - selfDamage;
                damageGradientX += halfLengthTangent.coordinateX * damageDifference;
                damageGradientY += halfLengthTangent.coordinateY * damageDifference;
                damageGradientZ += halfLengthTangent.coordinateZ * damageDifference;
            }
        }

        const auto& normal = grid.cellDirections[cellIndex];
        const auto projectTangent = [&](double rawX, double rawY, double rawZ) noexcept {
            const core::Vector3Double scaled{rawX * inverseArea, rawY * inverseArea, rawZ * inverseArea};
            return core::subtractVectors(scaled, core::scaleVector(normal, core::computeDotProduct(scaled, normal)));
        };
        const bool hasKeelGradient = (keelGradientX != 0.0 || keelGradientY != 0.0 || keelGradientZ != 0.0);
        gradientsOut = CellAdvectionGradients{
            .basaltGradientPerMeter = projectTangent(basaltGradientX, basaltGradientY, basaltGradientZ),
            .felsicGradientPerMeter = projectTangent(felsicGradientX, felsicGradientY, felsicGradientZ),
            .keelGradientPerMeter =
                hasKeelGradient ? projectTangent(keelGradientX, keelGradientY, keelGradientZ) : core::Vector3Double{},
            .fabricGradientPerMeter =
                hasFabric ? projectTangent(fabricGradientX, fabricGradientY, fabricGradientZ) : core::Vector3Double{},
            .damageGradientPerMeter =
                hasDamage ? projectTangent(damageGradientX, damageGradientY, damageGradientZ) : core::Vector3Double{},
        };
    }

    inline void computeSingleCellFused(std::size_t cellIndex, const world::voronoiSphere::VoronoiSphereGrid& grid,
                                       const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                       std::span<const double> basaltMeters, std::span<const double> felsicMeters,
                                       std::span<const double> keelMeters,
                                       std::span<const double> edgeRiftOpeningFactor = {},
                                       std::span<const double> lithosphereFabric = {},
                                       std::span<const double> brittleDamage = {}) noexcept {
        CellAdvectionScalars unusedScalars{};
        CellAdvectionGradients gradients{};
        computeSingleCellFusedPacked(cellIndex, grid, compactGeometry, basaltMeters, felsicMeters, keelMeters,
                                     edgeRiftOpeningFactor, lithosphereFabric, brittleDamage, unusedScalars, gradients);
        basaltGradientPerMeter[cellIndex] = gradients.basaltGradientPerMeter;
        felsicGradientPerMeter[cellIndex] = gradients.felsicGradientPerMeter;
        keelGradientPerMeter[cellIndex] = gradients.keelGradientPerMeter;
        if (!lithosphereFabric.empty()) {
            fabricGradientPerMeter[cellIndex] = gradients.fabricGradientPerMeter;
        }
        if (!brittleDamage.empty()) {
            damageGradientPerMeter[cellIndex] = gradients.damageGradientPerMeter;
        }
    }

    // Fused parallel single-pass Green-Gauss gradient evaluation for basalt, felsic, and cratonic keel thicknesses.
    void computeFused(const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const double> basaltMeters,
                      std::span<const double> felsicMeters, std::span<const double> keelMeters,
                      core::WorkQueue* workQueue = nullptr) {
        const std::uint32_t cellCount = grid.totalCellCount;
        resize(cellCount);
        if (cellCount == 0U) {
            return;
        }
        const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
        planetColumns::dispatchDeterministicChunks(
            cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    computeSingleCellFused(cellIndex, grid, *compactGeometry, basaltMeters, felsicMeters, keelMeters);
                }
            });
    }

    // Division-free algebraically exact Darwish & Moukalled (2003) signed TVD face value for MC and Superbee limiters.
    [[nodiscard]] static double evaluatePrecomputedSignedTvdFaceValue(double upwindValue, double downwindValue,
                                                                      const core::Vector3Double& upwindGradient,
                                                                      const core::Vector3Double& scaledUpwindTangent,
                                                                      bool useCompressiveSuperbee) noexcept {
        const double downwindDifference = downwindValue - upwindValue;
        if (!(std::abs(downwindDifference) > 1.0e-30)) {
            return upwindValue;
        }
        const double projectedGradientDifference = core::computeDotProduct(upwindGradient, scaledUpwindTangent);
        const double farUpwindDifference = 2.0 * projectedGradientDifference - downwindDifference;
        if (!((farUpwindDifference > 0.0 && downwindDifference > 0.0) ||
              (farUpwindDifference < 0.0 && downwindDifference < 0.0))) {
            return upwindValue;
        }
        const double downwindMagnitude = std::abs(downwindDifference);
        const double farUpwindMagnitude = std::abs(farUpwindDifference);
        const double limitedMagnitude =
            useCompressiveSuperbee
                ? std::max(std::min(farUpwindMagnitude, 0.5 * downwindMagnitude),
                           std::min(0.5 * farUpwindMagnitude, downwindMagnitude))
                : std::min({farUpwindMagnitude, 0.25 * (downwindMagnitude + farUpwindMagnitude), downwindMagnitude});
        const double limitedIncrement = downwindDifference > 0.0 ? limitedMagnitude : -limitedMagnitude;
        return upwindValue + limitedIncrement;
    }

    [[nodiscard]] static double evaluatePrecomputedTvdFaceValue(double upwindValue, double downwindValue,
                                                                const core::Vector3Double& upwindGradient,
                                                                const core::Vector3Double& scaledUpwindTangent,
                                                                bool useCompressiveSuperbee) noexcept {
        return std::max(0.0, evaluatePrecomputedSignedTvdFaceValue(upwindValue, downwindValue, upwindGradient,
                                                                   scaledUpwindTangent, useCompressiveSuperbee));
    }

    [[nodiscard]] static double evaluateUnstructuredTvdFaceValue(const world::voronoiSphere::VoronoiSphereEdge& edge,
                                                                 std::uint32_t upwindCellIndex, double upwindValue,
                                                                 double downwindValue,
                                                                 const core::Vector3Double& upwindGradient,
                                                                 bool useCompressiveSuperbee) noexcept {
        const auto& tangent =
            (edge.firstCellIndex == upwindCellIndex) ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
        const core::Vector3Double scaledTangent = core::scaleVector(tangent, edge.centerDistanceMeters);
        return evaluatePrecomputedTvdFaceValue(upwindValue, downwindValue, upwindGradient, scaledTangent,
                                               useCompressiveSuperbee);
    }
};

} // namespace derivean::simulation::columnTectonics
