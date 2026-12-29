#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereField.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

// Smooth C1 Band A Dual Contouring 3D detail (|d(delta)/dy| <= 0.34, zero QEF spikes): subtle horizontal blue-ice
// serac fracture ledges inside crevasse walls and crystalline granite crag facets on steep nunatak walls.
[[nodiscard]] inline double evaluateGlacialCryosphereThreeDimensionalSignedDistanceDelta(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    const double safeFilterWidthMeters = sanitizeNonNegativeDouble(horizontalFilterWidthMeters);
    const double nyquistWeight = evaluateWavelengthNyquistWeight(12.0, safeFilterWidthMeters);
    if (!(nyquistWeight > 1.0e-4)) {
        return 0.0;
    }
    const double surfaceWindow =
        1.0 - evaluateHermiteSmoothStep(2.5, 9.5, std::abs(queryElevationMeters - macroSurfaceElevationMeters));
    if (!(surfaceWindow > 1.0e-4)) {
        return 0.0;
    }

    const core::Vector3Double unitDirection = sanitizeUnitDirectionVector(
        core::finitePosition(queryWorldPositionMeters) && core::computeVectorLength(queryWorldPositionMeters) > 1.0
            ? queryWorldPositionMeters
            : worldContext.unitDirection);
    const auto basis = buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x474C414349414C31ULL);
    const auto frames = buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x474C414349414C32ULL);
    const GlacialCryospherePointSample pointSample =
        evaluateGlacialCryospherePoint(unitDirection, worldContext, safeFilterWidthMeters, basis, frames);

    const double iceWallGate = evaluateHermiteSmoothStep(0.10, 0.42, pointSample.crevasseDepthFraction);
    const double nunatakRockGate = evaluateHermiteSmoothStep(0.28, 0.68, pointSample.nunatakExposure);
    if (!(iceWallGate > 1.0e-4 || nunatakRockGate > 1.0e-4)) {
        return 0.0;
    }

    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double localHeightMeters = queryElevationMeters - baseElevationMeters;
    const double iceFractureWave =
        std::sin(twoPi * (localHeightMeters / 14.0)) *
        (0.65 + 0.35 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 18.0,
                                                        worldContext.planetSeed ^ 0x494345465231ULL));
    const double nunatakLedgeCoordinate = localHeightMeters +
                                          0.28 * core::computeDotProduct(queryWorldPositionMeters, basis[0U]) -
                                          0.16 * core::computeDotProduct(queryWorldPositionMeters, basis[2U]);
    const double nunatakCragWave =
        std::sin(twoPi * (nunatakLedgeCoordinate / 14.0)) *
        (0.60 + 0.40 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 18.0,
                                                        worldContext.planetSeed ^ 0x4E554E435231ULL));

    const double signedDeltaMeters = -0.38 * iceWallGate * iceFractureWave - 1.15 * nunatakRockGate * nunatakCragWave;
    return std::clamp(signedDeltaMeters, -1.7, 1.7) * nyquistWeight * surfaceWindow;
}

} // namespace derivean::engine::terrainArchetypes::detail
