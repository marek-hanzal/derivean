#pragma once

#include "terrain-archetypes/TerrainArchetypeTestHelpers.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeFluidFast.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>

namespace derivean::engine::test::detail {

[[nodiscard]] inline bool verifyTerrestrialChannelFluidArchetypes() {
    using namespace terrainArchetypes;

    constexpr double canonicalHorizontalFilterWidthMeters = 0.25;
    const core::Vector3Double originDirection = core::normalizeVector(core::Vector3Double{0.60, 0.48, 0.64});
    core::Vector3Double eastTangent{}, northTangent{};
    core::computeLocalEastNorthTangents(originDirection, eastTangent, northTangent);

    const auto makeShiftedDirection = [&](double eastMeters, double northMeters, double radiusMeters) noexcept {
        return core::normalizeVector(core::addVectors(
            originDirection, core::addVectors(core::scaleVector(eastTangent, eastMeters / radiusMeters),
                                              core::scaleVector(northTangent, northMeters / radiusMeters))));
    };

    // 1. CarbonateCascadeTerrace: stepped flat pools (0.25..1.6 m), spillway drops (2.5..6.5 m/s), plunge aeration,
    //    exact parity between evaluateTerrestrialArchetypeFluidFast and cached-point fluid evaluation.
    WorldArchetypeContext cascadeContext{};
    cascadeContext.unitDirection = originDirection;
    cascadeContext.planetRadiusMeters = defaultPlanetRadiusMeters;
    cascadeContext.elevationMeters = 360.0;
    cascadeContext.solidSeabedElevationMeters = 360.0;
    cascadeContext.worldPositionMeters = makeRadialQueryPosition(cascadeContext, 0.0);
    cascadeContext.crustalTotalThicknessMeters = 34'000.0;
    cascadeContext.surfaceTemperatureKelvin = 291.0;
    cascadeContext.carbonateThicknessMeters = 145.0;
    cascadeContext.carbonateFraction = 0.80;
    cascadeContext.sedimentLithificationFraction = 0.86;
    cascadeContext.poreMoistureFraction = 0.58;
    cascadeContext.runoffDischargeCubicMetersPerSecond = 68.0;
    cascadeContext.budykoAridityIndex = 0.68;
    cascadeContext.planetSeed = 202604U;
    const RegionalArchetypeWeights cascadeWeights = evaluateRegionalArchetype(cascadeContext);

    double maximumCascadePoolDepthMeters = 0.0;
    double maximumCascadeVelocityMetersPerSecond = 0.0;
    double maximumCascadeAeration = 0.0;
    int cascadeFluidCount = 0;
    int cascadeDryCount = 0;
    for (int northMeters = -420; northMeters <= 420; northMeters += 6) {
        for (int eastMeters = -420; eastMeters <= 420; eastMeters += 6) {
            const core::Vector3Double shiftedDirection = makeShiftedDirection(
                static_cast<double>(eastMeters), static_cast<double>(northMeters), cascadeContext.planetRadiusMeters);
            const core::Vector3Double queryPoint =
                core::scaleVector(shiftedDirection, cascadeContext.planetRadiusMeters + cascadeContext.elevationMeters);
            ArchetypeCachedPointSample cachedPoint{};
            static_cast<void>(evaluateArchetypeLandCornerElevationSample(
                queryPoint, cascadeContext, cascadeWeights, 1.0, canonicalHorizontalFilterWidthMeters, &cachedPoint));
            const ArchetypeFluidSample fastFluid = evaluateTerrestrialArchetypeFluidFast(
                queryPoint, cascadeContext, cascadeWeights, canonicalHorizontalFilterWidthMeters, 32);
            const ArchetypeFluidSample cachedFluid = evaluateTerrestrialArchetypeFluidFromCachedPoint(
                queryPoint, cascadeContext, cascadeWeights, canonicalHorizontalFilterWidthMeters, 32, &cachedPoint);
            if (cachedFluid != fastFluid) {
                std::fprintf(stderr,
                             "[FAIL] TerrainArchetypeTests: cascade cached fluid mismatch (cachedHas=%d fastHas=%d "
                             "cachedElevation=%.6f fastElevation=%.6f)\n",
                             cachedFluid.hasFluid ? 1 : 0, fastFluid.hasFluid ? 1 : 0,
                             cachedFluid.fluidSurfaceElevationMeters, fastFluid.fluidSurfaceElevationMeters);
                return false;
            }
            if (fastFluid.hasFluid) {
                ++cascadeFluidCount;
                maximumCascadePoolDepthMeters = std::max(maximumCascadePoolDepthMeters, fastFluid.fluidDepthMeters);
                maximumCascadeVelocityMetersPerSecond = std::max(
                    maximumCascadeVelocityMetersPerSecond, static_cast<double>(fastFluid.flowVelocityMetersPerSecond));
                maximumCascadeAeration =
                    std::max(maximumCascadeAeration, static_cast<double>(fastFluid.aerationFraction));
                if (glm::length(fastFluid.flowDirectionWorldUnit) < 0.9f) {
                    std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: cascade flow direction unnormalized\n");
                    return false;
                }
            } else {
                ++cascadeDryCount;
            }
        }
    }
    if (!(cascadeFluidCount > 80 && cascadeDryCount > 80 && maximumCascadePoolDepthMeters >= 1.15 &&
          maximumCascadePoolDepthMeters <= 1.85 && maximumCascadeVelocityMetersPerSecond >= 2.5 &&
          maximumCascadeVelocityMetersPerSecond <= 6.8 && maximumCascadeAeration >= 0.70)) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: cascade fluid ranges invalid (wet=%d dry=%d maximumDepth=%.2f "
                     "maximumVelocity=%.2f maximumAeration=%.2f)\n",
                     cascadeFluidCount, cascadeDryCount, maximumCascadePoolDepthMeters,
                     maximumCascadeVelocityMetersPerSecond, maximumCascadeAeration);
        return false;
    }

    // 2. StratifiedFluvialIncision: inner gorge river (1.5..4.5 m depth, 1.4..3.2 m/s speed, turquoise absorption).
    WorldArchetypeContext canyonContext{};
    canyonContext.unitDirection = originDirection;
    canyonContext.planetRadiusMeters = defaultPlanetRadiusMeters;
    canyonContext.elevationMeters = 880.0;
    canyonContext.solidSeabedElevationMeters = 880.0;
    canyonContext.worldPositionMeters = makeRadialQueryPosition(canyonContext, 0.0);
    canyonContext.crustalTotalThicknessMeters = 35'000.0;
    canyonContext.surfaceTemperatureKelvin = 301.0;
    canyonContext.coarseSiliciclasticThicknessMeters = 165.0;
    canyonContext.fineSiliciclasticThicknessMeters = 135.0;
    canyonContext.carbonateThicknessMeters = 95.0;
    canyonContext.sedimentLithificationFraction = 0.88;
    canyonContext.budykoAridityIndex = 9.0;
    canyonContext.runoffDischargeCubicMetersPerSecond = 0.2;
    canyonContext.planetSeed = 202604U;
    const RegionalArchetypeWeights canyonWeights = evaluateRegionalArchetype(canyonContext);

    double maximumRiverDepthMeters = 0.0;
    double maximumRiverVelocityMetersPerSecond = 0.0;
    int riverFluidCount = 0;
    for (int northMeters = -4'800; northMeters <= 4'800; northMeters += 60) {
        for (int eastMeters = -4'800; eastMeters <= 4'800; eastMeters += 60) {
            const core::Vector3Double shiftedDirection = makeShiftedDirection(
                static_cast<double>(eastMeters), static_cast<double>(northMeters), canyonContext.planetRadiusMeters);
            const core::Vector3Double queryPoint =
                core::scaleVector(shiftedDirection, canyonContext.planetRadiusMeters + canyonContext.elevationMeters);
            const ArchetypeFluidSample fluid = evaluateTerrestrialArchetypeFluidFast(
                queryPoint, canyonContext, canyonWeights, canonicalHorizontalFilterWidthMeters, 64);
            if (fluid.hasFluid) {
                ++riverFluidCount;
                maximumRiverDepthMeters = std::max(maximumRiverDepthMeters, fluid.fluidDepthMeters);
                maximumRiverVelocityMetersPerSecond = std::max(maximumRiverVelocityMetersPerSecond,
                                                               static_cast<double>(fluid.flowVelocityMetersPerSecond));
                if (!(fluid.opticalAbsorptionRgb.r > fluid.opticalAbsorptionRgb.g * 2.5f &&
                      glm::length(fluid.flowDirectionWorldUnit) >= 0.9f)) {
                    std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: canyon river optics or flow invalid\n");
                    return false;
                }
            }
        }
    }
    if (!(riverFluidCount > 20 && maximumRiverDepthMeters >= 1.5 && maximumRiverDepthMeters <= 4.8 &&
          maximumRiverVelocityMetersPerSecond >= 1.4 && maximumRiverVelocityMetersPerSecond <= 3.5)) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: canyon river ranges invalid (wet=%d maximumDepth=%.2f "
                     "maximumVelocity=%.2f)\n",
                     riverFluidCount, maximumRiverDepthMeters, maximumRiverVelocityMetersPerSecond);
        return false;
    }

    // 3. HumusCanopyFloor: incised woodland brook (0.20..0.75 m depth, 0.6..1.6 m/s speed, dry banks unflooded).
    WorldArchetypeContext forestContext{};
    forestContext.unitDirection = originDirection;
    forestContext.planetRadiusMeters = defaultPlanetRadiusMeters;
    forestContext.elevationMeters = 240.0;
    forestContext.solidSeabedElevationMeters = 240.0;
    forestContext.worldPositionMeters = makeRadialQueryPosition(forestContext, 0.0);
    forestContext.crustalTotalThicknessMeters = 33'500.0;
    forestContext.surfaceTemperatureKelvin = 287.5;
    forestContext.soilThicknessMeters = 1.15;
    forestContext.poreMoistureFraction = 0.45;
    forestContext.vegetationCarbonKilogramsPerSquareMeter = 4.2;
    forestContext.budykoAridityIndex = 0.62;
    forestContext.runoffDischargeCubicMetersPerSecond = 52.0;
    forestContext.planetSeed = 202604U;
    const RegionalArchetypeWeights forestWeights = evaluateRegionalArchetype(forestContext);

    double maximumBrookDepthMeters = 0.0;
    double maximumBrookVelocityMetersPerSecond = 0.0;
    int brookFluidCount = 0;
    int brookDryBankCount = 0;
    for (int northMeters = -1'200; northMeters <= 1'200; northMeters += 20) {
        for (int eastMeters = -1'200; eastMeters <= 1'200; eastMeters += 20) {
            const core::Vector3Double shiftedDirection = makeShiftedDirection(
                static_cast<double>(eastMeters), static_cast<double>(northMeters), forestContext.planetRadiusMeters);
            const core::Vector3Double queryPoint =
                core::scaleVector(shiftedDirection, forestContext.planetRadiusMeters + forestContext.elevationMeters);
            const ArchetypeFluidSample fluid = evaluateTerrestrialArchetypeFluidFast(
                queryPoint, forestContext, forestWeights, canonicalHorizontalFilterWidthMeters, 32);
            if (fluid.hasFluid) {
                ++brookFluidCount;
                maximumBrookDepthMeters = std::max(maximumBrookDepthMeters, fluid.fluidDepthMeters);
                maximumBrookVelocityMetersPerSecond = std::max(maximumBrookVelocityMetersPerSecond,
                                                               static_cast<double>(fluid.flowVelocityMetersPerSecond));
                if (glm::length(fluid.flowDirectionWorldUnit) < 0.9f) {
                    std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: woodland brook flow direction invalid\n");
                    return false;
                }
            } else {
                ++brookDryBankCount;
            }
        }
    }
    if (!(brookFluidCount > 10 && brookDryBankCount > 100 && maximumBrookDepthMeters >= 0.25 &&
          maximumBrookDepthMeters <= 0.85 && maximumBrookVelocityMetersPerSecond >= 0.6 &&
          maximumBrookVelocityMetersPerSecond <= 1.7)) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: woodland brook ranges invalid (wet=%d dry=%d maximumDepth=%.2f "
                     "maximumVelocity=%.2f)\n",
                     brookFluidCount, brookDryBankCount, maximumBrookDepthMeters, maximumBrookVelocityMetersPerSecond);
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
