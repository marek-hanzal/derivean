// Cohesive Deep Review #849 terrain math, world-lock invariance, crevasse Lipschitz, cellular temperature, and
// planetary Meso recipe/seed-grid continuity verification suite (314 lines).
#include "meso-parity/MesoAndWorldLockParityTests.hpp"
#include "meso-parity/OperatorSpaceVarietyChecks.hpp"

#include "meso-evolution/constant/PlanetaryMesoTileConstants.hpp"
#include "meso-evolution/fn/CompilePlanetaryMesoTileRecipe.hpp"
#include "meso-evolution/fn/SamplePlanetaryMesoSeedGrid.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <memory>
#include <vector>

namespace derivean::terrain::test {
namespace {

[[nodiscard]] float polynomialSmoothMinFloat(float valueA, float valueB, float blendRadius) noexcept {
    const float safeRadius = std::max(blendRadius, 1.0e-4F);
    const float blendFactor = std::clamp(0.5F + 0.5F * (valueB - valueA) / safeRadius, 0.0F, 1.0F);
    return std::lerp(valueB, valueA, blendFactor) - safeRadius * blendFactor * (1.0F - blendFactor);
}

[[nodiscard]] float polynomialSmoothMaxFloat(float valueA, float valueB, float blendRadius) noexcept {
    return -polynomialSmoothMinFloat(-valueA, -valueB, blendRadius);
}

// Replicates WorldLockedLatticeNoise3D.slang computeExactWorldLockedAxisProjectionMeters using strictly 32-bit
// int/float.
void referenceExactWorldLockedAxisProjection(glm::ivec3 anchorWhole, glm::vec3 anchorFraction,
                                             glm::vec3 localWorldOffset, glm::vec3 worldAxisUnit, int& wholeMetersOut,
                                             float& fractionMetersOut) noexcept {
    const glm::ivec3 anchorBlocks = anchorWhole / 4096;
    const glm::ivec3 anchorLow = anchorWhole - anchorBlocks * 4096;
    const glm::ivec3 axisHighInt{
        static_cast<int>(std::round(worldAxisUnit.x * 2048.0F)),
        static_cast<int>(std::round(worldAxisUnit.y * 2048.0F)),
        static_cast<int>(std::round(worldAxisUnit.z * 2048.0F)),
    };
    const glm::vec3 axisLow = worldAxisUnit - glm::vec3(axisHighInt) * (1.0F / 2048.0F);
    const glm::ivec3 axisMidInt{
        static_cast<int>(std::round(axisLow.x * 4194304.0F)),
        static_cast<int>(std::round(axisLow.y * 4194304.0F)),
        static_cast<int>(std::round(axisLow.z * 4194304.0F)),
    };
    const glm::vec3 axisTail = axisLow - glm::vec3(axisMidInt) * (1.0F / 4194304.0F);

    const int highWholeMeters =
        (anchorBlocks.x * axisHighInt.x + anchorBlocks.y * axisHighInt.y + anchorBlocks.z * axisHighInt.z) * 2;
    const int lowHighTicks2048 =
        anchorLow.x * axisHighInt.x + anchorLow.y * axisHighInt.y + anchorLow.z * axisHighInt.z;
    const int lowHighWhole = lowHighTicks2048 / 2048;
    const int lowHighRemainder = lowHighTicks2048 - lowHighWhole * 2048;
    const int highMidTicks1024 =
        anchorBlocks.x * axisMidInt.x + anchorBlocks.y * axisMidInt.y + anchorBlocks.z * axisMidInt.z;
    const int highMidWhole = highMidTicks1024 / 1024;
    const int highMidRemainder = highMidTicks1024 - highMidWhole * 1024;

    const float residualMeters = static_cast<float>(lowHighRemainder) * (1.0F / 2048.0F) +
                                 static_cast<float>(highMidRemainder) * (1.0F / 1024.0F) +
                                 glm::dot(glm::vec3(anchorBlocks) * 4096.0F, axisTail) +
                                 glm::dot(glm::vec3(anchorLow), axisLow) +
                                 glm::dot(anchorFraction + localWorldOffset, worldAxisUnit);
    const float residualWholeFloat = std::floor(residualMeters);
    wholeMetersOut = highWholeMeters + lowHighWhole + highMidWhole + static_cast<int>(residualWholeFloat);
    fractionMetersOut = residualMeters - residualWholeFloat;
}

[[nodiscard]] bool checkMesoRecipeBiasSeamsAndAbyssalSkip() {
    using namespace derivean::terrain::meso_evolution;
    PlanetaryTilePhysicalSummary subaerial{};
    subaerial.tileCenterEastMeters = 15'000.0F;
    subaerial.tileCenterSouthMeters = -25'000.0F;
    subaerial.minimumElevationMeters = 400.0F;
    subaerial.meanElevationMeters = 1'200.0F;
    subaerial.maximumElevationMeters = 2'400.0F;
    subaerial.elevationReliefMeters = 2'000.0F;
    subaerial.subaerialAreaFraction = 1.0F;
    subaerial.meanSlopeGradient = 0.28F;
    subaerial.steepSlopeAreaFraction = 0.35F;
    subaerial.maximumSlopeGradient = 0.85F;
    subaerial.meanTectonicStrainRatePerSecond = 2.0e-15F;
    subaerial.meanBrittleDamage = 0.45F;
    subaerial.meanExtrusiveEdificeThicknessMeters = 400.0F;
    subaerial.maximumThermalFluxWattsPerSquareMeter = 0.35F;
    subaerial.meanSiliciclasticThicknessMeters = 350.0F;
    subaerial.meanSedimentLithificationFraction = 0.72F;

    const PlanetaryMesoTileKey tileA{.tileEastIndex = 1, .tileSouthIndex = -3, .planetSeed = 77U};
    const PlanetaryMesoTileKey tileB{.tileEastIndex = 2, .tileSouthIndex = -3, .planetSeed = 77U};
    const MesoEvolutionRecipe recipeA = compilePlanetaryMesoTileRecipe(subaerial, tileA);
    const MesoEvolutionRecipe recipeB = compilePlanetaryMesoTileRecipe(subaerial, tileB);

    const bool caprockBiased =
        recipeA.bedrockStratigraphyHardness.caprockThresholdElevationMeters > planetaryMesoElevationBiasMeters + 100.0F;
    const bool effusiveTileIndependent = recipeA.effusiveFlowAndTephra.primarySourceEastMeters == 0.0F &&
                                         recipeA.effusiveFlowAndTephra.primarySourceSouthMeters == 0.0F &&
                                         recipeB.effusiveFlowAndTephra.primarySourceEastMeters == 0.0F;
    const bool dryTectonicActive = recipeA.tectonicUpliftAndFault.weight > 0.0F;

    PlanetaryTilePhysicalSummary abyssal{};
    abyssal.minimumElevationMeters = -3'400.0F;
    abyssal.meanElevationMeters = -3'000.0F;
    abyssal.maximumElevationMeters = -2'700.0F;
    abyssal.elevationReliefMeters = 700.0F;
    abyssal.hasPlanetaryStandingWater = true;
    abyssal.submergedAreaFraction = 1.0F;
    abyssal.subaerialAreaFraction = 0.0F;
    abyssal.meanTectonicStrainRatePerSecond = 2.0e-15F;
    const MesoEvolutionRecipe abyssalRecipe = compilePlanetaryMesoTileRecipe(abyssal, tileA);
    const bool abyssalFastSkip = abyssalRecipe.tectonicUpliftAndFault.weight == 0.0F &&
                                 abyssalRecipe.hydraulicErosionAndAlluvial.weight == 0.0F &&
                                 abyssalRecipe.effusiveFlowAndTephra.weight == 0.0F &&
                                 abyssalRecipe.massWastingLandslide.weight == 0.0F;

    if (!caprockBiased || !effusiveTileIndependent || !dryTectonicActive || !abyssalFastSkip) {
        std::fprintf(stderr,
                     "[FAIL] MesoRecipeParity: caprockBiased=%d effusiveWorldLocked=%d dryOp1=%d abyssalSkip=%d "
                     "(caprock=%.1f)\n",
                     caprockBiased ? 1 : 0, effusiveTileIndependent ? 1 : 0, dryTectonicActive ? 1 : 0,
                     abyssalFastSkip ? 1 : 0, recipeA.bedrockStratigraphyHardness.caprockThresholdElevationMeters);
        return false;
    }
    return true;
}

[[nodiscard]] bool checkExactWorldLockReanchorInvariance() {
    constexpr double planetRadiusMeters = 6'371'000.0;
    const glm::dvec3 anchorADirection = glm::normalize(glm::dvec3{0.48, 0.64, 0.60});
    const glm::dvec3 anchorAEast = glm::normalize(glm::cross(glm::dvec3{0.0, 1.0, 0.0}, anchorADirection));
    const glm::dvec3 anchorASouth = glm::normalize(glm::cross(anchorADirection, anchorAEast));
    const glm::dvec3 anchorAWorld = anchorADirection * planetRadiusMeters;

    // Re-anchor 16.4 km away across the sphere and evaluate the exact same world surface point in both charts.
    const glm::dvec3 anchorBWorld =
        glm::normalize(anchorAWorld + anchorAEast * 12'000.0 + anchorASouth * 11'150.0) * planetRadiusMeters;
    const glm::dvec3 sampleWorld =
        anchorAWorld + anchorAEast * 6'214.37 + anchorASouth * 5'108.62 + anchorADirection * 31.4;

    const auto splitAnchor = [](const glm::dvec3& anchor, glm::ivec3& wholeOut, glm::vec3& fractionOut) noexcept {
        const glm::dvec3 floorAnchor = glm::floor(anchor);
        wholeOut = glm::ivec3(static_cast<int>(floorAnchor.x), static_cast<int>(floorAnchor.y),
                              static_cast<int>(floorAnchor.z));
        fractionOut = glm::vec3(anchor - floorAnchor);
    };

    glm::ivec3 wholeA{};
    glm::vec3 fractionA{};
    glm::ivec3 wholeB{};
    glm::vec3 fractionB{};
    splitAnchor(anchorAWorld, wholeA, fractionA);
    splitAnchor(anchorBWorld, wholeB, fractionB);

    const glm::vec3 offsetA = glm::vec3(sampleWorld - anchorAWorld);
    const glm::vec3 offsetB = glm::vec3(sampleWorld - anchorBWorld);
    const glm::vec3 testAxes[3] = {
        glm::normalize(glm::vec3{0.57735F, 0.57735F, 0.57735F}),
        glm::normalize(glm::vec3{-0.81F, 0.37F, 0.455F}),
        glm::normalize(glm::vec3{0.19F, -0.92F, 0.342F}),
    };

    double maximumAxisDriftMeters = 0.0;
    for (const glm::vec3& axis : testAxes) {
        int wholeMetersA = 0;
        float fractionMetersA = 0.0F;
        int wholeMetersB = 0;
        float fractionMetersB = 0.0F;
        referenceExactWorldLockedAxisProjection(wholeA, fractionA, offsetA, axis, wholeMetersA, fractionMetersA);
        referenceExactWorldLockedAxisProjection(wholeB, fractionB, offsetB, axis, wholeMetersB, fractionMetersB);
        const double totalA = static_cast<double>(wholeMetersA) + static_cast<double>(fractionMetersA);
        const double totalB = static_cast<double>(wholeMetersB) + static_cast<double>(fractionMetersB);
        maximumAxisDriftMeters = std::max(maximumAxisDriftMeters, std::abs(totalA - totalB));
    }

    if (maximumAxisDriftMeters > 1.0e-3) {
        std::fprintf(stderr, "[FAIL] WorldLockReanchor: axis projection drift=%.6f m (> 1e-3 m)\n",
                     maximumAxisDriftMeters);
        return false;
    }
    return true;
}

[[nodiscard]] bool checkGlacialCrevasseLipschitzAndEffusiveTemperatureBound() {
    // Item 6: verify Euclidean CSG crevasse trench subtraction in VolumeStackMantle.slang keeps |grad SDF| <= 1.55.
    constexpr float stepMeters = 0.02F;
    const auto evaluateCrevasseSdf = [](float xMeters, float yMeters, float zMeters) noexcept -> float {
        const float iceSurfaceSdf = yMeters;
        const float crevasseHalfWidth = 0.85F;
        const float crevasseDepth = 2.40F;
        const float wave = 0.12F * std::sin(zMeters * 0.4F);
        const float wallDistance = std::abs(xMeters - wave) - crevasseHalfWidth;
        const float floorDistance = -(yMeters + crevasseDepth);
        const float crevasseCavitySdf = polynomialSmoothMaxFloat(wallDistance, floorDistance, 0.18F);
        return polynomialSmoothMaxFloat(iceSurfaceSdf, -crevasseCavitySdf, 0.16F);
    };

    float maximumGradientNorm = 0.0F;
    for (int sampleX = -30; sampleX <= 30; ++sampleX) {
        for (int sampleY = -30; sampleY <= 15; ++sampleY) {
            const float coordinateX = static_cast<float>(sampleX) * 0.07F;
            const float coordinateY = static_cast<float>(sampleY) * 0.10F;
            const float coordinateZ = 1.25F;
            const float derivativeX = (evaluateCrevasseSdf(coordinateX + stepMeters, coordinateY, coordinateZ) -
                                       evaluateCrevasseSdf(coordinateX - stepMeters, coordinateY, coordinateZ)) /
                                      (2.0F * stepMeters);
            const float derivativeY = (evaluateCrevasseSdf(coordinateX, coordinateY + stepMeters, coordinateZ) -
                                       evaluateCrevasseSdf(coordinateX, coordinateY - stepMeters, coordinateZ)) /
                                      (2.0F * stepMeters);
            const float derivativeZ = (evaluateCrevasseSdf(coordinateX, coordinateY, coordinateZ + stepMeters) -
                                       evaluateCrevasseSdf(coordinateX, coordinateY, coordinateZ - stepMeters)) /
                                      (2.0F * stepMeters);
            maximumGradientNorm =
                std::max(maximumGradientNorm,
                         std::sqrt(derivativeX * derivativeX + derivativeY * derivativeY + derivativeZ * derivativeZ));
        }
    }

    // Item 7: verify convex mass-weighted cellular effusive temperature update never amplifies by 1 / operatorWeight.
    constexpr float remainingDepth = 0.40F;
    constexpr float incomingDepth = 0.15F;
    constexpr float injectedDepth = 0.80F;
    constexpr float operatorWeight = 0.04F;
    constexpr float edgeBorderFade = 0.08F;
    constexpr float currentTemperature = 0.82F;
    constexpr float incomingTemperatureWeighted = incomingDepth * 0.90F;
    const float fadedRemainingDepth = remainingDepth * edgeBorderFade;
    const float fadedIncomingDepth = incomingDepth * edgeBorderFade;
    const float effectiveInjectedDepth = injectedDepth * operatorWeight * edgeBorderFade;
    const float updatedDepth = fadedRemainingDepth + fadedIncomingDepth + effectiveInjectedDepth;
    const float advectedTemperature = (fadedRemainingDepth * currentTemperature +
                                       incomingTemperatureWeighted * edgeBorderFade + effectiveInjectedDepth * 1.0F) /
                                      std::max(updatedDepth, 1.0e-5F);

    if (!(maximumGradientNorm <= 1.55F) || !(advectedTemperature >= 0.0F && advectedTemperature <= 1.0F + 1.0e-5F)) {
        std::fprintf(
            stderr,
            "[FAIL] CrevasseAndEffusiveParity: maximumGradient=%.3f (<=1.55) advectedTemperature=%.4f (<=1.0)\n",
            maximumGradientNorm, advectedTemperature);
        return false;
    }
    return true;
}

[[nodiscard]] bool checkSeedGridContinuityAcrossEightyMeterSeabed() {
    using namespace derivean::engine::surfaceExplorer;
    using namespace derivean::terrain::meso_evolution;
    constexpr double planetRadiusMeters = 500'000.0;
    const auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, planetRadiusMeters);
    // Smooth coastal ramp spanning -150 m to +50 m across the tile to catch any hard step at -80 m.
    std::vector<double> elevations(grid->totalCellCount, -80.0);
    for (std::size_t cellIndex = 0U; cellIndex < grid->totalCellCount; ++cellIndex) {
        elevations[cellIndex] = -80.0 + 4'000.0 * grid->cellDirections[cellIndex].coordinateX;
    }
    auto planetary = std::make_shared<PlanetarySurfaceRelief>(
        buildPlanetarySurfaceRelief(grid, planetRadiusMeters, elevations, {}, {}, true));
    const SurfaceRelief relief{.planetaryCells = planetary, .baseRevision = 1U, .revision = 1U};

    SurfaceExplorer explorer = placeSurfaceExplorer({0.0, 0.0, 1.0});
    static_cast<void>(alignTerrainChart(explorer, planetRadiusMeters));
    const PlanetaryMesoTileKey tileKey{
        .tileEastIndex = 0,
        .tileSouthIndex = 0,
        .planetSeed = 42U,
        .sourceMatterRevision = 1U,
        .chartFrameHash = 1U,
    };
    const PlanetaryMesoSeedGrid seedGrid =
        samplePlanetaryMesoSeedGrid(tileKey, explorer, relief, planetRadiusMeters, nullptr, nullptr);

    float maximumNeighborJumpMeters = 0.0F;
    const std::uint32_t middleRow = liveMesoSeedGridDimension / 2U;
    for (std::uint32_t column = 1U; column < liveMesoSeedGridDimension; ++column) {
        const float leftMeters = seedGrid.biasedElevationMeters[middleRow * liveMesoSeedGridDimension + (column - 1U)];
        const float rightMeters = seedGrid.biasedElevationMeters[middleRow * liveMesoSeedGridDimension + column];
        maximumNeighborJumpMeters = std::max(maximumNeighborJumpMeters, std::abs(rightMeters - leftMeters));
    }
    if (maximumNeighborJumpMeters > 15.0F) {
        std::fprintf(stderr, "[FAIL] SeedGridSeabedContinuity: maxJump=%.2f m across -80 m slope\n",
                     maximumNeighborJumpMeters);
        return false;
    }
    return true;
}

} // namespace

bool checkMesoAndWorldLockParity() {
    const bool recipePassed = checkMesoRecipeBiasSeamsAndAbyssalSkip();
    const bool worldLockPassed = checkExactWorldLockReanchorInvariance();
    const bool lipschitzAndTemperaturePassed = checkGlacialCrevasseLipschitzAndEffusiveTemperatureBound();
    const bool seabedContinuityPassed = checkSeedGridContinuityAcrossEightyMeterSeabed();
    const bool operatorContinuityPassed = detail::checkContinuousOperatorBlendingNoBinaryJumps();
    const bool mechanismsAndInspectorPassed = detail::checkAllPlanetaryMechanismsReachableAndInspectorHonest();
    const bool operatorHaloParityPassed = detail::checkOperatorWeightMapsHaloBitParityAndDeterminism();
    std::printf("  [meso-parity] recipe=%d worldLock=%d crevasseLipschitzAndTemperature=%d seabedContinuity=%d "
                "operatorContinuity=%d mechanismsAndInspector=%d operatorHaloParity=%d\n",
                recipePassed ? 1 : 0, worldLockPassed ? 1 : 0, lipschitzAndTemperaturePassed ? 1 : 0,
                seabedContinuityPassed ? 1 : 0, operatorContinuityPassed ? 1 : 0, mechanismsAndInspectorPassed ? 1 : 0,
                operatorHaloParityPassed ? 1 : 0);
    return recipePassed && worldLockPassed && lipschitzAndTemperaturePassed && seabedContinuityPassed &&
           operatorContinuityPassed && mechanismsAndInspectorPassed && operatorHaloParityPassed;
}

} // namespace derivean::terrain::test
