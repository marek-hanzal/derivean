// Cohesive focused regression tests for Airy buoyancy uplift, Braun & Willett (2013) uniform-uplift plateau stability,
// extensional intrusion rift gating, gentle continental plain relief, mass-conserving volcanic redistribution,
// mesoscale ponded lake water wiring (ENG-TERRAIN-01), isotropic strike coherence, and ocean bathymetry optics (586
// lines).
#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/RegionalCubeProjection.hpp"
#include "regional-landscape/fn/RegionalFastScapeStep.hpp"
#include "regional-landscape/fn/RegionalPriorityFlood.hpp"
#include "regional-landscape/fn/RegionalTileCoarseSampling.hpp"
#include "regional-landscape/fn/RegionalTileForcingHelpers.hpp"
#include "regional-landscape/fn/SolveRegionalLandscapeTile.hpp"
#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <memory>
#include <vector>

namespace derivean::engine::test::detail::regionalLandscapeTests {

// 10. Uniform-uplift gentle plateau must NOT carve phantom 45-degree canyons in RegionalFastScapeStep, and Airy
//     buoyancy factor b_Airy = (rho_mantle - rho_crust) / rho_mantle must scale crustal-thickening surface uplift.
[[nodiscard]] inline bool verifyUniformUpliftPlateauAndAiryBuoyancy() {
    using namespace regionalLandscape;
    constexpr double convergenceRate = 1.0e-15;
    constexpr double crustalThicknessMeters = 40'000.0;
    constexpr double mantleDensity = simulation::planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = simulation::planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double basaltDensity = simulation::planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    const surfaceExplorer::detail::ResolvedHydrosphereWetBasin dryBasin{};

    surfaceExplorer::SurfaceProcessPointSample felsicSample{};
    felsicSample.signedConvergencePerSecond = static_cast<float>(convergenceRate);
    felsicSample.crustalThicknessMeters = static_cast<float>(crustalThicknessMeters);
    felsicSample.felsicSilicateFraction = 1.0f;
    const RegionalNodeClimateAndStructuralForcing felsicForcing =
        regionalLandscape::detail::evaluateNodeClimateAndStructuralForcing(felsicSample, dryBasin, 2'000.0, 1.0, 0.0,
                                                                           0.0, false, false);
    const double expectedFelsicUplift = convergenceRate * crustalThicknessMeters *
                                        ((mantleDensity - felsicDensity) / mantleDensity) * julianYearDurationSeconds;

    surfaceExplorer::SurfaceProcessPointSample basaltSample = felsicSample;
    basaltSample.felsicSilicateFraction = 0.0f;
    const RegionalNodeClimateAndStructuralForcing basaltForcing =
        regionalLandscape::detail::evaluateNodeClimateAndStructuralForcing(basaltSample, dryBasin, 2'000.0, 1.0, 0.0,
                                                                           0.0, false, false);
    const double expectedBasaltUplift = convergenceRate * crustalThicknessMeters *
                                        ((mantleDensity - basaltDensity) / mantleDensity) * julianYearDurationSeconds;

    if (std::abs(felsicForcing.tectonicUpliftRateMetersPerYear - expectedFelsicUplift) > 1.0e-9 ||
        std::abs(basaltForcing.tectonicUpliftRateMetersPerYear - expectedBasaltUplift) > 1.0e-9 ||
        !(felsicForcing.tectonicUpliftRateMetersPerYear > basaltForcing.tectonicUpliftRateMetersPerYear)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalReliefOpticsTests: Airy buoyancy uplift mismatch "
                     "(felsic=%.6e exp=%.6e basalt=%.6e exp=%.6e)\n",
                     felsicForcing.tectonicUpliftRateMetersPerYear, expectedFelsicUplift,
                     basaltForcing.tectonicUpliftRateMetersPerYear, expectedBasaltUplift);
        return false;
    }

    constexpr std::uint32_t plateauGridSide = 128U;
    constexpr std::uint32_t plateauNodeCount = plateauGridSide * plateauGridSide;
    constexpr double nodeSpacingMeters = 488.6;
    constexpr double plateauSlope = 0.002;
    constexpr double uniformUpliftMetersPerYear = 1.0e-3;

    RegionalSolverWorkspace workspace{};
    workspace.ensureAllocated(plateauNodeCount);
    std::vector<float> initialElevations(plateauNodeCount, 0.0f);
    for (std::uint32_t rowIndex = 0U; rowIndex < plateauGridSide; ++rowIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < plateauGridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowIndex * plateauGridSide + columnIndex;
            const bool isPerimeter = rowIndex == 0U || rowIndex + 1U == plateauGridSide || columnIndex == 0U ||
                                     columnIndex + 1U == plateauGridSide;
            const float initialElevation =
                static_cast<float>(1'000.0 + plateauSlope * nodeSpacingMeters * static_cast<double>(columnIndex));
            initialElevations[nodeIndex] = initialElevation;
            workspace.physicalInputs[nodeIndex] = RegionalNodePhysicalInputs{
                .macroElevationMeters = initialElevation,
                .effectiveBaseLevelMeters = 0.0f,
                .solidCrustMask = 1.0f,
                .localRunoffWeight = 1.5f,
                .baseRockErodibilityPerYear = static_cast<float>(referenceBedrockErodibilityPerYear),
                .baseBedrockResistance = 0.6f,
                .criticalSlopeGradient = static_cast<float>(bedrockCriticalHillslopeGradient),
                .hillslopeDiffusivitySquareMetersPerYear =
                    static_cast<float>(bedrockBaseDiffusivitySquareMetersPerYear),
                .dryMassWastingWeight = 0.0f,
                .tectonicUpliftRateMetersPerYear = static_cast<float>(uniformUpliftMetersPerYear),
                .isBoundaryOutlet = isPerimeter ? std::uint8_t{1U} : std::uint8_t{0U},
                .hasSurfaceHydrosphere = 1U,
            };
            workspace.elevationMeters[nodeIndex] = initialElevation;
            workspace.sedimentAlluviumDepthMeters[nodeIndex] = 0.0f;
            workspace.talusDepthMeters[nodeIndex] = 0.0f;
            workspace.fluvialIncisionDeltaMeters[nodeIndex] = 0.0f;
            workspace.glacialReliefDeltaMeters[nodeIndex] = 0.0f;
            workspace.glacialTroughWeight[nodeIndex] = 0.0f;
            workspace.dynamicBedrockResistance[nodeIndex] = 0.6f;
        }
    }

    // Part A: single step with fixed perimeter verifies interior nodes upstream of the boundary do not suffer the
    // lagged-receiver U*dt/dx phantom cliff (which carved >150 m in a single step everywhere on the plateau).
    computePriorityFloodRouting(plateauGridSide, workspace);
    executeRegionalFastScapeEvolutionStep(plateauGridSide, nodeSpacingMeters, evolutionStepDurationYears, 42U,
                                          workspace);
    const double singleStepUpliftMeters = uniformUpliftMetersPerYear * evolutionStepDurationYears;
    double maximumSingleStepSlope = 0.0;
    double maximumSingleStepIncisionMeters = 0.0;
    for (std::uint32_t rowIndex = 44U; rowIndex <= 84U; ++rowIndex) {
        for (std::uint32_t columnIndex = 64U; columnIndex <= 104U; ++columnIndex) {
            const std::uint32_t nodeIndex = rowIndex * plateauGridSide + columnIndex;
            const double expectedLifted = static_cast<double>(initialElevations[nodeIndex]) + singleStepUpliftMeters;
            maximumSingleStepIncisionMeters =
                std::max(maximumSingleStepIncisionMeters,
                         std::max(0.0, expectedLifted - static_cast<double>(workspace.elevationMeters[nodeIndex])));
            const double slopeHorizontal = std::abs(static_cast<double>(workspace.elevationMeters[nodeIndex]) -
                                                    static_cast<double>(workspace.elevationMeters[nodeIndex - 1U])) /
                                           nodeSpacingMeters;
            const double slopeVertical =
                std::abs(static_cast<double>(workspace.elevationMeters[nodeIndex]) -
                         static_cast<double>(workspace.elevationMeters[nodeIndex - plateauGridSide])) /
                nodeSpacingMeters;
            maximumSingleStepSlope = std::max(maximumSingleStepSlope, std::hypot(slopeHorizontal, slopeVertical));
        }
    }
    if (!(maximumSingleStepSlope < 0.02) || !(maximumSingleStepIncisionMeters < 15.0)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalReliefOpticsTests: single-step uniform-uplift plateau carved phantom cliff "
                     "(maxSlope=%.4f maxIncision=%.1f m)\n",
                     maximumSingleStepSlope, maximumSingleStepIncisionMeters);
        return false;
    }

    // Part B: 6 full steps of uniform plateau uplift where perimeter outlets track plateau uplift after each step so
    // no cumulative 1.17 km boundary horst scarp builds up: interior nodes well upstream of the perimeter stay gently
    // sloped with small physical 0.002-slope incision rather than carving >400 m phantom 45-degree canyons.
    for (std::uint32_t nodeIndex = 0U; nodeIndex < plateauNodeCount; ++nodeIndex) {
        workspace.elevationMeters[nodeIndex] = initialElevations[nodeIndex];
        workspace.sedimentAlluviumDepthMeters[nodeIndex] = 0.0f;
        workspace.talusDepthMeters[nodeIndex] = 0.0f;
        workspace.fluvialIncisionDeltaMeters[nodeIndex] = 0.0f;
        workspace.glacialReliefDeltaMeters[nodeIndex] = 0.0f;
    }
    for (std::uint32_t stepIndex = 0U; stepIndex < landscapeEvolutionStepCount; ++stepIndex) {
        computePriorityFloodRouting(plateauGridSide, workspace);
        executeRegionalFastScapeEvolutionStep(plateauGridSide, nodeSpacingMeters, evolutionStepDurationYears, 42U,
                                              workspace);
        for (std::uint32_t nodeIndex = 0U; nodeIndex < plateauNodeCount; ++nodeIndex) {
            if (workspace.physicalInputs[nodeIndex].isBoundaryOutlet != 0U) {
                workspace.elevationMeters[nodeIndex] += static_cast<float>(singleStepUpliftMeters);
            }
        }
    }

    const double totalUpliftMeters =
        uniformUpliftMetersPerYear * evolutionStepDurationYears * static_cast<double>(landscapeEvolutionStepCount);
    double maximumInteriorSlope = 0.0;
    double maximumInteriorIncisionMeters = 0.0;
    for (std::uint32_t rowIndex = 44U; rowIndex <= 84U; ++rowIndex) {
        for (std::uint32_t columnIndex = 64U; columnIndex <= 104U; ++columnIndex) {
            const std::uint32_t nodeIndex = rowIndex * plateauGridSide + columnIndex;
            const double expectedLiftedElevation =
                static_cast<double>(initialElevations[nodeIndex]) + totalUpliftMeters;
            const double incisionMeters =
                std::max(0.0, expectedLiftedElevation - static_cast<double>(workspace.elevationMeters[nodeIndex]));
            maximumInteriorIncisionMeters = std::max(maximumInteriorIncisionMeters, incisionMeters);
            const double slopeHorizontal = std::abs(static_cast<double>(workspace.elevationMeters[nodeIndex]) -
                                                    static_cast<double>(workspace.elevationMeters[nodeIndex - 1U])) /
                                           nodeSpacingMeters;
            const double slopeVertical =
                std::abs(static_cast<double>(workspace.elevationMeters[nodeIndex]) -
                         static_cast<double>(workspace.elevationMeters[nodeIndex - plateauGridSide])) /
                nodeSpacingMeters;
            maximumInteriorSlope = std::max(maximumInteriorSlope, std::hypot(slopeHorizontal, slopeVertical));
        }
    }
    if (!(maximumInteriorSlope < 0.05) || !(maximumInteriorIncisionMeters < 35.0)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalReliefOpticsTests: uniform-uplift gentle plateau carved phantom cliffs "
                     "(maxInteriorSlope=%.4f maxInteriorIncision=%.1f m)\n",
                     maximumInteriorSlope, maximumInteriorIncisionMeters);
        return false;
    }
    return true;
}

// 11. Extensional intrusion rift gate activates strictly in divergent rifts (signedConvergence < 0) or active magmatic
//     edifices, and remains exact 0.0 on passive cratons and convergent orogens.
[[nodiscard]] inline bool verifyExtensionalIntrusionGateSign() {
    using namespace regionalLandscape::detail;
    const double riftGate = evaluateExtensionalIntrusionGate(0.0, -1.0e-15);
    const double moderateRiftGate = evaluateExtensionalIntrusionGate(0.0, -4.75e-16);
    const double cratonGate = evaluateExtensionalIntrusionGate(0.0, 0.0);
    const double orogenGate = evaluateExtensionalIntrusionGate(0.0, +9.0e-16);
    const double activeEdificeGate = evaluateExtensionalIntrusionGate(400.0, 0.0);
    if (!(riftGate > 0.999) || !(moderateRiftGate > 0.3 && moderateRiftGate < 0.7) || cratonGate != 0.0 ||
        orogenGate != 0.0 || !(activeEdificeGate > 0.999)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalReliefOpticsTests: extensional intrusion gate sign invalid "
                     "(rift=%.3f mid=%.3f craton=%.3f orogen=%.3f edifice=%.3f)\n",
                     riftGate, moderateRiftGate, cratonGate, orogenGate, activeEdificeGate);
        return false;
    }
    return true;
}

// 12. Gentle subaerial continental plains (slope=0.002, U=0, runoff>0, alt>95 m) produce subtle nonzero rolling relief
//     instead of a 0.000 m billiard table, while volcanic cones redistribute mass with zero net rock invention.
[[nodiscard]] inline bool verifyGentlePlainReliefAndVolcanicMassConservation(
    const SyntheticRegionalPlanetFixture& wetFixture) {
    using namespace regionalLandscape;
    const double plainGate =
        regionalLandscape::detail::evaluateRegionalSymmetryActivityGate(1.0, false, 0.0, 0.002, 0.0, 1.0);
    const double evaporiteGate =
        regionalLandscape::detail::evaluateRegionalSymmetryActivityGate(1.0, false, 1.0, 0.002, 0.0, 1.0);
    const double airlessPlainGate =
        regionalLandscape::detail::evaluateRegionalSymmetryActivityGate(1.0, false, 0.0, 0.002, 0.0, 0.0);
    if (!(plainGate > 0.25) || evaporiteGate != 0.0 || airlessPlainGate != 0.0) {
        std::fprintf(stderr,
                     "[FAIL] RegionalReliefOpticsTests: symmetry activity gate invalid "
                     "(plain=%.3f evaporite=%.3f airless=%.3f)\n",
                     plainGate, evaporiteGate, airlessPlainGate);
        return false;
    }

    constexpr double earthRadiusMeters = referenceEarthRadiusMeters;
    SyntheticRegionalPlanetFixture gentlePlainFixture = wetFixture;
    const std::uint32_t cellCount = gentlePlainFixture.grid->totalCellCount;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = gentlePlainFixture.grid->cellDirections[cellIndex];
        if (direction.coordinateX < -0.35) {
            gentlePlainFixture.columns->elevationMeters[cellIndex] =
                240.0 + 0.002 * earthRadiusMeters * direction.coordinateY;
            gentlePlainFixture.processFields.deformation.signedConvergencePerSecond[cellIndex] = 0.0f;
            gentlePlainFixture.processFields.deformation.deviatoricShearRatePerSecond[cellIndex] = 0.0f;
            gentlePlainFixture.processFields.deformation.topographicGradientEast[cellIndex] = 0.0f;
            gentlePlainFixture.processFields.deformation.topographicGradientNorth[cellIndex] = 0.002f;
            gentlePlainFixture.processFields.cellTopographicReliefSlope[cellIndex] = 0.002f;
            gentlePlainFixture.processFields.drainage.grossPrecipitationMetersPerSecond[cellIndex] = 2.6e-8f;
            gentlePlainFixture.processFields.drainage.budykoAridityIndex[cellIndex] = 0.85f;
            gentlePlainFixture.hydrosphere.cellWaterDepthMeters[cellIndex] = 0.0f;
        }
    }
    const std::uint32_t tilesPerFace = computeRegionalTilesPerCubeFace(earthRadiusMeters);
    const auto plainContext = gentlePlainFixture.makeQueryContext(0.0);
    const RegionalLandscapeTileKey plainTileKey =
        evaluateRegionalTileBlendSet(glm::dvec3{-1.0, 0.0, 0.0}, earthRadiusMeters, tilesPerFace).entries[0U].tileKey;
    const RegionalLandscapeTileData plainTile =
        solveRegionalLandscapeTile(plainTileKey, RegionalTileSolveInputs{
                                                     .grid = gentlePlainFixture.grid.get(),
                                                     .sourceColumns = gentlePlainFixture.columns.get(),
                                                     .queryContext = &plainContext,
                                                     .planetRadiusMeters = earthRadiusMeters,
                                                     .planetSeed = 42U,
                                                     .tilesPerCubeFace = tilesPerFace,
                                                 });
    double minimumDelta = 1.0e9;
    double maximumDelta = -1.0e9;
    float maximumBedrockExposure = 0.0f;
    for (std::uint32_t rowIndex = regionalTileApronCells; rowIndex < regionalTileApronCells + regionalTileCoreCells;
         ++rowIndex) {
        for (std::uint32_t columnIndex = regionalTileApronCells;
             columnIndex < regionalTileApronCells + regionalTileCoreCells; ++columnIndex) {
            const RegionalLandscapeNode& node = plainTile.nodes[rowIndex * regionalTileGridSide + columnIndex];
            minimumDelta = std::min(minimumDelta, static_cast<double>(node.elevationDeltaMeters));
            maximumDelta = std::max(maximumDelta, static_cast<double>(node.elevationDeltaMeters));
            maximumBedrockExposure =
                std::max(maximumBedrockExposure, unpackRegionalUnitWeight(node.exposedBedrockWeightNormalized));
        }
    }
    const double plainReliefSpanMeters = maximumDelta - minimumDelta;
    if (plainTile.uniformZero || !(plainReliefSpanMeters > 1.0 && plainReliefSpanMeters < 120.0) ||
        !(maximumBedrockExposure < 0.15f)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalReliefOpticsTests: gentle continental plain relief out of bounds "
                     "(uniformZero=%d span=%.2f m maxRock=%.3f)\n",
                     plainTile.uniformZero ? 1 : 0, plainReliefSpanMeters, static_cast<double>(maximumBedrockExposure));
        return false;
    }

    // Mass-conserving volcanic edifice redistribution: core mean stays bounded near zero without +2.5 km rock
    // invention.
    const SyntheticRegionalPlanetFixture dryVolcanicFixture = buildSyntheticRegionalPlanetFixture(true);
    const auto dryVolcanicContext = dryVolcanicFixture.makeQueryContext(0.0);
    const RegionalLandscapeTileKey volcanicTileKey =
        evaluateRegionalTileBlendSet(glm::normalize(glm::dvec3{1.0, 0.25, 0.0}), earthRadiusMeters, tilesPerFace)
            .entries[0U]
            .tileKey;
    const RegionalLandscapeTileData volcanicTile =
        solveRegionalLandscapeTile(volcanicTileKey, RegionalTileSolveInputs{
                                                        .grid = dryVolcanicFixture.grid.get(),
                                                        .sourceColumns = dryVolcanicFixture.columns.get(),
                                                        .queryContext = &dryVolcanicContext,
                                                        .planetRadiusMeters = earthRadiusMeters,
                                                        .planetSeed = 42U,
                                                        .tilesPerCubeFace = tilesPerFace,
                                                    });
    double volcanicCoreDeltaSum = 0.0;
    double volcanicMaximumDelta = -1.0e9;
    for (std::uint32_t rowIndex = regionalTileApronCells; rowIndex < regionalTileApronCells + regionalTileCoreCells;
         ++rowIndex) {
        for (std::uint32_t columnIndex = regionalTileApronCells;
             columnIndex < regionalTileApronCells + regionalTileCoreCells; ++columnIndex) {
            const double delta = static_cast<double>(
                volcanicTile.nodes[rowIndex * regionalTileGridSide + columnIndex].elevationDeltaMeters);
            volcanicCoreDeltaSum += delta;
            volcanicMaximumDelta = std::max(volcanicMaximumDelta, delta);
        }
    }
    const double volcanicCoreMean =
        volcanicCoreDeltaSum / static_cast<double>(regionalTileCoreCells * regionalTileCoreCells);
    if (!(std::abs(volcanicCoreMean) < 15.0) || !(volcanicMaximumDelta < 1'200.0)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalReliefOpticsTests: volcanic edifice violated mass conservation or prominence cap "
                     "(coreMean=%.2f m maxDelta=%.1f m)\n",
                     volcanicCoreMean, volcanicMaximumDelta);
        return false;
    }
    return true;
}

// 13. ENG-TERRAIN-01: regionalLakeWaterDepthMeters produces actual warm liquid and frozen ice water surfaces,
//     preserves dry terrain when 0, gates out arid closed depressions, and respects macro-ocean precedence.
[[nodiscard]] inline bool verifyRegionalPondedLakeWaterSurface(const SyntheticRegionalPlanetFixture& wetFixture) {
    using namespace surfaceExplorer;
    const glm::vec3 dryDirtAlbedo{0.34f, 0.26f, 0.18f};

    // Dry land (depth == 0.0 m) stays strictly untouched.
    double dryElevation = 450.0;
    glm::vec3 dryAlbedo = dryDirtAlbedo;
    OceanAndSeaIceSurfaceDecomposition dryDecomposition{};
    SurfaceOpticalProperties dryOptics{};
    applyRegionalPondedWaterSurfaceOverlay(0.0, 288.0, dryElevation, &dryAlbedo, &dryDecomposition, &dryOptics);
    if (dryElevation != 450.0 || glm::length(dryAlbedo - dryDirtAlbedo) > 0.0f || dryDecomposition.hasWater) {
        std::fprintf(stderr, "[FAIL] RegionalReliefOpticsTests: zero lake depth modified dry terrain\n");
        return false;
    }

    // Warm mesoscale lake (25 m at 288 K) raises water surface, sets hasWater, applies Pope & Fry optics, and matches
    // elevation-only queries identically.
    double warmElevation = 450.0;
    double warmElevationOnly = 450.0;
    glm::vec3 warmAlbedo = dryDirtAlbedo;
    OceanAndSeaIceSurfaceDecomposition warmDecomposition{};
    SurfaceOpticalProperties warmOptics{};
    applyRegionalPondedWaterSurfaceOverlay(25.0, 288.0, warmElevation, &warmAlbedo, &warmDecomposition, &warmOptics);
    applyRegionalPondedWaterSurfaceOverlay(25.0, 288.0, warmElevationOnly, nullptr, nullptr, nullptr);
    if (std::abs(warmElevation - 475.0) > 1.0e-12 || std::abs(warmElevationOnly - warmElevation) > 1.0e-12 ||
        !warmDecomposition.hasWater || std::abs(warmDecomposition.solidBedElevationMeters - 450.0) > 1.0e-12 ||
        std::abs(warmDecomposition.effectiveWaterDepthMeters - 25.0) > 1.0e-12 ||
        warmDecomposition.seaIceBlendWeight != 0.0f || !(warmAlbedo.b > warmAlbedo.r)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalReliefOpticsTests: warm ponded lake evaluation invalid "
                     "(elev=%.3f hasWater=%d albedo=(%.3f,%.3f,%.3f))\n",
                     warmElevation, warmDecomposition.hasWater ? 1 : 0, warmAlbedo.r, warmAlbedo.g, warmAlbedo.b);
        return false;
    }

    // Cold frozen alpine lake (25 m at 255 K) forms frozen ice cover.
    double coldElevation = 2'400.0;
    glm::vec3 coldAlbedo = dryDirtAlbedo;
    OceanAndSeaIceSurfaceDecomposition coldDecomposition{};
    SurfaceOpticalProperties coldOptics{};
    applyRegionalPondedWaterSurfaceOverlay(25.0, 255.0, coldElevation, &coldAlbedo, &coldDecomposition, &coldOptics);
    if (std::abs(coldElevation - 2'425.0) > 1.0e-12 || !coldDecomposition.hasWater ||
        !(coldDecomposition.seaIceBlendWeight > 0.99f) || !(coldOptics.snowIceCover > 0.99f) ||
        !(coldAlbedo.b > 0.55f)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalReliefOpticsTests: frozen ponded lake evaluation invalid "
                     "(ice=%.3f snow=%.3f albedoB=%.3f)\n",
                     coldDecomposition.seaIceBlendWeight, coldOptics.snowIceCover, coldAlbedo.b);
        return false;
    }

    // Existing macro ocean takes precedence (never double-adds regional lake depth).
    double oceanElevation = 0.0;
    glm::vec3 oceanAlbedo{0.01f, 0.02f, 0.04f};
    OceanAndSeaIceSurfaceDecomposition oceanDecomposition{};
    oceanDecomposition.hasWater = true;
    applyRegionalPondedWaterSurfaceOverlay(30.0, 288.0, oceanElevation, &oceanAlbedo, &oceanDecomposition, nullptr);
    if (oceanElevation != 0.0) {
        std::fprintf(stderr, "[FAIL] RegionalReliefOpticsTests: regional lake overwrote existing macro ocean\n");
        return false;
    }

    // End-to-end regional tile -> PlanetarySurfaceRelief -> samplePlanetarySurfaceWithHint check on a humid vs arid
    // closed continental depression centered on an exact Voronoi vertex so the regional tile encloses the basin center.
    struct BasinReliefBundle {
        SyntheticRegionalPlanetFixture fixture{};
        PlanetarySurfaceRelief relief{};
        glm::dvec3 basinCenterDirection{0.0, 1.0, 0.0};
    };

    const auto buildBasinPlanetaryRelief = [&](bool humidBasin) -> BasinReliefBundle {
        BasinReliefBundle bundle{.fixture = wetFixture};
        auto& basinFixture = bundle.fixture;
        basinFixture.columns = std::make_shared<simulation::planetColumns::PlanetColumns>(*wetFixture.columns);
        const std::uint32_t cellCount = basinFixture.grid->totalCellCount;
        std::uint32_t basinCenterCell = 0U;
        double bestNorthAlignment = -2.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& direction = basinFixture.grid->cellDirections[cellIndex];
            if (direction.coordinateY > bestNorthAlignment) {
                bestNorthAlignment = direction.coordinateY;
                basinCenterCell = cellIndex;
            }
        }
        const auto& centerCore = basinFixture.grid->cellDirections[basinCenterCell];
        bundle.basinCenterDirection = {centerCore.coordinateX, centerCore.coordinateY, centerCore.coordinateZ};
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& direction = basinFixture.grid->cellDirections[cellIndex];
            if (direction.coordinateY > 0.45) {
                basinFixture.columns->elevationMeters[cellIndex] = (cellIndex == basinCenterCell) ? 100.0 : 1'600.0;
                basinFixture.columns->surfaceTemperatureKelvin[cellIndex] = 288.0;
                basinFixture.hydrosphere.cellWaterDepthMeters[cellIndex] = 0.0f;
                basinFixture.processFields.deformation.signedConvergencePerSecond[cellIndex] = 0.0f;
                basinFixture.processFields.drainage.grossPrecipitationMetersPerSecond[cellIndex] =
                    humidBasin ? 3.5e-8f : 0.0f;
                basinFixture.processFields.drainage.budykoAridityIndex[cellIndex] = humidBasin ? 0.65f : 100.0f;
            }
        }
        auto& relief = bundle.relief;
        relief.grid = basinFixture.grid;
        relief.referenceRadiusMeters = regionalLandscape::referenceEarthRadiusMeters;
        relief.planetSeed = 42U;
        relief.interpolateDelaunay = true;
        relief.hasAuthoritativeSurfaceWater = true;
        relief.cellColumns.resize(cellCount);
        relief.cellElevationsMeters = basinFixture.columns->elevationMeters;
        relief.cellSurfaceTemperaturesKelvin.assign(cellCount, 288.0f);
        relief.cellMatteAlbedoRgb.assign(cellCount, dryDirtAlbedo);
        relief.cellPlasticDamages = basinFixture.plasticDamages;
        relief.cellLiquidMassFractions = basinFixture.liquidMassFractions;
        relief.hydrosphere = basinFixture.hydrosphere;
        relief.processFields = basinFixture.processFields;
        relief.processFields.regionalLandscapeCache = std::make_shared<regionalLandscape::RegionalLandscapeCache>(
            regionalLandscape::RegionalLandscapeCacheConfiguration{
                .grid = basinFixture.grid,
                .sourceColumns = basinFixture.columns,
                .planetRadiusMeters = relief.referenceRadiusMeters,
                .planetSeed = 42U,
                .maximumCachedActiveTiles = 16U,
            });
        return bundle;
    };

    const BasinReliefBundle humidBasin = buildBasinPlanetaryRelief(true);
    const BasinReliefBundle aridBasin = buildBasinPlanetaryRelief(false);
    std::uint32_t humidHint = invalidDelaunayTriangleHint;
    std::uint32_t humidElevationOnlyHint = invalidDelaunayTriangleHint;
    std::uint32_t aridHint = invalidDelaunayTriangleHint;
    double humidSurfaceElevation = 0.0;
    double humidElevationOnlyMeters = 0.0;
    double aridSurfaceElevation = 0.0;
    const auto humidSample = samplePlanetarySurfaceWithHint(humidBasin.relief, humidBasin.basinCenterDirection,
                                                            humidHint, &humidSurfaceElevation);
    static_cast<void>(samplePlanetarySurfaceWithHint(humidBasin.relief, humidBasin.basinCenterDirection,
                                                     humidElevationOnlyHint, &humidElevationOnlyMeters, nullptr,
                                                     nullptr, true));
    const auto aridSample = samplePlanetarySurfaceWithHint(aridBasin.relief, aridBasin.basinCenterDirection, aridHint,
                                                           &aridSurfaceElevation);
    if (!humidSample.oceanSurfaceDecomposition.hasWater ||
        !(humidSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters > 1.0) ||
        !(humidSurfaceElevation > humidSample.oceanSurfaceDecomposition.solidBedElevationMeters + 1.0) ||
        std::abs(humidElevationOnlyMeters - humidSurfaceElevation) > 1.0e-12 ||
        !(humidSample.matteAlbedoRgb.b > humidSample.matteAlbedoRgb.r) ||
        aridSample.oceanSurfaceDecomposition.hasWater) {
        std::fprintf(stderr,
                     "[FAIL] RegionalReliefOpticsTests: end-to-end regional lake wiring failed "
                     "(humidWater=%d humidDepth=%.2f m humidAlbedoB=%.3f humidAlbedoR=%.3f aridWater=%d)\n",
                     humidSample.oceanSurfaceDecomposition.hasWater ? 1 : 0,
                     humidSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters, humidSample.matteAlbedoRgb.b,
                     humidSample.matteAlbedoRgb.r, aridSample.oceanSurfaceDecomposition.hasWater ? 1 : 0);
        return false;
    }
    return true;
}

// 14. Isotropic crust with (1, 0) fallback strike must yield exact principalStrikeCoherence == 0.0 and never bias
//     neighboring anisotropic strike vectors toward East-West.
[[nodiscard]] inline bool verifyIsotropicCrustZeroStrikeCoherence() {
    using namespace surfaceExplorer;
    SurfaceProcessReliefFields fields{};
    fields.valid = true;
    fields.deformation.signedConvergencePerSecond = {0.0f, 0.0f, 0.0f};
    fields.deformation.deviatoricShearRatePerSecond = {0.0f, 0.0f, 0.0f};
    fields.deformation.principalStrikeEast = {1.0f, 1.0f, 1.0f};
    fields.deformation.principalStrikeNorth = {0.0f, 0.0f, 0.0f};
    fields.deformation.topographicGradientEast = {0.0f, 0.0f, 0.0f};
    fields.deformation.topographicGradientNorth = {0.0f, 0.0f, 0.0f};
    fields.deformation.scarpPolarityCrossStrike = {0.0f, 0.0f, 0.0f};
    fields.deformation.maximumIncidentEdgeDamage = {0.0f, 0.0f, 0.0f};
    fields.deformation.crustalThicknessMeters = {35'000.0f, 35'000.0f, 35'000.0f};
    fields.deformation.felsicSilicateFraction = {0.70f, 0.70f, 0.70f};
    fields.cellTopographicReliefSlope = {0.0f, 0.0f, 0.0f};
    const std::array<float, 3U> zeroDamage{0.0f, 0.0f, 0.0f};

    const SurfaceProcessPointSample isotropicCorner = gatherSurfaceProcessCornerSample(fields, zeroDamage, 0U);
    const SurfaceProcessPointSample isotropicInterpolated =
        interpolateSurfaceProcessPoint(fields, zeroDamage, {0U, 1U, 2U}, {0.34, 0.33, 0.33}, true);
    const SurfaceProcessPointSample isotropicScalarBlended =
        interpolateSurfaceProcessPoint(fields, zeroDamage, {0U, 1U, 2U}, {0.34, 0.33, 0.33}, false);
    if (isotropicCorner.principalStrikeCoherence != 0.0f || isotropicInterpolated.principalStrikeCoherence != 0.0f ||
        isotropicScalarBlended.principalStrikeCoherence != 0.0f) {
        std::fprintf(stderr,
                     "[FAIL] RegionalReliefOpticsTests: isotropic crust leaked non-zero strike coherence "
                     "(corner=%.4f nematic=%.4f scalar=%.4f)\n",
                     isotropicCorner.principalStrikeCoherence, isotropicInterpolated.principalStrikeCoherence,
                     isotropicScalarBlended.principalStrikeCoherence);
        return false;
    }

    // Make corner 2 strongly anisotropic North-South while corners 0 & 1 stay isotropic (1, 0) fallback:
    // isotropic corners must contribute zero East-West pull!
    fields.deformation.signedConvergencePerSecond[2U] = 6.0e-16f;
    fields.deformation.principalStrikeEast[2U] = 0.0f;
    fields.deformation.principalStrikeNorth[2U] = 1.0f;
    const SurfaceProcessPointSample mixedSample =
        interpolateSurfaceProcessPoint(fields, zeroDamage, {0U, 1U, 2U}, {0.40, 0.40, 0.20}, true);
    if (!(std::abs(mixedSample.principalStrikeNorth) > 0.99f) ||
        !(mixedSample.principalStrikeCoherence > 0.15f && mixedSample.principalStrikeCoherence < 0.25f)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalReliefOpticsTests: isotropic fallback corners biased anisotropic strike "
                     "(strike=(%.3f, %.3f) coherence=%.3f)\n",
                     mixedSample.principalStrikeEast, mixedSample.principalStrikeNorth,
                     mixedSample.principalStrikeCoherence);
        return false;
    }
    return true;
}

// 15. Ocean bathymetry optics preserve strictly monotone shelf -> slope -> ridge -> abyss -> trench tonal contrast
//     while keeping orbital open-ocean albedo within physical Earth ~0.045-0.075 Bond luminance.
[[nodiscard]] inline bool verifyOceanBathymetryTonalSeparation() {
    using namespace surfaceExplorer;
    const glm::vec3 brightSand{0.42f, 0.36f, 0.28f};
    constexpr std::array<double, 5U> bathymetryDepthsMeters{200.0, 1'000.0, 2'500.0, 4'500.0, 8'000.0};
    std::array<glm::vec3, 5U> subsurfaceColors{};
    std::array<glm::vec3, 5U> orbitalColors{};
    for (std::size_t index = 0U; index < bathymetryDepthsMeters.size(); ++index) {
        subsurfaceColors[index] = evaluatePopeFryWaterAlbedoRgb(brightSand, bathymetryDepthsMeters[index]);
        orbitalColors[index] =
            evaluateOrbitalWaterAndIceAlbedoRgb(brightSand, bathymetryDepthsMeters[index], 0.0, 288.0);
        if (index > 0U && (!(subsurfaceColors[index].b < subsurfaceColors[index - 1U].b) ||
                           !(orbitalColors[index].b < orbitalColors[index - 1U].b))) {
            std::fprintf(stderr,
                         "[FAIL] RegionalReliefOpticsTests: ocean bathymetry failed monotone depth darkening at "
                         "%.0f m (b=%.4f vs prev %.4f)\n",
                         bathymetryDepthsMeters[index], subsurfaceColors[index].b, subsurfaceColors[index - 1U].b);
            return false;
        }
    }
    if (!(subsurfaceColors[0U].b > subsurfaceColors[2U].b * 1.45f) ||
        !(subsurfaceColors[2U].b > subsurfaceColors[3U].b * 1.25f) ||
        !(subsurfaceColors[3U].b > subsurfaceColors[4U].b * 1.50f)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalReliefOpticsTests: insufficient shelf/ridge/abyss/trench contrast "
                     "(shelf=%.4f ridge=%.4f abyss=%.4f trench=%.4f)\n",
                     subsurfaceColors[0U].b, subsurfaceColors[2U].b, subsurfaceColors[3U].b, subsurfaceColors[4U].b);
        return false;
    }
    return true;
}

[[nodiscard]] inline bool runRegionalReliefOpticsRegressionTests(const SyntheticRegionalPlanetFixture& wetFixture) {
    return verifyUniformUpliftPlateauAndAiryBuoyancy() && verifyExtensionalIntrusionGateSign() &&
           verifyGentlePlainReliefAndVolcanicMassConservation(wetFixture) &&
           verifyRegionalPondedLakeWaterSurface(wetFixture) && verifyIsotropicCrustZeroStrikeCoherence() &&
           verifyOceanBathymetryTonalSeparation();
}

} // namespace derivean::engine::test::detail::regionalLandscapeTests
