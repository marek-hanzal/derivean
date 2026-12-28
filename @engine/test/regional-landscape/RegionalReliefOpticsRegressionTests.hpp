// Cohesive focused regression tests for Airy buoyancy uplift, Braun & Willett (2013) uniform-uplift plateau stability
// and two-tile sloping plateau seam/incision symmetry, extensional intrusion rift gating, en-echelon fold anti-barcode
// coverage (#583), gentle continental plain relief, and Watts (2001) flexural-moat volcanic mass conservation with zero
// phantom tectonic attribution (695 lines).
#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "regional-landscape/RegionalLakeAndOpticsRegressionTests.hpp"
#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/RegionalCubeProjection.hpp"
#include "regional-landscape/fn/RegionalFastScapeStep.hpp"
#include "regional-landscape/fn/RegionalPriorityFlood.hpp"
#include "regional-landscape/fn/RegionalTileCoarseSampling.hpp"
#include "regional-landscape/fn/RegionalTileForcingHelpers.hpp"
#include "regional-landscape/fn/SolveRegionalLandscapeTile.hpp"
#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "surface-relief/fn/EvaluateGlacialAndVolcanicRelief.hpp"
#include "surface-relief/fn/EvaluateMultiscaleLandformRelief.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <memory>
#include <numbers>
#include <span>
#include <vector>

namespace derivean::engine::test::detail::regionalLandscapeTests {

// 10. Uniform-uplift gentle plateau must NOT carve phantom 45-degree canyons or periodic tile-perimeter horst scarps
//     in RegionalFastScapeStep or across adjacent production tiles, and Airy buoyancy factor
//     b_Airy = (rho_mantle - rho_crust) / rho_mantle must scale crustal-thickening surface uplift.
[[nodiscard]] inline bool verifyUniformUpliftPlateauAndAiryBuoyancy(const SyntheticRegionalPlanetFixture& wetFixture) {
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
                     "(felsic=%.6e expected=%.6e basalt=%.6e expected=%.6e)\n",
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
                static_cast<float>(1'000.0 + plateauSlope * nodeSpacingMeters * static_cast<double>(columnIndex) +
                                   0.0002 * nodeSpacingMeters * static_cast<double>(rowIndex));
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
                .hasSubmergedOceanBaseLevel = 0U,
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

    // Part A: 6 full production steps of uniform plateau uplift (U = 1 mm/yr) vs zero uplift control (U = 0) without
    // any test-side perimeter lift workaround. Subaerial tile perimeters advance natively with local uplift, so uniform
    // uplift must satisfy exact Galilean frame invariance z(U) == z(0) + 6 * U * dt across all 16,384 nodes (zero
    // lagged-receiver phantom slope and zero perimeter horst cliff), while natural 0.002-slope fluvial grading stays
    // gentle (< 5 deg slope, < 52 m incision under planar Freeman MFD rather than > 400 m 45-degree phantom canyons).
    RegionalSolverWorkspace zeroUpliftWorkspace = workspace;
    for (std::uint32_t nodeIndex = 0U; nodeIndex < plateauNodeCount; ++nodeIndex) {
        zeroUpliftWorkspace.physicalInputs[nodeIndex].tectonicUpliftRateMetersPerYear = 0.0f;
    }
    double stepZeroMaximumFrameErrorMeters = 0.0;
    for (std::uint32_t stepIndex = 0U; stepIndex < landscapeEvolutionStepCount; ++stepIndex) {
        computePriorityFloodRouting(plateauGridSide, workspace);
        executeRegionalFastScapeEvolutionStep(plateauGridSide, nodeSpacingMeters, evolutionStepDurationYears, 42U,
                                              workspace);
        computePriorityFloodRouting(plateauGridSide, zeroUpliftWorkspace);
        executeRegionalFastScapeEvolutionStep(plateauGridSide, nodeSpacingMeters, evolutionStepDurationYears, 42U,
                                              zeroUpliftWorkspace);
        if (stepIndex == 0U) {
            const double singleStepUpliftMeters = uniformUpliftMetersPerYear * evolutionStepDurationYears;
            for (std::uint32_t nodeIndex = 0U; nodeIndex < plateauNodeCount; ++nodeIndex) {
                const double frameError =
                    std::abs((static_cast<double>(workspace.elevationMeters[nodeIndex]) -
                              static_cast<double>(zeroUpliftWorkspace.elevationMeters[nodeIndex])) -
                             singleStepUpliftMeters);
                stepZeroMaximumFrameErrorMeters = std::max(stepZeroMaximumFrameErrorMeters, frameError);
            }
        }
    }

    const double totalUpliftMeters =
        uniformUpliftMetersPerYear * evolutionStepDurationYears * static_cast<double>(landscapeEvolutionStepCount);
    double sixStepMeanFrameShiftSum = 0.0;
    for (std::uint32_t nodeIndex = 0U; nodeIndex < plateauNodeCount; ++nodeIndex) {
        sixStepMeanFrameShiftSum += static_cast<double>(workspace.elevationMeters[nodeIndex]) -
                                    static_cast<double>(zeroUpliftWorkspace.elevationMeters[nodeIndex]);
    }
    const double sixStepMeanFrameErrorMeters =
        std::abs((sixStepMeanFrameShiftSum / static_cast<double>(plateauNodeCount)) - totalUpliftMeters);

    double maximumInteriorSlope = 0.0;
    double maximumInteriorIncisionMeters = 0.0;
    for (std::uint32_t rowIndex = 16U; rowIndex + 16U < plateauGridSide; ++rowIndex) {
        for (std::uint32_t columnIndex = 16U; columnIndex + 16U < plateauGridSide; ++columnIndex) {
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
    if (!(stepZeroMaximumFrameErrorMeters < 0.01) || !(sixStepMeanFrameErrorMeters < 0.5) ||
        !(maximumInteriorSlope < 0.08) || !(maximumInteriorIncisionMeters < 52.0)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalReliefOpticsTests: native 6-step uniform-uplift plateau failed Galilean "
                     "invariance or carved phantom cliffs (step0FrameError=%.4f m sixStepMeanError=%.4f m "
                     "maximumInteriorSlope=%.4f maximumInteriorIncision=%.1f m)\n",
                     stepZeroMaximumFrameErrorMeters, sixStepMeanFrameErrorMeters, maximumInteriorSlope,
                     maximumInteriorIncisionMeters);
        return false;
    }

    // Part B: production two-tile sloping uplifting plateau seam + column 32 vs column 192 incision-symmetry check.
    constexpr double earthRadiusMeters = referenceEarthRadiusMeters;
    SyntheticRegionalPlanetFixture plateauFixture = wetFixture;
    plateauFixture.columns = std::make_shared<simulation::planetColumns::PlanetColumns>(*wetFixture.columns);
    const std::uint32_t cellCount = plateauFixture.grid->totalCellCount;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cellDirection = plateauFixture.grid->cellDirections[cellIndex];
        if (cellDirection.coordinateX > 0.25) {
            plateauFixture.columns->elevationMeters[cellIndex] =
                1'400.0 + 0.002 * earthRadiusMeters * cellDirection.coordinateZ;
            plateauFixture.columns->brittleDamage[cellIndex] = 0.0;
            plateauFixture.plasticDamages[cellIndex] = 0.0f;
            plateauFixture.hydrosphere.cellWaterDepthMeters[cellIndex] = 0.0f;
            plateauFixture.processFields.deformation.signedConvergencePerSecond[cellIndex] = 2.0e-15f;
            plateauFixture.processFields.deformation.deviatoricShearRatePerSecond[cellIndex] = 0.0f;
            plateauFixture.processFields.deformation.crustalThicknessMeters[cellIndex] = 40'000.0f;
            plateauFixture.processFields.deformation.felsicSilicateFraction[cellIndex] = 0.70f;
            plateauFixture.processFields.deformation.maximumIncidentEdgeDamage[cellIndex] = 0.0f;
            plateauFixture.processFields.deformation.topographicGradientEast[cellIndex] = -0.002f;
            plateauFixture.processFields.deformation.topographicGradientNorth[cellIndex] = 0.0f;
            plateauFixture.processFields.cellTopographicReliefSlope[cellIndex] = 0.002f;
            plateauFixture.processFields.drainage.grossPrecipitationMetersPerSecond[cellIndex] = 2.8e-8f;
            plateauFixture.processFields.drainage.budykoAridityIndex[cellIndex] = 0.75f;
            plateauFixture.processFields.cellMaficVolcanicEdificeThicknessMeters[cellIndex] = 0.0f;
            plateauFixture.processFields.cellFelsicVolcanicEdificeThicknessMeters[cellIndex] = 0.0f;
            plateauFixture.processFields.cellGlacialErosionDepthMeters[cellIndex] = 0.0f;
            plateauFixture.processFields.drainage.equilibriumGlacierFraction[cellIndex] = 0.0f;
        }
    }
    const std::uint32_t tilesPerFace = computeRegionalTilesPerCubeFace(earthRadiusMeters);
    const auto plateauContext = plateauFixture.makeQueryContext(0.0);
    const RegionalLandscapeTileKey leftTileKey =
        evaluateRegionalTileBlendSet(glm::dvec3{1.0, 0.0, 0.0}, earthRadiusMeters, tilesPerFace).entries[0U].tileKey;
    const RegionalLandscapeTileKey rightTileKey{
        leftTileKey.cubeFaceIndex,
        leftTileKey.tileColumn + 1U < tilesPerFace ? (leftTileKey.tileColumn + 1U) : (leftTileKey.tileColumn - 1U),
        leftTileKey.tileRow,
    };
    const RegionalTileSolveInputs plateauSolveInputs{
        .grid = plateauFixture.grid.get(),
        .sourceColumns = plateauFixture.columns.get(),
        .queryContext = &plateauContext,
        .planetRadiusMeters = earthRadiusMeters,
        .planetSeed = 42U,
        .tilesPerCubeFace = tilesPerFace,
    };
    const RegionalLandscapeTileData leftPlateauTile = solveRegionalLandscapeTile(leftTileKey, plateauSolveInputs);
    const RegionalLandscapeTileData rightPlateauTile = solveRegionalLandscapeTile(rightTileKey, plateauSolveInputs);
    if (leftPlateauTile.uniformZero || rightPlateauTile.uniformZero) {
        std::fprintf(stderr, "[FAIL] RegionalReliefOpticsTests: sloping uplifting plateau tile unexpectedly empty\n");
        return false;
    }

    const bool rightIsHigherColumn = rightTileKey.tileColumn > leftTileKey.tileColumn;
    const std::uint32_t leftSeamColumn =
        rightIsHigherColumn ? (regionalTileApronCells + regionalTileCoreCells) : regionalTileApronCells;
    const std::uint32_t rightSeamColumn =
        rightIsHigherColumn ? regionalTileApronCells : (regionalTileApronCells + regionalTileCoreCells);
    double seamDifferenceSumMeters = 0.0;
    double maximumSeamDifferenceMeters = 0.0;
    double columnThirtyTwoDeltaSum = 0.0;
    double columnOneNinetyTwoDeltaSum = 0.0;
    double columnThirtyTwoIncisionSum = 0.0;
    double columnOneNinetyTwoIncisionSum = 0.0;
    std::uint32_t sampleRowCount = 0U;
    for (std::uint32_t rowIndex = regionalTileApronCells; rowIndex < regionalTileApronCells + regionalTileCoreCells;
         ++rowIndex) {
        const float leftDelta =
            leftPlateauTile.nodes[rowIndex * regionalTileGridSide + leftSeamColumn].elevationDeltaMeters;
        const float rightDelta =
            rightPlateauTile.nodes[rowIndex * regionalTileGridSide + rightSeamColumn].elevationDeltaMeters;
        const double seamDifference = std::abs(static_cast<double>(leftDelta - rightDelta));
        seamDifferenceSumMeters += seamDifference;
        maximumSeamDifferenceMeters = std::max(maximumSeamDifferenceMeters, seamDifference);

        const RegionalLandscapeNode& leftCoreEdgeNode =
            leftPlateauTile.nodes[rowIndex * regionalTileGridSide + regionalTileApronCells];
        const RegionalLandscapeNode& rightCoreEdgeNode =
            leftPlateauTile.nodes[rowIndex * regionalTileGridSide + (regionalTileApronCells + regionalTileCoreCells)];
        columnThirtyTwoDeltaSum += static_cast<double>(leftCoreEdgeNode.elevationDeltaMeters);
        columnOneNinetyTwoDeltaSum += static_cast<double>(rightCoreEdgeNode.elevationDeltaMeters);
        columnThirtyTwoIncisionSum += static_cast<double>(leftCoreEdgeNode.fluvialIncisionDeltaMeters);
        columnOneNinetyTwoIncisionSum += static_cast<double>(rightCoreEdgeNode.fluvialIncisionDeltaMeters);
        ++sampleRowCount;
    }
    const double meanSeamDifferenceMeters = seamDifferenceSumMeters / static_cast<double>(sampleRowCount);
    const double edgeDeltaAsymmetryMeters =
        std::abs(columnThirtyTwoDeltaSum - columnOneNinetyTwoDeltaSum) / static_cast<double>(sampleRowCount);
    const double edgeIncisionAsymmetryMeters =
        std::abs(columnThirtyTwoIncisionSum - columnOneNinetyTwoIncisionSum) / static_cast<double>(sampleRowCount);
    if (!(meanSeamDifferenceMeters < 10.0) || !(maximumSeamDifferenceMeters < 35.0) ||
        !(edgeDeltaAsymmetryMeters < 10.0) || !(edgeIncisionAsymmetryMeters < 15.0)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalReliefOpticsTests: two-tile uplifting plateau perimeter cliff regression "
                     "(meanSeam=%.2f m maximumSeam=%.2f m edgeDeltaAsymmetry=%.2f m edgeIncisionAsymmetry=%.2f m)\n",
                     meanSeamDifferenceMeters, maximumSeamDifferenceMeters, edgeDeltaAsymmetryMeters,
                     edgeIncisionAsymmetryMeters);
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
                     "(rift=%.3f moderate=%.3f craton=%.3f orogen=%.3f edifice=%.3f)\n",
                     riftGate, moderateRiftGate, cratonGate, orogenGate, activeEdificeGate);
        return false;
    }

    // Direct 180-degree nematic strike-flip invariance of evaluateRegionalStructuralFields (including
    // foldAnticlineCosine, stratigraphicTiltOffsetMeters, faultFractureWeight, and igneousDikeMultiplier).
    constexpr double earthRadiusMeters = regionalLandscape::referenceEarthRadiusMeters;
    const glm::dvec3 probeOrigin = glm::normalize(glm::dvec3{0.62, 0.51, 0.59});
    const glm::dvec3 probeWorldOrigin = probeOrigin * earthRadiusMeters;
    const glm::dvec3 boxExtent{45'000.0, 45'000.0, 45'000.0};
    regionalLandscape::RegionalTileShellSiteCache faultCache{};
    regionalLandscape::RegionalTileShellSiteCache foldCache{};
    regionalLandscape::RegionalTileShellSiteCache dikeCache{};
    faultCache.build(probeWorldOrigin - boxExtent, probeWorldOrigin + boxExtent,
                     regionalLandscape::faultLatticeSpacingMeters, earthRadiusMeters,
                     42U ^ regionalLandscape::faultLatticeSeedSalt);
    foldCache.build(probeWorldOrigin - boxExtent, probeWorldOrigin + boxExtent,
                    regionalLandscape::foldHingeLatticeSpacingMeters, earthRadiusMeters,
                    42U ^ regionalLandscape::foldLatticeSeedSalt);
    dikeCache.build(probeWorldOrigin - boxExtent, probeWorldOrigin + boxExtent,
                    regionalLandscape::igneousDikeLatticeSpacingMeters, earthRadiusMeters,
                    42U ^ regionalLandscape::dikeLatticeSeedSalt);
    glm::dvec3 eastUnit{1.0, 0.0, 0.0};
    glm::dvec3 northUnit{0.0, 1.0, 0.0};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(probeOrigin, eastUnit, northUnit);
    double maximumAbsoluteFoldCosine = 0.0;
    for (int stepIndex = -4; stepIndex <= 4; ++stepIndex) {
        const glm::dvec3 shiftedDirection =
            offsetDirectionEastNorth(probeOrigin, earthRadiusMeters, static_cast<double>(stepIndex) * 2'100.0,
                                     static_cast<double>(stepIndex) * 1'300.0);
        const glm::dvec3 worldPoint = shiftedDirection * earthRadiusMeters;
        const auto forward = regionalLandscape::evaluateRegionalStructuralFields(
            worldPoint, northUnit, eastUnit, faultCache, foldCache, dikeCache, 0.75, 0.90, 0.40, 0.80);
        const auto reversed = regionalLandscape::evaluateRegionalStructuralFields(
            worldPoint, -northUnit, -eastUnit, faultCache, foldCache, dikeCache, 0.75, 0.90, 0.40, 0.80);
        maximumAbsoluteFoldCosine = std::max(maximumAbsoluteFoldCosine, std::abs(forward.foldAnticlineCosine));
        if (std::abs(forward.foldAnticlineCosine - reversed.foldAnticlineCosine) > 1.0e-15 ||
            std::abs(forward.stratigraphicTiltOffsetMeters - reversed.stratigraphicTiltOffsetMeters) > 1.0e-15 ||
            std::abs(forward.faultFractureWeight - reversed.faultFractureWeight) > 1.0e-15 ||
            std::abs(forward.faultErodibilityMultiplier - reversed.faultErodibilityMultiplier) > 1.0e-15 ||
            std::abs(forward.igneousDikeMultiplier - reversed.igneousDikeMultiplier) > 1.0e-15) {
            std::fprintf(stderr,
                         "[FAIL] RegionalReliefOpticsTests: 180-degree nematic strike-flip drift "
                         "(foldDiff=%.3e tiltDiff=%.3e faultDiff=%.3e)\n",
                         std::abs(forward.foldAnticlineCosine - reversed.foldAnticlineCosine),
                         std::abs(forward.stratigraphicTiltOffsetMeters - reversed.stratigraphicTiltOffsetMeters),
                         std::abs(forward.faultFractureWeight - reversed.faultFractureWeight));
            return false;
        }
    }
    if (!(maximumAbsoluteFoldCosine > 0.05)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalReliefOpticsTests: foldAnticlineCosine unexpectedly degenerate (max=%.4f)\n",
                     maximumAbsoluteFoldCosine);
        return false;
    }

    // Issue #583 anti-barcode & anti-bald-hole invariant: across a 144x144 km multi-cell fold patch, every 36x36 km
    // sub-tile must remain populated (no bald circular inter-disk gaps) and no single 1D cross-strike harmonic may
    // dominate the spatial power spectrum like corrugated sheet metal.
    const glm::dvec3 wideExtent{105'000.0, 105'000.0, 105'000.0};
    regionalLandscape::RegionalTileShellSiteCache wideFoldCache{};
    wideFoldCache.build(probeWorldOrigin - wideExtent, probeWorldOrigin + wideExtent,
                        regionalLandscape::foldHingeLatticeSpacingMeters, earthRadiusMeters,
                        42U ^ regionalLandscape::foldLatticeSeedSalt);
    constexpr std::uint32_t foldGridSide = 48U;
    constexpr double foldSampleSpacingMeters = 3'000.0;
    std::vector<double> foldFieldValues(foldGridSide * foldGridSide, 0.0);
    std::uint32_t nearZeroCellCount = 0U;
    for (std::uint32_t alongIndex = 0U; alongIndex < foldGridSide; ++alongIndex) {
        const double alongOffsetMeters =
            (static_cast<double>(alongIndex) - 0.5 * static_cast<double>(foldGridSide - 1U)) * foldSampleSpacingMeters;
        for (std::uint32_t crossIndex = 0U; crossIndex < foldGridSide; ++crossIndex) {
            const double crossOffsetMeters =
                (static_cast<double>(crossIndex) - 0.5 * static_cast<double>(foldGridSide - 1U)) *
                foldSampleSpacingMeters;
            const glm::dvec3 sampleDirection =
                offsetDirectionEastNorth(probeOrigin, earthRadiusMeters, crossOffsetMeters, alongOffsetMeters);
            const auto structural = regionalLandscape::evaluateRegionalStructuralFields(
                sampleDirection * earthRadiusMeters, northUnit, eastUnit, faultCache, wideFoldCache, dikeCache, 0.75,
                0.90, 0.40, 0.0);
            const double foldValue = structural.foldAnticlineCosine;
            foldFieldValues[alongIndex * foldGridSide + crossIndex] = foldValue;
            if (std::abs(foldValue) < 0.01) {
                ++nearZeroCellCount;
            }
        }
    }
    double minimumSubtileStandardDeviation = std::numeric_limits<double>::infinity();
    for (std::uint32_t tileRow = 0U; tileRow < 4U; ++tileRow) {
        for (std::uint32_t tileColumn = 0U; tileColumn < 4U; ++tileColumn) {
            double sum = 0.0;
            double squaredSum = 0.0;
            constexpr std::uint32_t subtileSide = foldGridSide / 4U;
            for (std::uint32_t rowOffset = 0U; rowOffset < subtileSide; ++rowOffset) {
                for (std::uint32_t columnOffset = 0U; columnOffset < subtileSide; ++columnOffset) {
                    const double value = foldFieldValues[(tileRow * subtileSide + rowOffset) * foldGridSide +
                                                         (tileColumn * subtileSide + columnOffset)];
                    sum += value;
                    squaredSum += value * value;
                }
            }
            const double sampleCount = static_cast<double>(subtileSide * subtileSide);
            const double mean = sum / sampleCount;
            const double standardDeviation = std::sqrt(std::max(0.0, squaredSum / sampleCount - mean * mean));
            minimumSubtileStandardDeviation = std::min(minimumSubtileStandardDeviation, standardDeviation);
        }
    }
    std::vector<double> meanCrossStrikePower(foldGridSide / 2U, 0.0);
    for (std::uint32_t alongIndex = 0U; alongIndex < foldGridSide; ++alongIndex) {
        double rowMean = 0.0;
        for (std::uint32_t crossIndex = 0U; crossIndex < foldGridSide; ++crossIndex) {
            rowMean += foldFieldValues[alongIndex * foldGridSide + crossIndex];
        }
        rowMean /= static_cast<double>(foldGridSide);
        for (std::uint32_t harmonicIndex = 1U; harmonicIndex < foldGridSide / 2U; ++harmonicIndex) {
            double realSum = 0.0;
            double imaginarySum = 0.0;
            const double baseAngle =
                (2.0 * std::numbers::pi * static_cast<double>(harmonicIndex)) / static_cast<double>(foldGridSide);
            for (std::uint32_t crossIndex = 0U; crossIndex < foldGridSide; ++crossIndex) {
                const double centered = foldFieldValues[alongIndex * foldGridSide + crossIndex] - rowMean;
                const double angle = baseAngle * static_cast<double>(crossIndex);
                realSum += centered * std::cos(angle);
                imaginarySum -= centered * std::sin(angle);
            }
            meanCrossStrikePower[harmonicIndex] += realSum * realSum + imaginarySum * imaginarySum;
        }
    }
    double totalSpectralPower = 0.0;
    double maximumHarmonicPower = 0.0;
    for (std::uint32_t harmonicIndex = 1U; harmonicIndex < foldGridSide / 2U; ++harmonicIndex) {
        totalSpectralPower += meanCrossStrikePower[harmonicIndex];
        maximumHarmonicPower = std::max(maximumHarmonicPower, meanCrossStrikePower[harmonicIndex]);
    }
    const double dominantHarmonicFraction =
        totalSpectralPower > 1.0e-12 ? (maximumHarmonicPower / totalSpectralPower) : 1.0;
    const double nearZeroFraction =
        static_cast<double>(nearZeroCellCount) / static_cast<double>(foldGridSide * foldGridSide);
    if (!(minimumSubtileStandardDeviation > 0.08) || !(nearZeroFraction < 0.15) || !(dominantHarmonicFraction < 0.35)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalReliefOpticsTests: foldAnticlineCosine #583 anti-barcode/anti-hole check failed "
                     "(minSubtileStdDev=%.3f nearZeroFrac=%.3f dominantHarmonicFrac=%.3f)\n",
                     minimumSubtileStandardDeviation, nearZeroFraction, dominantHarmonicFraction);
        return false;
    }
    return true;
}

// 12. Gentle subaerial continental plains (slope=0.002, U=0, runoff>0, altitude>95 m) produce subtle nonzero rolling
//     relief instead of a 0.000 m billiard table, while a centered mafic shield edifice retains full prominence with
//     flexural-moat mass balance and exact 0.0 m phantom tectonic attribution on an undeformed plain.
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
    gentlePlainFixture.columns = std::make_shared<simulation::planetColumns::PlanetColumns>(*wetFixture.columns);
    const std::uint32_t cellCount = gentlePlainFixture.grid->totalCellCount;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cellDirection = gentlePlainFixture.grid->cellDirections[cellIndex];
        if (cellDirection.coordinateX < -0.35) {
            gentlePlainFixture.columns->elevationMeters[cellIndex] =
                240.0 + 0.002 * earthRadiusMeters * cellDirection.coordinateY;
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
                     "(uniformZero=%d span=%.2f m maximumBedrock=%.3f)\n",
                     plainTile.uniformZero ? 1 : 0, plainReliefSpanMeters, static_cast<double>(maximumBedrockExposure));
        return false;
    }

    // Centered mafic shield vent on an undeformed flat airless plain: verifies Watts (2001) flexural-moat mass balance,
    // retained shield prominence (NOT erased by the 10.3 km erosional box filter), and exact zero phantom tectonic
    // attribution when evaluated through the full regional landform relief pipeline.
    SyntheticRegionalPlanetFixture shieldFixture = buildSyntheticRegionalPlanetFixture(true);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        shieldFixture.columns->elevationMeters[cellIndex] = 1'000.0;
        shieldFixture.columns->surfaceTemperatureKelvin[cellIndex] = 288.0;
        shieldFixture.columns->brittleDamage[cellIndex] = 0.0;
        shieldFixture.plasticDamages[cellIndex] = 0.0f;
        shieldFixture.processFields.deformation.signedConvergencePerSecond[cellIndex] = 0.0f;
        shieldFixture.processFields.deformation.deviatoricShearRatePerSecond[cellIndex] = 0.0f;
        shieldFixture.processFields.deformation.maximumIncidentEdgeDamage[cellIndex] = 0.0f;
        shieldFixture.processFields.deformation.topographicGradientEast[cellIndex] = 0.0f;
        shieldFixture.processFields.deformation.topographicGradientNorth[cellIndex] = 0.0f;
        shieldFixture.processFields.cellTopographicReliefSlope[cellIndex] = 0.0f;
        shieldFixture.processFields.cellMaficVolcanicEdificeThicknessMeters[cellIndex] = 2'500.0f;
        shieldFixture.processFields.cellFelsicVolcanicEdificeThicknessMeters[cellIndex] = 0.0f;
        shieldFixture.processFields.cellGlacialErosionDepthMeters[cellIndex] = 0.0f;
        shieldFixture.processFields.drainage.equilibriumGlacierFraction[cellIndex] = 0.0f;
    }

    surfaceExplorer::GlacialAndVolcanicReliefQuery ventProbe{};
    ventProbe.planetRadiusMeters = earthRadiusMeters;
    ventProbe.planetSeed = 42U;
    ventProbe.preElevationMeters = 1'000.0;
    ventProbe.macroBaseElevationMeters = 1'000.0;
    ventProbe.surfaceTemperatureKelvin = 288.0;
    ventProbe.processSample.maficVolcanicEdificeThicknessMeters = 2'500.0f;
    ventProbe.processSample.felsicSilicateFraction = 0.15f;
    ventProbe.processSample.crustalThicknessMeters = 25'000.0f;

    const glm::dvec3 searchOrigin = glm::normalize(glm::dvec3{1.0, 0.25, 0.10});
    glm::dvec3 centeredShieldDirection = searchOrigin;
    double bestShieldHeightMeters = -1.0e9;
    for (int northIndex = -18; northIndex <= 18; ++northIndex) {
        for (int eastIndex = -18; eastIndex <= 18; ++eastIndex) {
            ventProbe.unitDirection =
                offsetDirectionEastNorth(searchOrigin, earthRadiusMeters, static_cast<double>(eastIndex) * 9'000.0,
                                         static_cast<double>(northIndex) * 9'000.0);
            const auto candidate = surfaceExplorer::evaluateConstructiveVolcanicRelief(ventProbe);
            if (candidate.volcanicConeWeight > 0.35f && candidate.elevationDeltaMeters > bestShieldHeightMeters) {
                bestShieldHeightMeters = candidate.elevationDeltaMeters;
                centeredShieldDirection = ventProbe.unitDirection;
            }
        }
    }
    const glm::dvec3 coarseShieldDirection = centeredShieldDirection;
    for (int northIndex = -10; northIndex <= 10; ++northIndex) {
        for (int eastIndex = -10; eastIndex <= 10; ++eastIndex) {
            ventProbe.unitDirection = offsetDirectionEastNorth(coarseShieldDirection, earthRadiusMeters,
                                                               static_cast<double>(eastIndex) * 1'200.0,
                                                               static_cast<double>(northIndex) * 1'200.0);
            const auto candidate = surfaceExplorer::evaluateConstructiveVolcanicRelief(ventProbe);
            if (candidate.volcanicConeWeight > 0.50f && candidate.elevationDeltaMeters > bestShieldHeightMeters) {
                bestShieldHeightMeters = candidate.elevationDeltaMeters;
                centeredShieldDirection = ventProbe.unitDirection;
            }
        }
    }
    if (!(bestShieldHeightMeters > 400.0)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalReliefOpticsTests: failed to locate centered mafic shield vent (best=%.1f m)\n",
                     bestShieldHeightMeters);
        return false;
    }

    // Integrate exact analytical shield + flexural moat volume over the 3x3 vent footprint (~120 km radius).
    double ventFootprintSumMeters = 0.0;
    double ventFootprintMinimumMeters = 1.0e9;
    double ventFootprintMaximumMeters = -1.0e9;
    std::uint32_t ventFootprintSamples = 0U;
    for (int northIndex = -24; northIndex <= 24; ++northIndex) {
        for (int eastIndex = -24; eastIndex <= 24; ++eastIndex) {
            ventProbe.unitDirection = offsetDirectionEastNorth(centeredShieldDirection, earthRadiusMeters,
                                                               static_cast<double>(eastIndex) * 4'000.0,
                                                               static_cast<double>(northIndex) * 4'000.0);
            const double delta = surfaceExplorer::evaluateConstructiveVolcanicRelief(ventProbe).elevationDeltaMeters;
            ventFootprintSumMeters += delta;
            ventFootprintMinimumMeters = std::min(ventFootprintMinimumMeters, delta);
            ventFootprintMaximumMeters = std::max(ventFootprintMaximumMeters, delta);
            ++ventFootprintSamples;
        }
    }
    const double ventFootprintMeanMeters = ventFootprintSumMeters / static_cast<double>(ventFootprintSamples);

    const auto shieldContext = shieldFixture.makeQueryContext(0.0);
    const RegionalLandscapeTileKey volcanicTileKey =
        evaluateRegionalTileBlendSet(centeredShieldDirection, earthRadiusMeters, tilesPerFace).entries[0U].tileKey;
    const RegionalLandscapeTileData volcanicTile =
        solveRegionalLandscapeTile(volcanicTileKey, RegionalTileSolveInputs{
                                                        .grid = shieldFixture.grid.get(),
                                                        .sourceColumns = shieldFixture.columns.get(),
                                                        .queryContext = &shieldContext,
                                                        .planetRadiusMeters = earthRadiusMeters,
                                                        .planetSeed = 42U,
                                                        .tilesPerCubeFace = tilesPerFace,
                                                    });
    double volcanicMaximumDelta = -1.0e9;
    double volcanicMinimumDelta = 1.0e9;
    for (std::uint32_t rowIndex = regionalTileApronCells; rowIndex < regionalTileApronCells + regionalTileCoreCells;
         ++rowIndex) {
        for (std::uint32_t columnIndex = regionalTileApronCells;
             columnIndex < regionalTileApronCells + regionalTileCoreCells; ++columnIndex) {
            const double delta = static_cast<double>(
                volcanicTile.nodes[rowIndex * regionalTileGridSide + columnIndex].elevationDeltaMeters);
            volcanicMaximumDelta = std::max(volcanicMaximumDelta, delta);
            volcanicMinimumDelta = std::min(volcanicMinimumDelta, delta);
        }
    }

    shieldFixture.processFields.regionalLandscapeCache =
        std::make_shared<RegionalLandscapeCache>(RegionalLandscapeCacheConfiguration{
            .grid = shieldFixture.grid,
            .sourceColumns = shieldFixture.columns,
            .planetRadiusMeters = earthRadiusMeters,
            .planetSeed = 42U,
            .maximumCachedActiveTiles = 16U,
        });
    std::uint32_t locationHint = std::numeric_limits<std::uint32_t>::max();
    const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(
        *shieldFixture.grid,
        core::Vector3Double{centeredShieldDirection.x, centeredShieldDirection.y, centeredShieldDirection.z},
        locationHint);
    double summitElevationMeters = 1'000.0;
    const auto summitEvaluation = surfaceExplorer::applyMultiscaleLandformRelief(
        surfaceExplorer::MultiscaleLandformReliefInputs{
            .processFields = &shieldFixture.processFields,
            .cellPlasticDamages = shieldFixture.plasticDamages,
            .cellLiquidMassFractions = shieldFixture.liquidMassFractions,
            .hydrosphere = nullptr,
            .hasAuthoritativeSurfaceWater = false,
            .vertexCellIndices = location.vertexCellIndices,
            .barycentricWeights = location.barycentricWeights,
            .surfaceDirectionUnit = centeredShieldDirection,
            .planetRadiusMeters = earthRadiusMeters,
            .planetSeed = 42U,
            .surfaceTemperatureKelvin = 288.0,
            .cellDirections = std::span<const core::Vector3Double>(shieldFixture.grid->cellDirections),
        },
        summitElevationMeters);
    if (!(volcanicMaximumDelta > 350.0 && volcanicMaximumDelta < 1'200.0) || !(volcanicMinimumDelta < -30.0) ||
        !(ventFootprintMinimumMeters < -30.0) || !(std::abs(ventFootprintMeanMeters) < 25.0) ||
        !(std::abs(summitEvaluation.tectonicElevationDeltaMeters) < 1.0) ||
        !(summitEvaluation.glacialVolcanicElevationDeltaMeters > 350.0)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalReliefOpticsTests: centered mafic shield prominence/conservation/attribution "
                     "failed (tileMax=%.1f m tileMin=%.1f m footprintMean=%.2f m footprintMin=%.1f m "
                     "summitTectonic=%.2f m summitVolcanic=%.1f m)\n",
                     volcanicMaximumDelta, volcanicMinimumDelta, ventFootprintMeanMeters, ventFootprintMinimumMeters,
                     summitEvaluation.tectonicElevationDeltaMeters,
                     summitEvaluation.glacialVolcanicElevationDeltaMeters);
        return false;
    }
    return true;
}

[[nodiscard]] inline bool runRegionalReliefOpticsRegressionTests(const SyntheticRegionalPlanetFixture& wetFixture) {
    return verifyUniformUpliftPlateauAndAiryBuoyancy(wetFixture) && verifyExtensionalIntrusionGateSign() &&
           verifyGentlePlainReliefAndVolcanicMassConservation(wetFixture) &&
           runRegionalLakeAndOpticsRegressionTests(wetFixture);
}

} // namespace derivean::engine::test::detail::regionalLandscapeTests
