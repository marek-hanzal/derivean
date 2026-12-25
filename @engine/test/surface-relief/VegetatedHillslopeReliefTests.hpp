// Cohesive Milestone 5 Slice B2 vegetated rolling-hillslope relief smoothing, arid cliff preservation, and analytical
// gradient parity test suite (348 lines).
#pragma once

#include "surface-relief/fn/EvaluateFluvialCanyonAndTalusRelief.hpp"
#include "surface-relief/fn/EvaluateMultiscaleLandformRelief.hpp"
#include "surface-relief/fn/EvaluateTectonicMountainRelief.hpp"
#include "surface-relief/fn/EvaluateVegetatedHillslopeRelief.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::test::detail::realEarth {

// Controlled A/B verification of Milestone 5 Slice B2 vegetated rolling-hillslope relief smoothing:
// 1. Exact bitwise zero-change invariance when B == 0 or soil == 0.
// 2. Measurably lower high-frequency slope roughness on soil-mantled vegetated hills vs identical bare arid hills
//    while preserving macro mean elevation.
// 3. Steep bedrock cliff / Grand Canyon preservation when canyonWallExposure or macro slope is high.
// 4. Exact analytical-vs-finite-difference gradient parity (< 0.01%) across vegetated tectonic and fluvial hillslopes.
[[nodiscard]] inline bool checkVegetatedRollingHillslopeReliefSmoothing() {
    constexpr double earthRadiusMeters = 6'371'000.0;
    const glm::dvec3 hillCenter = glm::normalize(glm::dvec3{0.56, 0.49, 0.67});

    // 1. Direct weight bounds & cliff/glacier suppression checks.
    const double bareWeight = surfaceExplorer::evaluateVegetatedHillslopeSmoothingWeight(0.0, 0.0, 0.01, 0.0, 0.0);
    const double thinSoilWeight = surfaceExplorer::evaluateVegetatedHillslopeSmoothingWeight(0.05, 8.0, 0.01, 0.0, 0.0);
    const double fullHillWeight =
        surfaceExplorer::evaluateVegetatedHillslopeSmoothingWeight(0.85, 8.0, 0.015, 0.0, 0.0);
    const double steepMacroCliffWeight =
        surfaceExplorer::evaluateVegetatedHillslopeSmoothingWeight(0.85, 8.0, 0.30, 0.0, 0.0);
    const double canyonWallWeight =
        surfaceExplorer::evaluateVegetatedHillslopeSmoothingWeight(0.85, 8.0, 0.015, 0.0, 0.85);
    const double glaciatedPeakWeight =
        surfaceExplorer::evaluateVegetatedHillslopeSmoothingWeight(0.85, 8.0, 0.015, 0.85, 0.0);
    if (bareWeight != 0.0 || thinSoilWeight != 0.0 || std::abs(fullHillWeight - 1.0) > 1.0e-12 ||
        steepMacroCliffWeight != 0.0 || canyonWallWeight != 0.0 || glaciatedPeakWeight != 0.0) {
        std::fprintf(stderr,
                     "[FAIL] VegetatedHillslopeReliefTests: weight bounds/suppression failed "
                     "(bare=%.3f thin=%.3f full=%.3f cliff=%.3f canyon=%.3f glacier=%.3f)\n",
                     bareWeight, thinSoilWeight, fullHillWeight, steepMacroCliffWeight, canyonWallWeight,
                     glaciatedPeakWeight);
        return false;
    }

    // 2. Controlled A/B tectonic foothills: identical bare arid badland vs soil-mantled vegetated rolling hillslope.
    surfaceExplorer::TectonicLandformQuery bareHillsQuery{};
    bareHillsQuery.unitDirection = hillCenter;
    bareHillsQuery.planetRadiusMeters = earthRadiusMeters;
    bareHillsQuery.planetSeed = 42'2026ULL;
    bareHillsQuery.macroElevationMeters = 1'650.0;
    bareHillsQuery.elevationAboveWaterMeters = 1'650.0;
    bareHillsQuery.surfaceTemperatureKelvin = 289.0;
    bareHillsQuery.crustalThicknessMeters = 36'000.0;
    bareHillsQuery.deviatoricShearRatePerSecond = 2.0e-16;
    bareHillsQuery.principalStrikeEast = 0.80;
    bareHillsQuery.principalStrikeNorth = 0.60;
    bareHillsQuery.principalStrikeCoherence = 0.85;
    bareHillsQuery.scarpPolarityCrossStrike = 0.55;
    bareHillsQuery.topographicGradientEast = 0.012;
    bareHillsQuery.topographicGradientNorth = -0.008;
    bareHillsQuery.processSample.felsicSilicateFraction = 0.80f;
    bareHillsQuery.processSample.brittleDamage = 0.42f;
    bareHillsQuery.processSample.maximumIncidentEdgeDamage = 0.45f;
    bareHillsQuery.processSample.signedConvergencePerSecond = 5.0e-16f;
    bareHillsQuery.processSample.macroSlopeMagnitude = 0.015f;
    bareHillsQuery.processSample.topographicReliefSlope = 0.015f;

    auto bareWithSoilOnlyQuery = bareHillsQuery;
    bareWithSoilOnlyQuery.processSample.soilThicknessMeters = 0.85f;
    bareWithSoilOnlyQuery.processSample.vegetationBiomassKilogramsPerSquareMeter = 0.0f;

    auto vegetatedHillsQuery = bareHillsQuery;
    vegetatedHillsQuery.processSample.soilThicknessMeters = 0.85f;
    vegetatedHillsQuery.processSample.vegetationBiomassKilogramsPerSquareMeter = 8.0f;

    const auto bareCenter = surfaceExplorer::evaluateTectonicMountainRelief(bareHillsQuery);
    const auto bareSoilOnlyCenter = surfaceExplorer::evaluateTectonicMountainRelief(bareWithSoilOnlyQuery);
    if (bareCenter.elevationDeltaMeters != bareSoilOnlyCenter.elevationDeltaMeters ||
        bareCenter.analyticalGradientEastNorth != bareSoilOnlyCenter.analyticalGradientEastNorth) {
        std::fprintf(stderr, "[FAIL] VegetatedHillslopeReliefTests: B == 0 did not stay exact bitwise unchanged\n");
        return false;
    }

    // Standalone TectonicLandformQuery setting only topographicGradientEast/North triggers steep cliff suppression.
    auto standaloneGradientBareCliff = bareHillsQuery;
    standaloneGradientBareCliff.processSample.macroSlopeMagnitude = 0.0f;
    standaloneGradientBareCliff.processSample.topographicReliefSlope = 0.0f;
    standaloneGradientBareCliff.topographicGradientEast = 0.30;
    standaloneGradientBareCliff.topographicGradientNorth = 0.0;
    auto standaloneGradientVegetatedCliff = standaloneGradientBareCliff;
    standaloneGradientVegetatedCliff.processSample.soilThicknessMeters = 0.85f;
    standaloneGradientVegetatedCliff.processSample.vegetationBiomassKilogramsPerSquareMeter = 8.0f;
    const auto standaloneBareSample = surfaceExplorer::evaluateTectonicMountainRelief(standaloneGradientBareCliff);
    const auto standaloneVegetatedSample =
        surfaceExplorer::evaluateTectonicMountainRelief(standaloneGradientVegetatedCliff);
    if (standaloneBareSample.elevationDeltaMeters != standaloneVegetatedSample.elevationDeltaMeters ||
        standaloneBareSample.analyticalGradientEastNorth != standaloneVegetatedSample.analyticalGradientEastNorth) {
        std::fprintf(
            stderr,
            "[FAIL] VegetatedHillslopeReliefTests: standalone topographicGradient steep cliff failed suppression\n");
        return false;
    }

    // Sample a 25x25 patch (spacing = 120 m) measuring high-frequency slope roughness (RMS gradient + discrete
    // Laplacian) and a 17x17 wider patch (spacing = 4,000 m) verifying macro mean elevation preservation.
    double bareGradientSquaredSum = 0.0;
    double vegetatedGradientSquaredSum = 0.0;
    double bareMaximumSlope = 0.0;
    double vegetatedMaximumSlope = 0.0;
    constexpr int fineSide = 25;
    constexpr double fineSpacingMeters = 120.0;
    std::array<double, fineSide * fineSide> bareFineHeights{};
    std::array<double, fineSide * fineSide> vegetatedFineHeights{};
    surfaceExplorer::TectonicLandformQuery gradientProbe = vegetatedHillsQuery;
    double bestProbeSlope = -1.0;

    for (int row = 0; row < fineSide; ++row) {
        for (int column = 0; column < fineSide; ++column) {
            const double eastMeters = (static_cast<double>(column) - 12.0) * fineSpacingMeters;
            const double northMeters = (static_cast<double>(row) - 12.0) * fineSpacingMeters;
            const glm::dvec3 direction =
                offsetDirectionOnSphere(hillCenter, earthRadiusMeters, eastMeters, northMeters);
            auto bareProbe = bareHillsQuery;
            bareProbe.unitDirection = direction;
            auto vegetatedProbe = vegetatedHillsQuery;
            vegetatedProbe.unitDirection = direction;
            const auto bareSample = surfaceExplorer::evaluateTectonicMountainRelief(bareProbe);
            const auto vegetatedSample = surfaceExplorer::evaluateTectonicMountainRelief(vegetatedProbe);
            bareFineHeights[static_cast<std::size_t>(row * fineSide + column)] = bareSample.elevationDeltaMeters;
            vegetatedFineHeights[static_cast<std::size_t>(row * fineSide + column)] =
                vegetatedSample.elevationDeltaMeters;
            const double bareSlope = glm::length(bareSample.analyticalGradientEastNorth);
            const double vegetatedSlope = glm::length(vegetatedSample.analyticalGradientEastNorth);
            bareGradientSquaredSum += bareSlope * bareSlope;
            vegetatedGradientSquaredSum += vegetatedSlope * vegetatedSlope;
            bareMaximumSlope = std::max(bareMaximumSlope, bareSlope);
            vegetatedMaximumSlope = std::max(vegetatedMaximumSlope, vegetatedSlope);
            if (vegetatedSlope > bestProbeSlope) {
                bestProbeSlope = vegetatedSlope;
                gradientProbe = vegetatedProbe;
            }
        }
    }
    const double bareRootMeanSquareSlope = std::sqrt(bareGradientSquaredSum / static_cast<double>(fineSide * fineSide));
    const double vegetatedRootMeanSquareSlope =
        std::sqrt(vegetatedGradientSquaredSum / static_cast<double>(fineSide * fineSide));

    double bareCurvatureSquaredSum = 0.0;
    double vegetatedCurvatureSquaredSum = 0.0;
    int interiorCount = 0;
    for (int row = 1; row + 1 < fineSide; ++row) {
        for (int column = 1; column + 1 < fineSide; ++column) {
            const auto at = [](const std::array<double, fineSide * fineSide>& gridValues, int rowIndex,
                               int columnIndex) noexcept {
                return gridValues[static_cast<std::size_t>(rowIndex * fineSide + columnIndex)];
            };
            const double bareLaplacian = (at(bareFineHeights, row, column - 1) + at(bareFineHeights, row, column + 1) +
                                          at(bareFineHeights, row - 1, column) + at(bareFineHeights, row + 1, column) -
                                          4.0 * at(bareFineHeights, row, column)) /
                                         (fineSpacingMeters * fineSpacingMeters);
            const double vegetatedLaplacian =
                (at(vegetatedFineHeights, row, column - 1) + at(vegetatedFineHeights, row, column + 1) +
                 at(vegetatedFineHeights, row - 1, column) + at(vegetatedFineHeights, row + 1, column) -
                 4.0 * at(vegetatedFineHeights, row, column)) /
                (fineSpacingMeters * fineSpacingMeters);
            bareCurvatureSquaredSum += bareLaplacian * bareLaplacian;
            vegetatedCurvatureSquaredSum += vegetatedLaplacian * vegetatedLaplacian;
            ++interiorCount;
        }
    }
    const double bareRootMeanSquareCurvature = std::sqrt(bareCurvatureSquaredSum / static_cast<double>(interiorCount));
    const double vegetatedRootMeanSquareCurvature =
        std::sqrt(vegetatedCurvatureSquaredSum / static_cast<double>(interiorCount));

    // Wide macro mean check over 17x17 points (64 km x 64 km).
    double bareMacroMean = 0.0;
    double vegetatedMacroMean = 0.0;
    constexpr int macroSide = 17;
    for (int row = 0; row < macroSide; ++row) {
        for (int column = 0; column < macroSide; ++column) {
            const glm::dvec3 direction =
                offsetDirectionOnSphere(hillCenter, earthRadiusMeters, (static_cast<double>(column) - 8.0) * 4'000.0,
                                        (static_cast<double>(row) - 8.0) * 4'000.0);
            auto bareProbe = bareHillsQuery;
            bareProbe.unitDirection = direction;
            auto vegetatedProbe = vegetatedHillsQuery;
            vegetatedProbe.unitDirection = direction;
            bareMacroMean += surfaceExplorer::evaluateTectonicMountainRelief(bareProbe).elevationDeltaMeters;
            vegetatedMacroMean += surfaceExplorer::evaluateTectonicMountainRelief(vegetatedProbe).elevationDeltaMeters;
        }
    }
    bareMacroMean /= static_cast<double>(macroSide * macroSide);
    vegetatedMacroMean /= static_cast<double>(macroSide * macroSide);

    // 3. Analytical vs finite-difference gradient parity (< 0.01% = 1e-4) on vegetated tectonic hillslope.
    const auto tectonicProbeSample = surfaceExplorer::evaluateTectonicMountainRelief(gradientProbe);
    if (!checkAnalyticalGradientStrictParity(
            "vegetated-tectonic-hillslope", gradientProbe.unitDirection, earthRadiusMeters,
            tectonicProbeSample.analyticalGradientEastNorth,
            [&](double eastMeters, double northMeters) {
                auto shifted = gradientProbe;
                shifted.unitDirection =
                    offsetDirectionOnSphere(gradientProbe.unitDirection, earthRadiusMeters, eastMeters, northMeters);
                return surfaceExplorer::evaluateTectonicMountainRelief(shifted).elevationDeltaMeters;
            },
            1.0e-4)) {
        return false;
    }

    // 4. Vegetated fluvial valley/hillslope A/B badland-gully smoothing + exact analytical gradient parity.
    surfaceExplorer::FluvialCanyonQuery bareFluvialQuery{};
    bareFluvialQuery.unitDirection = hillCenter;
    bareFluvialQuery.planetRadiusMeters = earthRadiusMeters;
    bareFluvialQuery.planetSeed = 77'2026ULL;
    bareFluvialQuery.preFluvialElevationMeters = 900.0;
    bareFluvialQuery.waterSurfaceElevationMeters = 0.0;
    bareFluvialQuery.hasNearbyWaterBaseLevel = true;
    bareFluvialQuery.preFluvialGradientEastNorth = glm::dvec2{0.012, -0.005};
    bareFluvialQuery.downhillFlowEastNorth = glm::dvec2{0.92, -0.39};
    bareFluvialQuery.surfaceTemperatureKelvin = 290.0;
    bareFluvialQuery.hasSurfaceHydrosphere = true;
    bareFluvialQuery.processSample.macroSlopeMagnitude = 0.012f;
    bareFluvialQuery.processSample.budykoAridityIndex = 0.75f;
    bareFluvialQuery.processSample.runoffDischargeCubicMetersPerSecond = 320.0f;
    bareFluvialQuery.processSample.grossPrecipitationMetersPerSecond = 4.0e-8f;
    bareFluvialQuery.processSample.felsicSilicateFraction = 0.78f;
    bareFluvialQuery.processSample.brittleDamage = 0.25f;

    auto vegetatedFluvialQuery = bareFluvialQuery;
    vegetatedFluvialQuery.processSample.soilThicknessMeters = 0.85f;
    vegetatedFluvialQuery.processSample.vegetationBiomassKilogramsPerSquareMeter = 8.0f;

    surfaceExplorer::FluvialCanyonQuery bestFluvialProbe = vegetatedFluvialQuery;
    double bestFluvialSlope = -1.0;
    double bareFluvialGradientSquaredSum = 0.0;
    double vegetatedFluvialGradientSquaredSum = 0.0;
    constexpr int fluvialSide = 17;
    for (int row = 0; row < fluvialSide; ++row) {
        for (int column = 0; column < fluvialSide; ++column) {
            const double eastMeters = (static_cast<double>(column) - 8.0) * 180.0;
            const double northMeters = (static_cast<double>(row) - 8.0) * 180.0;
            const glm::dvec3 direction =
                offsetDirectionOnSphere(hillCenter, earthRadiusMeters, eastMeters, northMeters);
            auto bareProbe = bareFluvialQuery;
            bareProbe.unitDirection = direction;
            auto vegetatedProbe = vegetatedFluvialQuery;
            vegetatedProbe.unitDirection = direction;
            const auto bareSample = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(bareProbe);
            const auto vegetatedSample = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(vegetatedProbe);
            const double bareSlope = glm::length(bareSample.analyticalGradientEastNorth);
            const double vegetatedSlope = glm::length(vegetatedSample.analyticalGradientEastNorth);
            bareFluvialGradientSquaredSum += bareSlope * bareSlope;
            vegetatedFluvialGradientSquaredSum += vegetatedSlope * vegetatedSlope;
            if (vegetatedSlope > bestFluvialSlope) {
                bestFluvialSlope = vegetatedSlope;
                bestFluvialProbe = vegetatedProbe;
            }
        }
    }
    const double bareFluvialRootMeanSquareSlope =
        std::sqrt(bareFluvialGradientSquaredSum / static_cast<double>(fluvialSide * fluvialSide));
    const double vegetatedFluvialRootMeanSquareSlope =
        std::sqrt(vegetatedFluvialGradientSquaredSum / static_cast<double>(fluvialSide * fluvialSide));
    const auto fluvialProbeSample = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(bestFluvialProbe);
    if (!checkAnalyticalGradientStrictParity(
            "vegetated-fluvial-hillslope", bestFluvialProbe.unitDirection, earthRadiusMeters,
            fluvialProbeSample.analyticalGradientEastNorth,
            [&](double eastMeters, double northMeters) {
                auto shifted = bestFluvialProbe;
                shifted.unitDirection =
                    offsetDirectionOnSphere(bestFluvialProbe.unitDirection, earthRadiusMeters, eastMeters, northMeters);
                shifted.preFluvialElevationMeters = bestFluvialProbe.preFluvialElevationMeters +
                                                    eastMeters * bestFluvialProbe.preFluvialGradientEastNorth.x +
                                                    northMeters * bestFluvialProbe.preFluvialGradientEastNorth.y;
                return surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(shifted).elevationDeltaMeters;
            },
            1.0e-4)) {
        return false;
    }

    // 5. Steep arid Grand Canyon bedrock walls stay razor-sharp even if surrounding plateau cells carry soil/flora.
    surfaceExplorer::FluvialCanyonQuery bareCanyonQuery = bareFluvialQuery;
    bareCanyonQuery.preFluvialElevationMeters = 1'200.0;
    bareCanyonQuery.processSample.budykoAridityIndex = 3.8f;
    bareCanyonQuery.processSample.coarseSiliciclasticThicknessMeters = 450.0f;
    bareCanyonQuery.processSample.sedimentLithificationFraction = 0.90f;
    auto rimForestCanyonQuery = bareCanyonQuery;
    rimForestCanyonQuery.processSample.soilThicknessMeters = 0.85f;
    rimForestCanyonQuery.processSample.vegetationBiomassKilogramsPerSquareMeter = 8.0f;
    double bareCanyonMaximumWallSlope = 0.0;
    double rimForestCanyonMaximumWallSlope = 0.0;
    for (int row = -6; row <= 6; ++row) {
        for (int column = -6; column <= 6; ++column) {
            const glm::dvec3 direction = offsetDirectionOnSphere(
                hillCenter, earthRadiusMeters, static_cast<double>(column) * 220.0, static_cast<double>(row) * 220.0);
            auto bareProbe = bareCanyonQuery;
            bareProbe.unitDirection = direction;
            auto rimProbe = rimForestCanyonQuery;
            rimProbe.unitDirection = direction;
            const auto bareSample = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(bareProbe);
            const auto rimSample = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(rimProbe);
            bareCanyonMaximumWallSlope =
                std::max(bareCanyonMaximumWallSlope,
                         glm::length(bareProbe.preFluvialGradientEastNorth + bareSample.analyticalGradientEastNorth));
            rimForestCanyonMaximumWallSlope =
                std::max(rimForestCanyonMaximumWallSlope,
                         glm::length(rimProbe.preFluvialGradientEastNorth + rimSample.analyticalGradientEastNorth));
        }
    }

    std::printf("[vegetated-hillslope-b2] tectonic rootMeanSquareSlope=%.4f->%.4f (-%.1f%%) maxSlope=%.3f->%.3f "
                "rootMeanSquareCurvature=%.2e->%.2e (-%.1f%%) macroMean=%.1f->%.1f m | fluvial "
                "rootMeanSquareSlope=%.4f->%.4f | aridCanyonWallSlope=%.3f->%.3f\n",
                bareRootMeanSquareSlope, vegetatedRootMeanSquareSlope,
                (1.0 - vegetatedRootMeanSquareSlope / std::max(bareRootMeanSquareSlope, 1.0e-9)) * 100.0,
                bareMaximumSlope, vegetatedMaximumSlope, bareRootMeanSquareCurvature, vegetatedRootMeanSquareCurvature,
                (1.0 - vegetatedRootMeanSquareCurvature / std::max(bareRootMeanSquareCurvature, 1.0e-12)) * 100.0,
                bareMacroMean, vegetatedMacroMean, bareFluvialRootMeanSquareSlope, vegetatedFluvialRootMeanSquareSlope,
                bareCanyonMaximumWallSlope, rimForestCanyonMaximumWallSlope);

    if (!(vegetatedRootMeanSquareSlope < 0.65 * bareRootMeanSquareSlope) ||
        !(vegetatedRootMeanSquareCurvature < 0.45 * bareRootMeanSquareCurvature) ||
        !(std::abs(vegetatedMacroMean - bareMacroMean) < 40.0) ||
        !(vegetatedFluvialRootMeanSquareSlope < bareFluvialRootMeanSquareSlope) ||
        !(bareCanyonMaximumWallSlope > 0.50) ||
        !(rimForestCanyonMaximumWallSlope > 0.90 * bareCanyonMaximumWallSlope)) {
        std::fprintf(stderr,
                     "[FAIL] VegetatedHillslopeReliefTests: hillslope smoothing A/B targets failed "
                     "(tectonicSlope=%.4f/%.4f curvature=%.2e/%.2e meanShift=%.1f m fluvialSlope=%.4f/%.4f "
                     "canyonWall=%.3f/%.3f)\n",
                     vegetatedRootMeanSquareSlope, bareRootMeanSquareSlope, vegetatedRootMeanSquareCurvature,
                     bareRootMeanSquareCurvature, vegetatedMacroMean - bareMacroMean,
                     vegetatedFluvialRootMeanSquareSlope, bareFluvialRootMeanSquareSlope,
                     rimForestCanyonMaximumWallSlope, bareCanyonMaximumWallSlope);
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail::realEarth
