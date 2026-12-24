#pragma once

#include "surface-relief/fn/EvaluateTectonicMountainRelief.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "vector/fn/SphericalGeometry.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
#include <utility>

namespace derivean::engine::test {

[[nodiscard]] constexpr bool isTectonicTestSanitizerBuild() noexcept {
#if defined(__has_feature)
#if __has_feature(address_sanitizer) || __has_feature(thread_sanitizer) || __has_feature(undefined_behavior_sanitizer)
    return true;
#else
    return false;
#endif
#elif defined(__SANITIZE_ADDRESS__) || defined(__SANITIZE_THREAD__)
    return true;
#else
    return false;
#endif
}

[[nodiscard]] inline bool verifyTectonicAnalyticalGradientParity(const char* label,
                                                                 const surfaceExplorer::TectonicLandformQuery& probe,
                                                                 double stepMeters = 0.05,
                                                                 double maximumAllowedRelativeError = 2.0e-4) {
    const auto centerSample = surfaceExplorer::evaluateTectonicMountainRelief(probe);
    core::Vector3Double eastCore{};
    core::Vector3Double northCore{};
    core::computeLocalEastNorthTangents(
        core::Vector3Double{probe.unitDirection.x, probe.unitDirection.y, probe.unitDirection.z}, eastCore, northCore);
    const glm::dvec3 probeEast{eastCore.coordinateX, eastCore.coordinateY, eastCore.coordinateZ};
    const glm::dvec3 probeNorth{northCore.coordinateX, northCore.coordinateY, northCore.coordinateZ};
    const double angularStep = stepMeters / probe.planetRadiusMeters;

    auto eastPlus = probe;
    auto eastMinus = probe;
    auto northPlus = probe;
    auto northMinus = probe;
    eastPlus.unitDirection = glm::normalize(probe.unitDirection + angularStep * probeEast);
    eastMinus.unitDirection = glm::normalize(probe.unitDirection - angularStep * probeEast);
    northPlus.unitDirection = glm::normalize(probe.unitDirection + angularStep * probeNorth);
    northMinus.unitDirection = glm::normalize(probe.unitDirection - angularStep * probeNorth);

    const glm::dvec2 centralDifferenceGradient{
        (surfaceExplorer::evaluateTectonicMountainRelief(eastPlus).elevationDeltaMeters -
         surfaceExplorer::evaluateTectonicMountainRelief(eastMinus).elevationDeltaMeters) /
            (2.0 * stepMeters),
        (surfaceExplorer::evaluateTectonicMountainRelief(northPlus).elevationDeltaMeters -
         surfaceExplorer::evaluateTectonicMountainRelief(northMinus).elevationDeltaMeters) /
            (2.0 * stepMeters),
    };
    const double denominator = std::max(glm::length(centralDifferenceGradient), 1.0e-3);
    const double relativeError =
        glm::length(centerSample.analyticalGradientEastNorth - centralDifferenceGradient) / denominator;
    if (!std::isfinite(relativeError) || !(relativeError < maximumAllowedRelativeError)) {
        std::fprintf(stderr,
                     "[FAIL] TectonicLandformTests: %s analytical vs finite-difference gradient error=%.5f "
                     "(analytical=(%.5f, %.5f) finite=(%.5f, %.5f))\n",
                     label, relativeError, centerSample.analyticalGradientEastNorth.x,
                     centerSample.analyticalGradientEastNorth.y, centralDifferenceGradient.x,
                     centralDifferenceGradient.y);
        return false;
    }
    return true;
}

[[nodiscard]] inline bool runTectonicLandformTests() {
    using surfaceExplorer::evaluateTectonicMountainRelief;
    using surfaceExplorer::interpolateNematicStrikeDirection;
    using surfaceExplorer::interpolateNematicStrikeWithCoherence;
    using surfaceExplorer::interpolateSignInvariantScarpPolarity;
    using surfaceExplorer::interpolateSurfaceProcessCornerSamples;
    using surfaceExplorer::interpolateSurfaceProcessPoint;
    using surfaceExplorer::SurfaceProcessPointSample;
    using surfaceExplorer::SurfaceProcessReliefFields;
    using surfaceExplorer::TectonicLandformQuery;
    using surfaceExplorer::TectonicLandformSample;

    constexpr double earthRadiusMeters = 6'371'000.0;
    constexpr std::uint64_t testSeed = 42'1337ULL;

    const auto makeDirection = [](double latitudeRadians, double longitudeRadians) noexcept -> glm::dvec3 {
        const double cosineLatitude = std::cos(latitudeRadians);
        return glm::normalize(glm::dvec3{cosineLatitude * std::cos(longitudeRadians), std::sin(latitudeRadians),
                                         cosineLatitude * std::sin(longitudeRadians)});
    };

    const auto makeAlpineOrogenQuery = [&]() noexcept -> TectonicLandformQuery {
        TectonicLandformQuery query{};
        query.unitDirection = makeDirection(0.48, 0.73);
        query.planetRadiusMeters = earthRadiusMeters;
        query.planetSeed = testSeed;
        query.macroElevationMeters = 3'157.0;
        query.elevationAboveWaterMeters = 3'157.0;
        query.surfaceTemperatureKelvin = 266.0;
        query.liquidMassFraction = 0.0;
        query.processSample.felsicSilicateFraction = 0.85f;
        query.processSample.brittleDamage = 0.45f;
        query.processSample.maximumIncidentEdgeDamage = 0.50f;
        query.processSample.signedConvergencePerSecond = 6.0e-16f;
        query.processSample.macroSlopeMagnitude = 0.025f;
        query.processSample.equilibriumGlacierFraction = 0.45f;
        query.crustalThicknessMeters = 40'000.0;
        query.deviatoricShearRatePerSecond = 3.0e-16;
        query.principalStrikeEast = 0.80;
        query.principalStrikeNorth = 0.60;
        query.scarpPolarityCrossStrike = 0.72;
        query.topographicGradientEast = -0.015;
        query.topographicGradientNorth = 0.020;
        return query;
    };

    const auto makeRiftQuery = [&]() noexcept -> TectonicLandformQuery {
        TectonicLandformQuery query{};
        query.unitDirection = makeDirection(-0.32, 1.42);
        query.planetRadiusMeters = earthRadiusMeters;
        query.planetSeed = testSeed;
        query.macroElevationMeters = 420.0;
        query.elevationAboveWaterMeters = 420.0;
        query.surfaceTemperatureKelvin = 294.0;
        query.liquidMassFraction = 0.0;
        query.processSample.felsicSilicateFraction = 0.60f;
        query.processSample.brittleDamage = 0.68f;
        query.processSample.maximumIncidentEdgeDamage = 0.72f;
        query.processSample.signedConvergencePerSecond = -1.6e-15f;
        query.crustalThicknessMeters = 22'000.0;
        query.deviatoricShearRatePerSecond = 2.0e-16;
        query.principalStrikeEast = -0.45;
        query.principalStrikeNorth = 0.8930285549745876;
        query.scarpPolarityCrossStrike = -0.65;
        return query;
    };

    const auto makeFaultQuery = [&]() noexcept -> TectonicLandformQuery {
        TectonicLandformQuery query{};
        query.unitDirection = makeDirection(0.21, -0.84);
        query.planetRadiusMeters = earthRadiusMeters;
        query.planetSeed = testSeed;
        query.macroElevationMeters = 680.0;
        query.elevationAboveWaterMeters = 680.0;
        query.surfaceTemperatureKelvin = 290.0;
        query.liquidMassFraction = 0.0;
        query.processSample.felsicSilicateFraction = 0.70f;
        query.processSample.brittleDamage = 0.88f;
        query.processSample.maximumIncidentEdgeDamage = 0.92f;
        query.processSample.signedConvergencePerSecond = 0.0f;
        query.crustalThicknessMeters = 28'000.0;
        query.deviatoricShearRatePerSecond = 1.8e-15;
        query.principalStrikeEast = 0.92;
        query.principalStrikeNorth = -0.39191835884530846;
        query.scarpPolarityCrossStrike = 0.80;
        return query;
    };

    const auto makeShieldQuery = [&]() noexcept -> TectonicLandformQuery {
        TectonicLandformQuery query{};
        query.unitDirection = makeDirection(-0.55, -1.95);
        query.planetRadiusMeters = earthRadiusMeters;
        query.planetSeed = testSeed;
        query.macroElevationMeters = 280.0;
        query.elevationAboveWaterMeters = 280.0;
        query.surfaceTemperatureKelvin = 286.0;
        query.liquidMassFraction = 0.0;
        query.processSample.felsicSilicateFraction = 0.75f;
        query.crustalThicknessMeters = 32'000.0;
        return query;
    };

    // 1. Analytical vs central finite-difference gradient parity (< 3% error across mountain, rift, fault, and shield).
    const std::array<std::pair<const char*, TectonicLandformQuery>, 4U> gradientCases{{
        {"alpineOrogen", makeAlpineOrogenQuery()},
        {"extensionalRift", makeRiftQuery()},
        {"activeFaultScarp", makeFaultQuery()},
        {"continentalShield", makeShieldQuery()},
    }};
    for (const auto& [label, baseQuery] : gradientCases) {
        for (int sampleIndex = 0; sampleIndex < 16; ++sampleIndex) {
            TectonicLandformQuery probe = baseQuery;
            const double angle = 0.39269908169872414 * static_cast<double>(sampleIndex);
            core::Vector3Double eastCore{};
            core::Vector3Double northCore{};
            core::computeLocalEastNorthTangents(
                core::Vector3Double{probe.unitDirection.x, probe.unitDirection.y, probe.unitDirection.z}, eastCore,
                northCore);
            const glm::dvec3 eastAxis{eastCore.coordinateX, eastCore.coordinateY, eastCore.coordinateZ};
            const glm::dvec3 northAxis{northCore.coordinateX, northCore.coordinateY, northCore.coordinateZ};
            const double offsetMeters = 180.0 * static_cast<double>(sampleIndex + 1);
            probe.unitDirection = glm::normalize(probe.unitDirection + ((offsetMeters * std::cos(angle)) * eastAxis +
                                                                        (offsetMeters * std::sin(angle)) * northAxis) /
                                                                           probe.planetRadiusMeters);
            if (!verifyTectonicAnalyticalGradientParity(label, probe)) {
                return false;
            }
        }
    }

    // 2. Physical causality + zero-mean check across 1,024 samples on alpine, rift, fault, shield, quiet plateau,
    //    dry Martian rift basin, and waterless flat plain.
    struct PlateauStatistics {
        double meanElevationMeters = 0.0;
        double standardDeviationMeters = 0.0;
        double maximumSlopeDegrees = 0.0;
        float maximumBedrockBoost = 0.0f;
        float maximumTalusHint = 0.0f;
        float maximumBrecciaWeight = 0.0f;
        double crossStrikeRootMeanSquareGradient = 0.0;
        double alongStrikeRootMeanSquareGradient = 0.0;
    };

    const auto measurePlateau = [](const TectonicLandformQuery& baseQuery, double spacingMeters) noexcept {
        core::Vector3Double eastCore{};
        core::Vector3Double northCore{};
        core::computeLocalEastNorthTangents(
            core::Vector3Double{baseQuery.unitDirection.x, baseQuery.unitDirection.y, baseQuery.unitDirection.z},
            eastCore, northCore);
        const glm::dvec3 eastAxis{eastCore.coordinateX, eastCore.coordinateY, eastCore.coordinateZ};
        const glm::dvec3 northAxis{northCore.coordinateX, northCore.coordinateY, northCore.coordinateZ};
        const glm::dvec2 strikeUnit =
            glm::normalize(glm::dvec2{baseQuery.principalStrikeEast, baseQuery.principalStrikeNorth});
        const glm::dvec2 crossUnit{strikeUnit.y, -strikeUnit.x};

        constexpr int gridSide = 32;
        constexpr int totalSamples = gridSide * gridSide;
        double sumElevation = 0.0;
        double sumSquaredElevation = 0.0;
        double sumSquaredCross = 0.0;
        double sumSquaredAlong = 0.0;
        PlateauStatistics statistics{};
        for (int rowIndex = 0; rowIndex < gridSide; ++rowIndex) {
            for (int columnIndex = 0; columnIndex < gridSide; ++columnIndex) {
                TectonicLandformQuery query = baseQuery;
                const double eastOffset = (static_cast<double>(columnIndex) - 15.5) * spacingMeters;
                const double northOffset = (static_cast<double>(rowIndex) - 15.5) * spacingMeters;
                query.unitDirection =
                    glm::normalize(baseQuery.unitDirection +
                                   (eastOffset * eastAxis + northOffset * northAxis) / baseQuery.planetRadiusMeters);
                const TectonicLandformSample evaluated = evaluateTectonicMountainRelief(query);
                sumElevation += evaluated.elevationDeltaMeters;
                sumSquaredElevation += evaluated.elevationDeltaMeters * evaluated.elevationDeltaMeters;
                const double slopeDegrees =
                    std::atan(glm::length(evaluated.analyticalGradientEastNorth)) * (180.0 / std::numbers::pi);
                statistics.maximumSlopeDegrees = std::max(statistics.maximumSlopeDegrees, slopeDegrees);
                statistics.maximumBedrockBoost =
                    std::max(statistics.maximumBedrockBoost, evaluated.exposedBedrockBoost);
                statistics.maximumTalusHint = std::max(statistics.maximumTalusHint, evaluated.talusScreeHint);
                statistics.maximumBrecciaWeight =
                    std::max(statistics.maximumBrecciaWeight, evaluated.fractureBrecciaWeight);
                const double crossGradient = glm::dot(evaluated.analyticalGradientEastNorth, crossUnit);
                const double alongGradient = glm::dot(evaluated.analyticalGradientEastNorth, strikeUnit);
                sumSquaredCross += crossGradient * crossGradient;
                sumSquaredAlong += alongGradient * alongGradient;
            }
        }
        statistics.meanElevationMeters = sumElevation / static_cast<double>(totalSamples);
        statistics.standardDeviationMeters =
            std::sqrt(std::max(0.0, (sumSquaredElevation / static_cast<double>(totalSamples)) -
                                        statistics.meanElevationMeters * statistics.meanElevationMeters));
        statistics.crossStrikeRootMeanSquareGradient = std::sqrt(sumSquaredCross / static_cast<double>(totalSamples));
        statistics.alongStrikeRootMeanSquareGradient = std::sqrt(sumSquaredAlong / static_cast<double>(totalSamples));
        return statistics;
    };

    const TectonicLandformQuery alpineBase = makeAlpineOrogenQuery();
    TectonicLandformQuery unglaciatedAlpine = alpineBase;
    unglaciatedAlpine.processSample.equilibriumGlacierFraction = 0.0f;
    const PlateauStatistics alpineStatistics = measurePlateau(alpineBase, 6'500.0);
    const PlateauStatistics unglaciatedStatistics = measurePlateau(unglaciatedAlpine, 6'500.0);
    const PlateauStatistics riftStatistics = measurePlateau(makeRiftQuery(), 4'500.0);
    const PlateauStatistics faultStatistics = measurePlateau(makeFaultQuery(), 6'500.0);
    const PlateauStatistics shieldStatistics = measurePlateau(makeShieldQuery(), 4'500.0);

    TectonicLandformQuery quietHighPlateau = makeShieldQuery();
    quietHighPlateau.macroElevationMeters = 2'400.0;
    quietHighPlateau.elevationAboveWaterMeters = 2'400.0;
    quietHighPlateau.crustalThicknessMeters = 32'000.0;
    quietHighPlateau.processSample.brittleDamage = 0.05f;
    const PlateauStatistics quietPlateauStatistics = measurePlateau(quietHighPlateau, 4'500.0);

    // Flat elevated craton (+2,492 m ASL, thick 40 km crust, zero convergence/damage/shear, gentle 0.002 slope) must
    // suppress orogen completely (gentle shield relief < 50 m, never a 500 m dome or bare grey crest blanket).
    TectonicLandformQuery flatElevatedCraton = makeShieldQuery();
    flatElevatedCraton.macroElevationMeters = 2'492.0;
    flatElevatedCraton.elevationAboveWaterMeters = 1.0e6;
    flatElevatedCraton.crustalThicknessMeters = 40'000.0;
    flatElevatedCraton.deviatoricShearRatePerSecond = 0.0;
    flatElevatedCraton.topographicGradientEast = 0.002;
    flatElevatedCraton.topographicGradientNorth = 0.0;
    flatElevatedCraton.processSample.signedConvergencePerSecond = 0.0f;
    flatElevatedCraton.processSample.brittleDamage = 0.0f;
    flatElevatedCraton.processSample.maximumIncidentEdgeDamage = 0.0f;
    flatElevatedCraton.processSample.macroSlopeMagnitude = 0.002f;
    const PlateauStatistics flatCratonStatistics = measurePlateau(flatElevatedCraton, 4'500.0);
    double flatCratonMaximumAbsoluteMeters = 0.0;
    {
        core::Vector3Double eastCore{};
        core::Vector3Double northCore{};
        core::computeLocalEastNorthTangents(core::Vector3Double{flatElevatedCraton.unitDirection.x,
                                                                flatElevatedCraton.unitDirection.y,
                                                                flatElevatedCraton.unitDirection.z},
                                            eastCore, northCore);
        const glm::dvec3 eastAxis{eastCore.coordinateX, eastCore.coordinateY, eastCore.coordinateZ};
        const glm::dvec3 northAxis{northCore.coordinateX, northCore.coordinateY, northCore.coordinateZ};
        for (int row = -8; row <= 8; ++row) {
            for (int column = -8; column <= 8; ++column) {
                TectonicLandformQuery probe = flatElevatedCraton;
                probe.unitDirection =
                    glm::normalize(flatElevatedCraton.unitDirection + (static_cast<double>(column) * 900.0 * eastAxis +
                                                                       static_cast<double>(row) * 900.0 * northAxis) /
                                                                          flatElevatedCraton.planetRadiusMeters);
                flatCratonMaximumAbsoluteMeters =
                    std::max(flatCratonMaximumAbsoluteMeters,
                             std::abs(evaluateTectonicMountainRelief(probe).elevationDeltaMeters));
            }
        }
    }

    // Dead-flat interior craton (2S 100E: +2,492 m ASL, 40 km crust, 0.0012 macro slope, zero convergence/damage/shear)
    // must keep orogen identically zero, and an L=4 thickened alpine belt (42S 78W: +2,912 m ASL, 38 km crust, 0.0055
    // macro slope) must restore sharp craggy mountain peaks.
    TectonicLandformQuery deadFlatInteriorCraton = flatElevatedCraton;
    deadFlatInteriorCraton.topographicGradientEast = 0.001;
    deadFlatInteriorCraton.processSample.macroSlopeMagnitude = 0.001f;
    deadFlatInteriorCraton.processSample.topographicReliefSlope = 0.001f;
    const PlateauStatistics deadFlatCratonStatistics = measurePlateau(deadFlatInteriorCraton, 4'500.0);
    double deadFlatCratonMaximumAbsoluteMeters = 0.0;
    {
        core::Vector3Double eastCore{};
        core::Vector3Double northCore{};
        core::computeLocalEastNorthTangents(core::Vector3Double{deadFlatInteriorCraton.unitDirection.x,
                                                                deadFlatInteriorCraton.unitDirection.y,
                                                                deadFlatInteriorCraton.unitDirection.z},
                                            eastCore, northCore);
        const glm::dvec3 eastAxis{eastCore.coordinateX, eastCore.coordinateY, eastCore.coordinateZ};
        const glm::dvec3 northAxis{northCore.coordinateX, northCore.coordinateY, northCore.coordinateZ};
        for (int row = -6; row <= 6; ++row) {
            for (int column = -6; column <= 6; ++column) {
                TectonicLandformQuery probe = deadFlatInteriorCraton;
                probe.unitDirection = glm::normalize(
                    deadFlatInteriorCraton.unitDirection +
                    (static_cast<double>(column) * 900.0 * eastAxis + static_cast<double>(row) * 900.0 * northAxis) /
                        deadFlatInteriorCraton.planetRadiusMeters);
                deadFlatCratonMaximumAbsoluteMeters =
                    std::max(deadFlatCratonMaximumAbsoluteMeters,
                             std::abs(evaluateTectonicMountainRelief(probe).elevationDeltaMeters));
            }
        }
    }

    // Symmetric mid-elevation mountain summit (+2,200 m ASL, nabla h == 0, 1-ring RMS relief slope 0.0055) must
    // preserve strong alpine peaks via S_rms alone, AND high Airy-isostatic cordillera massif (+3,106 m ASL, 37.1 km
    // crust, S_rms == 0.0002) must preserve alpine peaks while +2,703 m / 34.1 km elevated craton stays calm.
    TectonicLandformQuery mountainSummitQuery = makeShieldQuery();
    mountainSummitQuery.unitDirection = makeDirection(-0.733, -1.361);
    mountainSummitQuery.macroElevationMeters = 2'200.0;
    mountainSummitQuery.elevationAboveWaterMeters = 2'200.0;
    mountainSummitQuery.surfaceTemperatureKelvin = 268.0;
    mountainSummitQuery.crustalThicknessMeters = 40'000.0;
    mountainSummitQuery.topographicGradientEast = 0.0;
    mountainSummitQuery.topographicGradientNorth = 0.0;
    mountainSummitQuery.processSample.felsicSilicateFraction = 0.85f;
    mountainSummitQuery.processSample.macroSlopeMagnitude = 0.0f;
    mountainSummitQuery.processSample.topographicReliefSlope = 0.0055f;
    mountainSummitQuery.processSample.equilibriumGlacierFraction = 0.30f;
    const PlateauStatistics mountainSummitStatistics = measurePlateau(mountainSummitQuery, 6'500.0);
    if (!verifyTectonicAnalyticalGradientParity("mountainSummitZeroGradient", mountainSummitQuery)) {
        return false;
    }

    TectonicLandformQuery highCordilleraMassif = mountainSummitQuery;
    highCordilleraMassif.macroElevationMeters = 3'106.0;
    highCordilleraMassif.elevationAboveWaterMeters = 3'106.0;
    highCordilleraMassif.crustalThicknessMeters = 37'126.0;
    highCordilleraMassif.processSample.topographicReliefSlope = 0.00022f;
    const PlateauStatistics cordilleraMassifStatistics = measurePlateau(highCordilleraMassif, 6'500.0);
    if (!verifyTectonicAnalyticalGradientParity("highCordilleraMassif", highCordilleraMassif)) {
        return false;
    }

    TectonicLandformQuery highCratonControl = deadFlatInteriorCraton;
    highCratonControl.macroElevationMeters = 2'703.0;
    highCratonControl.crustalThicknessMeters = 34'059.0;
    highCratonControl.topographicGradientEast = 0.00014;
    highCratonControl.processSample.macroSlopeMagnitude = 0.00014f;
    highCratonControl.processSample.topographicReliefSlope = 0.00016f;
    const PlateauStatistics highCratonControlStatistics = measurePlateau(highCratonControl, 4'500.0);

    TectonicLandformQuery planetaryAlpineBelt = makeShieldQuery();
    planetaryAlpineBelt.unitDirection = makeDirection(-0.733, -1.361);
    planetaryAlpineBelt.macroElevationMeters = 2'912.0;
    planetaryAlpineBelt.elevationAboveWaterMeters = 2'912.0;
    planetaryAlpineBelt.surfaceTemperatureKelvin = 264.0;
    planetaryAlpineBelt.crustalThicknessMeters = 38'000.0;
    planetaryAlpineBelt.topographicGradientEast = 0.0055;
    planetaryAlpineBelt.topographicGradientNorth = 0.0;
    planetaryAlpineBelt.processSample.felsicSilicateFraction = 0.85f;
    planetaryAlpineBelt.processSample.macroSlopeMagnitude = 0.0055f;
    planetaryAlpineBelt.processSample.equilibriumGlacierFraction = 0.30f;
    const PlateauStatistics planetaryAlpineStatistics = measurePlateau(planetaryAlpineBelt, 6'500.0);
    if (!verifyTectonicAnalyticalGradientParity("planetaryAlpineBelt", planetaryAlpineBelt)) {
        return false;
    }

    TectonicLandformQuery dryMartianRift = makeRiftQuery();
    dryMartianRift.macroElevationMeters = -1'500.0;
    dryMartianRift.elevationAboveWaterMeters = 1.0e6;
    const PlateauStatistics dryRiftStatistics = measurePlateau(dryMartianRift, 4'500.0);

    TectonicLandformQuery dryZeroPlain = makeShieldQuery();
    dryZeroPlain.macroElevationMeters = 0.0;
    dryZeroPlain.elevationAboveWaterMeters = 1.0e6;
    dryZeroPlain.crustalThicknessMeters = 28'000.0;
    const PlateauStatistics dryPlainStatistics = measurePlateau(dryZeroPlain, 4'500.0);

    if (!(alpineStatistics.standardDeviationMeters > 80.0) || !(alpineStatistics.maximumSlopeDegrees > 25.0) ||
        !(alpineStatistics.maximumBedrockBoost > 0.5f) || !(alpineStatistics.maximumTalusHint > 0.25f) ||
        !(std::abs(alpineStatistics.meanElevationMeters) < 0.15 * alpineStatistics.standardDeviationMeters) ||
        !(std::abs(unglaciatedStatistics.meanElevationMeters) < 0.15 * unglaciatedStatistics.standardDeviationMeters) ||
        !(std::abs(riftStatistics.meanElevationMeters) < 0.15 * riftStatistics.standardDeviationMeters) ||
        !(std::abs(faultStatistics.meanElevationMeters) < 0.15 * faultStatistics.standardDeviationMeters) ||
        !(std::abs(shieldStatistics.meanElevationMeters) < 0.15 * shieldStatistics.standardDeviationMeters) ||
        !(faultStatistics.maximumBrecciaWeight > 0.5f) ||
        !(riftStatistics.crossStrikeRootMeanSquareGradient > riftStatistics.alongStrikeRootMeanSquareGradient) ||
        !(quietPlateauStatistics.standardDeviationMeters < 0.35 * alpineStatistics.standardDeviationMeters) ||
        !(flatCratonMaximumAbsoluteMeters < 14.0) || !(flatCratonStatistics.standardDeviationMeters < 6.0) ||
        !(flatCratonStatistics.maximumBedrockBoost < 0.05f) || !(deadFlatCratonMaximumAbsoluteMeters < 14.0) ||
        !(deadFlatCratonStatistics.standardDeviationMeters < 6.0) ||
        !(deadFlatCratonStatistics.maximumBedrockBoost == 0.0f) ||
        !(mountainSummitStatistics.standardDeviationMeters > 140.0) ||
        !(mountainSummitStatistics.maximumBedrockBoost > 0.80f) ||
        !(cordilleraMassifStatistics.standardDeviationMeters > 140.0) ||
        !(cordilleraMassifStatistics.maximumBedrockBoost > 0.80f) ||
        !(highCratonControlStatistics.standardDeviationMeters < 6.0) ||
        !(highCratonControlStatistics.maximumBedrockBoost == 0.0f) ||
        !(planetaryAlpineStatistics.standardDeviationMeters > 120.0) ||
        !(planetaryAlpineStatistics.maximumSlopeDegrees > 35.0) ||
        !(planetaryAlpineStatistics.maximumBedrockBoost > 0.50f) ||
        !(dryRiftStatistics.standardDeviationMeters > 30.0) || !(dryPlainStatistics.standardDeviationMeters < 6.0)) {
        std::fprintf(stderr,
                     "[FAIL] TectonicLandformTests: plateau causality/zero-mean check failed "
                     "(alpine mean=%.2f std=%.2f slope=%.1f unglaciatedMean=%.2f quietPlateauStd=%.2f "
                     "flatCratonMax=%.2f flatCratonStd=%.2f flatCratonBedrock=%.3f deadFlatMax=%.2f deadFlatStd=%.2f "
                     "summitStd=%.2f summitBedrock=%.3f cordilleraStd=%.2f highCratonStd=%.2f "
                     "planetaryAlpineStd=%.2f planetaryAlpineSlope=%.1f "
                     "dryRiftStd=%.2f dryPlainStd=%.2f riftAnisotropy=%.2f faultMean=%.2f breccia=%.2f)\n",
                     alpineStatistics.meanElevationMeters, alpineStatistics.standardDeviationMeters,
                     alpineStatistics.maximumSlopeDegrees, unglaciatedStatistics.meanElevationMeters,
                     quietPlateauStatistics.standardDeviationMeters, flatCratonMaximumAbsoluteMeters,
                     flatCratonStatistics.standardDeviationMeters,
                     static_cast<double>(flatCratonStatistics.maximumBedrockBoost), deadFlatCratonMaximumAbsoluteMeters,
                     deadFlatCratonStatistics.standardDeviationMeters, mountainSummitStatistics.standardDeviationMeters,
                     static_cast<double>(mountainSummitStatistics.maximumBedrockBoost),
                     cordilleraMassifStatistics.standardDeviationMeters,
                     highCratonControlStatistics.standardDeviationMeters,
                     planetaryAlpineStatistics.standardDeviationMeters, planetaryAlpineStatistics.maximumSlopeDegrees,
                     dryRiftStatistics.standardDeviationMeters, dryPlainStatistics.standardDeviationMeters,
                     riftStatistics.crossStrikeRootMeanSquareGradient /
                         std::max(riftStatistics.alongStrikeRootMeanSquareGradient, 1.0e-9),
                     faultStatistics.meanElevationMeters, static_cast<double>(faultStatistics.maximumBrecciaWeight));
        return false;
    }

    // 3. Exact 0.0 m guards on molten magma oceans, deep abyssal oceans, and smooth shallow-shelf attenuation.
    TectonicLandformQuery moltenQuery = alpineBase;
    moltenQuery.surfaceTemperatureKelvin = 1'800.0;
    moltenQuery.liquidMassFraction = 0.80;
    const TectonicLandformSample moltenSample = evaluateTectonicMountainRelief(moltenQuery);
    TectonicLandformQuery abyssalQuery = alpineBase;
    abyssalQuery.elevationAboveWaterMeters = -2'000.0;
    const TectonicLandformSample abyssalSample = evaluateTectonicMountainRelief(abyssalQuery);
    TectonicLandformQuery seamountQuery = alpineBase;
    seamountQuery.elevationAboveWaterMeters = -220.0;
    const PlateauStatistics seamountStatistics = measurePlateau(seamountQuery, 3'500.0);
    if (moltenSample.elevationDeltaMeters != 0.0 || moltenSample.analyticalGradientEastNorth != glm::dvec2{0.0, 0.0} ||
        moltenSample.exposedBedrockBoost != 0.0f || abyssalSample.elevationDeltaMeters != 0.0 ||
        abyssalSample.analyticalGradientEastNorth != glm::dvec2{0.0, 0.0} ||
        !(seamountStatistics.standardDeviationMeters > 1.0) ||
        !(seamountStatistics.standardDeviationMeters < 0.35 * alpineStatistics.standardDeviationMeters)) {
        std::fprintf(stderr, "[FAIL] TectonicLandformTests: molten, abyssal, or seamount envelope check failed\n");
        return false;
    }

    // 3b. Krok 3 landform geography checks: gentle 465.5 m interior ramp (< 1.2 deg), dead-flat evaporite playa
    //     (< 0.5 m), convex summit Laplacian activation, and alpine massif-vs-intermontane-basin bimodality.
    {
        TectonicLandformQuery gentleInteriorRamp = makeShieldQuery();
        gentleInteriorRamp.macroElevationMeters = 465.5;
        gentleInteriorRamp.elevationAboveWaterMeters = 465.5;
        gentleInteriorRamp.crustalThicknessMeters = 32'000.0;
        gentleInteriorRamp.topographicGradientEast = 0.0028;
        gentleInteriorRamp.processSample.macroSlopeMagnitude = 0.0028f;
        gentleInteriorRamp.processSample.topographicReliefSlope = 0.0028f;
        const PlateauStatistics interiorRampStatistics = measurePlateau(gentleInteriorRamp, 1'800.0);

        TectonicLandformQuery evaporitePlaya = makeShieldQuery();
        evaporitePlaya.macroElevationMeters = 320.0;
        evaporitePlaya.elevationAboveWaterMeters = 320.0;
        evaporitePlaya.processSample.closedBasinEvaporiteIndex = 0.60f;
        double maximumPlayaReliefMeters = 0.0;
        for (int index = 0; index < 32; ++index) {
            TectonicLandformQuery probe = evaporitePlaya;
            probe.unitDirection = makeDirection(-0.55 + static_cast<double>(index) * 0.0005, -1.95);
            maximumPlayaReliefMeters = std::max(maximumPlayaReliefMeters,
                                                std::abs(evaluateTectonicMountainRelief(probe).elevationDeltaMeters));
        }

        TectonicLandformQuery pureMassifBelt = alpineBase;
        pureMassifBelt.processSample.brittleDamage = 0.05f;
        pureMassifBelt.processSample.maximumIncidentEdgeDamage = 0.05f;
        pureMassifBelt.deviatoricShearRatePerSecond = 0.0;
        core::Vector3Double eastCore{};
        core::Vector3Double northCore{};
        core::computeLocalEastNorthTangents(core::Vector3Double{pureMassifBelt.unitDirection.x,
                                                                pureMassifBelt.unitDirection.y,
                                                                pureMassifBelt.unitDirection.z},
                                            eastCore, northCore);
        const glm::dvec3 eastAxis{eastCore.coordinateX, eastCore.coordinateY, eastCore.coordinateZ};
        const glm::dvec3 northAxis{northCore.coordinateX, northCore.coordinateY, northCore.coordinateZ};
        constexpr int bimodalitySide = 32;
        constexpr int bimodalityTotal = bimodalitySide * bimodalitySide;
        int calmBasinSamples = 0;
        int steepMassifSamples = 0;
        for (int row = 0; row < bimodalitySide; ++row) {
            for (int column = 0; column < bimodalitySide; ++column) {
                TectonicLandformQuery probe = pureMassifBelt;
                const double eastOffset = (static_cast<double>(column) - 15.5) * 4'000.0;
                const double northOffset = (static_cast<double>(row) - 15.5) * 4'000.0;
                probe.unitDirection =
                    glm::normalize(pureMassifBelt.unitDirection + (eastOffset * eastAxis + northOffset * northAxis) /
                                                                      pureMassifBelt.planetRadiusMeters);
                const auto sample = evaluateTectonicMountainRelief(probe);
                const double slopeDegrees =
                    std::atan(glm::length(sample.analyticalGradientEastNorth)) * (180.0 / std::numbers::pi);
                if (slopeDegrees < 5.0) {
                    ++calmBasinSamples;
                }
                if (slopeDegrees > 30.0) {
                    ++steepMassifSamples;
                }
            }
        }
        const double calmBasinFraction = static_cast<double>(calmBasinSamples) / static_cast<double>(bimodalityTotal);
        const double steepMassifFraction =
            static_cast<double>(steepMassifSamples) / static_cast<double>(bimodalityTotal);
        // Measure macro mountain-chain elongation anisotropy at 3 km cross-strike vs along-strike chord scale.
        const glm::dvec2 strikeUnit =
            glm::normalize(glm::dvec2{pureMassifBelt.principalStrikeEast, pureMassifBelt.principalStrikeNorth});
        const glm::dvec2 crossUnit{strikeUnit.y, -strikeUnit.x};
        const glm::dvec3 strikeAxisWorld = strikeUnit.x * eastAxis + strikeUnit.y * northAxis;
        const glm::dvec3 crossAxisWorld = crossUnit.x * eastAxis + crossUnit.y * northAxis;
        double sumSquaredMacroCross = 0.0;
        double sumSquaredMacroAlong = 0.0;
        constexpr double macroChordMeters = 3'000.0;
        for (int row = 0; row < 16; ++row) {
            for (int column = 0; column < 16; ++column) {
                const double eastOffset = (static_cast<double>(column) - 7.5) * 6'000.0;
                const double northOffset = (static_cast<double>(row) - 7.5) * 6'000.0;
                const glm::dvec3 centerDirection =
                    glm::normalize(pureMassifBelt.unitDirection + (eastOffset * eastAxis + northOffset * northAxis) /
                                                                      pureMassifBelt.planetRadiusMeters);
                auto probeCrossPlus = pureMassifBelt;
                auto probeCrossMinus = pureMassifBelt;
                auto probeAlongPlus = pureMassifBelt;
                auto probeAlongMinus = pureMassifBelt;
                probeCrossPlus.unitDirection = glm::normalize(
                    centerDirection + (macroChordMeters / pureMassifBelt.planetRadiusMeters) * crossAxisWorld);
                probeCrossMinus.unitDirection = glm::normalize(
                    centerDirection - (macroChordMeters / pureMassifBelt.planetRadiusMeters) * crossAxisWorld);
                probeAlongPlus.unitDirection = glm::normalize(
                    centerDirection + (macroChordMeters / pureMassifBelt.planetRadiusMeters) * strikeAxisWorld);
                probeAlongMinus.unitDirection = glm::normalize(
                    centerDirection - (macroChordMeters / pureMassifBelt.planetRadiusMeters) * strikeAxisWorld);
                const double crossDifference = evaluateTectonicMountainRelief(probeCrossPlus).elevationDeltaMeters -
                                               evaluateTectonicMountainRelief(probeCrossMinus).elevationDeltaMeters;
                const double alongDifference = evaluateTectonicMountainRelief(probeAlongPlus).elevationDeltaMeters -
                                               evaluateTectonicMountainRelief(probeAlongMinus).elevationDeltaMeters;
                sumSquaredMacroCross += crossDifference * crossDifference;
                sumSquaredMacroAlong += alongDifference * alongDifference;
            }
        }
        const double strikeAnisotropy = std::sqrt(sumSquaredMacroCross / std::max(sumSquaredMacroAlong, 1.0e-12));
        // Direct 4-tap strike-filter elongation ratio check on the primary 16 km fold-belt signal.
        double filterCrossSquared = 0.0;
        double filterAlongSquared = 0.0;
        for (int row = 0; row < 16; ++row) {
            for (int column = 0; column < 16; ++column) {
                const double eastOffset = (static_cast<double>(column) - 7.5) * 4'000.0;
                const double northOffset = (static_cast<double>(row) - 7.5) * 4'000.0;
                const glm::dvec3 direction =
                    glm::normalize(pureMassifBelt.unitDirection + (eastOffset * eastAxis + northOffset * northAxis) /
                                                                      pureMassifBelt.planetRadiusMeters);
                const auto tangentFrame = surfaceExplorer::detail::buildSharedSphericalTangentFrame(
                    direction, pureMassifBelt.planetRadiusMeters);
                const surfaceExplorer::detail::SphericalTangentVector worldPoint{
                    tangentFrame.normalUnit * pureMassifBelt.planetRadiusMeters, tangentFrame.eastUnit,
                    tangentFrame.northUnit};
                const auto strikeSample = surfaceExplorer::detail::evaluateStrikeAlignedNoise(
                    worldPoint, 16'000.0, 1.0 / 16'000.0, tangentFrame.tangentVector(strikeUnit.x, strikeUnit.y), 1.0,
                    {0.0, 0.0}, testSeed);
                const double crossComponent = glm::dot(strikeSample.gradientEastNorth, crossUnit);
                const double alongComponent = glm::dot(strikeSample.gradientEastNorth, strikeUnit);
                filterCrossSquared += crossComponent * crossComponent;
                filterAlongSquared += alongComponent * alongComponent;
            }
        }
        const double fourTapFilterAnisotropy = std::sqrt(filterCrossSquared / std::max(filterAlongSquared, 1.0e-18));
        std::printf("[tectonic-landform-k3] interiorRampStd=%.2f m maxSlope=%.2f deg | playaMax=%.3f m | "
                    "massifBimodality calm(<5deg)=%.1f%% alpine(>30deg)=%.1f%% macroChainAnisotropy=%.2fx "
                    "fourTapStrikeRatio=%.2fx\n",
                    interiorRampStatistics.standardDeviationMeters, interiorRampStatistics.maximumSlopeDegrees,
                    maximumPlayaReliefMeters, calmBasinFraction * 100.0, steepMassifFraction * 100.0, strikeAnisotropy,
                    fourTapFilterAnisotropy);
        if (!(interiorRampStatistics.standardDeviationMeters < 6.0) ||
            !(interiorRampStatistics.maximumSlopeDegrees < 1.2) ||
            !(interiorRampStatistics.maximumBedrockBoost == 0.0f) || !(maximumPlayaReliefMeters < 0.5) ||
            !(calmBasinFraction >= 0.20) || !(steepMassifFraction >= 0.15) || !(strikeAnisotropy > 1.4) ||
            !(fourTapFilterAnisotropy > 1.70)) {
            std::fprintf(stderr,
                         "[FAIL] TectonicLandformTests: Krok 3 plain/playa/massif-bimodality check failed "
                         "(rampStd=%.2f rampSlope=%.2f playa=%.3f calm=%.2f steep=%.2f aniso=%.2f)\n",
                         interiorRampStatistics.standardDeviationMeters, interiorRampStatistics.maximumSlopeDegrees,
                         maximumPlayaReliefMeters, calmBasinFraction, steepMassifFraction, strikeAnisotropy);
            return false;
        }
    }

    // 4. [R1 P1-1] Macro ridge-crest continuity across topographicGradientEast == 0 (-1e-3 .. +1e-3).
    {
        TectonicLandformQuery crestQuery = alpineBase;
        crestQuery.topographicGradientNorth = 0.0;
        double previousElevation = 0.0;
        double maximumStepMeters = 0.0;
        for (int stepIndex = -20; stepIndex <= 20; ++stepIndex) {
            crestQuery.topographicGradientEast = static_cast<double>(stepIndex) * 5.0e-5;
            const double elevation = evaluateTectonicMountainRelief(crestQuery).elevationDeltaMeters;
            if (stepIndex > -20) {
                maximumStepMeters = std::max(maximumStepMeters, std::abs(elevation - previousElevation));
            }
            previousElevation = elevation;
        }
        crestQuery.topographicGradientEast = 0.0;
        if (!(maximumStepMeters < 0.75) || !verifyTectonicAnalyticalGradientParity("macro-crest-zero", crestQuery)) {
            std::fprintf(stderr, "[FAIL] TectonicLandformTests: macro crest continuity failed (maxStep=%.4f m)\n",
                         maximumStepMeters);
            return false;
        }
    }

    // 5. [R1 P1-4] North & South Pole neighborhood continuity across r = 6.37 m + high-latitude Christoffel parity
    //    + 3D parallel-transport interpolation across a polar Delaunay triangle.
    for (const double poleSign : {1.0, -1.0}) {
        const auto polarDirectionAtMeters = [&](double radiusOffsetMeters, double azimuthRadians) noexcept {
            const double angle = radiusOffsetMeters / earthRadiusMeters;
            return glm::normalize(glm::dvec3{std::sin(angle) * std::cos(azimuthRadians), poleSign * std::cos(angle),
                                             std::sin(angle) * std::sin(azimuthRadians)});
        };
        const std::array<double, 6U> radiiMeters{1.0, 6.3, 6.5, 100.0, 500.0, 10'000.0};
        for (const double radiusMeters : radiiMeters) {
            TectonicLandformQuery firstProbe = alpineBase;
            firstProbe.unitDirection = polarDirectionAtMeters(radiusMeters, 0.73);
            TectonicLandformQuery secondProbe = alpineBase;
            secondProbe.unitDirection = polarDirectionAtMeters(radiusMeters + 0.2, 0.73);
            const double stepDelta = std::abs(evaluateTectonicMountainRelief(secondProbe).elevationDeltaMeters -
                                              evaluateTectonicMountainRelief(firstProbe).elevationDeltaMeters);
            if (!std::isfinite(stepDelta) || !(stepDelta < 0.5)) {
                std::fprintf(stderr,
                             "[FAIL] TectonicLandformTests: pole=%.0f r=%.2f m 0.2m-step jump=%.4f m (>= 0.5 m)\n",
                             poleSign, radiusMeters, stepDelta);
                return false;
            }
        }
        for (const double latitudeDegrees : {89.5, 89.99}) {
            TectonicLandformQuery highLatitudeProbe = alpineBase;
            highLatitudeProbe.unitDirection =
                makeDirection(poleSign * latitudeDegrees * (std::numbers::pi / 180.0), 0.73);
            if (!verifyTectonicAnalyticalGradientParity("high-latitude-christoffel", highLatitudeProbe, 0.05)) {
                return false;
            }
        }
        TectonicLandformQuery taperProbe = alpineBase;
        taperProbe.unitDirection = polarDirectionAtMeters(500.0, 0.73);
        if (!verifyTectonicAnalyticalGradientParity("polar-taper-ring", taperProbe, 0.05)) {
            return false;
        }
    }

    // 3D parallel-transport interpolation across a North Pole triangle with uniform 3D strike & gradient along +X.
    {
        const std::array<glm::dvec3, 3U> polarCorners{{
            makeDirection(88.0 * std::numbers::pi / 180.0, 0.0),
            makeDirection(88.0 * std::numbers::pi / 180.0, 2.0 * std::numbers::pi / 3.0),
            makeDirection(88.0 * std::numbers::pi / 180.0, 4.0 * std::numbers::pi / 3.0),
        }};
        std::array<SurfaceProcessPointSample, 3U> polarSamples{};
        const glm::dvec3 uniformStrike3D{1.0, 0.0, 0.0};
        const glm::dvec3 uniformWind3D{0.0, 0.0, 12.0};
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            glm::dvec3 cornerEast{}, cornerNorth{};
            surfaceExplorer::detail::computeSphericalEastNorthAxes(polarCorners[corner], cornerEast, cornerNorth);
            const glm::dvec3 tangentStrike = glm::normalize(
                uniformStrike3D - polarCorners[corner] * glm::dot(uniformStrike3D, polarCorners[corner]));
            const glm::dvec3 tangentWind =
                uniformWind3D - polarCorners[corner] * glm::dot(uniformWind3D, polarCorners[corner]);
            polarSamples[corner].principalStrikeEast = static_cast<float>(glm::dot(tangentStrike, cornerEast));
            polarSamples[corner].principalStrikeNorth = static_cast<float>(glm::dot(tangentStrike, cornerNorth));
            polarSamples[corner].windEastMetersPerSecond = static_cast<float>(glm::dot(tangentWind, cornerEast));
            polarSamples[corner].windNorthMetersPerSecond = static_cast<float>(glm::dot(tangentWind, cornerNorth));
        }
        const glm::dvec3 poleTarget{0.0, 1.0, 0.0};
        const SurfaceProcessPointSample poleInterpolated = interpolateSurfaceProcessCornerSamples(
            polarSamples, {1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0}, true, &polarCorners, &poleTarget);
        const double recoveredWindSpeed =
            std::hypot(poleInterpolated.windEastMetersPerSecond, poleInterpolated.windNorthMetersPerSecond);
        if (!(poleInterpolated.principalStrikeCoherence > 0.99f) || !(recoveredWindSpeed > 11.5)) {
            std::fprintf(
                stderr, "[FAIL] TectonicLandformTests: polar 3D parallel transport failed (coherence=%.4f wind=%.2f)\n",
                static_cast<double>(poleInterpolated.principalStrikeCoherence), recoveredWindSpeed);
            return false;
        }
    }

    // 6. [R1 P1-5] Nematic strike invariance + topological disclination continuity (+1/2 defect & 0/90 junction).
    const std::array<glm::dvec2, 3U> consistentCorners{
        glm::dvec2{0.80, 0.60},
        glm::dvec2{0.78, 0.6257795138864806},
        glm::dvec2{0.82, 0.5723635208501674},
    };
    const std::array<glm::dvec2, 3U> flippedCorners{consistentCorners[0U], -consistentCorners[1U],
                                                    consistentCorners[2U]};
    const std::array<double, 3U> consistentPolarities{0.70, 0.65, 0.75};
    const std::array<double, 3U> flippedPolarities{0.70, -0.65, 0.75};
    const std::array<double, 3U> weights{0.30, 0.45, 0.25};
    const glm::dvec2 strikeConsistent = interpolateNematicStrikeDirection(consistentCorners, weights);
    const glm::dvec2 strikeFlipped = interpolateNematicStrikeDirection(flippedCorners, weights);
    const double polarityConsistent =
        interpolateSignInvariantScarpPolarity(consistentCorners, consistentPolarities, weights, strikeConsistent);
    const double polarityFlipped =
        interpolateSignInvariantScarpPolarity(flippedCorners, flippedPolarities, weights, strikeFlipped);
    TectonicLandformQuery flippedAlpine = alpineBase;
    flippedAlpine.principalStrikeEast = -alpineBase.principalStrikeEast;
    flippedAlpine.principalStrikeNorth = -alpineBase.principalStrikeNorth;
    flippedAlpine.scarpPolarityCrossStrike = -alpineBase.scarpPolarityCrossStrike;
    const TectonicLandformSample directAlpineSample = evaluateTectonicMountainRelief(alpineBase);
    const TectonicLandformSample flippedAlpineSample = evaluateTectonicMountainRelief(flippedAlpine);
    SurfaceProcessReliefFields syntheticFields{};
    syntheticFields.deformation.crustalThicknessMeters = {36'000.0f, 40'000.0f, 42'000.0f};
    syntheticFields.deformation.deviatoricShearRatePerSecond = {2.0e-16f, 4.0e-16f, 3.0e-16f};
    syntheticFields.deformation.principalStrikeEast = {0.80f, -0.78f, 0.82f};
    syntheticFields.deformation.principalStrikeNorth = {0.60f, -0.6257795f, 0.5723635f};
    syntheticFields.deformation.scarpPolarityCrossStrike = {0.70f, -0.65f, 0.75f};
    syntheticFields.deformation.topographicGradientEast = {-0.01f, -0.02f, -0.015f};
    syntheticFields.deformation.topographicGradientNorth = {0.015f, 0.025f, 0.020f};
    const SurfaceProcessPointSample interpolatedSynthetic =
        interpolateSurfaceProcessPoint(syntheticFields, {}, {0U, 1U, 2U}, weights, true);
    if (std::abs(std::abs(glm::dot(strikeConsistent, strikeFlipped)) - 1.0) > 1.0e-12 ||
        std::abs(polarityConsistent - polarityFlipped) > 1.0e-12 ||
        std::abs(directAlpineSample.elevationDeltaMeters - flippedAlpineSample.elevationDeltaMeters) > 1.0e-12 ||
        glm::length(directAlpineSample.analyticalGradientEastNorth - flippedAlpineSample.analyticalGradientEastNorth) >
            1.0e-12 ||
        std::abs(static_cast<double>(interpolatedSynthetic.crustalThicknessMeters) - 39'300.0) > 1.0e-2 ||
        std::abs(static_cast<double>(interpolatedSynthetic.scarpPolarityCrossStrike) - polarityConsistent) > 1.0e-5) {
        std::fprintf(stderr, "[FAIL] TectonicLandformTests: 180-degree nematic strike invariance failed\n");
        return false;
    }

    // +1/2 disclination (0, 60, 120 deg) and orthogonal (0, 90 deg) sweeps across S == 0.
    {
        const auto checkDisclinationSweep = [&](const char* label, const std::array<glm::dvec2, 3U>& defectCorners,
                                                const std::array<double, 3U>& centerWeights,
                                                const std::array<double, 3U>& sweepDirection) -> bool {
            const auto centerNematic = interpolateNematicStrikeWithCoherence(defectCorners, centerWeights);
            if (!(centerNematic.coherence < 1.0e-9)) {
                std::fprintf(stderr, "[FAIL] TectonicLandformTests: %s expected S==0 at center, got %.6f\n", label,
                             centerNematic.coherence);
                return false;
            }
            double previousElevation = 0.0;
            double maximumJumpMeters = 0.0;
            double centerJumpMeters = 0.0;
            constexpr int halfSteps = 240;
            for (int step = -halfSteps; step <= halfSteps; ++step) {
                const double offset = static_cast<double>(step) * 0.0005;
                const std::array<double, 3U> barycentric{centerWeights[0U] + offset * sweepDirection[0U],
                                                         centerWeights[1U] + offset * sweepDirection[1U],
                                                         centerWeights[2U] + offset * sweepDirection[2U]};
                const auto nematic = interpolateNematicStrikeWithCoherence(defectCorners, barycentric);
                const double polarity = interpolateSignInvariantScarpPolarity(defectCorners, consistentPolarities,
                                                                              barycentric, nematic.strikeEastNorth);
                TectonicLandformQuery probe = alpineBase;
                probe.principalStrikeEast = nematic.strikeEastNorth.x;
                probe.principalStrikeNorth = nematic.strikeEastNorth.y;
                probe.principalStrikeCoherence = nematic.coherence;
                probe.scarpPolarityCrossStrike = polarity;
                const double elevation = evaluateTectonicMountainRelief(probe).elevationDeltaMeters;
                if (step > -halfSteps) {
                    const double stepJump = std::abs(elevation - previousElevation);
                    maximumJumpMeters = std::max(maximumJumpMeters, stepJump);
                    if (step == 0 || step == 1) {
                        centerJumpMeters = std::max(centerJumpMeters, stepJump);
                    }
                }
                previousElevation = elevation;
            }
            if (!(centerJumpMeters < 1.0e-9) || !(maximumJumpMeters < 0.75)) {
                std::fprintf(stderr,
                             "[FAIL] TectonicLandformTests: %s discontinuity across S==0 "
                             "(centerJump=%.6f m maxJump=%.3f m)\n",
                             label, centerJumpMeters, maximumJumpMeters);
                return false;
            }
            return true;
        };
        const std::array<glm::dvec2, 3U> halfDefectCorners{{
            {1.0, 0.0},
            {0.5, 0.8660254037844386},
            {-0.5, 0.8660254037844386},
        }};
        const std::array<glm::dvec2, 3U> orthogonalJunctionCorners{{
            {1.0, 0.0},
            {0.0, 1.0},
            {1.0, 0.0},
        }};
        if (!checkDisclinationSweep("plus-half-disclination", halfDefectCorners, {1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0},
                                    {1.0, -0.5, -0.5}) ||
            !checkDisclinationSweep("orthogonal-junction", orthogonalJunctionCorners, {0.5, 0.5, 0.0},
                                    {1.0, -1.0, 0.0})) {
            return false;
        }
    }

    // 7. Speed benchmark over 100,000 active samples and 100,000 molten early-outs (sanitizer-safe ceilings).
    core::Vector3Double alpineEastCore{};
    core::Vector3Double alpineNorthCore{};
    core::computeLocalEastNorthTangents(
        core::Vector3Double{alpineBase.unitDirection.x, alpineBase.unitDirection.y, alpineBase.unitDirection.z},
        alpineEastCore, alpineNorthCore);
    const glm::dvec3 alpineEast{alpineEastCore.coordinateX, alpineEastCore.coordinateY, alpineEastCore.coordinateZ};
    constexpr int benchmarkCount = 100'000;
    const auto measureNanoseconds = [&](const TectonicLandformQuery& baseQuery,
                                        bool varyTemperature) noexcept -> double {
        double accumulator = 0.0;
        TectonicLandformQuery probe = baseQuery;
        const auto start = std::chrono::steady_clock::now();
        for (int index = 0; index < benchmarkCount; ++index) {
            if (varyTemperature) {
                probe.surfaceTemperatureKelvin = 1'800.0 + static_cast<double>(index & 15);
            } else {
                const double step = static_cast<double>(index) * 1.0e-6;
                probe.unitDirection = alpineBase.unitDirection + step * alpineEast;
            }
            accumulator += evaluateTectonicMountainRelief(probe).elevationDeltaMeters;
        }
        const double elapsedNanoseconds =
            std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - start).count();
        volatile double sink = accumulator;
        static_cast<void>(sink);
        return elapsedNanoseconds / static_cast<double>(benchmarkCount);
    };
    TectonicLandformQuery pureOrogenBenchmark = alpineBase;
    pureOrogenBenchmark.processSample.brittleDamage = 0.10f;
    pureOrogenBenchmark.processSample.maximumIncidentEdgeDamage = 0.10f;
    pureOrogenBenchmark.deviatoricShearRatePerSecond = 0.0;
    const double activeNanosecondsPerSample = measureNanoseconds(alpineBase, false);
    const double pureOrogenNanosecondsPerSample = measureNanoseconds(pureOrogenBenchmark, false);
    const double shieldNanosecondsPerSample = measureNanoseconds(makeShieldQuery(), false);
    const double earlyOutNanosecondsPerSample = measureNanoseconds(moltenQuery, true);

    std::printf("[tectonic-landform-tests] alpine mean=%.2f m unglaciatedMean=%.2f m faultMean=%.2f m "
                "standardDeviation=%.2f m slope=%.2f deg bedrock=%.3f quietPlateauStd=%.2f m flatCratonMax=%.2f m "
                "flatCratonBedrock=%.3f planetaryAlpineStd=%.2f m planetaryAlpineSlope=%.1f deg riftAnisotropy=%.2fx "
                "faultedAlpine=%.1f ns pureAlpine=%.1f ns shield=%.1f ns earlyOut=%.1f ns\n",
                alpineStatistics.meanElevationMeters, unglaciatedStatistics.meanElevationMeters,
                faultStatistics.meanElevationMeters, alpineStatistics.standardDeviationMeters,
                alpineStatistics.maximumSlopeDegrees, static_cast<double>(alpineStatistics.maximumBedrockBoost),
                quietPlateauStatistics.standardDeviationMeters, flatCratonMaximumAbsoluteMeters,
                static_cast<double>(flatCratonStatistics.maximumBedrockBoost),
                planetaryAlpineStatistics.standardDeviationMeters, planetaryAlpineStatistics.maximumSlopeDegrees,
                riftStatistics.crossStrikeRootMeanSquareGradient /
                    std::max(riftStatistics.alongStrikeRootMeanSquareGradient, 1.0e-9),
                activeNanosecondsPerSample, pureOrogenNanosecondsPerSample, shieldNanosecondsPerSample,
                earlyOutNanosecondsPerSample);
    if (!isTectonicTestSanitizerBuild() &&
        (!(activeNanosecondsPerSample < 450.0) || !(earlyOutNanosecondsPerSample < 40.0))) {
        std::fprintf(stderr, "[FAIL] TectonicLandformTests: speed budget exceeded (active=%.1f ns earlyOut=%.1f ns)\n",
                     activeNanosecondsPerSample, earlyOutNanosecondsPerSample);
        return false;
    }
    return true;
}

} // namespace derivean::engine::test
