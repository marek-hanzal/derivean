#pragma once

#include "../../../@render/src/regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "../../../@render/src/regional-surface-geometry/fn/PackSurfaceChunkGeologicalStructure.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-relief/fn/EvaluateFluvialCanyonAndTalusRelief.hpp"
#include "surface-relief/fn/EvaluateGeologicalSurfaceOptics.hpp"
#include "surface-relief/fn/EvaluateGlacialAndVolcanicRelief.hpp"
#include "surface-relief/fn/EvaluateTectonicMountainRelief.hpp"
#include "surface-relief/fn/InternalSedimentaryStratigraphyProfile.hpp"
#include "surface-relief/fn/InternalTectonicReliefComponents.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/fn/PopulateColumnLithologyProcessFields.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <limits>
#include <numbers>

namespace derivean::engine::test {
namespace detail::realEarth {

[[nodiscard]] constexpr bool isRealEarthSanitizerBuild() noexcept {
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

[[nodiscard]] inline glm::dvec3 offsetDirectionOnSphere(const glm::dvec3& originDirection, double radiusMeters,
                                                        double eastMeters, double northMeters) noexcept {
    const auto frame = surfaceExplorer::detail::fluvial::buildSphericalTangentFrame(originDirection, radiusMeters);
    return glm::normalize(frame.normalUnit + (eastMeters / radiusMeters) * frame.eastUnit +
                          (northMeters / radiusMeters) * frame.northUnit);
}

template <typename Evaluator>
[[nodiscard]] inline bool checkAnalyticalGradientStrictParity(const char* label, const glm::dvec3& unitDirection,
                                                              double planetRadiusMeters,
                                                              const glm::dvec2& analyticalGradient,
                                                              Evaluator&& evaluateOffsetElevation,
                                                              double maximumAllowedRelativeError = 1.0e-5) {
    constexpr double finiteDifferenceStepMeters = 0.02;
    const double eastDifference = (evaluateOffsetElevation(finiteDifferenceStepMeters, 0.0) -
                                   evaluateOffsetElevation(-finiteDifferenceStepMeters, 0.0)) /
                                  (2.0 * finiteDifferenceStepMeters);
    const double northDifference = (evaluateOffsetElevation(0.0, finiteDifferenceStepMeters) -
                                    evaluateOffsetElevation(0.0, -finiteDifferenceStepMeters)) /
                                   (2.0 * finiteDifferenceStepMeters);
    const glm::dvec2 finiteGradient{eastDifference, northDifference};
    const double magnitude = std::max(glm::length(finiteGradient), 1.0e-3);
    const double relativeError = glm::length(analyticalGradient - finiteGradient) / magnitude;
    static_cast<void>(unitDirection);
    static_cast<void>(planetRadiusMeters);
    if (!std::isfinite(relativeError) || !(relativeError < maximumAllowedRelativeError)) {
        std::fprintf(stderr,
                     "[FAIL] RealEarthGeomorphologyTests (%s): analytical vs finite-difference gradient error=%.3e "
                     "limit=%.3e analytical=(%.6f, %.6f) finite=(%.6f, %.6f)\n",
                     label, relativeError, maximumAllowedRelativeError, analyticalGradient.x, analyticalGradient.y,
                     finiteGradient.x, finiteGradient.y);
        return false;
    }
    std::printf("[real-earth-grad] %-32s error=%.2e analytical=(%+.5f, %+.5f)\n", label, relativeError,
                analyticalGradient.x, analyticalGradient.y);
    return true;
}

[[nodiscard]] inline bool checkColumnLithologyPlumbingAndInterpolation() {
    simulation::planetColumns::PlanetColumns columns{};
    columns.basaltMassKilograms = {1.0e14, 0.0, 5.0e13};
    columns.felsicMassKilograms = {1.0e14, 2.0e14, 5.0e13};
    columns.surfaceIronMassKilograms = {5.0e13, 0.0, 0.0};
    columns.crustAgeSeconds = {1.0e6 * simulation::chronology::secondsPerJulianYear,
                               300.0e6 * simulation::chronology::secondsPerJulianYear,
                               50.0e6 * simulation::chronology::secondsPerJulianYear};
    constexpr double areaSquareMeters = 1.0e10;
    columns.coarseSiliciclasticMassKilograms = {2'550.0 * 400.0 * areaSquareMeters, 0.0, 0.0};
    columns.fineSiliciclasticMassKilograms = {2'400.0 * 250.0 * areaSquareMeters, 0.0, 0.0};
    columns.crustCarbonateCarbonDioxideMassKilograms = {(2'710.0 * 180.0 * areaSquareMeters) / (100.0869 / 44.0095),
                                                        0.0, 0.0};
    columns.evaporiteThicknessMeters = {12.5, 0.0, 0.0};
    columns.sedimentLithificationFraction = {0.85, 0.15, 0.50};
    columns.maficVolcanicEdificeThicknessMeters = {2'400.0, 0.0, 0.0};
    columns.felsicVolcanicEdificeThicknessMeters = {0.0, 1'850.0, 0.0};
    columns.glacialErosionDepthMeters = {0.0, 320.0, 160.0};

    surfaceExplorer::SurfaceProcessReliefFields fields{};
    fields.valid = true;
    fields.deformation.felsicSilicateFraction = {0.5f, 1.0f, 0.5f};
    fields.deformation.crustalThicknessMeters = {35'000.0f, 40'000.0f, 35'000.0f};
    fields.cellTopographicReliefSlope = {0.01f, 0.02f, 0.01f};
    fields.cellTopographicLaplacianPerMeter = {0.0f, 0.0f, 0.0f};
    fields.cellDrainageAreaRatio = {1.0f, 1.0f, 1.0f};
    surfaceExplorer::detail::resizeColumnLithologyProcessFields(fields, 3U);
    for (std::uint32_t cellIndex = 0U; cellIndex < 3U; ++cellIndex) {
        surfaceExplorer::detail::populateColumnLithologyProcessFieldsForCell(columns, areaSquareMeters, cellIndex,
                                                                             fields);
    }

    const auto nearEqual = [](float actual, float expected, float tolerance) noexcept {
        return std::isfinite(actual) && std::abs(actual - expected) <= tolerance;
    };
    if (!nearEqual(fields.cellCoarseSiliciclasticThicknessMeters[0U], 400.0f, 1.0e-2f) ||
        !nearEqual(fields.cellFineSiliciclasticThicknessMeters[0U], 250.0f, 1.0e-2f) ||
        !nearEqual(fields.cellCarbonateThicknessMeters[0U], 180.0f, 1.0e-2f) ||
        !nearEqual(fields.cellEvaporiteThicknessMeters[0U], 12.5f, 1.0e-3f) ||
        !nearEqual(fields.cellSedimentLithificationFraction[0U], 0.85f, 1.0e-4f) ||
        !nearEqual(fields.cellMaficVolcanicEdificeThicknessMeters[0U], 2'400.0f, 1.0e-2f) ||
        !nearEqual(fields.cellFelsicVolcanicEdificeThicknessMeters[1U], 1'850.0f, 1.0e-2f) ||
        !nearEqual(fields.cellGlacialErosionDepthMeters[1U], 320.0f, 1.0e-2f) ||
        !(fields.cellBasaltFreshness[0U] > 0.99f && fields.cellBasaltFreshness[1U] < 0.01f)) {
        std::fprintf(stderr, "[FAIL] RealEarthGeomorphologyTests: lithology column-to-field conversion mismatch\n");
        return false;
    }

    const auto sample =
        surfaceExplorer::interpolateSurfaceProcessPoint(fields, {}, {0U, 1U, 2U}, {0.5, 0.25, 0.25}, false);
    if (!nearEqual(sample.coarseSiliciclasticThicknessMeters, 200.0f, 1.0e-2f) ||
        !nearEqual(sample.fineSiliciclasticThicknessMeters, 125.0f, 1.0e-2f) ||
        !nearEqual(sample.carbonateThicknessMeters, 90.0f, 1.0e-2f) ||
        !nearEqual(sample.evaporiteThicknessMeters, 6.25f, 1.0e-3f) ||
        !nearEqual(sample.sedimentLithificationFraction, 0.5875f, 1.0e-3f) ||
        !nearEqual(sample.maficVolcanicEdificeThicknessMeters, 1'200.0f, 1.0e-2f) ||
        !nearEqual(sample.felsicVolcanicEdificeThicknessMeters, 462.5f, 1.0e-2f) ||
        !nearEqual(sample.glacialErosionDepthMeters, 120.0f, 1.0e-2f)) {
        std::fprintf(stderr,
                     "[FAIL] RealEarthGeomorphologyTests: barycentric interpolation of 8 lithology fields failed\n");
        return false;
    }
    return true;
}

[[nodiscard]] inline bool checkTectonicBiotWavelengthAndStrikeAnisotropy() {
    constexpr double earthRadiusMeters = 6'371'000.0;
    const double thinScale = surfaceExplorer::detail::evaluateBiotCrustalWavelengthScale(22'000.0);
    const double thickScale = surfaceExplorer::detail::evaluateBiotCrustalWavelengthScale(58'000.0);
    if (std::abs(thinScale - 0.72) > 1.0e-9 || std::abs(thickScale - 1.37) > 1.0e-9) {
        std::fprintf(stderr, "[FAIL] RealEarthGeomorphologyTests: Biot wavelength scale bounds mismatch (%.4f, %.4f)\n",
                     thinScale, thickScale);
        return false;
    }

    const glm::dvec3 baseDirection = glm::normalize(glm::dvec3{0.58, 0.52, 0.63});
    surfaceExplorer::TectonicLandformQuery baseQuery{};
    baseQuery.unitDirection = baseDirection;
    baseQuery.planetRadiusMeters = earthRadiusMeters;
    baseQuery.planetSeed = 918273ULL;
    baseQuery.macroElevationMeters = 3'100.0;
    baseQuery.elevationAboveWaterMeters = 3'100.0;
    baseQuery.surfaceTemperatureKelvin = 268.0;
    baseQuery.processSample.felsicSilicateFraction = 0.85f;
    baseQuery.processSample.brittleDamage = 0.40f;
    baseQuery.processSample.maximumIncidentEdgeDamage = 0.45f;
    baseQuery.processSample.signedConvergencePerSecond = 8.0e-16f;
    baseQuery.processSample.macroSlopeMagnitude = 0.025f;
    baseQuery.processSample.equilibriumGlacierFraction = 0.35f;
    baseQuery.principalStrikeEast = 0.8660254;
    baseQuery.principalStrikeNorth = 0.50;
    baseQuery.principalStrikeCoherence = 0.92;
    baseQuery.scarpPolarityCrossStrike = 0.65;
    baseQuery.topographicGradientEast = -0.015;
    baseQuery.topographicGradientNorth = 0.010;

    for (const double thicknessMeters : {22'000.0, 58'000.0}) {
        surfaceExplorer::TectonicLandformQuery query = baseQuery;
        query.crustalThicknessMeters = thicknessMeters;
        // Scan briefly to land on an active massif flank with strong analytical gradient.
        surfaceExplorer::TectonicLandformQuery bestQuery = query;
        double bestSlope = -1.0;
        for (int index = 0; index < 25; ++index) {
            query.unitDirection =
                offsetDirectionOnSphere(baseDirection, earthRadiusMeters, (index % 5) * 3'200.0, (index / 5) * 3'200.0);
            const auto candidate = surfaceExplorer::evaluateTectonicMountainRelief(query);
            const double slope = glm::length(candidate.analyticalGradientEastNorth);
            if (slope > bestSlope) {
                bestSlope = slope;
                bestQuery = query;
            }
        }
        const auto centerSample = surfaceExplorer::evaluateTectonicMountainRelief(bestQuery);
        const char* label = thicknessMeters < 30'000.0 ? "tectonic-biot-thin-arc" : "tectonic-biot-thick-orogen";
        if (!(bestSlope > 0.15) ||
            !checkAnalyticalGradientStrictParity(
                label, bestQuery.unitDirection, earthRadiusMeters, centerSample.analyticalGradientEastNorth,
                [&](double eastMeters, double northMeters) {
                    auto shifted = bestQuery;
                    shifted.unitDirection =
                        offsetDirectionOnSphere(bestQuery.unitDirection, earthRadiusMeters, eastMeters, northMeters);
                    return surfaceExplorer::evaluateTectonicMountainRelief(shifted).elevationDeltaMeters;
                })) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool checkGrandCanyonDifferentialStratigraphyAndDrainage() {
    constexpr double earthRadiusMeters = 6'371'000.0;
    const glm::dvec3 plateauCenter = glm::normalize(glm::dvec3{0.61, 0.47, 0.64});

    // 1. Climate & structure drainage branching angles + lithology-controlled trunk spacing.
    surfaceExplorer::SurfaceProcessPointSample aridPlateauProcess{};
    aridPlateauProcess.coarseSiliciclasticThicknessMeters = 450.0f;
    aridPlateauProcess.fineSiliciclasticThicknessMeters = 280.0f;
    aridPlateauProcess.carbonateThicknessMeters = 220.0f;
    aridPlateauProcess.sedimentLithificationFraction = 0.90f;
    aridPlateauProcess.felsicSilicateFraction = 0.72f;
    aridPlateauProcess.brittleDamage = 0.45f;
    aridPlateauProcess.budykoAridityIndex = 4.5f;
    aridPlateauProcess.runoffDischargeCubicMetersPerSecond = 260.0f;
    aridPlateauProcess.grossPrecipitationMetersPerSecond = 3.0e-9f;
    aridPlateauProcess.macroSlopeMagnitude = 0.004f;
    aridPlateauProcess.drainageAreaRatio = 10.0f;

    surfaceExplorer::SurfaceProcessPointSample aridUnlithified{};
    surfaceExplorer::SurfaceProcessPointSample jointedPlateauProcess{};
    jointedPlateauProcess.coarseSiliciclasticThicknessMeters = 480.0f;
    jointedPlateauProcess.carbonateThicknessMeters = 240.0f;
    jointedPlateauProcess.sedimentLithificationFraction = 0.95f;
    const auto aridContext =
        surfaceExplorer::detail::fluvial::buildSedimentaryStratigraphyContext(aridUnlithified, 0.004, 0.10, 1.0, 0.0);
    const auto humidContext =
        surfaceExplorer::detail::fluvial::buildSedimentaryStratigraphyContext(aridUnlithified, 0.004, 0.10, 0.0, 1.0);
    const auto trellisContext = surfaceExplorer::detail::fluvial::buildSedimentaryStratigraphyContext(
        jointedPlateauProcess, 0.004, 0.60, 0.2, 0.5);
    surfaceExplorer::SurfaceProcessPointSample weakShaleProcess{};
    weakShaleProcess.fineSiliciclasticThicknessMeters = 320.0f;
    weakShaleProcess.sedimentLithificationFraction = 0.10f;
    const auto weakShaleContext =
        surfaceExplorer::detail::fluvial::buildSedimentaryStratigraphyContext(weakShaleProcess, 0.004, 0.20, 0.0, 0.8);

    const auto toDegrees = [](double cosineValue, double sineValue) noexcept {
        return std::atan2(sineValue, cosineValue) * (180.0 / std::numbers::pi);
    };
    const double aridDegrees = toDegrees(aridContext.confluenceCosine, aridContext.confluenceSine);
    const double humidDegrees = toDegrees(humidContext.confluenceCosine, humidContext.confluenceSine);
    const double trellisDegrees = toDegrees(trellisContext.confluenceCosine, trellisContext.confluenceSine);
    if (!(aridDegrees < 48.0) || !(humidDegrees > 69.0 && humidDegrees < 75.0) || !(trellisDegrees > 77.0) ||
        !(weakShaleContext.trunkWavelengthMetersLocal < 7'200.0) ||
        !(trellisContext.trunkWavelengthMetersLocal > 10'800.0)) {
        std::fprintf(stderr,
                     "[FAIL] RealEarthGeomorphologyTests: drainage angle/spacing mismatch "
                     "(arid=%.1f deg humid=%.1f deg trellis=%.1f deg shaleSpacing=%.0f m plateauSpacing=%.0f m)\n",
                     aridDegrees, humidDegrees, trellisDegrees, weakShaleContext.trunkWavelengthMetersLocal,
                     trellisContext.trunkWavelengthMetersLocal);
        return false;
    }

    // 2. Arid lithified Grand Canyon incision > 400 m, non-uniform strata resistance, and exact gradient parity.
    surfaceExplorer::FluvialCanyonQuery canyonQuery{};
    canyonQuery.planetRadiusMeters = earthRadiusMeters;
    canyonQuery.planetSeed = 42'777ULL;
    canyonQuery.preFluvialElevationMeters = 1'650.0;
    canyonQuery.waterSurfaceElevationMeters = 0.0;
    canyonQuery.hasNearbyWaterBaseLevel = true;
    canyonQuery.preFluvialGradientEastNorth = {0.003, -0.002};
    canyonQuery.downhillFlowEastNorth = {1.0, 0.0};
    canyonQuery.surfaceTemperatureKelvin = 295.0;
    canyonQuery.hasSurfaceHydrosphere = true;
    canyonQuery.processSample = aridPlateauProcess;

    double deepestIncisionMeters = 0.0;
    float minimumResistance = 1.0f;
    float maximumResistance = 0.0f;
    double steepestWallSlope = 0.0;
    surfaceExplorer::FluvialCanyonQuery steepestWallQuery = canyonQuery;
    for (int northIndex = -18; northIndex <= 18; ++northIndex) {
        for (int eastIndex = -18; eastIndex <= 18; ++eastIndex) {
            canyonQuery.unitDirection =
                offsetDirectionOnSphere(plateauCenter, earthRadiusMeters, eastIndex * 420.0, northIndex * 420.0);
            const auto sample = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(canyonQuery);
            deepestIncisionMeters = std::min(deepestIncisionMeters, sample.elevationDeltaMeters);
            minimumResistance = std::min(minimumResistance, sample.sedimentaryBedResistance);
            maximumResistance = std::max(maximumResistance, sample.sedimentaryBedResistance);
            const double slope = glm::length(sample.analyticalGradientEastNorth);
            if (slope > steepestWallSlope && sample.elevationDeltaMeters < -150.0) {
                steepestWallSlope = slope;
                steepestWallQuery = canyonQuery;
            }
        }
    }

    // Verify strict base-level clearance cap when rawHead is small (50 m above sea level).
    surfaceExplorer::FluvialCanyonQuery coastalCapQuery = canyonQuery;
    coastalCapQuery.preFluvialElevationMeters = 50.0;
    double minimumFinalCoastalElevation = 1.0e9;
    for (int step = -15; step <= 15; ++step) {
        coastalCapQuery.unitDirection = offsetDirectionOnSphere(plateauCenter, earthRadiusMeters, step * 450.0, 0.0);
        const auto sample = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(coastalCapQuery);
        minimumFinalCoastalElevation = std::min(
            minimumFinalCoastalElevation, coastalCapQuery.preFluvialElevationMeters + sample.elevationDeltaMeters);
    }

    // Verify non-periodic 3-scale stratigraphy variation across vertical wall heights.
    surfaceExplorer::FluvialCanyonQuery verticalProbe = steepestWallQuery;
    verticalProbe.preFluvialGradientEastNorth = {0.75, 0.0};
    float verticalMinimumResistance = 1.0f;
    float verticalMaximumResistance = 0.0f;
    double resistanceAtBase = 0.0;
    double resistanceShifted180 = 0.0;
    for (int heightStep = 0; heightStep <= 40; ++heightStep) {
        verticalProbe.preFluvialElevationMeters = 900.0 + static_cast<double>(heightStep) * 18.0;
        const auto sample = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(verticalProbe);
        verticalMinimumResistance = std::min(verticalMinimumResistance, sample.sedimentaryBedResistance);
        verticalMaximumResistance = std::max(verticalMaximumResistance, sample.sedimentaryBedResistance);
        if (heightStep == 0) {
            resistanceAtBase = sample.sedimentaryBedResistance;
        }
        if (heightStep == 10) {
            resistanceShifted180 = sample.sedimentaryBedResistance;
        }
    }

    std::printf("[real-earth-canyon] deepest=%.1f m wallSlope=%.2f resistance=[%.2f, %.2f] coastalMin=%.2f m "
                "angles(arid/humid/trellis)=(%.1f/%.1f/%.1f)deg spacing(shale/plateau)=(%.0f/%.0f)m\n",
                deepestIncisionMeters, steepestWallSlope, static_cast<double>(verticalMinimumResistance),
                static_cast<double>(verticalMaximumResistance), minimumFinalCoastalElevation, aridDegrees, humidDegrees,
                trellisDegrees, weakShaleContext.trunkWavelengthMetersLocal, trellisContext.trunkWavelengthMetersLocal);
    if (!(deepestIncisionMeters < -400.0) || !(deepestIncisionMeters > -900.0) ||
        !(minimumFinalCoastalElevation >= 0.25) || !(verticalMinimumResistance < 0.25f) ||
        !(verticalMaximumResistance > 0.75f) || std::abs(resistanceAtBase - resistanceShifted180) < 1.0e-3) {
        std::fprintf(stderr, "[FAIL] RealEarthGeomorphologyTests: Grand Canyon stratigraphy/depth invariant failed\n");
        return false;
    }

    const auto wallSample = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(steepestWallQuery);
    return checkAnalyticalGradientStrictParity(
        "grand-canyon-stratigraphy-wall", steepestWallQuery.unitDirection, earthRadiusMeters,
        wallSample.analyticalGradientEastNorth, [&](double eastMeters, double northMeters) {
            auto shifted = steepestWallQuery;
            shifted.unitDirection =
                offsetDirectionOnSphere(steepestWallQuery.unitDirection, earthRadiusMeters, eastMeters, northMeters);
            shifted.preFluvialElevationMeters = steepestWallQuery.preFluvialElevationMeters +
                                                eastMeters * steepestWallQuery.preFluvialGradientEastNorth.x +
                                                northMeters * steepestWallQuery.preFluvialGradientEastNorth.y;
            return surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(shifted).elevationDeltaMeters;
        });
}

[[nodiscard]] inline bool checkAlpineGlacialAndVolcanicReliefAndEarlyOut() {
    constexpr double earthRadiusMeters = 6'371'000.0;
    const glm::dvec3 patchOrigin = glm::normalize(glm::dvec3{0.55, 0.57, 0.61});

    // 1. Alpine cirques, arêtes, and pyramidal horns above ELA.
    surfaceExplorer::GlacialAndVolcanicReliefQuery alpineQuery{};
    alpineQuery.planetRadiusMeters = earthRadiusMeters;
    alpineQuery.planetSeed = 13579ULL;
    alpineQuery.preElevationMeters = 3'600.0;
    alpineQuery.macroBaseElevationMeters = 3'100.0;
    alpineQuery.waterSurfaceElevationMeters = 0.0;
    alpineQuery.hasNearbyWater = false;
    alpineQuery.hasAtmosphere = true;
    alpineQuery.environmentalLapseRateKelvinPerMeter = 0.0065;
    alpineQuery.surfaceTemperatureKelvin = 269.0; // ELA ~ 2,946 m -> 654 m above ELA.
    alpineQuery.preGradientEastNorth = {0.06, -0.04};
    alpineQuery.processSample.crustalThicknessMeters = 45'000.0f;
    alpineQuery.processSample.macroSlopeMagnitude = 0.06f;
    alpineQuery.processSample.equilibriumGlacierFraction = 0.70f;
    alpineQuery.processSample.glacialErosionDepthMeters = 280.0f;

    double minimumCirqueDelta = 0.0;
    double maximumHornDelta = 0.0;
    float maximumCirqueWallWeight = 0.0f;
    double bestCirqueSlope = 0.0;
    surfaceExplorer::GlacialAndVolcanicReliefQuery bestCirqueQuery = alpineQuery;
    for (int northIndex = -14; northIndex <= 14; ++northIndex) {
        for (int eastIndex = -14; eastIndex <= 14; ++eastIndex) {
            alpineQuery.unitDirection =
                offsetDirectionOnSphere(patchOrigin, earthRadiusMeters, eastIndex * 220.0, northIndex * 220.0);
            const auto sample = surfaceExplorer::evaluateGlacialAndVolcanicRelief(alpineQuery);
            minimumCirqueDelta = std::min(minimumCirqueDelta, sample.elevationDeltaMeters);
            maximumHornDelta = std::max(maximumHornDelta, sample.elevationDeltaMeters);
            maximumCirqueWallWeight = std::max(maximumCirqueWallWeight, sample.glacialCirqueWallWeight);
            const double slope = glm::length(sample.analyticalGradientEastNorth);
            if (slope > bestCirqueSlope) {
                bestCirqueSlope = slope;
                bestCirqueQuery = alpineQuery;
            }
        }
    }

    // 2. Drowned coastal fjord (below sea level) + offshore terminal moraine sill.
    surfaceExplorer::GlacialAndVolcanicReliefQuery fjordQuery{};
    fjordQuery.planetRadiusMeters = earthRadiusMeters;
    fjordQuery.planetSeed = 24680ULL;
    fjordQuery.preElevationMeters = 40.0;
    fjordQuery.macroBaseElevationMeters = 40.0;
    fjordQuery.waterSurfaceElevationMeters = 0.0;
    fjordQuery.hasNearbyWater = true;
    fjordQuery.hasAtmosphere = true;
    fjordQuery.environmentalLapseRateKelvinPerMeter = 0.0065;
    fjordQuery.surfaceTemperatureKelvin = 278.0;
    fjordQuery.preGradientEastNorth = {0.015, 0.0};
    fjordQuery.processSample.glacialErosionDepthMeters = 260.0f;
    fjordQuery.processSample.downhillFlowEast = 1.0f;
    fjordQuery.processSample.macroSlopeMagnitude = 0.02f;

    double minimumFjordElevation = 1.0e9;
    double bestFjordSlope = 0.0;
    surfaceExplorer::GlacialAndVolcanicReliefQuery bestFjordQuery = fjordQuery;
    for (int northIndex = -12; northIndex <= 12; ++northIndex) {
        for (int eastIndex = -12; eastIndex <= 12; ++eastIndex) {
            fjordQuery.unitDirection =
                offsetDirectionOnSphere(patchOrigin, earthRadiusMeters, eastIndex * 320.0, northIndex * 320.0);
            const auto sample = surfaceExplorer::evaluateGlacialAndVolcanicRelief(fjordQuery);
            minimumFjordElevation =
                std::min(minimumFjordElevation, fjordQuery.preElevationMeters + sample.elevationDeltaMeters);
            const double slope = glm::length(sample.analyticalGradientEastNorth);
            if (slope > bestFjordSlope) {
                bestFjordSlope = slope;
                bestFjordQuery = fjordQuery;
            }
        }
    }

    // 3. Deglaciated hummocky moraine plain.
    surfaceExplorer::GlacialAndVolcanicReliefQuery moraineQuery{};
    moraineQuery.planetRadiusMeters = earthRadiusMeters;
    moraineQuery.planetSeed = 11223ULL;
    moraineQuery.preElevationMeters = 180.0;
    moraineQuery.macroBaseElevationMeters = 180.0;
    moraineQuery.waterSurfaceElevationMeters = 0.0;
    moraineQuery.hasNearbyWater = true;
    moraineQuery.surfaceTemperatureKelvin = 282.0;
    moraineQuery.processSample.glacialErosionDepthMeters = 120.0f;
    moraineQuery.processSample.equilibriumGlacierFraction = 0.0f;
    moraineQuery.processSample.macroSlopeMagnitude = 0.008f;
    double minimumMoraineDelta = 0.0;
    double maximumMoraineDelta = 0.0;
    float maximumMoraineWeight = 0.0f;
    for (int step = 0; step < 36; ++step) {
        moraineQuery.unitDirection =
            offsetDirectionOnSphere(patchOrigin, earthRadiusMeters, (step % 6) * 85.0, (step / 6) * 85.0);
        const auto sample = surfaceExplorer::evaluateGlacialAndVolcanicRelief(moraineQuery);
        minimumMoraineDelta = std::min(minimumMoraineDelta, sample.elevationDeltaMeters);
        maximumMoraineDelta = std::max(maximumMoraineDelta, sample.elevationDeltaMeters);
        maximumMoraineWeight = std::max(maximumMoraineWeight, sample.glacialMoraineWeight);
    }

    // 4. Mafic shield volcano + collapsed summit caldera.
    surfaceExplorer::GlacialAndVolcanicReliefQuery shieldQuery{};
    shieldQuery.planetRadiusMeters = earthRadiusMeters;
    shieldQuery.planetSeed = 54321ULL;
    shieldQuery.preElevationMeters = 600.0;
    shieldQuery.macroBaseElevationMeters = 600.0;
    shieldQuery.surfaceTemperatureKelvin = 290.0;
    shieldQuery.processSample.maficVolcanicEdificeThicknessMeters = 2'600.0f;
    double maximumShieldDelta = 0.0;
    float maximumShieldConeWeight = 0.0f;
    float maximumShieldCalderaWeight = 0.0f;
    double bestShieldSlope = 0.0;
    surfaceExplorer::GlacialAndVolcanicReliefQuery bestShieldQuery = shieldQuery;
    for (int northIndex = -18; northIndex <= 18; ++northIndex) {
        for (int eastIndex = -18; eastIndex <= 18; ++eastIndex) {
            shieldQuery.unitDirection =
                offsetDirectionOnSphere(patchOrigin, earthRadiusMeters, eastIndex * 750.0, northIndex * 750.0);
            const auto sample = surfaceExplorer::evaluateGlacialAndVolcanicRelief(shieldQuery);
            maximumShieldDelta = std::max(maximumShieldDelta, sample.elevationDeltaMeters);
            maximumShieldConeWeight = std::max(maximumShieldConeWeight, sample.volcanicConeWeight);
            maximumShieldCalderaWeight = std::max(maximumShieldCalderaWeight, sample.volcanicCalderaWeight);
            const double slope = glm::length(sample.analyticalGradientEastNorth);
            if (slope > bestShieldSlope && sample.volcanicCalderaWeight > 0.1f) {
                bestShieldSlope = slope;
                bestShieldQuery = shieldQuery;
            }
        }
    }

    // 5. Felsic arc stratovolcano + radial barranco gullies + summit crater.
    surfaceExplorer::GlacialAndVolcanicReliefQuery stratoQuery{};
    stratoQuery.planetRadiusMeters = earthRadiusMeters;
    stratoQuery.planetSeed = 98765ULL;
    stratoQuery.preElevationMeters = 900.0;
    stratoQuery.macroBaseElevationMeters = 900.0;
    stratoQuery.surfaceTemperatureKelvin = 285.0;
    stratoQuery.processSample.felsicVolcanicEdificeThicknessMeters = 2'400.0f;
    double maximumStratoDelta = 0.0;
    double maximumStratoSlope = 0.0;
    float maximumStratoConeWeight = 0.0f;
    surfaceExplorer::GlacialAndVolcanicReliefQuery bestStratoQuery = stratoQuery;
    for (int northIndex = -18; northIndex <= 18; ++northIndex) {
        for (int eastIndex = -18; eastIndex <= 18; ++eastIndex) {
            stratoQuery.unitDirection =
                offsetDirectionOnSphere(patchOrigin, earthRadiusMeters, eastIndex * 500.0, northIndex * 500.0);
            const auto sample = surfaceExplorer::evaluateGlacialAndVolcanicRelief(stratoQuery);
            maximumStratoDelta = std::max(maximumStratoDelta, sample.elevationDeltaMeters);
            maximumStratoConeWeight = std::max(maximumStratoConeWeight, sample.volcanicConeWeight);
            const double slope = glm::length(sample.analyticalGradientEastNorth);
            if (slope > maximumStratoSlope) {
                maximumStratoSlope = slope;
                bestStratoQuery = stratoQuery;
            }
        }
    }

    // 6. Fast early-out benchmark when glacial & volcanic fields are inactive.
    surfaceExplorer::GlacialAndVolcanicReliefQuery inactiveQuery{};
    inactiveQuery.unitDirection = patchOrigin;
    inactiveQuery.planetRadiusMeters = earthRadiusMeters;
    inactiveQuery.preElevationMeters = 300.0;
    inactiveQuery.surfaceTemperatureKelvin = 290.0;
    constexpr int benchmarkIterations = 200'000;
    const auto startTime = std::chrono::steady_clock::now();
    double earlyOutChecksum = 0.0;
    bool earlyOutApplied = false;
    for (int iteration = 0; iteration < benchmarkIterations; ++iteration) {
        const auto sample = surfaceExplorer::evaluateGlacialAndVolcanicRelief(inactiveQuery);
        earlyOutChecksum += sample.elevationDeltaMeters;
        earlyOutApplied = earlyOutApplied || sample.applied;
    }
    const double earlyOutNanoseconds =
        std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - startTime).count() /
        static_cast<double>(benchmarkIterations);
    volatile double sink = earlyOutChecksum;
    static_cast<void>(sink);

    std::printf("[real-earth-glacial-volcanic] cirqueMin=%.1f m hornMax=%.1f m cirqueWall=%.2f fjordMin=%.1f m "
                "moraineSpan=%.1f m shieldMax=%.1f m calderaW=%.2f stratoMax=%.1f m stratoSlope=%.1f deg "
                "earlyOut=%.2f ns\n",
                minimumCirqueDelta, maximumHornDelta, static_cast<double>(maximumCirqueWallWeight),
                minimumFjordElevation, maximumMoraineDelta - minimumMoraineDelta, maximumShieldDelta,
                static_cast<double>(maximumShieldCalderaWeight), maximumStratoDelta,
                std::atan(maximumStratoSlope) * (180.0 / std::numbers::pi), earlyOutNanoseconds);

    if (!(minimumCirqueDelta < -120.0) || !(maximumCirqueWallWeight > 0.40f) || !(minimumFjordElevation < -100.0) ||
        !(maximumMoraineDelta - minimumMoraineDelta > 6.0) || !(maximumMoraineWeight > 0.50f) ||
        !(maximumShieldDelta > 150.0) || !(maximumShieldConeWeight > 0.40f) || !(maximumShieldCalderaWeight > 0.40f) ||
        !(maximumStratoDelta > 350.0) || !(maximumStratoConeWeight > 0.50f) || !(maximumStratoSlope > 0.30) ||
        earlyOutApplied || earlyOutChecksum != 0.0 || (!isRealEarthSanitizerBuild() && !(earlyOutNanoseconds < 10.0))) {
        std::fprintf(stderr, "[FAIL] RealEarthGeomorphologyTests: glacial/volcanic morphology or early-out failed\n");
        return false;
    }

    const auto verifyGlacialVolcanicGradient = [&](const char* label,
                                                   const surfaceExplorer::GlacialAndVolcanicReliefQuery& query) {
        const auto center = surfaceExplorer::evaluateGlacialAndVolcanicRelief(query);
        return checkAnalyticalGradientStrictParity(
            label, query.unitDirection, earthRadiusMeters, center.analyticalGradientEastNorth,
            [&](double eastMeters, double northMeters) {
                auto shifted = query;
                shifted.unitDirection =
                    offsetDirectionOnSphere(query.unitDirection, earthRadiusMeters, eastMeters, northMeters);
                shifted.preElevationMeters = query.preElevationMeters + eastMeters * query.preGradientEastNorth.x +
                                             northMeters * query.preGradientEastNorth.y;
                return surfaceExplorer::evaluateGlacialAndVolcanicRelief(shifted).elevationDeltaMeters;
            });
    };
    return verifyGlacialVolcanicGradient("alpine-cirque-arete-horn", bestCirqueQuery) &&
           verifyGlacialVolcanicGradient("drowned-coastal-fjord", bestFjordQuery) &&
           verifyGlacialVolcanicGradient("mafic-shield-caldera", bestShieldQuery) &&
           verifyGlacialVolcanicGradient("felsic-stratovolcano", bestStratoQuery);
}

[[nodiscard]] inline bool checkUsgsMineralOpticsAndSeaCliffFix() {
    surfaceExplorer::GeologicalSurfaceOpticsQuery baseCliffQuery{};
    baseCliffQuery.surfaceDirectionUnit = glm::normalize(glm::dvec3{0.6, 0.5, 0.62});
    baseCliffQuery.planetSeed = 42U;
    baseCliffQuery.localElevationMeters = 45.0;
    baseCliffQuery.macroBaseElevationMeters = 45.0;
    baseCliffQuery.seaLevelElevationMeters = 0.0;
    baseCliffQuery.surfaceTemperatureKelvin = 286.0;
    baseCliffQuery.localSlopeMagnitudeOverride = 1.4;
    baseCliffQuery.hasAtmosphere = true;
    baseCliffQuery.hasSurfaceHydrosphere = true;
    baseCliffQuery.hasNearbyWetBasin = true;
    baseCliffQuery.heightAboveWaterlineMeters = 18.0;
    baseCliffQuery.landform.seaCliffExposureWeight = 1.0f;
    baseCliffQuery.landform.exposedBedrockBoost = 0.95f;
    baseCliffQuery.landform.applied = true;

    // 1. Carbonate chalk/limestone sea cliff (White Cliffs of Dover): must stay bright (> 0.45 linear sRGB!).
    auto carbonateCliffQuery = baseCliffQuery;
    carbonateCliffQuery.process.felsicSilicateFraction = 0.75f;
    carbonateCliffQuery.process.carbonateThicknessMeters = 420.0f;
    carbonateCliffQuery.process.sedimentLithificationFraction = 0.92f;
    carbonateCliffQuery.process.budykoAridityIndex = 0.90f;
    carbonateCliffQuery.landform.sedimentaryBedResistance = 0.85f;
    const auto carbonateCliff = surfaceExplorer::evaluateGeologicalSurfaceOptics(carbonateCliffQuery);

    // 2. Arid oxidized redbed sandstone sea cliff (Algarve): warm ochre-red.
    auto redSandstoneCliffQuery = baseCliffQuery;
    redSandstoneCliffQuery.process.felsicSilicateFraction = 0.72f;
    redSandstoneCliffQuery.process.coarseSiliciclasticThicknessMeters = 420.0f;
    redSandstoneCliffQuery.process.sedimentLithificationFraction = 0.90f;
    redSandstoneCliffQuery.process.budykoAridityIndex = 3.8f;
    redSandstoneCliffQuery.process.surfaceIronMassFraction = 0.08f;
    redSandstoneCliffQuery.landform.sedimentaryBedResistance = 0.85f;
    const auto redSandstoneCliff = surfaceExplorer::evaluateGeologicalSurfaceOptics(redSandstoneCliffQuery);

    // 3. Basalt sea cliff (Iceland / Hawaii): stays dark volcanic charcoal (< 0.12).
    auto basaltCliffQuery = baseCliffQuery;
    basaltCliffQuery.process.felsicSilicateFraction = 0.04f;
    basaltCliffQuery.process.basaltFreshness = 0.85f;
    const auto basaltCliff = surfaceExplorer::evaluateGeologicalSurfaceOptics(basaltCliffQuery);

    // 4. Evaporite salt playa: bright salt flat (> 0.65 linear sRGB).
    surfaceExplorer::GeologicalSurfaceOpticsQuery playaQuery{};
    playaQuery.surfaceDirectionUnit = baseCliffQuery.surfaceDirectionUnit;
    playaQuery.planetSeed = 42U;
    playaQuery.localElevationMeters = 420.0;
    playaQuery.macroBaseElevationMeters = 420.0;
    playaQuery.surfaceTemperatureKelvin = 302.0;
    playaQuery.localSlopeMagnitudeOverride = 0.005;
    playaQuery.hasAtmosphere = true;
    playaQuery.hasSurfaceHydrosphere = true;
    playaQuery.process.felsicSilicateFraction = 0.70f;
    playaQuery.process.budykoAridityIndex = 8.0f;
    playaQuery.process.closedBasinEvaporiteIndex = 0.95f;
    playaQuery.process.evaporiteThicknessMeters = 10.0f;
    const auto evaporitePlaya = surfaceExplorer::evaluateGeologicalSurfaceOptics(playaQuery);

    // 5. Grand Canyon strata synchronization: resistant sandstone caprock (R=0.90) vs weak shale (R=0.10).
    auto strataBaseQuery = redSandstoneCliffQuery;
    strataBaseQuery.hasNearbyWetBasin = false;
    strataBaseQuery.heightAboveWaterlineMeters = 900.0;
    strataBaseQuery.landform.seaCliffExposureWeight = 0.0f;
    strataBaseQuery.landform.canyonWallExposure = 0.95f;
    strataBaseQuery.process.coarseSiliciclasticThicknessMeters = 320.0f;
    strataBaseQuery.process.fineSiliciclasticThicknessMeters = 320.0f;
    strataBaseQuery.process.budykoAridityIndex = 1.2f;
    auto caprockQuery = strataBaseQuery;
    caprockQuery.landform.sedimentaryBedResistance = 0.90f;
    auto shaleQuery = strataBaseQuery;
    shaleQuery.landform.sedimentaryBedResistance = 0.10f;
    const auto caprockOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(caprockQuery);
    const auto shaleOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(shaleQuery);

    std::printf(
        "[real-earth-optics] chalkCliff=(%.3f,%.3f,%.3f) redSandCliff=(%.3f,%.3f,%.3f) "
        "basaltCliff=(%.3f,%.3f,%.3f) playa=(%.3f,%.3f,%.3f) caprockVsShale=%.3f\n",
        static_cast<double>(carbonateCliff.matteAlbedoRgb.r), static_cast<double>(carbonateCliff.matteAlbedoRgb.g),
        static_cast<double>(carbonateCliff.matteAlbedoRgb.b), static_cast<double>(redSandstoneCliff.matteAlbedoRgb.r),
        static_cast<double>(redSandstoneCliff.matteAlbedoRgb.g),
        static_cast<double>(redSandstoneCliff.matteAlbedoRgb.b), static_cast<double>(basaltCliff.matteAlbedoRgb.r),
        static_cast<double>(basaltCliff.matteAlbedoRgb.g), static_cast<double>(basaltCliff.matteAlbedoRgb.b),
        static_cast<double>(evaporitePlaya.matteAlbedoRgb.r), static_cast<double>(evaporitePlaya.matteAlbedoRgb.g),
        static_cast<double>(evaporitePlaya.matteAlbedoRgb.b),
        static_cast<double>(glm::length(caprockOptics.matteAlbedoRgb - shaleOptics.matteAlbedoRgb)));

    if (!(carbonateCliff.matteAlbedoRgb.r > 0.45f && carbonateCliff.matteAlbedoRgb.g > 0.45f &&
          carbonateCliff.matteAlbedoRgb.b > 0.45f) ||
        !(redSandstoneCliff.matteAlbedoRgb.r > 0.25f &&
          redSandstoneCliff.matteAlbedoRgb.r > redSandstoneCliff.matteAlbedoRgb.b * 1.4f) ||
        !(basaltCliff.matteAlbedoRgb.r < 0.12f && basaltCliff.matteAlbedoRgb.g < 0.12f &&
          basaltCliff.matteAlbedoRgb.b < 0.12f) ||
        !(evaporitePlaya.matteAlbedoRgb.r > 0.65f && evaporitePlaya.matteAlbedoRgb.g > 0.65f &&
          evaporitePlaya.matteAlbedoRgb.b > 0.65f) ||
        !(glm::length(caprockOptics.matteAlbedoRgb - shaleOptics.matteAlbedoRgb) > 0.04f) ||
        !(caprockOptics.matteAlbedoRgb.r > shaleOptics.matteAlbedoRgb.r)) {
        std::fprintf(stderr, "[FAIL] RealEarthGeomorphologyTests: USGS v7 optics / sea-cliff invariants failed\n");
        return false;
    }
    return true;
}

[[nodiscard]] inline bool checkChunkGeologicalStructurePackingInvariants() {
    static_assert(render::world::heightfieldSurfaceChunkDrawWords == 239U,
                  "Heightfield chunk draw word count must remain strictly 239U (zero extra GPU bytes).");
    using namespace render::world;

    const UnpackedSurfaceChunkGeologicalStructure sampleInput{
        .strikeEastSouthChart = {0.6f, 0.8f},
        .sedimentaryBeddingWeight = 0.78f,
        .columnarBasaltWeight = 0.24f,
        .metamorphicFoliationWeight = 0.56f,
        .evaporitePolygonsWeight = 0.91f,
        .strikeCoherence = 0.835f,
        .beddingDipRadians = 0.73f,
    };
    const glm::vec4 packed = packSurfaceChunkGeologicalStructureWord(sampleInput);
    const std::uint32_t fabricBits = std::bit_cast<std::uint32_t>(packed.z);
    const std::uint32_t coherenceDipBits = std::bit_cast<std::uint32_t>(packed.w);
    if (!std::isfinite(packed.x) || !std::isfinite(packed.y) || !std::isfinite(packed.z) || !std::isfinite(packed.w) ||
        (fabricBits & 0x60000000U) != safeGeologicalStructureExponentTagBits ||
        (coherenceDipBits & 0x60000000U) != safeGeologicalStructureExponentTagBits) {
        std::fprintf(stderr, "[FAIL] RealEarthGeomorphologyTests: packed Word 1 violated safe-float bit tag\n");
        return false;
    }

    const auto unpacked = unpackSurfaceChunkGeologicalStructureWord(packed);
    constexpr float sixBitTolerance = 0.51f / 63.0f;
    constexpr float twelveBitTolerance = 0.51f / 4095.0f;
    if (std::abs(unpacked.strikeEastSouthChart.x - 0.6f) > 1.0e-5f ||
        std::abs(unpacked.strikeEastSouthChart.y - 0.8f) > 1.0e-5f ||
        std::abs(unpacked.sedimentaryBeddingWeight - sampleInput.sedimentaryBeddingWeight) > sixBitTolerance ||
        std::abs(unpacked.columnarBasaltWeight - sampleInput.columnarBasaltWeight) > sixBitTolerance ||
        std::abs(unpacked.metamorphicFoliationWeight - sampleInput.metamorphicFoliationWeight) > sixBitTolerance ||
        std::abs(unpacked.evaporitePolygonsWeight - sampleInput.evaporitePolygonsWeight) > sixBitTolerance ||
        std::abs(unpacked.strikeCoherence - sampleInput.strikeCoherence) > twelveBitTolerance ||
        std::abs(unpacked.beddingDipRadians - sampleInput.beddingDipRadians) >
            twelveBitTolerance * static_cast<float>(0.5 * std::numbers::pi)) {
        std::fprintf(stderr, "[FAIL] RealEarthGeomorphologyTests: Word 1 pack/unpack roundtrip exceeded tolerance\n");
        return false;
    }

    // Verify 180-degree nematic strike canonicalization and shortest-arc blending across 0/180 deg seam.
    auto negatedInput = sampleInput;
    negatedInput.strikeEastSouthChart = -sampleInput.strikeEastSouthChart;
    const glm::vec4 packedNegated = packSurfaceChunkGeologicalStructureWord(negatedInput);
    if (packedNegated != packed) {
        std::fprintf(stderr, "[FAIL] RealEarthGeomorphologyTests: nematic strike canonicalization failed\n");
        return false;
    }
    const glm::vec4 seamFirst = packSurfaceChunkGeologicalStructureWord({.strikeEastSouthChart = {0.98f, 0.20f}});
    const glm::vec4 seamSecond = packSurfaceChunkGeologicalStructureWord({.strikeEastSouthChart = {-0.98f, 0.20f}});
    const auto midpoint =
        unpackSurfaceChunkGeologicalStructureWord(blendPackedGeologicalStructureWords(seamFirst, seamSecond, 0.5f));
    if (std::abs(midpoint.strikeEastSouthChart.x) < 0.99f || std::abs(midpoint.strikeEastSouthChart.y) > 0.05f) {
        std::fprintf(stderr, "[FAIL] RealEarthGeomorphologyTests: nematic strike blend took long arc (%.3f, %.3f)\n",
                     static_cast<double>(midpoint.strikeEastSouthChart.x),
                     static_cast<double>(midpoint.strikeEastSouthChart.y));
        return false;
    }

    // Verify non-finite and degenerate inputs sanitize cleanly into safe normal floats.
    const float quietNan = std::numeric_limits<float>::quiet_NaN();
    const glm::vec4 sanitized = packSurfaceChunkGeologicalStructureWord({
        .strikeEastSouthChart = {0.0f, 0.0f},
        .sedimentaryBeddingWeight = quietNan,
        .columnarBasaltWeight = -5.0f,
        .metamorphicFoliationWeight = 9.0f,
        .evaporitePolygonsWeight = std::numeric_limits<float>::infinity(),
        .strikeCoherence = quietNan,
        .beddingDipRadians = 100.0f,
    });
    const auto unpackedSanitized = unpackSurfaceChunkGeologicalStructureWord(sanitized);
    if (!std::isfinite(sanitized.x) || !std::isfinite(sanitized.y) || !std::isfinite(sanitized.z) ||
        !std::isfinite(sanitized.w) || unpackedSanitized.sedimentaryBeddingWeight != 0.0f ||
        unpackedSanitized.columnarBasaltWeight != 0.0f || unpackedSanitized.metamorphicFoliationWeight != 1.0f ||
        unpackedSanitized.evaporitePolygonsWeight != 0.0f) {
        std::fprintf(stderr, "[FAIL] RealEarthGeomorphologyTests: non-finite sanitization failed\n");
        return false;
    }
    return true;
}

} // namespace detail::realEarth

[[nodiscard]] inline bool runRealEarthGeomorphologyTests() {
    return detail::realEarth::checkColumnLithologyPlumbingAndInterpolation() &&
           detail::realEarth::checkTectonicBiotWavelengthAndStrikeAnisotropy() &&
           detail::realEarth::checkGrandCanyonDifferentialStratigraphyAndDrainage() &&
           detail::realEarth::checkAlpineGlacialAndVolcanicReliefAndEarlyOut() &&
           detail::realEarth::checkUsgsMineralOpticsAndSeaCliffFix() &&
           detail::realEarth::checkChunkGeologicalStructurePackingInvariants();
}

} // namespace derivean::engine::test
