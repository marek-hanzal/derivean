// Cohesive Real-Earth geomorphology, lithology plumbing, Biot folding, Grand Canyon stratigraphy, alpine glacial &
// volcanic morphology, continuity/taper, and USGS mineral + groundcover + reef optics regression suite (1,265 lines).
#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-relief/fn/EvaluateFluvialCanyonAndTalusRelief.hpp"
#include "surface-relief/fn/EvaluateGeologicalSurfaceOptics.hpp"
#include "surface-relief/fn/EvaluateGlacialAndVolcanicRelief.hpp"
#include "surface-relief/fn/EvaluateMultiscaleLandformRelief.hpp"
#include "surface-relief/fn/EvaluateTectonicMountainRelief.hpp"
#include "surface-relief/fn/InternalSedimentaryStratigraphyProfile.hpp"
#include "surface-relief/fn/InternalTectonicReliefComponents.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/fn/PopulateColumnLithologyProcessFields.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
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
    std::printf("[real-earth-gradient] %-32s error=%.2e analytical=(%+.5f, %+.5f)\n", label, relativeError,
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
                                                        0.0,
                                                        (2'710.0 * 40.0 * areaSquareMeters) / (100.0869 / 44.0095)};
    columns.biogenicCarbonateCarbonDioxideMassKilograms = {(2'710.0 * 60.0 * areaSquareMeters) / (100.0869 / 44.0095),
                                                           0.0,
                                                           (2'710.0 * 20.0 * areaSquareMeters) / (100.0869 / 44.0095)};
    columns.evaporiteThicknessMeters = {12.5, 0.0, 0.0};
    columns.sedimentLithificationFraction = {0.85, 0.15, 0.50};
    columns.maficVolcanicEdificeThicknessMeters = {2'400.0, 0.0, 0.0};
    columns.felsicVolcanicEdificeThicknessMeters = {0.0, 1'850.0, 0.0};
    columns.glacialErosionDepthMeters = {0.0, 320.0, 160.0};
    columns.soilRegolithMassKilograms = {0.0, 1'450.0 * 1.2 * areaSquareMeters, 1'450.0 * 0.4 * areaSquareMeters};
    columns.vegetationCarbonMassKilograms = {0.0, 12.0 * areaSquareMeters, 4.0 * areaSquareMeters};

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
        !nearEqual(fields.cellBiogenicCarbonateThicknessMeters[0U], 60.0f, 1.0e-2f) ||
        !nearEqual(fields.cellBiogenicCarbonateThicknessMeters[2U], 20.0f, 1.0e-2f) ||
        !nearEqual(fields.cellEvaporiteThicknessMeters[0U], 12.5f, 1.0e-3f) ||
        !nearEqual(fields.cellSedimentLithificationFraction[0U], 0.85f, 1.0e-4f) ||
        !nearEqual(fields.cellMaficVolcanicEdificeThicknessMeters[0U], 2'400.0f, 1.0e-2f) ||
        !nearEqual(fields.cellFelsicVolcanicEdificeThicknessMeters[1U], 1'850.0f, 1.0e-2f) ||
        !nearEqual(fields.cellGlacialErosionDepthMeters[1U], 320.0f, 1.0e-2f) ||
        !nearEqual(fields.cellSoilThicknessMeters[1U], 1.2f, 1.0e-3f) ||
        !nearEqual(fields.cellVegetationBiomassKilogramsPerSquareMeter[1U], 12.0f, 1.0e-3f) ||
        !(fields.cellBasaltFreshness[0U] > 0.99f && fields.cellBasaltFreshness[1U] < 0.01f)) {
        std::fprintf(stderr, "[FAIL] RealEarthGeomorphologyTests: lithology column-to-field conversion mismatch\n");
        return false;
    }

    const auto sample =
        surfaceExplorer::interpolateSurfaceProcessPoint(fields, {}, {0U, 1U, 2U}, {0.5, 0.25, 0.25}, false);
    if (!nearEqual(sample.coarseSiliciclasticThicknessMeters, 200.0f, 1.0e-2f) ||
        !nearEqual(sample.fineSiliciclasticThicknessMeters, 125.0f, 1.0e-2f) ||
        !nearEqual(sample.carbonateThicknessMeters, 100.0f, 1.0e-2f) ||
        !nearEqual(sample.biogenicCarbonateThicknessMeters, 35.0f, 1.0e-2f) ||
        !nearEqual(sample.evaporiteThicknessMeters, 6.25f, 1.0e-3f) ||
        !nearEqual(sample.sedimentLithificationFraction, 0.5875f, 1.0e-3f) ||
        !nearEqual(sample.maficVolcanicEdificeThicknessMeters, 1'200.0f, 1.0e-2f) ||
        !nearEqual(sample.felsicVolcanicEdificeThicknessMeters, 462.5f, 1.0e-2f) ||
        !nearEqual(sample.glacialErosionDepthMeters, 120.0f, 1.0e-2f) ||
        !nearEqual(sample.soilThicknessMeters, 0.4f, 1.0e-3f) ||
        !nearEqual(sample.vegetationBiomassKilogramsPerSquareMeter, 4.0f, 1.0e-3f)) {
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

    // 1. Alpine cirques localized near the ELA bench (+154 m) and towering arêtes/pyramidal horns on high peaks (+804 m
    // above ELA with zero swiss-cheese bowl pitting).
    surfaceExplorer::GlacialAndVolcanicReliefQuery alpineQuery{};
    alpineQuery.planetRadiusMeters = earthRadiusMeters;
    alpineQuery.planetSeed = 13579ULL;
    alpineQuery.preElevationMeters = 3'100.0;
    alpineQuery.macroBaseElevationMeters = 3'100.0;
    alpineQuery.waterSurfaceElevationMeters = 0.0;
    alpineQuery.environmentalLapseRateKelvinPerMeter = 0.0065;
    alpineQuery.surfaceTemperatureKelvin = 269.0; // ELA ~ 2,946 m -> +154 m cirque bench band.
    alpineQuery.preGradientEastNorth = {0.06, -0.04};
    alpineQuery.processSample.crustalThicknessMeters = 45'000.0f;
    alpineQuery.processSample.macroSlopeMagnitude = 0.06f;
    alpineQuery.processSample.equilibriumGlacierFraction = 0.70f;
    alpineQuery.processSample.glacialErosionDepthMeters = 280.0f;

    double minimumCirqueDelta = 0.0;
    float maximumCirqueWallWeight = 0.0f;
    double bestCirqueSlope = 0.0;
    surfaceExplorer::GlacialAndVolcanicReliefQuery bestCirqueQuery = alpineQuery;
    double minimumHighPeakDelta = 0.0;
    double maximumHornDelta = 0.0;
    double bestHornSlope = 0.0;
    surfaceExplorer::GlacialAndVolcanicReliefQuery highPeakQuery = alpineQuery;
    highPeakQuery.preElevationMeters = 3'750.0; // +804 m above ELA -> cirqueFloorBand == 0.0, pure arêtes & horns.
    surfaceExplorer::GlacialAndVolcanicReliefQuery bestHornQuery = highPeakQuery;
    for (int northIndex = -14; northIndex <= 14; ++northIndex) {
        for (int eastIndex = -14; eastIndex <= 14; ++eastIndex) {
            const glm::dvec3 direction =
                offsetDirectionOnSphere(patchOrigin, earthRadiusMeters, eastIndex * 360.0, northIndex * 360.0);
            alpineQuery.unitDirection = direction;
            const auto sample = surfaceExplorer::evaluateGlacialAndVolcanicRelief(alpineQuery);
            minimumCirqueDelta = std::min(minimumCirqueDelta, sample.elevationDeltaMeters);
            maximumCirqueWallWeight = std::max(maximumCirqueWallWeight, sample.glacialCirqueWallWeight);
            const double slope = glm::length(sample.analyticalGradientEastNorth);
            if (slope > bestCirqueSlope) {
                bestCirqueSlope = slope;
                bestCirqueQuery = alpineQuery;
            }
            highPeakQuery.unitDirection = direction;
            const auto highPeakSample = surfaceExplorer::evaluateGlacialAndVolcanicRelief(highPeakQuery);
            minimumHighPeakDelta = std::min(minimumHighPeakDelta, highPeakSample.elevationDeltaMeters);
            maximumHornDelta = std::max(maximumHornDelta, highPeakSample.elevationDeltaMeters);
            const double hornSlope = glm::length(highPeakSample.analyticalGradientEastNorth);
            if (hornSlope > bestHornSlope) {
                bestHornSlope = hornSlope;
                bestHornQuery = highPeakQuery;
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
    fjordQuery.wetWeightSum = 0.50;
    fjordQuery.wetDomainWeight = 1.0;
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

    // 3. Deglaciated gentle inland plain: isotropic Quintic hummocky moraine Perlin noise is purged (exact 0.0 m).
    surfaceExplorer::GlacialAndVolcanicReliefQuery moraineQuery{};
    moraineQuery.planetRadiusMeters = earthRadiusMeters;
    moraineQuery.planetSeed = 11223ULL;
    moraineQuery.preElevationMeters = 180.0;
    moraineQuery.macroBaseElevationMeters = 180.0;
    moraineQuery.waterSurfaceElevationMeters = 0.0;
    moraineQuery.wetWeightSum = 0.0;
    moraineQuery.wetDomainWeight = 0.0;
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

    // 4. Sparse macro-spaced mafic shield complexes (95 km spacing, sparse occupancy, tectonic elongation, caldera).
    surfaceExplorer::GlacialAndVolcanicReliefQuery shieldQuery{};
    shieldQuery.planetRadiusMeters = earthRadiusMeters;
    shieldQuery.planetSeed = 54321ULL;
    shieldQuery.preElevationMeters = 600.0;
    shieldQuery.macroBaseElevationMeters = 600.0;
    shieldQuery.surfaceTemperatureKelvin = 290.0;
    shieldQuery.processSample.maficVolcanicEdificeThicknessMeters = 2'600.0f;
    shieldQuery.processSample.brittleDamage = 0.45f;
    shieldQuery.processSample.principalStrikeEast = 0.8660254f;
    shieldQuery.processSample.principalStrikeNorth = 0.50f;
    shieldQuery.processSample.principalStrikeCoherence = 0.90f;
    shieldQuery.processSample.topographicGradientEast = -0.020f;
    shieldQuery.processSample.topographicGradientNorth = 0.010f;
    int shieldActiveCoarseSamples = 0;
    int shieldTotalCoarseSamples = 0;
    float bestCoarseShieldWeight = 0.0f;
    glm::dvec3 bestCoarseShieldDirection = patchOrigin;
    for (int northIndex = -20; northIndex <= 20; ++northIndex) {
        for (int eastIndex = -20; eastIndex <= 20; ++eastIndex) {
            shieldQuery.unitDirection =
                offsetDirectionOnSphere(patchOrigin, earthRadiusMeters, eastIndex * 14'000.0, northIndex * 14'000.0);
            const auto sample = surfaceExplorer::evaluateConstructiveVolcanicRelief(shieldQuery);
            ++shieldTotalCoarseSamples;
            if (sample.volcanicConeWeight > 0.05f) {
                ++shieldActiveCoarseSamples;
            }
            if (sample.volcanicConeWeight > bestCoarseShieldWeight) {
                bestCoarseShieldWeight = sample.volcanicConeWeight;
                bestCoarseShieldDirection = shieldQuery.unitDirection;
            }
        }
    }
    const double shieldOccupiedFraction =
        static_cast<double>(shieldActiveCoarseSamples) / static_cast<double>(std::max(shieldTotalCoarseSamples, 1));
    double maximumShieldDelta = 0.0;
    float maximumShieldConeWeight = 0.0f;
    float maximumShieldCalderaWeight = 0.0f;
    double bestShieldSlope = 0.0;
    double bestShieldFlankSlope = 0.0;
    glm::dvec3 shieldCenterDirection = bestCoarseShieldDirection;
    glm::dvec3 shieldCalderaDirection = bestCoarseShieldDirection;
    surfaceExplorer::GlacialAndVolcanicReliefQuery bestShieldQuery = shieldQuery;
    surfaceExplorer::GlacialAndVolcanicReliefQuery bestShieldFlankQuery = shieldQuery;
    for (int northIndex = -16; northIndex <= 16; ++northIndex) {
        for (int eastIndex = -16; eastIndex <= 16; ++eastIndex) {
            shieldQuery.unitDirection = offsetDirectionOnSphere(bestCoarseShieldDirection, earthRadiusMeters,
                                                                eastIndex * 1'600.0, northIndex * 1'600.0);
            const auto sample = surfaceExplorer::evaluateConstructiveVolcanicRelief(shieldQuery);
            maximumShieldDelta = std::max(maximumShieldDelta, sample.elevationDeltaMeters);
            if (sample.volcanicConeWeight > maximumShieldConeWeight) {
                maximumShieldConeWeight = sample.volcanicConeWeight;
                shieldCenterDirection = shieldQuery.unitDirection;
            }
            if (sample.volcanicCalderaWeight > maximumShieldCalderaWeight) {
                maximumShieldCalderaWeight = sample.volcanicCalderaWeight;
                shieldCalderaDirection = shieldQuery.unitDirection;
            }
            const double slope = glm::length(sample.analyticalGradientEastNorth);
            if (slope > bestShieldSlope && sample.volcanicCalderaWeight > 0.1f) {
                bestShieldSlope = slope;
                bestShieldQuery = shieldQuery;
            }
            if (slope > bestShieldFlankSlope && sample.volcanicConeWeight > 0.15f &&
                sample.volcanicCalderaWeight < 0.05f) {
                bestShieldFlankSlope = slope;
                bestShieldFlankQuery = shieldQuery;
            }
        }
    }
    const glm::dvec3 fineCalderaOrigin =
        maximumShieldCalderaWeight > 0.0f ? shieldCalderaDirection : shieldCenterDirection;
    for (int northIndex = -10; northIndex <= 10; ++northIndex) {
        for (int eastIndex = -10; eastIndex <= 10; ++eastIndex) {
            shieldQuery.unitDirection =
                offsetDirectionOnSphere(fineCalderaOrigin, earthRadiusMeters, eastIndex * 250.0, northIndex * 250.0);
            const auto sample = surfaceExplorer::evaluateConstructiveVolcanicRelief(shieldQuery);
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

    // 5. Sparse macro-spaced felsic arc stratovolcanoes (72 km spacing, strike elongation, gravitational sector
    //    collapse horseshoe breach, radial barranco gullies, and summit crater).
    surfaceExplorer::GlacialAndVolcanicReliefQuery stratovolcanoQuery{};
    stratovolcanoQuery.planetRadiusMeters = earthRadiusMeters;
    stratovolcanoQuery.planetSeed = 98765ULL;
    stratovolcanoQuery.preElevationMeters = 900.0;
    stratovolcanoQuery.macroBaseElevationMeters = 900.0;
    stratovolcanoQuery.surfaceTemperatureKelvin = 285.0;
    stratovolcanoQuery.processSample.felsicVolcanicEdificeThicknessMeters = 2'400.0f;
    stratovolcanoQuery.processSample.brittleDamage = 0.55f;
    stratovolcanoQuery.processSample.signedConvergencePerSecond = 8.0e-16f;
    stratovolcanoQuery.processSample.principalStrikeEast = 0.8660254f;
    stratovolcanoQuery.processSample.principalStrikeNorth = 0.50f;
    stratovolcanoQuery.processSample.principalStrikeCoherence = 0.92f;
    stratovolcanoQuery.processSample.topographicGradientEast = -0.025f;
    stratovolcanoQuery.processSample.topographicGradientNorth = 0.015f;
    int stratovolcanoActiveCoarseSamples = 0;
    int stratovolcanoTotalCoarseSamples = 0;
    float bestCoarseStratovolcanoWeight = 0.0f;
    glm::dvec3 bestCoarseStratovolcanoDirection = patchOrigin;
    for (int northIndex = -22; northIndex <= 22; ++northIndex) {
        for (int eastIndex = -22; eastIndex <= 22; ++eastIndex) {
            stratovolcanoQuery.unitDirection =
                offsetDirectionOnSphere(patchOrigin, earthRadiusMeters, eastIndex * 9'000.0, northIndex * 9'000.0);
            const auto sample = surfaceExplorer::evaluateConstructiveVolcanicRelief(stratovolcanoQuery);
            ++stratovolcanoTotalCoarseSamples;
            if (sample.volcanicConeWeight > 0.05f) {
                ++stratovolcanoActiveCoarseSamples;
            }
            if (sample.volcanicConeWeight > bestCoarseStratovolcanoWeight) {
                bestCoarseStratovolcanoWeight = sample.volcanicConeWeight;
                bestCoarseStratovolcanoDirection = stratovolcanoQuery.unitDirection;
            }
        }
    }
    const double stratovolcanoOccupiedFraction = static_cast<double>(stratovolcanoActiveCoarseSamples) /
                                                 static_cast<double>(std::max(stratovolcanoTotalCoarseSamples, 1));
    double maximumStratovolcanoDelta = 0.0;
    double maximumStratovolcanoSlope = 0.0;
    float maximumStratovolcanoConeWeight = 0.0f;
    glm::dvec3 stratovolcanoCenterDirection = bestCoarseStratovolcanoDirection;
    surfaceExplorer::GlacialAndVolcanicReliefQuery bestStratovolcanoQuery = stratovolcanoQuery;
    for (int northIndex = -14; northIndex <= 14; ++northIndex) {
        for (int eastIndex = -14; eastIndex <= 14; ++eastIndex) {
            stratovolcanoQuery.unitDirection = offsetDirectionOnSphere(
                bestCoarseStratovolcanoDirection, earthRadiusMeters, eastIndex * 1'000.0, northIndex * 1'000.0);
            const auto sample = surfaceExplorer::evaluateConstructiveVolcanicRelief(stratovolcanoQuery);
            if (sample.volcanicConeWeight > maximumStratovolcanoConeWeight) {
                maximumStratovolcanoConeWeight = sample.volcanicConeWeight;
                stratovolcanoCenterDirection = stratovolcanoQuery.unitDirection;
            }
        }
    }
    glm::dvec3 refinedStratovolcanoCenter = stratovolcanoCenterDirection;
    float refinedPeakConeWeight = 0.0f;
    for (int northIndex = -12; northIndex <= 12; ++northIndex) {
        for (int eastIndex = -12; eastIndex <= 12; ++eastIndex) {
            stratovolcanoQuery.unitDirection = offsetDirectionOnSphere(stratovolcanoCenterDirection, earthRadiusMeters,
                                                                       eastIndex * 200.0, northIndex * 200.0);
            const auto sample = surfaceExplorer::evaluateConstructiveVolcanicRelief(stratovolcanoQuery);
            maximumStratovolcanoDelta = std::max(maximumStratovolcanoDelta, sample.elevationDeltaMeters);
            if (sample.volcanicConeWeight > refinedPeakConeWeight) {
                refinedPeakConeWeight = sample.volcanicConeWeight;
                refinedStratovolcanoCenter = stratovolcanoQuery.unitDirection;
            }
            const double slope = glm::length(sample.analyticalGradientEastNorth);
            if (slope > maximumStratovolcanoSlope) {
                maximumStratovolcanoSlope = slope;
                bestStratovolcanoQuery = stratovolcanoQuery;
            }
        }
    }
    maximumStratovolcanoConeWeight = std::max(maximumStratovolcanoConeWeight, refinedPeakConeWeight);

    // Verify azimuthal asymmetry at equal radius (3.5 km) due to tectonic strike elongation + gravitational sector
    // collapse horseshoe breach + asymmetric ridge buttresses (not a symmetric circular cone).
    double minimumRingFlankDelta = 1.0e9;
    double maximumRingFlankDelta = -1.0e9;
    for (int azimuthIndex = 0; azimuthIndex < 16; ++azimuthIndex) {
        const double angleRadians = (static_cast<double>(azimuthIndex) / 16.0) * (2.0 * std::numbers::pi);
        stratovolcanoQuery.unitDirection =
            offsetDirectionOnSphere(refinedStratovolcanoCenter, earthRadiusMeters, 3'500.0 * std::cos(angleRadians),
                                    3'500.0 * std::sin(angleRadians));
        const double delta =
            surfaceExplorer::evaluateConstructiveVolcanicRelief(stratovolcanoQuery).elevationDeltaMeters;
        minimumRingFlankDelta = std::min(minimumRingFlankDelta, delta);
        maximumRingFlankDelta = std::max(maximumRingFlankDelta, delta);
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

    std::printf(
        "[real-earth-glacial-volcanic] cirqueMinimum=%.1f m highPeakMinimum=%.1f m hornMaximum=%.1f m cirqueWall=%.2f "
        "fjordMinimum=%.1f m moraineSpan=%.1f m shieldOcc=%.3f shieldMaximum=%.1f m calderaWeight=%.2f "
        "stratoOcc=%.3f stratovolcanoMaximum=%.1f m flankAsymmetry=[%.1f, %.1f] m stratovolcanoSlope=%.1f deg "
        "earlyOut=%.2f ns\n",
        minimumCirqueDelta, minimumHighPeakDelta, maximumHornDelta, static_cast<double>(maximumCirqueWallWeight),
        minimumFjordElevation, maximumMoraineDelta - minimumMoraineDelta, shieldOccupiedFraction, maximumShieldDelta,
        static_cast<double>(maximumShieldCalderaWeight), stratovolcanoOccupiedFraction, maximumStratovolcanoDelta,
        minimumRingFlankDelta, maximumRingFlankDelta, std::atan(maximumStratovolcanoSlope) * (180.0 / std::numbers::pi),
        earlyOutNanoseconds);

    if (!(minimumCirqueDelta < -60.0) || !(minimumHighPeakDelta >= -1.0e-6) || !(maximumHornDelta > 40.0) ||
        !(maximumCirqueWallWeight > 0.40f) || !(minimumFjordElevation < -100.0) || minimumMoraineDelta != 0.0 ||
        maximumMoraineDelta != 0.0 || maximumMoraineWeight != 0.0f || !(shieldActiveCoarseSamples > 0) ||
        !(shieldOccupiedFraction < 0.30) || !(maximumShieldDelta > 150.0) || !(maximumShieldConeWeight > 0.40f) ||
        !(maximumShieldCalderaWeight > 0.40f) || !(stratovolcanoActiveCoarseSamples > 0) ||
        !(stratovolcanoOccupiedFraction < 0.25) || !(maximumStratovolcanoDelta > 350.0) ||
        !(maximumStratovolcanoConeWeight > 0.50f) || !(maximumStratovolcanoSlope > 0.30) ||
        !(maximumRingFlankDelta > minimumRingFlankDelta * 1.25) ||
        !(maximumRingFlankDelta - minimumRingFlankDelta > 80.0) || earlyOutApplied || earlyOutChecksum != 0.0 ||
        (!isRealEarthSanitizerBuild() && !(earlyOutNanoseconds < 10.0))) {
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

    // 7. Delaunay triangle-edge wetWeightSum continuity, flat sea-level fjord water, and smooth downhill flow blend.
    constexpr std::array<double, 9U> wetWeights{0.0, 0.005, 0.015, 0.02, 0.0201, 0.025, 0.05, 0.10, 0.15};
    double deltaAtEdge = 0.0;
    double deltaJustInside = 0.0;
    bool observedActiveFjordExcavation = false;
    for (const double wetWeightSum : wetWeights) {
        auto sweepQuery = bestFjordQuery;
        sweepQuery.processSample.macroSlopeMagnitude = 0.25f; // Isolate pure fjord trough (moraineGate == 0).
        sweepQuery.wetWeightSum = wetWeightSum;
        sweepQuery.wetDomainWeight = surfaceExplorer::detail::fluvial::smoothStep(0.0, 0.02, wetWeightSum);
        const auto sample = surfaceExplorer::evaluateGlacialAndVolcanicRelief(sweepQuery);
        if (wetWeightSum <= 0.02 && sample.elevationDeltaMeters != 0.0) {
            std::fprintf(stderr, "[FAIL] RealEarthGeomorphologyTests: fjord leaked across landward Delaunay edge\n");
            return false;
        }
        if (sample.elevationDeltaMeters < 0.0) {
            observedActiveFjordExcavation = true;
            if (!(sweepQuery.wetDomainWeight == 1.0)) {
                std::fprintf(stderr,
                             "[FAIL] RealEarthGeomorphologyTests: fjord water non-flat (wetDomainWeight < 1.0)\n");
                return false;
            }
        }
        if (wetWeightSum == 0.02) {
            deltaAtEdge = sample.elevationDeltaMeters;
        }
        if (wetWeightSum == 0.0201) {
            deltaJustInside = sample.elevationDeltaMeters;
        }
    }
    if (!observedActiveFjordExcavation || !(std::abs(deltaJustInside - deltaAtEdge) < 1.0e-3)) {
        std::fprintf(stderr, "[FAIL] RealEarthGeomorphologyTests: fjord wetWeightSum step exceeded 1e-3 m (%.4e)\n",
                     std::abs(deltaJustInside - deltaAtEdge));
        return false;
    }

    // Verify coastal moraine subaerial gate is continuous across wetWeightSum = 0.0..0.02 (no hard hasNearbyWater
    // step).
    auto coastalMoraineEdgeQuery = moraineQuery;
    coastalMoraineEdgeQuery.unitDirection = offsetDirectionOnSphere(patchOrigin, earthRadiusMeters, 85.0, 170.0);
    coastalMoraineEdgeQuery.preElevationMeters = 4.0;
    coastalMoraineEdgeQuery.wetWeightSum = 0.0;
    coastalMoraineEdgeQuery.wetDomainWeight = 0.0;
    const double moraineAtDryEdge =
        surfaceExplorer::evaluateGlacialAndVolcanicRelief(coastalMoraineEdgeQuery).elevationDeltaMeters;
    coastalMoraineEdgeQuery.wetWeightSum = 1.0e-4;
    coastalMoraineEdgeQuery.wetDomainWeight = surfaceExplorer::detail::fluvial::smoothStep(0.0, 0.02, 1.0e-4);
    const double moraineJustInsideWet =
        surfaceExplorer::evaluateGlacialAndVolcanicRelief(coastalMoraineEdgeQuery).elevationDeltaMeters;
    if (!(std::abs(moraineJustInsideWet - moraineAtDryEdge) < 1.0e-3)) {
        std::fprintf(stderr, "[FAIL] RealEarthGeomorphologyTests: moraine wetDomainWeight jumped at edge (%.4e m)\n",
                     std::abs(moraineJustInsideWet - moraineAtDryEdge));
        return false;
    }

    auto flowBlendQuery = bestFjordQuery;
    flowBlendQuery.processSample.topographicGradientEast = -0.02f;
    flowBlendQuery.processSample.topographicGradientNorth = 0.015f;
    flowBlendQuery.processSample.downhillFlowNorth = 0.0f;
    flowBlendQuery.processSample.downhillFlowEast = 5.0e-5f;
    const double deltaBelowFlowCutoff =
        surfaceExplorer::evaluateGlacialAndVolcanicRelief(flowBlendQuery).elevationDeltaMeters;
    flowBlendQuery.processSample.downhillFlowEast = 2.0e-4f;
    const double deltaAboveFlowCutoff =
        surfaceExplorer::evaluateGlacialAndVolcanicRelief(flowBlendQuery).elevationDeltaMeters;
    if (!(std::abs(deltaAboveFlowCutoff - deltaBelowFlowCutoff) < 1.0e-3)) {
        std::fprintf(stderr, "[FAIL] RealEarthGeomorphologyTests: fjord downhill flow jumped at 1e-4 (%.4e m)\n",
                     std::abs(deltaAboveFlowCutoff - deltaBelowFlowCutoff));
        return false;
    }

    // 8. Abyssal -509.5 m vs -510.5 m exact 0.0 m agreement + < 1e-5 gradient parity across bathymetric tapers.
    auto abyssalShieldQuery = bestShieldQuery;
    abyssalShieldQuery.wetWeightSum = 1.0;
    abyssalShieldQuery.wetDomainWeight = 1.0;
    abyssalShieldQuery.waterSurfaceElevationMeters = 0.0;
    abyssalShieldQuery.macroBaseElevationMeters = -509.5;
    abyssalShieldQuery.preElevationMeters = -509.5;
    const double shieldAtAbyssalBoundary =
        surfaceExplorer::evaluateGlacialAndVolcanicRelief(abyssalShieldQuery).elevationDeltaMeters;
    auto midBathymetricShieldQuery = abyssalShieldQuery;
    midBathymetricShieldQuery.macroBaseElevationMeters = -220.0;
    midBathymetricShieldQuery.preElevationMeters = -220.0;
    const auto midBathymetricShield = surfaceExplorer::evaluateGlacialAndVolcanicRelief(midBathymetricShieldQuery);

    auto abyssalCirqueQuery = bestCirqueQuery;
    abyssalCirqueQuery.wetWeightSum = 1.0;
    abyssalCirqueQuery.wetDomainWeight = 1.0;
    abyssalCirqueQuery.waterSurfaceElevationMeters = 0.0;
    abyssalCirqueQuery.surfaceTemperatureKelvin = 260.0;
    abyssalCirqueQuery.macroBaseElevationMeters = -509.5;
    abyssalCirqueQuery.preElevationMeters = -509.5;
    const double cirqueAtAbyssalBoundary =
        surfaceExplorer::evaluateGlacialAndVolcanicRelief(abyssalCirqueQuery).elevationDeltaMeters;
    auto midSubaerialCirqueQuery = bestCirqueQuery;
    midSubaerialCirqueQuery.wetWeightSum = 1.0;
    midSubaerialCirqueQuery.wetDomainWeight = 1.0;
    midSubaerialCirqueQuery.waterSurfaceElevationMeters = 0.0;
    midSubaerialCirqueQuery.surfaceTemperatureKelvin = 269.0;
    midSubaerialCirqueQuery.macroBaseElevationMeters = -10.0;
    midSubaerialCirqueQuery.preElevationMeters = -10.0;
    const auto midSubaerialCirque = surfaceExplorer::evaluateGlacialAndVolcanicRelief(midSubaerialCirqueQuery);

    if (shieldAtAbyssalBoundary != 0.0 || cirqueAtAbyssalBoundary != 0.0 ||
        !(std::abs(midBathymetricShield.elevationDeltaMeters) > 10.0) ||
        !(glm::length(midSubaerialCirque.analyticalGradientEastNorth) > 1.0e-3)) {
        std::fprintf(stderr,
                     "[FAIL] RealEarthGeomorphologyTests: abyssal -509.5 m taper failed (shield=%.4f cirque=%.4f)\n",
                     shieldAtAbyssalBoundary, cirqueAtAbyssalBoundary);
        return false;
    }

    // 9. Smooth equilibriumGlacierFraction onset across 0.01 early-out threshold (0.0099f vs 0.0101f).
    auto glacierThresholdQuery = bestCirqueQuery;
    glacierThresholdQuery.processSample.glacialErosionDepthMeters = 0.0f;
    glacierThresholdQuery.processSample.equilibriumGlacierFraction = 0.0099f;
    const double glacierDeltaBelow =
        surfaceExplorer::evaluateGlacialAndVolcanicRelief(glacierThresholdQuery).elevationDeltaMeters;
    glacierThresholdQuery.processSample.equilibriumGlacierFraction = 0.0101f;
    const double glacierDeltaAbove =
        surfaceExplorer::evaluateGlacialAndVolcanicRelief(glacierThresholdQuery).elevationDeltaMeters;
    if (glacierDeltaBelow != 0.0 || !(std::abs(glacierDeltaAbove - glacierDeltaBelow) < 1.0e-4)) {
        std::fprintf(stderr, "[FAIL] RealEarthGeomorphologyTests: equilibriumGlacierFraction jumped at 0.01 (%.4e m)\n",
                     std::abs(glacierDeltaAbove - glacierDeltaBelow));
        return false;
    }

    return verifyGlacialVolcanicGradient("alpine-cirque-bench", bestCirqueQuery) &&
           verifyGlacialVolcanicGradient("alpine-high-peak-horn", bestHornQuery) &&
           verifyGlacialVolcanicGradient("drowned-coastal-fjord", bestFjordQuery) &&
           verifyGlacialVolcanicGradient("mafic-shield-caldera", bestShieldQuery) &&
           verifyGlacialVolcanicGradient("mafic-shield-breached-flank", bestShieldFlankQuery) &&
           verifyGlacialVolcanicGradient("bathymetric-mafic-shield", midBathymetricShieldQuery) &&
           verifyGlacialVolcanicGradient("bathymetric-polar-cirque", midSubaerialCirqueQuery) &&
           verifyGlacialVolcanicGradient("felsic-stratovolcano", bestStratovolcanoQuery);
}

[[nodiscard]] inline bool checkVolcanicToFluvialAndGlacialCausalOrder() {
    constexpr double earthRadiusMeters = 6'371'000.0;
    const glm::dvec3 searchOrigin = glm::normalize(glm::dvec3{0.55, 0.57, 0.61});

    surfaceExplorer::SurfaceProcessPointSample activeVolcanoProcess{};
    activeVolcanoProcess.felsicSilicateFraction = 0.75f;
    activeVolcanoProcess.crustalThicknessMeters = 25'000.0f;
    activeVolcanoProcess.felsicVolcanicEdificeThicknessMeters = 2'400.0f;
    activeVolcanoProcess.macroSlopeMagnitude = 0.025f;
    activeVolcanoProcess.drainageAreaRatio = 12.0f;
    activeVolcanoProcess.runoffDischargeCubicMetersPerSecond = 320.0f;
    activeVolcanoProcess.grossPrecipitationMetersPerSecond = 3.0e-8f;
    activeVolcanoProcess.budykoAridityIndex = 0.65f;
    activeVolcanoProcess.downhillFlowEast = 1.0f;
    activeVolcanoProcess.principalStrikeEast = 0.8660254f;
    activeVolcanoProcess.principalStrikeNorth = 0.50f;
    activeVolcanoProcess.principalStrikeCoherence = 0.90f;

    // Locate an active sparse stratovolcano center.
    surfaceExplorer::GlacialAndVolcanicReliefQuery probe{};
    probe.planetRadiusMeters = earthRadiusMeters;
    probe.planetSeed = 98765ULL;
    probe.preElevationMeters = 40.0;
    probe.macroBaseElevationMeters = 40.0;
    probe.waterSurfaceElevationMeters = 0.0;
    probe.surfaceTemperatureKelvin = 290.0;
    probe.processSample = activeVolcanoProcess;
    glm::dvec3 coarseCenter = searchOrigin;
    float bestWeight = 0.0f;
    for (int northIndex = -22; northIndex <= 22; ++northIndex) {
        for (int eastIndex = -22; eastIndex <= 22; ++eastIndex) {
            probe.unitDirection =
                offsetDirectionOnSphere(searchOrigin, earthRadiusMeters, eastIndex * 9'000.0, northIndex * 9'000.0);
            const auto sample = surfaceExplorer::evaluateConstructiveVolcanicRelief(probe);
            if (sample.volcanicConeWeight > bestWeight) {
                bestWeight = sample.volcanicConeWeight;
                coarseCenter = probe.unitDirection;
            }
        }
    }
    glm::dvec3 volcanoCenter = coarseCenter;
    for (int northIndex = -12; northIndex <= 12; ++northIndex) {
        for (int eastIndex = -12; eastIndex <= 12; ++eastIndex) {
            probe.unitDirection =
                offsetDirectionOnSphere(coarseCenter, earthRadiusMeters, eastIndex * 1'000.0, northIndex * 1'000.0);
            const auto sample = surfaceExplorer::evaluateConstructiveVolcanicRelief(probe);
            if (sample.volcanicConeWeight > bestWeight) {
                bestWeight = sample.volcanicConeWeight;
                volcanoCenter = probe.unitDirection;
            }
        }
    }

    surfaceExplorer::SurfaceProcessReliefFields fields{};
    fields.valid = true;
    fields.hasAtmosphere = true;
    fields.hasSurfaceHydrosphere = true;
    fields.environmentalLapseRateKelvinPerMeter = 0.0065;
    fields.referenceBaseElevationMeters = 0.0;
    fields.deformation.signedConvergencePerSecond.assign(3U, 0.0f);

    surfaceExplorer::SurfaceProcessPointSample controlProcess = activeVolcanoProcess;
    controlProcess.felsicVolcanicEdificeThicknessMeters = 0.0f;
    const std::array<surfaceExplorer::SurfaceProcessPointSample, 3U> activeCorners{
        activeVolcanoProcess, activeVolcanoProcess, activeVolcanoProcess};
    const std::array<surfaceExplorer::SurfaceProcessPointSample, 3U> controlCorners{controlProcess, controlProcess,
                                                                                    controlProcess};

    surfaceExplorer::MultiscaleLandformReliefInputs baseInputs{};
    baseInputs.processFields = &fields;
    baseInputs.vertexCellIndices = {0U, 1U, 2U};
    baseInputs.barycentricWeights = {1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0};
    baseInputs.planetRadiusMeters = earthRadiusMeters;
    baseInputs.planetSeed = 98765ULL;
    baseInputs.surfaceTemperatureKelvin = 290.0;

    // Controlled perturbation across the volcanic flank: Stage 1b volcanism must feed into Stage 2a fluvial erosion
    // so rivers dissect deeper valleys into the elevated volcanic edifice than into the low 40 m control plain.
    double strongestExtraDissectionMeters = 0.0;
    double maximumStageSumErrorMeters = 0.0;
    for (int northIndex = -14; northIndex <= 14; ++northIndex) {
        for (int eastIndex = -14; eastIndex <= 14; ++eastIndex) {
            const glm::dvec3 direction =
                offsetDirectionOnSphere(volcanoCenter, earthRadiusMeters, eastIndex * 480.0, northIndex * 480.0);
            auto activeInputs = baseInputs;
            activeInputs.surfaceDirectionUnit = direction;
            activeInputs.cachedProcessCorners = &activeCorners;
            double activeElevation = 40.0;
            const auto activeEvaluation = surfaceExplorer::applyMultiscaleLandformRelief(activeInputs, activeElevation);

            auto controlInputs = activeInputs;
            controlInputs.cachedProcessCorners = &controlCorners;
            double controlElevation = 40.0;
            const auto controlEvaluation =
                surfaceExplorer::applyMultiscaleLandformRelief(controlInputs, controlElevation);

            const double stageSum = activeEvaluation.tectonicElevationDeltaMeters +
                                    activeEvaluation.fluvialElevationDeltaMeters +
                                    activeEvaluation.glacialVolcanicElevationDeltaMeters +
                                    activeEvaluation.coastalAeolianElevationDeltaMeters;
            maximumStageSumErrorMeters =
                std::max(maximumStageSumErrorMeters, std::abs(activeEvaluation.elevationDeltaMeters - stageSum));
            if (activeEvaluation.volcanicConeWeight > 0.15f) {
                strongestExtraDissectionMeters =
                    std::max(strongestExtraDissectionMeters, controlEvaluation.fluvialElevationDeltaMeters -
                                                                 activeEvaluation.fluvialElevationDeltaMeters);
            }
        }
    }
    std::printf("[real-earth-causal-order] volcanicFluvialExtraDissection=%.1f m stageSumError=%.2e m\n",
                strongestExtraDissectionMeters, maximumStageSumErrorMeters);
    if (!(bestWeight > 0.50f) || !(strongestExtraDissectionMeters > 50.0) || !(maximumStageSumErrorMeters < 1.0e-9)) {
        std::fprintf(stderr,
                     "[FAIL] RealEarthGeomorphologyTests: Stage 1b volcanism -> Stage 2a fluvial causal order failed "
                     "(peakWeight=%.2f extraDissection=%.1f m stageSumError=%.2e m)\n",
                     static_cast<double>(bestWeight), strongestExtraDissectionMeters, maximumStageSumErrorMeters);
        return false;
    }
    return true;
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

    // 2. Arid oxidized redbed sandstone sea cliff (Algarve, post-GOE 1 PAL O2): warm ochre-red vs pre-GOE anoxic drab.
    auto redSandstoneCliffQuery = baseCliffQuery;
    redSandstoneCliffQuery.process.felsicSilicateFraction = 0.72f;
    redSandstoneCliffQuery.process.coarseSiliciclasticThicknessMeters = 420.0f;
    redSandstoneCliffQuery.process.sedimentLithificationFraction = 0.90f;
    redSandstoneCliffQuery.process.budykoAridityIndex = 3.8f;
    redSandstoneCliffQuery.process.surfaceIronMassFraction = 0.08f;
    redSandstoneCliffQuery.process.oxygenPartialPressurePascals = 21'223.0f;
    redSandstoneCliffQuery.landform.sedimentaryBedResistance = 0.85f;
    const auto redSandstoneCliff = surfaceExplorer::evaluateGeologicalSurfaceOptics(redSandstoneCliffQuery);

    auto anoxicSandstoneCliffQuery = redSandstoneCliffQuery;
    anoxicSandstoneCliffQuery.process.oxygenPartialPressurePascals = 0.0f;
    const auto anoxicSandstoneCliff = surfaceExplorer::evaluateGeologicalSurfaceOptics(anoxicSandstoneCliffQuery);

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

    if (!(carbonateCliff.matteAlbedoRgb.r > 0.48f && carbonateCliff.matteAlbedoRgb.g > 0.48f &&
          carbonateCliff.matteAlbedoRgb.b > 0.45f) ||
        !(redSandstoneCliff.matteAlbedoRgb.r > 0.25f &&
          redSandstoneCliff.matteAlbedoRgb.r > redSandstoneCliff.matteAlbedoRgb.b * 1.4f) ||
        !(anoxicSandstoneCliff.matteAlbedoRgb.r < anoxicSandstoneCliff.matteAlbedoRgb.b * 1.25f &&
          redSandstoneCliff.matteAlbedoRgb.r - redSandstoneCliff.matteAlbedoRgb.b >
              anoxicSandstoneCliff.matteAlbedoRgb.r - anoxicSandstoneCliff.matteAlbedoRgb.b + 0.12f) ||
        !(basaltCliff.matteAlbedoRgb.r < 0.12f && basaltCliff.matteAlbedoRgb.g < 0.12f &&
          basaltCliff.matteAlbedoRgb.b < 0.12f) ||
        !(evaporitePlaya.matteAlbedoRgb.r > 0.65f && evaporitePlaya.matteAlbedoRgb.g > 0.65f &&
          evaporitePlaya.matteAlbedoRgb.b > 0.65f) ||
        !(glm::length(caprockOptics.matteAlbedoRgb - shaleOptics.matteAlbedoRgb) > 0.04f) ||
        !(caprockOptics.matteAlbedoRgb.r > shaleOptics.matteAlbedoRgb.r)) {
        std::fprintf(stderr, "[FAIL] RealEarthGeomorphologyTests: USGS v7 optics / sea-cliff invariants failed\n");
        return false;
    }

    // 6. Gentle carbonate plateaus weather to realistic karst grey while Dover sea cliffs stay bright pale chalk.
    auto gentleKarstQuery = carbonateCliffQuery;
    gentleKarstQuery.localSlopeMagnitudeOverride = 0.01;
    gentleKarstQuery.hasNearbyWetBasin = false;
    gentleKarstQuery.landform.seaCliffExposureWeight = 0.0f;
    gentleKarstQuery.landform.exposedBedrockBoost = 0.0f;
    gentleKarstQuery.process.grossPrecipitationMetersPerSecond = 2.0e-8f;
    gentleKarstQuery.process.runoffDischargeCubicMetersPerSecond = 120.0f;
    const auto gentleKarst = surfaceExplorer::evaluateGeologicalSurfaceOptics(gentleKarstQuery);

    // 7. Continuous lithology optics across sedimentaryCoverMeters = 19..21 m and carbonateShare = 0.149..0.151.
    auto coverSweepQuery = strataBaseQuery;
    coverSweepQuery.process.fineSiliciclasticThicknessMeters = 0.0f;
    coverSweepQuery.process.carbonateThicknessMeters = 0.0f;
    coverSweepQuery.process.budykoAridityIndex = 4.0f;
    coverSweepQuery.process.coarseSiliciclasticThicknessMeters = 19.0f;
    const auto coverLow = surfaceExplorer::evaluateGeologicalSurfaceOptics(coverSweepQuery);
    coverSweepQuery.process.coarseSiliciclasticThicknessMeters = 21.0f;
    const auto coverHigh = surfaceExplorer::evaluateGeologicalSurfaceOptics(coverSweepQuery);
    const float coverAlbedoDifference = glm::length(coverHigh.matteAlbedoRgb - coverLow.matteAlbedoRgb);

    auto carbonateSandQuery = baseCliffQuery;
    carbonateSandQuery.localSlopeMagnitudeOverride = 0.02;
    carbonateSandQuery.heightAboveWaterlineMeters = 1.0;
    carbonateSandQuery.wetDomainWeight = 1.0;
    carbonateSandQuery.landform.seaCliffExposureWeight = 0.0f;
    carbonateSandQuery.landform.exposedBedrockBoost = 0.0f;
    carbonateSandQuery.landform.beachSandWeight = 0.95f;
    carbonateSandQuery.process.felsicSilicateFraction = 0.10f;
    carbonateSandQuery.process.coarseSiliciclasticThicknessMeters = 170.2f;
    carbonateSandQuery.process.carbonateThicknessMeters = 29.8f; // share = 0.149
    const auto sandShareLow = surfaceExplorer::evaluateGeologicalSurfaceOptics(carbonateSandQuery);
    carbonateSandQuery.process.coarseSiliciclasticThicknessMeters = 169.8f;
    carbonateSandQuery.process.carbonateThicknessMeters = 30.2f; // share = 0.151
    const auto sandShareHigh = surfaceExplorer::evaluateGeologicalSurfaceOptics(carbonateSandQuery);
    const float sandShareAlbedoDifference = glm::length(sandShareHigh.matteAlbedoRgb - sandShareLow.matteAlbedoRgb);

    if (!(gentleKarst.matteAlbedoRgb.r < carbonateCliff.matteAlbedoRgb.r - 0.10f) || !(coverAlbedoDifference < 0.01f) ||
        !(sandShareAlbedoDifference < 0.01f)) {
        std::fprintf(stderr,
                     "[FAIL] RealEarthGeomorphologyTests: karst/continuity optics check failed "
                     "(karstR=%.3f cliffR=%.3f coverDiff=%.4f shareDiff=%.4f)\n",
                     static_cast<double>(gentleKarst.matteAlbedoRgb.r),
                     static_cast<double>(carbonateCliff.matteAlbedoRgb.r), static_cast<double>(coverAlbedoDifference),
                     static_cast<double>(sandShareAlbedoDifference));
        return false;
    }
    return true;
}

[[nodiscard]] inline bool checkPedogenicSoilAndVegetationGroundcoverOptics() {
    surfaceExplorer::GeologicalSurfaceOpticsQuery flatForestQuery{};
    flatForestQuery.surfaceDirectionUnit = glm::normalize(glm::dvec3{0.5, 0.5, 0.7071});
    flatForestQuery.planetSeed = 42U;
    flatForestQuery.localElevationMeters = 280.0;
    flatForestQuery.macroBaseElevationMeters = 280.0;
    flatForestQuery.seaLevelElevationMeters = 0.0;
    flatForestQuery.surfaceTemperatureKelvin = 292.0;
    flatForestQuery.localSlopeMagnitudeOverride = 0.03;
    flatForestQuery.hasAtmosphere = true;
    flatForestQuery.hasSurfaceHydrosphere = true;
    flatForestQuery.process.felsicSilicateFraction = 0.75f;
    flatForestQuery.process.grossPrecipitationMetersPerSecond = 3.5e-8f;
    flatForestQuery.process.budykoAridityIndex = 0.65f;
    flatForestQuery.process.soilThicknessMeters = 0.90f;
    flatForestQuery.process.vegetationBiomassKilogramsPerSquareMeter = 12.0f;

    auto bareFlatQuery = flatForestQuery;
    bareFlatQuery.process.soilThicknessMeters = 0.0f;
    bareFlatQuery.process.vegetationBiomassKilogramsPerSquareMeter = 0.0f;
    const auto bareFlat = surfaceExplorer::evaluateGeologicalSurfaceOptics(bareFlatQuery);
    const auto humidForest = surfaceExplorer::evaluateGeologicalSurfaceOptics(flatForestQuery);

    // 1. Humid woodland turns flat terrain matte green (G > R, G > B, roughness >= 0.88).
    const bool forestIsMatteGreen =
        humidForest.applied && humidForest.matteAlbedoRgb.g > humidForest.matteAlbedoRgb.r * 1.25f &&
        humidForest.matteAlbedoRgb.g > humidForest.matteAlbedoRgb.b * 1.25f &&
        humidForest.opticalProperties.roughness >= 0.88f && humidForest.matteAlbedoRgb.r < bareFlat.matteAlbedoRgb.r;

    // 2. Semi-arid steppe grass shifts continuously warmer/more golden than humid meadow grass.
    auto meadowQuery = flatForestQuery;
    meadowQuery.process.vegetationBiomassKilogramsPerSquareMeter = 1.1f;
    meadowQuery.process.budykoAridityIndex = 0.6f;
    auto steppeQuery = meadowQuery;
    steppeQuery.process.budykoAridityIndex = 2.0f;
    const auto humidMeadow = surfaceExplorer::evaluateGeologicalSurfaceOptics(meadowQuery);
    const auto aridSteppe = surfaceExplorer::evaluateGeologicalSurfaceOptics(steppeQuery);
    const bool steppeWarmerThanMeadow = aridSteppe.matteAlbedoRgb.r > humidMeadow.matteAlbedoRgb.r + 0.05f;

    // 3. Steep bedrock cliff (> 35 deg, slope = 1.4) suppresses vegetation groundcover back to bare cliff rock.
    auto steepCliffVegetatedQuery = flatForestQuery;
    steepCliffVegetatedQuery.localSlopeMagnitudeOverride = 1.4;
    steepCliffVegetatedQuery.landform.canyonWallExposure = 0.95f;
    steepCliffVegetatedQuery.landform.exposedBedrockBoost = 0.90f;
    steepCliffVegetatedQuery.landform.applied = true;
    auto steepCliffBareQuery = steepCliffVegetatedQuery;
    steepCliffBareQuery.process.soilThicknessMeters = 0.0f;
    steepCliffBareQuery.process.vegetationBiomassKilogramsPerSquareMeter = 0.0f;
    const auto steepCliffVegetated = surfaceExplorer::evaluateGeologicalSurfaceOptics(steepCliffVegetatedQuery);
    const auto steepCliffBare = surfaceExplorer::evaluateGeologicalSurfaceOptics(steepCliffBareQuery);
    const bool cliffSuppressed =
        glm::length(steepCliffVegetated.matteAlbedoRgb - steepCliffBare.matteAlbedoRgb) < 0.01f;

    // 4. Salt playa, submerged seabed, and molten lava strictly suppress vegetation groundcover.
    auto playaVegetatedQuery = flatForestQuery;
    playaVegetatedQuery.process.evaporiteThicknessMeters = 10.0f;
    playaVegetatedQuery.process.budykoAridityIndex = 6.0f;
    const auto playaVegetated = surfaceExplorer::evaluateGeologicalSurfaceOptics(playaVegetatedQuery);
    const bool playaSuppressed = playaVegetated.matteAlbedoRgb.r > 0.60f && playaVegetated.matteAlbedoRgb.b > 0.55f;

    auto submergedQuery = flatForestQuery;
    submergedQuery.isSubmerged = true;
    submergedQuery.heightAboveWaterlineMeters = -25.0;
    auto submergedBareQuery = submergedQuery;
    submergedBareQuery.process.soilThicknessMeters = 0.0f;
    submergedBareQuery.process.vegetationBiomassKilogramsPerSquareMeter = 0.0f;
    const auto submergedVegetated = surfaceExplorer::evaluateGeologicalSurfaceOptics(submergedQuery);
    const auto submergedBare = surfaceExplorer::evaluateGeologicalSurfaceOptics(submergedBareQuery);
    const bool submergedSuppressed =
        glm::length(submergedVegetated.matteAlbedoRgb - submergedBare.matteAlbedoRgb) < 1.0e-5f;

    auto lavaQuery = flatForestQuery;
    lavaQuery.surfaceTemperatureKelvin = 980.0;
    lavaQuery.liquidMassFraction = 0.25;
    const auto lavaOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(lavaQuery);
    const bool lavaSuppressed = !lavaOptics.applied;

    // 5. Shoreline C1 continuity across heightAboveWaterlineMeters = -0.01 m vs +0.01 m (with wetDomainWeight = 0.30)
    //    and exact coastal beach / dune / shore-platform groundcover suppression.
    auto shorelineAboveQuery = flatForestQuery;
    shorelineAboveQuery.hasNearbyWetBasin = true;
    shorelineAboveQuery.wetDomainWeight = 0.30;
    shorelineAboveQuery.isSubmerged = false;
    shorelineAboveQuery.localElevationMeters = 0.01;
    shorelineAboveQuery.macroBaseElevationMeters = 0.01;
    shorelineAboveQuery.heightAboveWaterlineMeters = 0.01;
    auto shorelineAboveBareQuery = shorelineAboveQuery;
    shorelineAboveBareQuery.process.soilThicknessMeters = 0.0f;
    shorelineAboveBareQuery.process.vegetationBiomassKilogramsPerSquareMeter = 0.0f;
    auto shorelineBelowQuery = shorelineAboveQuery;
    shorelineBelowQuery.isSubmerged = true;
    shorelineBelowQuery.localElevationMeters = -0.01;
    shorelineBelowQuery.macroBaseElevationMeters = -0.01;
    shorelineBelowQuery.heightAboveWaterlineMeters = -0.01;
    auto shorelineBelowBareQuery = shorelineBelowQuery;
    shorelineBelowBareQuery.process.soilThicknessMeters = 0.0f;
    shorelineBelowBareQuery.process.vegetationBiomassKilogramsPerSquareMeter = 0.0f;
    const auto shorelineAboveVegetated = surfaceExplorer::evaluateGeologicalSurfaceOptics(shorelineAboveQuery);
    const auto shorelineAboveBare = surfaceExplorer::evaluateGeologicalSurfaceOptics(shorelineAboveBareQuery);
    const auto shorelineBelowVegetated = surfaceExplorer::evaluateGeologicalSurfaceOptics(shorelineBelowQuery);
    const auto shorelineBelowBare = surfaceExplorer::evaluateGeologicalSurfaceOptics(shorelineBelowBareQuery);
    const bool shorelineContinuous =
        glm::length(shorelineAboveVegetated.matteAlbedoRgb - shorelineAboveBare.matteAlbedoRgb) < 1.0e-3f &&
        glm::length(shorelineBelowVegetated.matteAlbedoRgb - shorelineBelowBare.matteAlbedoRgb) < 1.0e-5f;

    auto coastalBeachQuery = flatForestQuery;
    coastalBeachQuery.hasNearbyWetBasin = true;
    coastalBeachQuery.wetDomainWeight = 0.40;
    coastalBeachQuery.localElevationMeters = 4.0;
    coastalBeachQuery.macroBaseElevationMeters = 4.0;
    coastalBeachQuery.heightAboveWaterlineMeters = 4.0;
    coastalBeachQuery.landform.beachSandWeight = 0.95f;
    coastalBeachQuery.landform.applied = true;
    auto coastalBeachBareQuery = coastalBeachQuery;
    coastalBeachBareQuery.process.soilThicknessMeters = 0.0f;
    coastalBeachBareQuery.process.vegetationBiomassKilogramsPerSquareMeter = 0.0f;
    const auto coastalBeachVegetated = surfaceExplorer::evaluateGeologicalSurfaceOptics(coastalBeachQuery);
    const auto coastalBeachBare = surfaceExplorer::evaluateGeologicalSurfaceOptics(coastalBeachBareQuery);
    const bool coastalBeachSuppressed =
        glm::length(coastalBeachVegetated.matteAlbedoRgb - coastalBeachBare.matteAlbedoRgb) < 1.0e-5f;

    // 6. Betts (2000) boreal canopy snow-masking darkens partial boreal snow relative to bare snowpack.
    auto borealSnowQuery = flatForestQuery;
    borealSnowQuery.surfaceTemperatureKelvin = 270.0;
    borealSnowQuery.process.equilibriumSnowIceFraction = 0.60f;
    borealSnowQuery.process.equilibriumGlacierFraction = 0.0f;
    auto bareSnowQuery = borealSnowQuery;
    bareSnowQuery.process.soilThicknessMeters = 0.0f;
    bareSnowQuery.process.vegetationBiomassKilogramsPerSquareMeter = 0.0f;
    const auto borealSnow = surfaceExplorer::evaluateGeologicalSurfaceOptics(borealSnowQuery);
    const auto bareSnow = surfaceExplorer::evaluateGeologicalSurfaceOptics(bareSnowQuery);
    const bool borealSnowDarkened = borealSnow.matteAlbedoRgb.r < bareSnow.matteAlbedoRgb.r - 0.08f &&
                                    borealSnow.opticalProperties.snowIceCover > 0.30f;

    if (!forestIsMatteGreen || !steppeWarmerThanMeadow || !cliffSuppressed || !playaSuppressed ||
        !submergedSuppressed || !lavaSuppressed || !shorelineContinuous || !coastalBeachSuppressed ||
        !borealSnowDarkened) {
        std::fprintf(stderr,
                     "[FAIL] RealEarthGeomorphologyTests: groundcover optics check failed "
                     "(forest=%d steppe=%d cliff=%d playa=%d submerged=%d lava=%d shoreline=%d beach=%d "
                     "borealSnow=%d)\n",
                     forestIsMatteGreen ? 1 : 0, steppeWarmerThanMeadow ? 1 : 0, cliffSuppressed ? 1 : 0,
                     playaSuppressed ? 1 : 0, submergedSuppressed ? 1 : 0, lavaSuppressed ? 1 : 0,
                     shorelineContinuous ? 1 : 0, coastalBeachSuppressed ? 1 : 0, borealSnowDarkened ? 1 : 0);
        return false;
    }
    return true;
}

[[nodiscard]] inline bool checkBiogenicReefAndFossilLimestoneOptics() {
    surfaceExplorer::GeologicalSurfaceOpticsQuery shallowReefQuery{};
    shallowReefQuery.surfaceDirectionUnit = glm::normalize(glm::dvec3{0.42, 0.54, 0.73});
    shallowReefQuery.planetSeed = 42U;
    shallowReefQuery.localElevationMeters = -10.0;
    shallowReefQuery.macroBaseElevationMeters = -10.0;
    shallowReefQuery.seaLevelElevationMeters = 0.0;
    shallowReefQuery.heightAboveWaterlineMeters = -10.0;
    shallowReefQuery.isSubmerged = true;
    shallowReefQuery.hasNearbyWetBasin = true;
    shallowReefQuery.wetDomainWeight = 1.0;
    shallowReefQuery.surfaceTemperatureKelvin = 300.0;
    shallowReefQuery.localSlopeMagnitudeOverride = 0.04;
    shallowReefQuery.hasAtmosphere = true;
    shallowReefQuery.hasSurfaceHydrosphere = true;
    shallowReefQuery.process.felsicSilicateFraction = 0.0f;
    shallowReefQuery.process.carbonateThicknessMeters = 20.0f;
    shallowReefQuery.process.biogenicCarbonateThicknessMeters = 15.0f;

    auto bareSubmergedQuery = shallowReefQuery;
    bareSubmergedQuery.process.carbonateThicknessMeters = 0.0f;
    bareSubmergedQuery.process.biogenicCarbonateThicknessMeters = 0.0f;
    const auto shallowReefOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(shallowReefQuery);
    const auto bareSubmergedOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(bareSubmergedQuery);

    // 1. Shallow submerged coral reef seabed brightens toward ivory coral-sand {0.68, 0.65, 0.56} for Pope-Fry
    //    turquoise lagoons.
    const bool shallowReefBrightIvory =
        shallowReefOptics.applied && shallowReefOptics.matteAlbedoRgb.r > 0.58f &&
        shallowReefOptics.matteAlbedoRgb.g > 0.55f && shallowReefOptics.matteAlbedoRgb.b > 0.46f &&
        shallowReefOptics.matteAlbedoRgb.r > bareSubmergedOptics.matteAlbedoRgb.r + 0.35f;

    // 2. Deep submerged pelagic ooze (> 65 m depth) does NOT brighten into shallow coral lagoon seabed.
    auto deepPelagicQuery = shallowReefQuery;
    deepPelagicQuery.localElevationMeters = -80.0;
    deepPelagicQuery.macroBaseElevationMeters = -80.0;
    deepPelagicQuery.heightAboveWaterlineMeters = -80.0;
    auto deepBareQuery = deepPelagicQuery;
    deepBareQuery.process.biogenicCarbonateThicknessMeters = 0.0f;
    const auto deepPelagicOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(deepPelagicQuery);
    const auto deepBareOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(deepBareQuery);
    const bool deepPelagicUnchanged =
        glm::length(deepPelagicOptics.matteAlbedoRgb - deepBareOptics.matteAlbedoRgb) < 1.0e-5f;

    // 3. Uplifted subaerial fossil reef limestone brightens exposed bedrock/sea cliffs toward pale ivory-cream
    //    {0.66, 0.63, 0.56} (Dolomites / White Cliffs of Dover) relative to bare abiotic bedrock.
    surfaceExplorer::GeologicalSurfaceOpticsQuery fossilCliffQuery{};
    fossilCliffQuery.surfaceDirectionUnit = glm::normalize(glm::dvec3{0.58, 0.46, 0.67});
    fossilCliffQuery.planetSeed = 42U;
    fossilCliffQuery.localElevationMeters = 450.0;
    fossilCliffQuery.macroBaseElevationMeters = 450.0;
    fossilCliffQuery.seaLevelElevationMeters = 0.0;
    fossilCliffQuery.heightAboveWaterlineMeters = 450.0;
    fossilCliffQuery.isSubmerged = false;
    fossilCliffQuery.surfaceTemperatureKelvin = 286.0;
    fossilCliffQuery.localSlopeMagnitudeOverride = 0.90;
    fossilCliffQuery.hasAtmosphere = true;
    fossilCliffQuery.hasSurfaceHydrosphere = true;
    fossilCliffQuery.landform.seaCliffExposureWeight = 0.85f;
    fossilCliffQuery.landform.exposedBedrockBoost = 0.90f;
    fossilCliffQuery.landform.applied = true;
    fossilCliffQuery.process.felsicSilicateFraction = 0.70f;
    fossilCliffQuery.process.carbonateThicknessMeters = 35.0f;
    fossilCliffQuery.process.biogenicCarbonateThicknessMeters = 25.0f;
    auto abioticCliffQuery = fossilCliffQuery;
    abioticCliffQuery.process.biogenicCarbonateThicknessMeters = 0.0f;
    const auto fossilCliffOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(fossilCliffQuery);
    const auto abioticCliffOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(abioticCliffQuery);
    const bool fossilCliffBrightened = fossilCliffOptics.applied && fossilCliffOptics.matteAlbedoRgb.r > 0.50f &&
                                       fossilCliffOptics.matteAlbedoRgb.g > 0.47f &&
                                       fossilCliffOptics.matteAlbedoRgb.r > abioticCliffOptics.matteAlbedoRgb.r + 0.08f;

    // 4. Shoreline C1 continuity across z = 0 (-1e-3 m vs 0 m vs +1e-3 m) for both submerged coral seabed and
    //    exposed reef limestone rock, plus exact wetDomainWeight == 0 suppression.
    auto shorelineShallowZero = shallowReefQuery;
    shorelineShallowZero.localElevationMeters = 0.0;
    shorelineShallowZero.macroBaseElevationMeters = 0.0;
    shorelineShallowZero.heightAboveWaterlineMeters = 0.0;
    auto shorelineShallowMinusMillimeter = shorelineShallowZero;
    shorelineShallowMinusMillimeter.localElevationMeters = -1.0e-3;
    shorelineShallowMinusMillimeter.macroBaseElevationMeters = -1.0e-3;
    shorelineShallowMinusMillimeter.heightAboveWaterlineMeters = -1.0e-3;
    const auto shorelineShallowZeroOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(shorelineShallowZero);
    const auto shorelineShallowMinusOptics =
        surfaceExplorer::evaluateGeologicalSurfaceOptics(shorelineShallowMinusMillimeter);

    auto dryDomainSubmergedQuery = shallowReefQuery;
    dryDomainSubmergedQuery.wetDomainWeight = 0.0;
    auto dryDomainBareQuery = dryDomainSubmergedQuery;
    dryDomainBareQuery.process.biogenicCarbonateThicknessMeters = 0.0f;
    const auto dryDomainSubmergedOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(dryDomainSubmergedQuery);
    const auto dryDomainBareOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(dryDomainBareQuery);

    auto shorelineCliffBelow = fossilCliffQuery;
    shorelineCliffBelow.hasNearbyWetBasin = true;
    shorelineCliffBelow.wetDomainWeight = 1.0;
    shorelineCliffBelow.isSubmerged = true;
    shorelineCliffBelow.localElevationMeters = -1.0e-3;
    shorelineCliffBelow.macroBaseElevationMeters = -1.0e-3;
    shorelineCliffBelow.heightAboveWaterlineMeters = -1.0e-3;
    shorelineCliffBelow.landform.seaCliffExposureWeight = 0.0f;
    shorelineCliffBelow.landform.exposedBedrockBoost = 1.0f;
    shorelineCliffBelow.landform.sedimentaryBedResistance = 1.0f;
    shorelineCliffBelow.process.carbonateThicknessMeters = 120.0f;
    shorelineCliffBelow.process.biogenicCarbonateThicknessMeters = 25.0f;
    auto shorelineCliffAtZero = shorelineCliffBelow;
    shorelineCliffAtZero.localElevationMeters = 0.0;
    shorelineCliffAtZero.macroBaseElevationMeters = 0.0;
    shorelineCliffAtZero.heightAboveWaterlineMeters = 0.0;
    auto shorelineCliffAbove = shorelineCliffBelow;
    shorelineCliffAbove.isSubmerged = false;
    shorelineCliffAbove.localElevationMeters = 1.0e-3;
    shorelineCliffAbove.macroBaseElevationMeters = 1.0e-3;
    shorelineCliffAbove.heightAboveWaterlineMeters = 1.0e-3;
    const auto shorelineCliffBelowOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(shorelineCliffBelow);
    const auto shorelineCliffZeroOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(shorelineCliffAtZero);
    const auto shorelineCliffAboveOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(shorelineCliffAbove);
    const bool shorelineContinuous =
        glm::length(shorelineShallowMinusOptics.matteAlbedoRgb - shorelineShallowZeroOptics.matteAlbedoRgb) < 1.0e-4f &&
        glm::length(shorelineCliffBelowOptics.matteAlbedoRgb - shorelineCliffZeroOptics.matteAlbedoRgb) < 1.0e-4f &&
        glm::length(shorelineCliffBelowOptics.matteAlbedoRgb - shorelineCliffAboveOptics.matteAlbedoRgb) < 1.0e-4f &&
        dryDomainSubmergedOptics.matteAlbedoRgb.r < shallowReefOptics.matteAlbedoRgb.r - 0.30f &&
        glm::length(dryDomainSubmergedOptics.matteAlbedoRgb - dryDomainBareOptics.matteAlbedoRgb) < 0.02f;

    // 5. C1 depth falloff across 65 m photic cutoff (64.9 m vs 65.0 m vs 65.1 m).
    auto cutoffInsideQuery = shallowReefQuery;
    cutoffInsideQuery.localElevationMeters = -64.9;
    cutoffInsideQuery.macroBaseElevationMeters = -64.9;
    cutoffInsideQuery.heightAboveWaterlineMeters = -64.9;
    auto cutoffBoundaryQuery = cutoffInsideQuery;
    cutoffBoundaryQuery.localElevationMeters = -65.0;
    cutoffBoundaryQuery.macroBaseElevationMeters = -65.0;
    cutoffBoundaryQuery.heightAboveWaterlineMeters = -65.0;
    auto cutoffOutsideQuery = cutoffInsideQuery;
    cutoffOutsideQuery.localElevationMeters = -65.1;
    cutoffOutsideQuery.macroBaseElevationMeters = -65.1;
    cutoffOutsideQuery.heightAboveWaterlineMeters = -65.1;
    auto cutoffBareQuery = cutoffBoundaryQuery;
    cutoffBareQuery.process.biogenicCarbonateThicknessMeters = 0.0f;
    const auto cutoffInsideOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(cutoffInsideQuery);
    const auto cutoffBoundaryOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(cutoffBoundaryQuery);
    const auto cutoffOutsideOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(cutoffOutsideQuery);
    const auto cutoffBareOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(cutoffBareQuery);
    const bool depthCutoffContinuous =
        glm::length(cutoffInsideOptics.matteAlbedoRgb - cutoffBoundaryOptics.matteAlbedoRgb) < 1.0e-4f &&
        glm::length(cutoffBoundaryOptics.matteAlbedoRgb - cutoffOutsideOptics.matteAlbedoRgb) < 1.0e-5f &&
        glm::length(cutoffBoundaryOptics.matteAlbedoRgb - cutoffBareOptics.matteAlbedoRgb) < 1.0e-5f;

    // 6. Muddy-shelf suppression (150 m fine mud buries coral seabed) and thick siliciclastic canyon non-overwrite.
    auto muddyShelfQuery = shallowReefQuery;
    muddyShelfQuery.process.fineSiliciclasticThicknessMeters = 150.0f;
    auto muddyShelfBareQuery = muddyShelfQuery;
    muddyShelfBareQuery.process.biogenicCarbonateThicknessMeters = 0.0f;
    const auto muddyShelfOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(muddyShelfQuery);
    const auto muddyShelfBareOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(muddyShelfBareQuery);
    const bool muddyShelfSuppressed =
        glm::length(muddyShelfOptics.matteAlbedoRgb - muddyShelfBareOptics.matteAlbedoRgb) < 0.01f &&
        muddyShelfOptics.matteAlbedoRgb.r < shallowReefOptics.matteAlbedoRgb.r - 0.25f;

    auto buriedCanyonQuery = fossilCliffQuery;
    buriedCanyonQuery.process.coarseSiliciclasticThicknessMeters = 600.0f;
    buriedCanyonQuery.process.fineSiliciclasticThicknessMeters = 300.0f;
    auto buriedCanyonAbioticQuery = buriedCanyonQuery;
    buriedCanyonAbioticQuery.process.biogenicCarbonateThicknessMeters = 0.0f;
    const auto buriedCanyonOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(buriedCanyonQuery);
    const auto buriedCanyonAbioticOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(buriedCanyonAbioticQuery);
    const bool buriedCanyonPreserved =
        glm::length(buriedCanyonOptics.matteAlbedoRgb - buriedCanyonAbioticOptics.matteAlbedoRgb) < 0.01f;

    // 7. Dense vegetation and alpine/polar snowpack cleanly cover uplifted gentle fossil reef plateaus.
    auto vegetatedFossilPlateauQuery = fossilCliffQuery;
    vegetatedFossilPlateauQuery.localSlopeMagnitudeOverride = 0.03;
    vegetatedFossilPlateauQuery.landform.seaCliffExposureWeight = 0.0f;
    vegetatedFossilPlateauQuery.landform.exposedBedrockBoost = 0.0f;
    vegetatedFossilPlateauQuery.process.grossPrecipitationMetersPerSecond = 3.5e-8f;
    vegetatedFossilPlateauQuery.process.budykoAridityIndex = 0.65f;
    vegetatedFossilPlateauQuery.process.soilThicknessMeters = 0.90f;
    vegetatedFossilPlateauQuery.process.vegetationBiomassKilogramsPerSquareMeter = 12.0f;
    const auto vegetatedFossilPlateau = surfaceExplorer::evaluateGeologicalSurfaceOptics(vegetatedFossilPlateauQuery);
    const bool vegetationNonOverride =
        vegetatedFossilPlateau.applied &&
        vegetatedFossilPlateau.matteAlbedoRgb.g > vegetatedFossilPlateau.matteAlbedoRgb.r * 1.20f &&
        vegetatedFossilPlateau.matteAlbedoRgb.g > vegetatedFossilPlateau.matteAlbedoRgb.b * 1.20f &&
        vegetatedFossilPlateau.opticalProperties.roughness >= 0.88f;

    auto snowFossilPlateauQuery = vegetatedFossilPlateauQuery;
    snowFossilPlateauQuery.surfaceTemperatureKelvin = 262.0;
    snowFossilPlateauQuery.process.soilThicknessMeters = 0.0f;
    snowFossilPlateauQuery.process.vegetationBiomassKilogramsPerSquareMeter = 0.0f;
    snowFossilPlateauQuery.process.equilibriumSnowIceFraction = 0.95f;
    const auto snowFossilPlateau = surfaceExplorer::evaluateGeologicalSurfaceOptics(snowFossilPlateauQuery);
    const bool snowNonOverride = snowFossilPlateau.applied &&
                                 snowFossilPlateau.opticalProperties.snowIceCover > 0.80f &&
                                 snowFossilPlateau.matteAlbedoRgb.b > snowFossilPlateau.matteAlbedoRgb.r &&
                                 snowFossilPlateau.matteAlbedoRgb.b > 0.75f;

    if (!shallowReefBrightIvory || !deepPelagicUnchanged || !fossilCliffBrightened || !shorelineContinuous ||
        !depthCutoffContinuous || !muddyShelfSuppressed || !buriedCanyonPreserved || !vegetationNonOverride ||
        !snowNonOverride) {
        std::fprintf(stderr,
                     "[FAIL] RealEarthGeomorphologyTests: biogenic reef/fossil optics check failed "
                     "(shallowIvory=%d deepUnchanged=%d fossilCliff=%d shoreline=%d cutoff=%d muddy=%d "
                     "buriedCanyon=%d vegetation=%d snow=%d)\n",
                     shallowReefBrightIvory ? 1 : 0, deepPelagicUnchanged ? 1 : 0, fossilCliffBrightened ? 1 : 0,
                     shorelineContinuous ? 1 : 0, depthCutoffContinuous ? 1 : 0, muddyShelfSuppressed ? 1 : 0,
                     buriedCanyonPreserved ? 1 : 0, vegetationNonOverride ? 1 : 0, snowNonOverride ? 1 : 0);
        return false;
    }
    return true;
}

} // namespace detail::realEarth

} // namespace derivean::engine::test

#include "surface-relief/VegetatedHillslopeReliefTests.hpp"

namespace derivean::engine::test {

[[nodiscard]] inline bool runRealEarthGeomorphologyTests() {
    return detail::realEarth::checkColumnLithologyPlumbingAndInterpolation() &&
           detail::realEarth::checkTectonicBiotWavelengthAndStrikeAnisotropy() &&
           detail::realEarth::checkGrandCanyonDifferentialStratigraphyAndDrainage() &&
           detail::realEarth::checkAlpineGlacialAndVolcanicReliefAndEarlyOut() &&
           detail::realEarth::checkVolcanicToFluvialAndGlacialCausalOrder() &&
           detail::realEarth::checkUsgsMineralOpticsAndSeaCliffFix() &&
           detail::realEarth::checkPedogenicSoilAndVegetationGroundcoverOptics() &&
           detail::realEarth::checkVegetatedRollingHillslopeReliefSmoothing() &&
           detail::realEarth::checkBiogenicReefAndFossilLimestoneOptics();
}

} // namespace derivean::engine::test
