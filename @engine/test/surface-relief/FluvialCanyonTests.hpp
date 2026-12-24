#pragma once

#include "surface-relief/fn/EvaluateFluvialCanyonAndTalusRelief.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::test {

[[nodiscard]] constexpr bool isFluvialTestSanitizerBuild() noexcept {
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

[[nodiscard]] inline bool verifyFluvialAnalyticalGradientParity(const char* label,
                                                                const surfaceExplorer::FluvialCanyonQuery& probe,
                                                                double maximumAllowedRelativeError = 2.0e-4) {
    const auto centerSample = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(probe);
    const auto frame =
        surfaceExplorer::detail::fluvial::buildSphericalTangentFrame(probe.unitDirection, probe.planetRadiusMeters);
    constexpr double finiteDifferenceStepMeters = 0.05;

    const auto evaluateShifted = [&](double eastMeters, double northMeters) -> double {
        surfaceExplorer::FluvialCanyonQuery shiftedQuery = probe;
        shiftedQuery.unitDirection =
            glm::normalize(frame.normalUnit + (eastMeters / probe.planetRadiusMeters) * frame.eastUnit +
                           (northMeters / probe.planetRadiusMeters) * frame.northUnit);
        shiftedQuery.preFluvialElevationMeters = probe.preFluvialElevationMeters +
                                                 eastMeters * probe.preFluvialGradientEastNorth.x +
                                                 northMeters * probe.preFluvialGradientEastNorth.y;
        return surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(shiftedQuery).elevationDeltaMeters;
    };

    const double finiteEast =
        (evaluateShifted(finiteDifferenceStepMeters, 0.0) - evaluateShifted(-finiteDifferenceStepMeters, 0.0)) /
        (2.0 * finiteDifferenceStepMeters);
    const double finiteNorth =
        (evaluateShifted(0.0, finiteDifferenceStepMeters) - evaluateShifted(0.0, -finiteDifferenceStepMeters)) /
        (2.0 * finiteDifferenceStepMeters);
    const glm::dvec2 finiteGradient{finiteEast, finiteNorth};
    const double referenceMagnitude = std::max(glm::length(finiteGradient), 1.0e-3);
    const double relativeError =
        glm::length(centerSample.analyticalGradientEastNorth - finiteGradient) / referenceMagnitude;
    if (!std::isfinite(relativeError) || relativeError >= maximumAllowedRelativeError) {
        std::fprintf(stderr,
                     "[FAIL] FluvialCanyonTests (%s): analytical vs finite-difference gradient mismatch "
                     "(analytical=(%.6f, %.6f) finite=(%.6f, %.6f) relativeError=%.6f limit=%.6f)\n",
                     label, centerSample.analyticalGradientEastNorth.x, centerSample.analyticalGradientEastNorth.y,
                     finiteGradient.x, finiteGradient.y, relativeError, maximumAllowedRelativeError);
        return false;
    }
    std::printf("[fluvial-canyon] gradient parity %-28s analytical=(%+.5f, %+.5f) finite=(%+.5f, %+.5f) error=%.5f%%\n",
                label, centerSample.analyticalGradientEastNorth.x, centerSample.analyticalGradientEastNorth.y,
                finiteGradient.x, finiteGradient.y, relativeError * 100.0);
    return true;
}

[[nodiscard]] inline bool runFluvialCanyonTests() {
    constexpr double earthRadiusMeters = 6'371'000.0;
    const glm::dvec3 patchCenterUnit = glm::normalize(glm::dvec3{0.62, 0.48, 0.62});
    const auto patchFrame =
        surfaceExplorer::detail::fluvial::buildSphericalTangentFrame(patchCenterUnit, earthRadiusMeters);

    const auto directionAtMeters = [&](double eastMeters, double northMeters) -> glm::dvec3 {
        return glm::normalize(patchFrame.normalUnit + (eastMeters / earthRadiusMeters) * patchFrame.eastUnit +
                              (northMeters / earthRadiusMeters) * patchFrame.northUnit);
    };

    // 1. Dry waterless planet invariance + molten crust + submerged ocean early-out exact 0.0 m checks.
    {
        surfaceExplorer::FluvialCanyonQuery dryGentleQuery{};
        dryGentleQuery.planetRadiusMeters = earthRadiusMeters;
        dryGentleQuery.planetSeed = 42U;
        dryGentleQuery.preFluvialElevationMeters = 850.0;
        dryGentleQuery.waterSurfaceElevationMeters = 0.0;
        dryGentleQuery.hasNearbyWaterBaseLevel = false;
        dryGentleQuery.preFluvialGradientEastNorth = glm::dvec2{0.08, -0.06};
        dryGentleQuery.surfaceTemperatureKelvin = 290.0;
        dryGentleQuery.liquidMassFraction = 0.0;
        dryGentleQuery.hasSurfaceHydrosphere = false;
        dryGentleQuery.processSample.grossPrecipitationMetersPerSecond = 0.0f;
        dryGentleQuery.processSample.runoffDischargeCubicMetersPerSecond = 0.0f;
        dryGentleQuery.processSample.budykoAridityIndex = 100.0f;
        dryGentleQuery.processSample.felsicSilicateFraction = 0.5f;
        dryGentleQuery.processSample.brittleDamage = 0.2f;

        for (int eastStep = -4; eastStep <= 4; ++eastStep) {
            for (int northStep = -4; northStep <= 4; ++northStep) {
                dryGentleQuery.unitDirection =
                    directionAtMeters(static_cast<double>(eastStep) * 650.0, static_cast<double>(northStep) * 650.0);
                const auto result = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(dryGentleQuery);
                if (result.elevationDeltaMeters != 0.0 || result.analyticalGradientEastNorth.x != 0.0 ||
                    result.analyticalGradientEastNorth.y != 0.0 || result.canyonWallExposure != 0.0f ||
                    result.riparianWetnessBoost != 0.0f || result.alluvialFloorWeight != 0.0f ||
                    result.talusApronWeight != 0.0f) {
                    std::fprintf(stderr,
                                 "[FAIL] FluvialCanyonTests: dry waterless gentle terrain produced nonzero relief\n");
                    return false;
                }
            }
        }

        surfaceExplorer::FluvialCanyonQuery zeroMoistureQuery = dryGentleQuery;
        zeroMoistureQuery.hasSurfaceHydrosphere = true;
        zeroMoistureQuery.unitDirection = patchCenterUnit;
        const auto zeroMoistureResult = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(zeroMoistureQuery);
        if (zeroMoistureResult.elevationDeltaMeters != 0.0 || zeroMoistureResult.riparianWetnessBoost != 0.0f ||
            zeroMoistureResult.alluvialFloorWeight != 0.0f) {
            std::fprintf(stderr, "[FAIL] FluvialCanyonTests: zero precipitation & discharge carved terrain\n");
            return false;
        }

        surfaceExplorer::FluvialCanyonQuery moltenQuery = dryGentleQuery;
        moltenQuery.unitDirection = patchCenterUnit;
        moltenQuery.hasSurfaceHydrosphere = true;
        moltenQuery.preFluvialGradientEastNorth = glm::dvec2{0.65, 0.0};
        moltenQuery.processSample.runoffDischargeCubicMetersPerSecond = 800.0f;
        moltenQuery.processSample.grossPrecipitationMetersPerSecond = 2.0e-8f;
        moltenQuery.surfaceTemperatureKelvin = 1250.0;
        const auto hotResult = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(moltenQuery);
        moltenQuery.surfaceTemperatureKelvin = 600.0;
        moltenQuery.liquidMassFraction = 0.08;
        const auto meltResult = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(moltenQuery);
        if (hotResult.elevationDeltaMeters != 0.0 || meltResult.elevationDeltaMeters != 0.0 ||
            hotResult.canyonWallExposure != 0.0f || meltResult.talusApronWeight != 0.0f) {
            std::fprintf(stderr, "[FAIL] FluvialCanyonTests: molten crust guard failed to return exact 0.0 m\n");
            return false;
        }

        surfaceExplorer::FluvialCanyonQuery submergedQuery = moltenQuery;
        submergedQuery.surfaceTemperatureKelvin = 285.0;
        submergedQuery.liquidMassFraction = 0.0;
        submergedQuery.hasNearbyWaterBaseLevel = true;
        submergedQuery.waterSurfaceElevationMeters = 0.0;
        submergedQuery.preFluvialElevationMeters = -120.0;
        const auto submergedResult = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(submergedQuery);
        if (submergedResult.elevationDeltaMeters != 0.0 || submergedResult.canyonWallExposure != 0.0f ||
            submergedResult.riparianWetnessBoost != 0.0f) {
            std::fprintf(stderr, "[FAIL] FluvialCanyonTests: submerged seabed produced nonzero relief\n");
            return false;
        }
    }

    // 2. Arid uplifted plateau terraced canyon check (+1,200 m above sea level, aridity = 2.5, strong Q) + base-level
    //    clamping + deep thalweg probe capture.
    surfaceExplorer::FluvialCanyonQuery aridWallProbe{};
    surfaceExplorer::FluvialCanyonQuery aridTalusProbe{};
    surfaceExplorer::FluvialCanyonQuery aridThalwegProbe{};
    double aridMinimumDeltaMeters = 0.0;
    double aridMaximumWallSlope = 0.0;
    float aridMaximumWallExposure = 0.0f;
    float aridMaximumTalusWeight = 0.0f;
    double aridDeepFloorFraction = 0.0;
    double aridMeanDepthRatio = 0.0;
    {
        surfaceExplorer::FluvialCanyonQuery aridQuery{};
        aridQuery.planetRadiusMeters = earthRadiusMeters;
        aridQuery.planetSeed = 1337U;
        aridQuery.preFluvialElevationMeters = 1200.0;
        aridQuery.waterSurfaceElevationMeters = 0.0;
        aridQuery.hasNearbyWaterBaseLevel = true;
        aridQuery.preFluvialGradientEastNorth = glm::dvec2{0.01, 0.0};
        aridQuery.downhillFlowEastNorth = glm::dvec2{1.0, 0.15};
        aridQuery.surfaceTemperatureKelvin = 296.0;
        aridQuery.liquidMassFraction = 0.0;
        aridQuery.hasSurfaceHydrosphere = true;
        aridQuery.processSample.macroSlopeMagnitude = 0.01f;
        aridQuery.processSample.budykoAridityIndex = 2.5f;
        aridQuery.processSample.runoffDischargeCubicMetersPerSecond = 500.0f;
        aridQuery.processSample.grossPrecipitationMetersPerSecond = 4.0e-9f;
        aridQuery.processSample.felsicSilicateFraction = 0.78f;
        aridQuery.processSample.brittleDamage = 0.25f;
        aridQuery.processSample.equilibriumGlacierFraction = 0.0f;

        std::array<double, 41U * 41U> aridDeltas{};
        std::size_t sampleIndex = 0U;
        for (int eastStep = -20; eastStep <= 20; ++eastStep) {
            for (int northStep = -20; northStep <= 20; ++northStep) {
                aridQuery.unitDirection =
                    directionAtMeters(static_cast<double>(eastStep) * 180.0, static_cast<double>(northStep) * 180.0);
                const auto result = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(aridQuery);
                aridDeltas[sampleIndex++] = result.elevationDeltaMeters;
                if (aridQuery.preFluvialElevationMeters + result.elevationDeltaMeters <
                    aridQuery.waterSurfaceElevationMeters) {
                    std::fprintf(stderr, "[FAIL] FluvialCanyonTests: arid canyon incised below water base level\n");
                    return false;
                }
                const double wallSlope =
                    glm::length(aridQuery.preFluvialGradientEastNorth + result.analyticalGradientEastNorth);
                if (result.elevationDeltaMeters < aridMinimumDeltaMeters) {
                    aridMinimumDeltaMeters = result.elevationDeltaMeters;
                    aridThalwegProbe = aridQuery;
                }
                if (wallSlope > aridMaximumWallSlope) {
                    aridMaximumWallSlope = wallSlope;
                    aridWallProbe = aridQuery;
                }
                if (result.canyonWallExposure > aridMaximumWallExposure) {
                    aridMaximumWallExposure = result.canyonWallExposure;
                }
                if (result.talusApronWeight > aridMaximumTalusWeight) {
                    aridMaximumTalusWeight = result.talusApronWeight;
                    aridTalusProbe = aridQuery;
                }
            }
        }

        const auto repeatFirst = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(aridWallProbe);
        const auto repeatSecond = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(aridWallProbe);
        if (repeatFirst.elevationDeltaMeters != repeatSecond.elevationDeltaMeters ||
            repeatFirst.analyticalGradientEastNorth != repeatSecond.analyticalGradientEastNorth) {
            std::fprintf(stderr, "[FAIL] FluvialCanyonTests: non-deterministic canyon evaluation\n");
            return false;
        }

        if (!(aridMinimumDeltaMeters < -40.0) || !(aridMaximumWallSlope > 0.55) || !(aridMaximumWallExposure > 0.60f) ||
            !(aridMaximumTalusWeight > 0.20f)) {
            std::fprintf(stderr,
                         "[FAIL] FluvialCanyonTests: arid plateau canyon failed targets "
                         "(minimumDelta=%.2f m maximumSlope=%.3f maximumExposure=%.3f maximumTalus=%.3f)\n",
                         aridMinimumDeltaMeters, aridMaximumWallSlope, aridMaximumWallExposure, aridMaximumTalusWeight);
            return false;
        }

        std::size_t incisedCount = 0U;
        std::size_t deepFloorCount = 0U;
        double depthSum = 0.0;
        for (const double delta : aridDeltas) {
            if (delta < -10.0) {
                ++incisedCount;
                depthSum += -delta;
                if (delta < 0.70 * aridMinimumDeltaMeters) {
                    ++deepFloorCount;
                }
            }
        }
        aridDeepFloorFraction =
            incisedCount > 0U ? (static_cast<double>(deepFloorCount) / static_cast<double>(incisedCount)) : 0.0;
        aridMeanDepthRatio = (incisedCount > 0U && aridMinimumDeltaMeters < 0.0)
                                 ? ((depthSum / static_cast<double>(incisedCount)) / (-aridMinimumDeltaMeters))
                                 : 0.0;

        for (const double lowElevationMeters : {12.0, 2.5}) {
            surfaceExplorer::FluvialCanyonQuery coastalQuery = aridQuery;
            coastalQuery.preFluvialElevationMeters = lowElevationMeters;
            coastalQuery.waterSurfaceElevationMeters = 0.0;
            coastalQuery.hasNearbyWaterBaseLevel = true;
            coastalQuery.processSample.runoffDischargeCubicMetersPerSecond = 5000.0f;
            for (int eastStep = -12; eastStep <= 12; ++eastStep) {
                for (int northStep = -12; northStep <= 12; ++northStep) {
                    coastalQuery.unitDirection = directionAtMeters(static_cast<double>(eastStep) * 240.0,
                                                                   static_cast<double>(northStep) * 240.0);
                    const auto coastalResult = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(coastalQuery);
                    const double finalElevation = lowElevationMeters + coastalResult.elevationDeltaMeters;
                    if (finalElevation < coastalQuery.waterSurfaceElevationMeters + 0.24) {
                        std::fprintf(stderr,
                                     "[FAIL] FluvialCanyonTests: low coastal canyon breached base level "
                                     "(pre=%.2f final=%.4f base=%.2f)\n",
                                     lowElevationMeters, finalElevation, coastalQuery.waterSurfaceElevationMeters);
                        return false;
                    }
                }
            }
        }
    }

    // 3. Humid valley floodplain & riparian check + glacial parabolic U-trough cross-section comparison.
    surfaceExplorer::FluvialCanyonQuery humidFlankProbe{};
    surfaceExplorer::FluvialCanyonQuery glacialWallProbe{};
    {
        surfaceExplorer::FluvialCanyonQuery humidQuery{};
        humidQuery.planetRadiusMeters = earthRadiusMeters;
        humidQuery.planetSeed = 1337U;
        humidQuery.preFluvialElevationMeters = 360.0;
        humidQuery.waterSurfaceElevationMeters = 0.0;
        humidQuery.hasNearbyWaterBaseLevel = true;
        humidQuery.preFluvialGradientEastNorth = glm::dvec2{0.02, -0.01};
        humidQuery.downhillFlowEastNorth = glm::dvec2{1.0, 0.15};
        humidQuery.surfaceTemperatureKelvin = 290.0;
        humidQuery.hasSurfaceHydrosphere = true;
        humidQuery.processSample.macroSlopeMagnitude = static_cast<float>(std::hypot(0.02, -0.01));
        humidQuery.processSample.budykoAridityIndex = 0.50f;
        humidQuery.processSample.runoffDischargeCubicMetersPerSecond = 320.0f;
        humidQuery.processSample.grossPrecipitationMetersPerSecond = 4.5e-8f;
        humidQuery.processSample.felsicSilicateFraction = 0.65f;
        humidQuery.processSample.brittleDamage = 0.20f;
        humidQuery.processSample.equilibriumGlacierFraction = 0.0f;

        float maximumAlluvialFloor = 0.0f;
        float maximumRiparianWetness = 0.0f;
        double maximumHumidSlope = 0.0;
        for (int eastStep = -18; eastStep <= 18; ++eastStep) {
            for (int northStep = -18; northStep <= 18; ++northStep) {
                humidQuery.unitDirection =
                    directionAtMeters(static_cast<double>(eastStep) * 180.0, static_cast<double>(northStep) * 180.0);
                const auto result = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(humidQuery);
                maximumAlluvialFloor = std::max(maximumAlluvialFloor, result.alluvialFloorWeight);
                maximumRiparianWetness = std::max(maximumRiparianWetness, result.riparianWetnessBoost);
                const double slope = glm::length(result.analyticalGradientEastNorth);
                if (slope > maximumHumidSlope) {
                    maximumHumidSlope = slope;
                    humidFlankProbe = humidQuery;
                }
            }
        }
        if (!(maximumAlluvialFloor > 0.40f) || !(maximumRiparianWetness > 0.30f)) {
            std::fprintf(stderr,
                         "[FAIL] FluvialCanyonTests: humid valley floodplain/riparian check failed "
                         "(alluvial=%.3f riparian=%.3f)\n",
                         maximumAlluvialFloor, maximumRiparianWetness);
            return false;
        }

        surfaceExplorer::FluvialCanyonQuery glacialQuery{};
        glacialQuery.planetRadiusMeters = earthRadiusMeters;
        glacialQuery.planetSeed = 1337U;
        glacialQuery.preFluvialElevationMeters = 1200.0;
        glacialQuery.waterSurfaceElevationMeters = 0.0;
        glacialQuery.hasNearbyWaterBaseLevel = true;
        glacialQuery.preFluvialGradientEastNorth = glm::dvec2{0.01, 0.0};
        glacialQuery.downhillFlowEastNorth = glm::dvec2{1.0, 0.15};
        glacialQuery.surfaceTemperatureKelvin = 263.0;
        glacialQuery.hasSurfaceHydrosphere = true;
        glacialQuery.processSample.macroSlopeMagnitude = 0.01f;
        glacialQuery.processSample.budykoAridityIndex = 0.80f;
        glacialQuery.processSample.runoffDischargeCubicMetersPerSecond = 500.0f;
        glacialQuery.processSample.grossPrecipitationMetersPerSecond = 2.0e-8f;
        glacialQuery.processSample.felsicSilicateFraction = 0.78f;
        glacialQuery.processSample.brittleDamage = 0.25f;
        glacialQuery.processSample.equilibriumGlacierFraction = 0.90f;

        std::array<double, 41U * 41U> glacialDeltas{};
        std::size_t glacialIndex = 0U;
        double glacialMinimumDeltaMeters = 0.0;
        double glacialMaximumSlope = 0.0;
        float glacialMaximumRiparian = 0.0f;
        for (int eastStep = -20; eastStep <= 20; ++eastStep) {
            for (int northStep = -20; northStep <= 20; ++northStep) {
                glacialQuery.unitDirection =
                    directionAtMeters(static_cast<double>(eastStep) * 180.0, static_cast<double>(northStep) * 180.0);
                const auto result = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(glacialQuery);
                glacialDeltas[glacialIndex++] = result.elevationDeltaMeters;
                glacialMinimumDeltaMeters = std::min(glacialMinimumDeltaMeters, result.elevationDeltaMeters);
                glacialMaximumRiparian = std::max(glacialMaximumRiparian, result.riparianWetnessBoost);
                const double slope = glm::length(result.analyticalGradientEastNorth);
                if (slope > glacialMaximumSlope) {
                    glacialMaximumSlope = slope;
                    glacialWallProbe = glacialQuery;
                }
            }
        }
        std::size_t glacialIncisedCount = 0U;
        std::size_t glacialDeepFloorCount = 0U;
        double glacialDepthSum = 0.0;
        for (const double delta : glacialDeltas) {
            if (delta < -10.0) {
                ++glacialIncisedCount;
                glacialDepthSum += -delta;
                if (delta < 0.70 * glacialMinimumDeltaMeters) {
                    ++glacialDeepFloorCount;
                }
            }
        }
        const double glacialDeepFloorFraction =
            glacialIncisedCount > 0U
                ? (static_cast<double>(glacialDeepFloorCount) / static_cast<double>(glacialIncisedCount))
                : 0.0;
        const double glacialMeanDepthRatio =
            (glacialIncisedCount > 0U && glacialMinimumDeltaMeters < 0.0)
                ? ((glacialDepthSum / static_cast<double>(glacialIncisedCount)) / (-glacialMinimumDeltaMeters))
                : 0.0;
        std::printf(
            "[fluvial-canyon] arid minimumDelta=%.1f m maximumSlope=%.2f wallExposure=%.2f talus=%.2f deepFloor=%.3f "
            "meanRatio=%.3f | humid alluvial=%.2f riparian=%.2f | glacial deepFloor=%.3f meanRatio=%.3f\n",
            aridMinimumDeltaMeters, aridMaximumWallSlope, aridMaximumWallExposure, aridMaximumTalusWeight,
            aridDeepFloorFraction, aridMeanDepthRatio, maximumAlluvialFloor, maximumRiparianWetness,
            glacialDeepFloorFraction, glacialMeanDepthRatio);
        if (!(glacialDeepFloorFraction > aridDeepFloorFraction * 1.15) ||
            !(glacialMeanDepthRatio > aridMeanDepthRatio) || !(glacialMaximumRiparian < 0.05f)) {
            std::fprintf(stderr,
                         "[FAIL] FluvialCanyonTests: glacial U-trough failed broader flat-bottom check "
                         "(glacialDeep=%.3f aridDeep=%.3f glacialMean=%.3f aridMean=%.3f glacialRiparian=%.3f)\n",
                         glacialDeepFloorFraction, aridDeepFloorFraction, glacialMeanDepthRatio, aridMeanDepthRatio,
                         glacialMaximumRiparian);
            return false;
        }
    }

    // 3b. Planetary L=4 interior plain datum & macro-slope regression: dead-flat humid elevated craton (+5,514 m with
    //     +3,022 m ocean datum, slope 0.001) must carve only shallow gentle valleys (< 55 m, low wall exposure) rather
    //     than 240 m flat-topped grey residual mesas, while a sloped arid highland canyon (slope 0.010, aridity 2.8,
    //     Q = 120 m^3/s) still carves deep (> 90 m) exposed terraced walls, and endorheic basins below sea level do not
    //     carve ocean-graded canyons.
    {
        surfaceExplorer::FluvialCanyonQuery flatCratonQuery{};
        flatCratonQuery.planetRadiusMeters = earthRadiusMeters;
        flatCratonQuery.planetSeed = 1337U;
        flatCratonQuery.preFluvialElevationMeters = 5'514.0;
        flatCratonQuery.waterSurfaceElevationMeters = 3'022.0;
        flatCratonQuery.hasNearbyWaterBaseLevel = false;
        flatCratonQuery.preFluvialGradientEastNorth = glm::dvec2{0.001, 0.0};
        flatCratonQuery.downhillFlowEastNorth = glm::dvec2{1.0, 0.0};
        flatCratonQuery.surfaceTemperatureKelvin = 294.0;
        flatCratonQuery.hasSurfaceHydrosphere = true;
        flatCratonQuery.processSample.macroSlopeMagnitude = 0.001f;
        flatCratonQuery.processSample.budykoAridityIndex = 0.60f;
        flatCratonQuery.processSample.runoffDischargeCubicMetersPerSecond = 20.0f;
        flatCratonQuery.processSample.grossPrecipitationMetersPerSecond = 2.5e-8f;
        flatCratonQuery.processSample.felsicSilicateFraction = 0.80f;
        flatCratonQuery.processSample.brittleDamage = 0.05f;

        double flatCratonMinimumDeltaMeters = 0.0;
        float flatCratonMaximumWallExposure = 0.0f;
        double highFlowCratonMinimumDeltaMeters = 0.0;
        float highFlowCratonMaximumWallExposure = 0.0f;
        surfaceExplorer::FluvialCanyonQuery highFlowCratonQuery = flatCratonQuery;
        highFlowCratonQuery.processSample.runoffDischargeCubicMetersPerSecond = 1'000.0f;
        for (int eastStep = -16; eastStep <= 16; ++eastStep) {
            for (int northStep = -16; northStep <= 16; ++northStep) {
                const glm::dvec3 direction =
                    directionAtMeters(static_cast<double>(eastStep) * 180.0, static_cast<double>(northStep) * 180.0);
                flatCratonQuery.unitDirection = direction;
                highFlowCratonQuery.unitDirection = direction;
                const auto lowFlowResult = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(flatCratonQuery);
                const auto highFlowResult = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(highFlowCratonQuery);
                flatCratonMinimumDeltaMeters =
                    std::min(flatCratonMinimumDeltaMeters, lowFlowResult.elevationDeltaMeters);
                flatCratonMaximumWallExposure =
                    std::max(flatCratonMaximumWallExposure, lowFlowResult.canyonWallExposure);
                highFlowCratonMinimumDeltaMeters =
                    std::min(highFlowCratonMinimumDeltaMeters, highFlowResult.elevationDeltaMeters);
                highFlowCratonMaximumWallExposure =
                    std::max(highFlowCratonMaximumWallExposure, highFlowResult.canyonWallExposure);
            }
        }

        surfaceExplorer::FluvialCanyonQuery slopedHighlandCanyonQuery{};
        slopedHighlandCanyonQuery.planetRadiusMeters = earthRadiusMeters;
        slopedHighlandCanyonQuery.planetSeed = 1337U;
        slopedHighlandCanyonQuery.preFluvialElevationMeters = 4'222.0;
        slopedHighlandCanyonQuery.waterSurfaceElevationMeters = 3'022.0;
        slopedHighlandCanyonQuery.hasNearbyWaterBaseLevel = false;
        slopedHighlandCanyonQuery.preFluvialGradientEastNorth = glm::dvec2{0.010, 0.0};
        slopedHighlandCanyonQuery.downhillFlowEastNorth = glm::dvec2{1.0, 0.15};
        slopedHighlandCanyonQuery.surfaceTemperatureKelvin = 296.0;
        slopedHighlandCanyonQuery.hasSurfaceHydrosphere = true;
        slopedHighlandCanyonQuery.processSample.macroSlopeMagnitude = 0.010f;
        slopedHighlandCanyonQuery.processSample.budykoAridityIndex = 2.80f;
        slopedHighlandCanyonQuery.processSample.runoffDischargeCubicMetersPerSecond = 120.0f;
        slopedHighlandCanyonQuery.processSample.grossPrecipitationMetersPerSecond = 4.0e-9f;
        slopedHighlandCanyonQuery.processSample.felsicSilicateFraction = 0.78f;
        slopedHighlandCanyonQuery.processSample.brittleDamage = 0.25f;

        double highlandCanyonMinimumDeltaMeters = 0.0;
        double highlandCanyonMaximumSlope = 0.0;
        float highlandCanyonMaximumWallExposure = 0.0f;
        surfaceExplorer::FluvialCanyonQuery highlandCanyonWallProbe{};
        for (int eastStep = -18; eastStep <= 18; ++eastStep) {
            for (int northStep = -18; northStep <= 18; ++northStep) {
                slopedHighlandCanyonQuery.unitDirection =
                    directionAtMeters(static_cast<double>(eastStep) * 180.0, static_cast<double>(northStep) * 180.0);
                const auto result = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(slopedHighlandCanyonQuery);
                highlandCanyonMinimumDeltaMeters =
                    std::min(highlandCanyonMinimumDeltaMeters, result.elevationDeltaMeters);
                highlandCanyonMaximumWallExposure =
                    std::max(highlandCanyonMaximumWallExposure, result.canyonWallExposure);
                const double slope = glm::length(slopedHighlandCanyonQuery.preFluvialGradientEastNorth +
                                                 result.analyticalGradientEastNorth);
                if (slope > highlandCanyonMaximumSlope) {
                    highlandCanyonMaximumSlope = slope;
                    highlandCanyonWallProbe = slopedHighlandCanyonQuery;
                }
            }
        }

        surfaceExplorer::FluvialCanyonQuery aridFlatPlateauQuery{};
        aridFlatPlateauQuery.planetRadiusMeters = earthRadiusMeters;
        aridFlatPlateauQuery.planetSeed = 1337U;
        aridFlatPlateauQuery.preFluvialElevationMeters = 5'006.0;
        aridFlatPlateauQuery.waterSurfaceElevationMeters = 3'022.0;
        aridFlatPlateauQuery.hasNearbyWaterBaseLevel = false;
        aridFlatPlateauQuery.preFluvialGradientEastNorth = glm::dvec2{0.001, 0.0};
        aridFlatPlateauQuery.downhillFlowEastNorth = glm::dvec2{1.0, 0.15};
        aridFlatPlateauQuery.surfaceTemperatureKelvin = 286.0;
        aridFlatPlateauQuery.hasSurfaceHydrosphere = true;
        aridFlatPlateauQuery.processSample.macroSlopeMagnitude = 0.001f;
        aridFlatPlateauQuery.processSample.drainageAreaRatio = 4.5f;
        aridFlatPlateauQuery.processSample.budykoAridityIndex = 2.80f;
        aridFlatPlateauQuery.processSample.runoffDischargeCubicMetersPerSecond = 10.0f;
        aridFlatPlateauQuery.processSample.grossPrecipitationMetersPerSecond = 2.0e-9f;
        aridFlatPlateauQuery.processSample.felsicSilicateFraction = 0.78f;
        aridFlatPlateauQuery.processSample.brittleDamage = 0.25f;

        double aridFlatPlateauMinimumDeltaMeters = 0.0;
        float aridFlatPlateauMaximumWallExposure = 0.0f;
        double aridFlatPlateauMaximumSlope = 0.0;
        surfaceExplorer::FluvialCanyonQuery aridFlatPlateauWallProbe{};
        for (int eastStep = -18; eastStep <= 18; ++eastStep) {
            for (int northStep = -18; northStep <= 18; ++northStep) {
                aridFlatPlateauQuery.unitDirection =
                    directionAtMeters(static_cast<double>(eastStep) * 180.0, static_cast<double>(northStep) * 180.0);
                const auto result = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(aridFlatPlateauQuery);
                aridFlatPlateauMinimumDeltaMeters =
                    std::min(aridFlatPlateauMinimumDeltaMeters, result.elevationDeltaMeters);
                aridFlatPlateauMaximumWallExposure =
                    std::max(aridFlatPlateauMaximumWallExposure, result.canyonWallExposure);
                const double slope =
                    glm::length(aridFlatPlateauQuery.preFluvialGradientEastNorth + result.analyticalGradientEastNorth);
                if (slope > aridFlatPlateauMaximumSlope) {
                    aridFlatPlateauMaximumSlope = slope;
                    aridFlatPlateauWallProbe = aridFlatPlateauQuery;
                }
            }
        }

        surfaceExplorer::FluvialCanyonQuery endorheicBasinQuery = flatCratonQuery;
        endorheicBasinQuery.unitDirection = patchCenterUnit;
        endorheicBasinQuery.preFluvialElevationMeters = 2'900.0;
        const auto endorheicResult = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(endorheicBasinQuery);

        // Krok 3 checks: wide flat-floored humid alluvial valley (flattening > 0.70, depth > -20 m, zero 320 m gullies)
        // vs narrow steep arid plateau canyon with dead-flat intact mesa rim (>= 60% undisturbed plateau), plus exact
        // < 0.02% analytical gradient parity on valleyFloorFlattening.
        surfaceExplorer::FluvialCanyonQuery humidPlainRiverQuery = flatCratonQuery;
        humidPlainRiverQuery.preFluvialElevationMeters = 465.5;
        humidPlainRiverQuery.waterSurfaceElevationMeters = 0.0;
        humidPlainRiverQuery.processSample.macroSlopeMagnitude = 0.0015f;
        humidPlainRiverQuery.processSample.drainageAreaRatio = 5.0f;
        humidPlainRiverQuery.processSample.runoffDischargeCubicMetersPerSecond = 350.0f;
        double humidPlainMinimumDelta = 0.0;
        double humidPlainMaximumFlattening = 0.0;
        double humidPlainMaximumSlope = 0.0;
        surfaceExplorer::FluvialCanyonQuery flatteningEdgeProbe{};
        double bestFlatteningGradient = 0.0;
        for (int eastStep = -18; eastStep <= 18; ++eastStep) {
            for (int northStep = -18; northStep <= 18; ++northStep) {
                humidPlainRiverQuery.unitDirection =
                    directionAtMeters(static_cast<double>(eastStep) * 400.0, static_cast<double>(northStep) * 400.0);
                const auto result = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(humidPlainRiverQuery);
                humidPlainMinimumDelta = std::min(humidPlainMinimumDelta, result.elevationDeltaMeters);
                humidPlainMaximumFlattening = std::max(humidPlainMaximumFlattening, result.valleyFloorFlattening);
                humidPlainMaximumSlope =
                    std::max(humidPlainMaximumSlope, glm::length(result.analyticalGradientEastNorth));
                const double flatteningSlope = glm::length(result.valleyFloorFlatteningGradientEastNorth);
                if (flatteningSlope > bestFlatteningGradient) {
                    bestFlatteningGradient = flatteningSlope;
                    flatteningEdgeProbe = humidPlainRiverQuery;
                }
            }
        }
        int aridMesaRimCount = 0;
        constexpr int mesaSide = 37;
        for (int eastStep = -18; eastStep <= 18; ++eastStep) {
            for (int northStep = -18; northStep <= 18; ++northStep) {
                aridFlatPlateauQuery.unitDirection =
                    directionAtMeters(static_cast<double>(eastStep) * 400.0, static_cast<double>(northStep) * 400.0);
                if (std::abs(surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(aridFlatPlateauQuery)
                                 .elevationDeltaMeters) < 0.05) {
                    ++aridMesaRimCount;
                }
            }
        }
        const double aridMesaRimFraction =
            static_cast<double>(aridMesaRimCount) / static_cast<double>(mesaSide * mesaSide);
        const auto flatteningCenter = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(flatteningEdgeProbe);
        const auto flatteningFrame = surfaceExplorer::detail::fluvial::buildSphericalTangentFrame(
            flatteningEdgeProbe.unitDirection, flatteningEdgeProbe.planetRadiusMeters);
        const auto sampleFlattening = [&](double eastOffsetMeters, double northOffsetMeters) -> double {
            auto shifted = flatteningEdgeProbe;
            shifted.unitDirection = glm::normalize(
                flatteningFrame.normalUnit +
                (eastOffsetMeters / flatteningEdgeProbe.planetRadiusMeters) * flatteningFrame.eastUnit +
                (northOffsetMeters / flatteningEdgeProbe.planetRadiusMeters) * flatteningFrame.northUnit);
            shifted.preFluvialElevationMeters = flatteningEdgeProbe.preFluvialElevationMeters +
                                                eastOffsetMeters * flatteningEdgeProbe.preFluvialGradientEastNorth.x +
                                                northOffsetMeters * flatteningEdgeProbe.preFluvialGradientEastNorth.y;
            return surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(shifted).valleyFloorFlattening;
        };
        const glm::dvec2 finiteFlatteningGradient{(sampleFlattening(0.05, 0.0) - sampleFlattening(-0.05, 0.0)) / 0.10,
                                                  (sampleFlattening(0.0, 0.05) - sampleFlattening(0.0, -0.05)) / 0.10};
        const double flatteningGradientError =
            glm::length(flatteningCenter.valleyFloorFlatteningGradientEastNorth - finiteFlatteningGradient) /
            std::max(glm::length(finiteFlatteningGradient), 1.0e-5);
        std::printf("[fluvial-canyon-k3] humidPlainRiver minDelta=%.2f m maxSlope=%.4f maxFlattening=%.3f "
                    "flatteningGradErr=%.5f%% | aridIntactMesaRim=%.1f%%\n",
                    humidPlainMinimumDelta, humidPlainMaximumSlope, humidPlainMaximumFlattening,
                    flatteningGradientError * 100.0, aridMesaRimFraction * 100.0);
        if (!(humidPlainMinimumDelta < -5.0) || !(humidPlainMinimumDelta > -20.0) ||
            !(humidPlainMaximumFlattening > 0.70) || !(humidPlainMaximumSlope < 0.05) ||
            !(aridMesaRimFraction >= 0.50) || !(flatteningGradientError < 2.0e-4)) {
            std::fprintf(stderr,
                         "[FAIL] FluvialCanyonTests: Krok 3 humid-alluvial vs arid-mesa-rim check failed "
                         "(humidMin=%.2f m slope=%.4f flat=%.3f flatGradErr=%.5f mesaRim=%.2f)\n",
                         humidPlainMinimumDelta, humidPlainMaximumSlope, humidPlainMaximumFlattening,
                         flatteningGradientError, aridMesaRimFraction);
            return false;
        }

        std::printf(
            "[fluvial-canyon] flatCraton(Q=20)=%.1f m exp=%.3f | flatCraton(Q=1000)=%.1f m exp=%.3f | "
            "aridFlatPlateau(Q=10)=%.1f m slope=%.2f exp=%.2f | slopedCanyon(Q=120)=%.1f m slope=%.2f exp=%.2f\n",
            flatCratonMinimumDeltaMeters, static_cast<double>(flatCratonMaximumWallExposure),
            highFlowCratonMinimumDeltaMeters, static_cast<double>(highFlowCratonMaximumWallExposure),
            aridFlatPlateauMinimumDeltaMeters, aridFlatPlateauMaximumSlope,
            static_cast<double>(aridFlatPlateauMaximumWallExposure), highlandCanyonMinimumDeltaMeters,
            highlandCanyonMaximumSlope, static_cast<double>(highlandCanyonMaximumWallExposure));
        if (!(flatCratonMinimumDeltaMeters == 0.0) || !(flatCratonMaximumWallExposure == 0.0f) ||
            !(highFlowCratonMinimumDeltaMeters < -5.0) || !(highFlowCratonMinimumDeltaMeters > -20.0) ||
            !(highFlowCratonMaximumWallExposure < 0.05f) || !(aridFlatPlateauMinimumDeltaMeters < -90.0) ||
            !(aridFlatPlateauMaximumWallExposure > 0.70f) || !(highlandCanyonMinimumDeltaMeters < -90.0) ||
            !(highlandCanyonMaximumSlope > 0.55) || !(highlandCanyonMaximumWallExposure > 0.65f) ||
            endorheicResult.elevationDeltaMeters != 0.0 ||
            !verifyFluvialAnalyticalGradientParity("arid-flat-plateau-canyon", aridFlatPlateauWallProbe, 2.0e-4) ||
            !verifyFluvialAnalyticalGradientParity("sloped-highland-canyon", highlandCanyonWallProbe)) {
            std::fprintf(stderr,
                         "[FAIL] FluvialCanyonTests: planetary macro-slope datum regression failed "
                         "(flatQ20=%.2f m exp=%.3f flatQ1000=%.2f m exp=%.3f aridPlateau=%.2f m exp=%.3f "
                         "highland=%.2f m slope=%.2f exp=%.3f endorheic=%.4f m)\n",
                         flatCratonMinimumDeltaMeters, static_cast<double>(flatCratonMaximumWallExposure),
                         highFlowCratonMinimumDeltaMeters, static_cast<double>(highFlowCratonMaximumWallExposure),
                         aridFlatPlateauMinimumDeltaMeters, static_cast<double>(aridFlatPlateauMaximumWallExposure),
                         highlandCanyonMinimumDeltaMeters, highlandCanyonMaximumSlope,
                         static_cast<double>(highlandCanyonMaximumWallExposure), endorheicResult.elevationDeltaMeters);
            return false;
        }
    }

    // 4. Dry steep cliff caprock benches & talus scree (Process B) + [R1 P2-6] [-20 m, +20 m] sweep through 0.0 m.
    surfaceExplorer::FluvialCanyonQuery dryCliffProbe{};
    {
        surfaceExplorer::FluvialCanyonQuery cliffQuery{};
        cliffQuery.unitDirection = patchCenterUnit;
        cliffQuery.planetRadiusMeters = earthRadiusMeters;
        cliffQuery.planetSeed = 99U;
        cliffQuery.preFluvialGradientEastNorth = glm::dvec2{0.58, 0.12};
        cliffQuery.surfaceTemperatureKelvin = 280.0;
        cliffQuery.hasSurfaceHydrosphere = false;
        cliffQuery.hasNearbyWaterBaseLevel = false;
        cliffQuery.processSample.brittleDamage = 0.20f;
        cliffQuery.processSample.felsicSilicateFraction = 0.70f;

        double minimumBenchMeters = 0.0;
        double maximumBenchMeters = 0.0;
        float maximumCliffTalus = 0.0f;
        double maximumBenchGradient = 0.0;
        for (int elevationStep = 0; elevationStep <= 100; ++elevationStep) {
            cliffQuery.preFluvialElevationMeters = 100.0 + static_cast<double>(elevationStep) * 1.5;
            const auto result = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(cliffQuery);
            minimumBenchMeters = std::min(minimumBenchMeters, result.elevationDeltaMeters);
            maximumBenchMeters = std::max(maximumBenchMeters, result.elevationDeltaMeters);
            maximumCliffTalus = std::max(maximumCliffTalus, result.talusApronWeight);
            const double effectiveEastSlope =
                cliffQuery.preFluvialGradientEastNorth.x + result.analyticalGradientEastNorth.x;
            if (!(effectiveEastSlope > 0.0) || result.riparianWetnessBoost != 0.0f ||
                result.alluvialFloorWeight != 0.0f) {
                std::fprintf(stderr, "[FAIL] FluvialCanyonTests: dry steep cliff inverted slope or emitted wet\n");
                return false;
            }
            const double gradientNorm = glm::length(result.analyticalGradientEastNorth);
            if (gradientNorm > maximumBenchGradient) {
                maximumBenchGradient = gradientNorm;
                dryCliffProbe = cliffQuery;
            }
        }
        if (!(maximumBenchMeters > 1.0) || !(minimumBenchMeters < -1.0) || !(maximumBenchMeters < 9.0) ||
            !(maximumCliffTalus > 0.25f)) {
            std::fprintf(stderr,
                         "[FAIL] FluvialCanyonTests: dry cliff caprock bench/talus range failed "
                         "(min=%.2f m max=%.2f m talus=%.3f)\n",
                         minimumBenchMeters, maximumBenchMeters, maximumCliffTalus);
            return false;
        }

        // Sweep across z = 0.0 m (-20 m .. +20 m) on a dry steep cliff verifying zero discontinuity & < 1% FD parity.
        double previousDelta = 0.0;
        double maximumZeroCrossingStep = 0.0;
        for (int step = -40; step <= 40; ++step) {
            cliffQuery.preFluvialElevationMeters = static_cast<double>(step) * 0.5;
            const double delta = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(cliffQuery).elevationDeltaMeters;
            if (step > -40) {
                maximumZeroCrossingStep = std::max(maximumZeroCrossingStep, std::abs(delta - previousDelta));
            }
            previousDelta = delta;
        }
        cliffQuery.preFluvialElevationMeters = 0.0;
        if (!(maximumZeroCrossingStep < 0.5) ||
            !verifyFluvialAnalyticalGradientParity("dry-cliff-zero-datum", cliffQuery, 0.01)) {
            std::fprintf(stderr,
                         "[FAIL] FluvialCanyonTests: dry cliff z=0.0 m discontinuity detected (maxStep=%.4f m)\n",
                         maximumZeroCrossingStep);
            return false;
        }
    }

    // 5. [R1 P1-2] Drainage-divide continuity sweep across downhillFlowEastNorth == (0, 0) on steep flank (|g| = 0.5).
    {
        surfaceExplorer::FluvialCanyonQuery divideQuery = aridWallProbe;
        divideQuery.preFluvialGradientEastNorth = glm::dvec2{0.50, 0.0};
        divideQuery.downhillFlowEastNorth = glm::dvec2{0.0, 0.0};
        divideQuery.useGradientFlowFallback = false;
        const std::array<double, 13U> flowSteps{-2.0e-2, -5.0e-3, -1.5e-4, -1.05e-4, -9.5e-5, -1.0e-5, 0.0,
                                                1.0e-5,  9.5e-5,  1.05e-4, 1.5e-4,   5.0e-3,  2.0e-2};
        double previousDelta = 0.0;
        double maximumDivideJump = 0.0;
        for (std::size_t index = 0U; index < flowSteps.size(); ++index) {
            divideQuery.downhillFlowEastNorth = glm::dvec2{flowSteps[index], 0.0};
            const double delta = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(divideQuery).elevationDeltaMeters;
            if (index > 0U) {
                maximumDivideJump = std::max(maximumDivideJump, std::abs(delta - previousDelta));
            }
            previousDelta = delta;
        }
        if (!(maximumDivideJump < 0.5)) {
            std::fprintf(stderr,
                         "[FAIL] FluvialCanyonTests: drainage-divide jump across downhillFlow=0 (maxJump=%.3f m)\n",
                         maximumDivideJump);
            return false;
        }
    }

    // 6. [R1 P1-4] North & South Pole neighborhood continuity across r = 6.37 m + lat=89.5 & 89.99 deg FD parity.
    for (const double poleSign : {1.0, -1.0}) {
        const auto polarDirectionAtMeters = [&](double radiusOffsetMeters, double azimuthRadians) noexcept {
            const double angle = radiusOffsetMeters / earthRadiusMeters;
            return glm::normalize(glm::dvec3{std::sin(angle) * std::cos(azimuthRadians), poleSign * std::cos(angle),
                                             std::sin(angle) * std::sin(azimuthRadians)});
        };
        const std::array<double, 6U> radiiMeters{1.0, 6.3, 6.5, 100.0, 500.0, 10'000.0};
        for (const double radiusMeters : radiiMeters) {
            auto firstProbe = aridWallProbe;
            firstProbe.unitDirection = polarDirectionAtMeters(radiusMeters, 0.73);
            auto secondProbe = aridWallProbe;
            secondProbe.unitDirection = polarDirectionAtMeters(radiusMeters + 0.2, 0.73);
            const double stepDelta =
                std::abs(surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(secondProbe).elevationDeltaMeters -
                         surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(firstProbe).elevationDeltaMeters);
            if (!std::isfinite(stepDelta) || !(stepDelta < 0.5)) {
                std::fprintf(stderr, "[FAIL] FluvialCanyonTests: pole=%.0f r=%.2f m 0.2m-step jump=%.4f m (>= 0.5 m)\n",
                             poleSign, radiusMeters, stepDelta);
                return false;
            }
        }
        for (const double latitudeDegrees : {89.5, 89.99}) {
            const double latitudeRadians = poleSign * latitudeDegrees * (std::numbers::pi / 180.0);
            const double cosineLatitude = std::cos(latitudeRadians);
            auto highLatitudeProbe = aridWallProbe;
            highLatitudeProbe.unitDirection = glm::normalize(glm::dvec3{
                cosineLatitude * std::cos(0.73), std::sin(latitudeRadians), cosineLatitude * std::sin(0.73)});
            if (!verifyFluvialAnalyticalGradientParity("fluvial-high-latitude", highLatitudeProbe)) {
                return false;
            }
        }
        auto taperProbe = aridWallProbe;
        taperProbe.unitDirection = polarDirectionAtMeters(500.0, 0.73);
        if (!verifyFluvialAnalyticalGradientParity("fluvial-polar-taper", taperProbe)) {
            return false;
        }
    }

    // 7. Analytical vs central finite-difference gradient parity across all regimes + [R1 P1-3] coastal valley-floor
    //    smoothCapPowerFour precision check (< 0.05% error at rawHead=25 m, Q=5000).
    surfaceExplorer::FluvialCanyonQuery coastalMouthProbe = aridWallProbe;
    coastalMouthProbe.preFluvialElevationMeters = 18.0;
    coastalMouthProbe.preFluvialGradientEastNorth = glm::dvec2{0.04, 0.02};
    coastalMouthProbe.waterSurfaceElevationMeters = 0.0;
    coastalMouthProbe.hasNearbyWaterBaseLevel = true;
    coastalMouthProbe.processSample.macroSlopeMagnitude = static_cast<float>(std::hypot(0.04, 0.02));
    coastalMouthProbe.processSample.runoffDischargeCubicMetersPerSecond = 800.0f;

    surfaceExplorer::FluvialCanyonQuery coastalFloorProbe = aridThalwegProbe;
    coastalFloorProbe.preFluvialElevationMeters = 25.0;
    coastalFloorProbe.preFluvialGradientEastNorth = glm::dvec2{0.06, -0.04};
    coastalFloorProbe.waterSurfaceElevationMeters = 0.0;
    coastalFloorProbe.hasNearbyWaterBaseLevel = true;
    coastalFloorProbe.processSample.macroSlopeMagnitude = static_cast<float>(std::hypot(0.06, -0.04));
    coastalFloorProbe.processSample.runoffDischargeCubicMetersPerSecond = 5000.0f;

    if (!verifyFluvialAnalyticalGradientParity("arid-canyon-wall", aridWallProbe) ||
        !verifyFluvialAnalyticalGradientParity("arid-talus-apron", aridTalusProbe) ||
        !verifyFluvialAnalyticalGradientParity("humid-valley-flank", humidFlankProbe) ||
        !verifyFluvialAnalyticalGradientParity("glacial-trough-wall", glacialWallProbe) ||
        !verifyFluvialAnalyticalGradientParity("dry-cliff-caprock-bench", dryCliffProbe) ||
        !verifyFluvialAnalyticalGradientParity("coastal-base-level-clamp", coastalMouthProbe) ||
        !verifyFluvialAnalyticalGradientParity("coastal-valley-floor-cap", coastalFloorProbe, 5.0e-4)) {
        return false;
    }

    // 7b. Curved upstream surface stationary-point continuity: upstream gradient vanishing at local
    // peaks/troughs/saddles
    //     must NOT collapse stream power or produce needle spikes inside an active incised valley.
    {
        surfaceExplorer::FluvialCanyonQuery curvedBase = aridThalwegProbe;
        curvedBase.preFluvialElevationMeters = 420.0;
        curvedBase.processSample.macroSlopeMagnitude = 0.035f;
        curvedBase.processSample.runoffDischargeCubicMetersPerSecond = 500.0f;
        const auto curvedFrame = surfaceExplorer::detail::fluvial::buildSphericalTangentFrame(
            curvedBase.unitDirection, curvedBase.planetRadiusMeters);
        const auto evaluateCurvedPoint = [&](double eastMeters, double northMeters,
                                             glm::dvec2* analyticalGradientOut = nullptr) -> double {
            constexpr double waveNumber = 1.0 / 12.0;
            constexpr double amplitudeMeters = 4.5;
            const double cosineEast = std::cos(eastMeters * waveNumber);
            const double sineEast = std::sin(eastMeters * waveNumber);
            const double cosineNorth = std::cos(northMeters * waveNumber);
            const double sineNorth = std::sin(northMeters * waveNumber);
            const double upstreamElevation = 420.0 + amplitudeMeters * cosineEast * cosineNorth;
            const glm::dvec2 upstreamGradient{
                -amplitudeMeters * waveNumber * sineEast * cosineNorth,
                -amplitudeMeters * waveNumber * cosineEast * sineNorth,
            };
            surfaceExplorer::FluvialCanyonQuery probe = curvedBase;
            probe.unitDirection = glm::normalize(curvedFrame.normalUnit +
                                                 (eastMeters / curvedBase.planetRadiusMeters) * curvedFrame.eastUnit +
                                                 (northMeters / curvedBase.planetRadiusMeters) * curvedFrame.northUnit);
            probe.preFluvialElevationMeters = upstreamElevation;
            probe.preFluvialGradientEastNorth = upstreamGradient;
            const auto result = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(probe);
            if (analyticalGradientOut != nullptr) {
                *analyticalGradientOut = upstreamGradient + result.analyticalGradientEastNorth;
            }
            return upstreamElevation + result.elevationDeltaMeters;
        };
        constexpr int gridHalfExtent = 16;
        constexpr int gridSize = 2 * gridHalfExtent + 1;
        std::array<double, static_cast<std::size_t>(gridSize * gridSize)> elevations{};
        for (int row = -gridHalfExtent; row <= gridHalfExtent; ++row) {
            for (int column = -gridHalfExtent; column <= gridHalfExtent; ++column) {
                elevations[static_cast<std::size_t>((row + gridHalfExtent) * gridSize + (column + gridHalfExtent))] =
                    evaluateCurvedPoint(static_cast<double>(column), static_cast<double>(row));
            }
        }
        double maximumProminenceMeters = 0.0;
        double maximumFiniteSlope = 0.0;
        for (int row = 1; row < gridSize - 1; ++row) {
            for (int column = 1; column < gridSize - 1; ++column) {
                const double center = elevations[static_cast<std::size_t>(row * gridSize + column)];
                const double eastPlus = elevations[static_cast<std::size_t>(row * gridSize + column + 1)];
                const double eastMinus = elevations[static_cast<std::size_t>(row * gridSize + column - 1)];
                const double northPlus = elevations[static_cast<std::size_t>((row + 1) * gridSize + column)];
                const double northMinus = elevations[static_cast<std::size_t>((row - 1) * gridSize + column)];
                const double neighborMean = 0.25 * (eastPlus + eastMinus + northPlus + northMinus);
                maximumProminenceMeters = std::max(maximumProminenceMeters, std::abs(center - neighborMean));
                maximumFiniteSlope = std::max(maximumFiniteSlope,
                                              std::hypot(0.5 * (eastPlus - eastMinus), 0.5 * (northPlus - northMinus)));
            }
        }
        glm::dvec2 analyticalAtStationary{0.0, 0.0};
        static_cast<void>(evaluateCurvedPoint(0.0, 0.0, &analyticalAtStationary));
        constexpr double step = 0.05;
        const glm::dvec2 finiteAtStationary{
            (evaluateCurvedPoint(step, 0.0) - evaluateCurvedPoint(-step, 0.0)) / (2.0 * step),
            (evaluateCurvedPoint(0.0, step) - evaluateCurvedPoint(0.0, -step)) / (2.0 * step),
        };
        const double stationaryGradientError = glm::length(analyticalAtStationary - finiteAtStationary) /
                                               std::max(glm::length(finiteAtStationary), 1.0e-3);
        const double maximumSlopeDegrees = std::atan(maximumFiniteSlope) * (180.0 / std::numbers::pi);
        if (!(maximumProminenceMeters < 1.5) || !(maximumSlopeDegrees < 70.0) || !(stationaryGradientError < 0.03)) {
            std::fprintf(stderr,
                         "[FAIL] FluvialCanyonTests: stationary-point stability failed "
                         "(prominence=%.3f m maxSlope=%.1f deg gradErr=%.5f)\n",
                         maximumProminenceMeters, maximumSlopeDegrees, stationaryGradientError);
            return false;
        }
    }

    // 8. Performance benchmark (sanitizer-safe regression ceilings).
    {
        constexpr std::size_t directionRingSize = 1024U;
        std::array<glm::dvec3, directionRingSize> precomputedDirections{};
        for (std::size_t slot = 0U; slot < directionRingSize; ++slot) {
            const double eastOffset = static_cast<double>(slot & 31U) * 145.0;
            const double northOffset = static_cast<double>(slot >> 5U) * 145.0;
            precomputedDirections[slot] = directionAtMeters(eastOffset, northOffset);
        }

        constexpr std::size_t fullIterations = 100'000U;
        surfaceExplorer::FluvialCanyonQuery benchmarkQuery = aridWallProbe;
        double fullAccumulator = 0.0;
        const auto fullStart = std::chrono::steady_clock::now();
        for (std::size_t iteration = 0U; iteration < fullIterations; ++iteration) {
            benchmarkQuery.unitDirection = precomputedDirections[iteration & (directionRingSize - 1U)];
            const auto sample = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(benchmarkQuery);
            fullAccumulator += sample.elevationDeltaMeters + sample.analyticalGradientEastNorth.x;
        }
        const double fullNanosecondsPerSample =
            std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - fullStart).count() /
            static_cast<double>(fullIterations);

        constexpr std::size_t fastIterations = 500'000U;
        surfaceExplorer::FluvialCanyonQuery dryFastQuery{};
        dryFastQuery.planetRadiusMeters = earthRadiusMeters;
        dryFastQuery.unitDirection = patchCenterUnit;
        dryFastQuery.preFluvialElevationMeters = 500.0;
        dryFastQuery.preFluvialGradientEastNorth = glm::dvec2{0.05, 0.02};
        dryFastQuery.hasSurfaceHydrosphere = false;
        double fastAccumulator = 0.0;
        const auto fastStart = std::chrono::steady_clock::now();
        for (std::size_t iteration = 0U; iteration < fastIterations; ++iteration) {
            dryFastQuery.preFluvialElevationMeters = 400.0 + static_cast<double>(iteration & 255U);
            const auto sample = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(dryFastQuery);
            fastAccumulator += sample.elevationDeltaMeters;
        }
        const double fastNanosecondsPerSample =
            std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - fastStart).count() /
            static_cast<double>(fastIterations);

        std::printf(
            "[fluvial-canyon-bench] full=%.1f ns/sample dry-flat-early-out=%.2f ns/sample (checksum=%.2f/%.2f)\n",
            fullNanosecondsPerSample, fastNanosecondsPerSample, fullAccumulator, fastAccumulator);
        if (!isFluvialTestSanitizerBuild() &&
            (!(fullNanosecondsPerSample < 450.0) || !(fastNanosecondsPerSample < 40.0))) {
            std::fprintf(stderr,
                         "[FAIL] FluvialCanyonTests: speed budget exceeded (full=%.1f ns/sample fast=%.2f ns/sample)\n",
                         fullNanosecondsPerSample, fastNanosecondsPerSample);
            return false;
        }
    }

    return true;
}

} // namespace derivean::engine::test
