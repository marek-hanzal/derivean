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

namespace derivean::engine::test {

[[nodiscard]] inline bool verifyFluvialAnalyticalGradientParity(const char* label,
                                                                const surfaceExplorer::FluvialCanyonQuery& probe) {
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
    if (!std::isfinite(relativeError) || relativeError >= 0.03) {
        std::fprintf(stderr,
                     "[FAIL] FluvialCanyonTests (%s): analytical vs finite-difference gradient mismatch "
                     "(analytical=(%.6f, %.6f) finite=(%.6f, %.6f) relativeError=%.5f)\n",
                     label, centerSample.analyticalGradientEastNorth.x, centerSample.analyticalGradientEastNorth.y,
                     finiteGradient.x, finiteGradient.y, relativeError);
        return false;
    }
    std::printf("[fluvial-canyon] gradient parity %-24s analytical=(%+.5f, %+.5f) finite=(%+.5f, %+.5f) error=%.5f%%\n",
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

        // Zero-precipitation/zero-discharge with hydrosphere flag true must also yield exact 0.0 m.
        surfaceExplorer::FluvialCanyonQuery zeroMoistureQuery = dryGentleQuery;
        zeroMoistureQuery.hasSurfaceHydrosphere = true;
        zeroMoistureQuery.unitDirection = patchCenterUnit;
        const auto zeroMoistureResult = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(zeroMoistureQuery);
        if (zeroMoistureResult.elevationDeltaMeters != 0.0 || zeroMoistureResult.riparianWetnessBoost != 0.0f ||
            zeroMoistureResult.alluvialFloorWeight != 0.0f) {
            std::fprintf(stderr, "[FAIL] FluvialCanyonTests: zero precipitation & discharge carved terrain\n");
            return false;
        }

        // Molten crust guard (T > 1100 K || liquidMassFraction > 0.05) must yield exact 0.0 m even on steep wet
        // terrain.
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

        // Submerged seabed guard must yield exact 0.0 m.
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
    // clamping.
    surfaceExplorer::FluvialCanyonQuery aridWallProbe{};
    surfaceExplorer::FluvialCanyonQuery aridTalusProbe{};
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

        // Determinism check on peak wall probe.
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

        // Strict base-level clamping check on low coastal plateau (+12 m and +2.5 m above sea level, extreme Q).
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

        // Glaciated catchment on the exact same patch and relief as the arid plateau check.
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

    // 4. Dry steep cliff caprock benches & talus scree (Process B, active even on dry airless worlds).
    surfaceExplorer::FluvialCanyonQuery dryCliffProbe{};
    {
        surfaceExplorer::FluvialCanyonQuery cliffQuery{};
        cliffQuery.unitDirection = patchCenterUnit;
        cliffQuery.planetRadiusMeters = earthRadiusMeters;
        cliffQuery.planetSeed = 99U;
        cliffQuery.preFluvialGradientEastNorth = glm::dvec2{0.58, 0.12};
        cliffQuery.surfaceTemperatureKelvin = 280.0;
        cliffQuery.hasSurfaceHydrosphere = false;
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
                std::fprintf(stderr,
                             "[FAIL] FluvialCanyonTests: dry steep cliff inverted slope or emitted wet weight "
                             "(effectiveSlope=%.4f riparian=%.3f alluvial=%.3f)\n",
                             effectiveEastSlope, result.riparianWetnessBoost, result.alluvialFloorWeight);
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
    }

    // 5. Analytical vs central finite-difference gradient parity (< 3% relative error across all regimes).
    surfaceExplorer::FluvialCanyonQuery coastalMouthProbe = aridWallProbe;
    coastalMouthProbe.preFluvialElevationMeters = 18.0;
    coastalMouthProbe.preFluvialGradientEastNorth = glm::dvec2{0.04, 0.02};
    coastalMouthProbe.waterSurfaceElevationMeters = 0.0;
    coastalMouthProbe.hasNearbyWaterBaseLevel = true;
    coastalMouthProbe.processSample.runoffDischargeCubicMetersPerSecond = 800.0f;

    if (!verifyFluvialAnalyticalGradientParity("arid-canyon-wall", aridWallProbe) ||
        !verifyFluvialAnalyticalGradientParity("arid-talus-apron", aridTalusProbe) ||
        !verifyFluvialAnalyticalGradientParity("humid-valley-flank", humidFlankProbe) ||
        !verifyFluvialAnalyticalGradientParity("glacial-trough-wall", glacialWallProbe) ||
        !verifyFluvialAnalyticalGradientParity("dry-cliff-caprock-bench", dryCliffProbe) ||
        !verifyFluvialAnalyticalGradientParity("coastal-base-level-clamp", coastalMouthProbe)) {
        return false;
    }

    // 6. Performance benchmark (full arid canyon path < 250 ns/sample; dry flat & molten early-out < 15 ns/sample).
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
        if (!(fullNanosecondsPerSample < 250.0) || !(fastNanosecondsPerSample < 15.0)) {
            std::fprintf(stderr,
                         "[FAIL] FluvialCanyonTests: speed budget exceeded (full=%.1f ns/sample fast=%.2f ns/sample)\n",
                         fullNanosecondsPerSample, fastNanosecondsPerSample);
            return false;
        }
    }

    return true;
}

} // namespace derivean::engine::test
