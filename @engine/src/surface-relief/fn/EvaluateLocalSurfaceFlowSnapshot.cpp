#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"

#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::engine::surfaceExplorer {

BlendedShorelineOverlayAttributes blendFourCornerShorelineOverlayAttributes(
    const std::array<ShorelineBlendCornerSample, 4U>& corners, bool applyLiquidShorelineWetting) noexcept {
    constexpr float wettingThresholdMeters = 1.0e-3f;
    double interpolatedDepthMeters = 0.0;
    double activeWaterWeightSum = 0.0;
    bool allWet = true;
    bool allDry = true;
    for (const auto& corner : corners) {
        interpolatedDepthMeters += corner.bilinearWeight * static_cast<double>(corner.mobileDepthMeters);
        const bool isWet = corner.mobileDepthMeters > wettingThresholdMeters;
        if (isWet || corner.wasInitiallyWater) {
            activeWaterWeightSum += corner.bilinearWeight;
        }
        allWet = allWet && isWet;
        allDry = allDry && !isWet;
    }

    if (allWet || allDry) {
        double temperatureSum = 0.0;
        double bulkTemperatureSum = 0.0;
        double liquidFractionSum = 0.0;
        double velocityEastSum = 0.0;
        double velocitySouthSum = 0.0;
        glm::vec3 albedoSum{0.0f, 0.0f, 0.0f};
        for (const auto& corner : corners) {
            temperatureSum += corner.bilinearWeight * static_cast<double>(corner.temperatureKelvin);
            bulkTemperatureSum += corner.bilinearWeight * static_cast<double>(corner.bulkTemperatureKelvin);
            liquidFractionSum += corner.bilinearWeight * static_cast<double>(corner.liquidMassFraction);
            if (allWet) {
                velocityEastSum +=
                    corner.bilinearWeight * static_cast<double>(corner.surfaceVelocityEastMetersPerSecond);
                velocitySouthSum +=
                    corner.bilinearWeight * static_cast<double>(corner.surfaceVelocitySouthMetersPerSecond);
            }
            albedoSum += static_cast<float>(corner.bilinearWeight) * corner.matteAlbedoRgb;
        }
        const float resolvedMobileDepthMeters =
            (applyLiquidShorelineWetting && allDry) ? 0.0f : static_cast<float>(interpolatedDepthMeters);
        return BlendedShorelineOverlayAttributes{
            .temperatureKelvin = static_cast<float>(temperatureSum),
            .bulkTemperatureKelvin = static_cast<float>(bulkTemperatureSum),
            .liquidMassFraction = static_cast<float>(liquidFractionSum),
            .mobileDepthMeters = resolvedMobileDepthMeters,
            .wetCornerWeight = static_cast<float>(activeWaterWeightSum),
            .surfaceVelocityEastMetersPerSecond = allWet ? resolveBlendedSurfaceFlowVelocityComponentMetersPerSecond(
                                                               1.0, static_cast<float>(velocityEastSum))
                                                         : 0.0f,
            .surfaceVelocitySouthMetersPerSecond = allWet ? resolveBlendedSurfaceFlowVelocityComponentMetersPerSecond(
                                                                1.0, static_cast<float>(velocitySouthSum))
                                                          : 0.0f,
            .matteAlbedoRgb = albedoSum,
        };
    }

    double wetWeightSum = 0.0;
    double wetDepthSum = 0.0;
    double wetTemperatureSum = 0.0;
    double wetBulkTemperatureSum = 0.0;
    double wetLiquidFractionSum = 0.0;
    double wetVelocityEastSum = 0.0;
    double wetVelocitySouthSum = 0.0;
    glm::vec3 wetAlbedoSum{0.0f, 0.0f, 0.0f};
    double dryWeightSum = 0.0;
    double dryTemperatureSum = 0.0;
    double dryBulkTemperatureSum = 0.0;
    double dryLiquidFractionSum = 0.0;
    glm::vec3 dryAlbedoSum{0.0f, 0.0f, 0.0f};
    for (const auto& corner : corners) {
        if (corner.mobileDepthMeters > wettingThresholdMeters) {
            wetWeightSum += corner.bilinearWeight;
            wetDepthSum += corner.bilinearWeight * static_cast<double>(corner.mobileDepthMeters);
            wetTemperatureSum += corner.bilinearWeight * static_cast<double>(corner.temperatureKelvin);
            wetBulkTemperatureSum += corner.bilinearWeight * static_cast<double>(corner.bulkTemperatureKelvin);
            wetLiquidFractionSum += corner.bilinearWeight * static_cast<double>(corner.liquidMassFraction);
            wetVelocityEastSum +=
                corner.bilinearWeight * static_cast<double>(corner.surfaceVelocityEastMetersPerSecond);
            wetVelocitySouthSum +=
                corner.bilinearWeight * static_cast<double>(corner.surfaceVelocitySouthMetersPerSecond);
            wetAlbedoSum += static_cast<float>(corner.bilinearWeight) * corner.matteAlbedoRgb;
        } else {
            dryWeightSum += corner.bilinearWeight;
            dryTemperatureSum += corner.bilinearWeight * static_cast<double>(corner.temperatureKelvin);
            dryBulkTemperatureSum += corner.bilinearWeight * static_cast<double>(corner.bulkTemperatureKelvin);
            dryLiquidFractionSum += corner.bilinearWeight * static_cast<double>(corner.liquidMassFraction);
            dryAlbedoSum += static_cast<float>(corner.bilinearWeight) * corner.matteAlbedoRgb;
        }
    }

    const auto smoothstepUnit = [](float value, float edgeStart, float edgeEnd) noexcept -> float {
        const float fraction = std::clamp((value - edgeStart) / (edgeEnd - edgeStart), 0.0f, 1.0f);
        return fraction * fraction * (3.0f - 2.0f * fraction);
    };
    const float wetFractionFloat = static_cast<float>(wetWeightSum);
    const float occupancyBlend = smoothstepUnit(wetFractionFloat, 0.42f, 0.62f);
    const float depthGate = smoothstepUnit(static_cast<float>(interpolatedDepthMeters), 0.005f, 0.06f);
    const float wetEdgeContinuity = smoothstepUnit(wetFractionFloat, 0.85f, 1.0f);
    const float shorelineBlend = occupancyBlend * std::max(depthGate, wetEdgeContinuity);
    // For Water patches, preserve wet-only mobile depth across the active-water footprint so sub-voxel shoreline
    // submergence is governed by exact 0.25 m bed geometry (pureLiquidWaterElevationMeters > solidBedElevationMeters)
    // instead of punching dry holes whenever wetFractionFloat falls below 0.42, while tapering smoothly to 0 across
    // drained initially-water neighbors (activeWaterWeightSum = wetWeightSum + drainedWaterWeightSum).
    const float resolvedWaterMobileDepthMeters = (wetWeightSum > 1.0e-9 && activeWaterWeightSum > 1.0e-9)
                                                     ? static_cast<float>(wetDepthSum / activeWaterWeightSum)
                                                     : 0.0f;
    const float resolvedMobileDepthMeters = applyLiquidShorelineWetting
                                                ? resolvedWaterMobileDepthMeters
                                                : (shorelineBlend * static_cast<float>(interpolatedDepthMeters));

    const auto resolveDryAverage = [&](double drySum, double wetSum) noexcept -> float {
        return dryWeightSum > 1.0e-9 ? static_cast<float>(drySum / dryWeightSum)
                                     : static_cast<float>(wetSum / std::max(wetWeightSum, 1.0e-9));
    };
    const auto resolveWetAverage = [&](double wetSum, float fallbackDry) noexcept -> float {
        return wetWeightSum > 1.0e-9 ? static_cast<float>(wetSum / wetWeightSum) : fallbackDry;
    };
    const float dryTemperature = resolveDryAverage(dryTemperatureSum, wetTemperatureSum);
    const float wetTemperature = resolveWetAverage(wetTemperatureSum, dryTemperature);
    const float dryBulkTemperature = resolveDryAverage(dryBulkTemperatureSum, wetBulkTemperatureSum);
    const float wetBulkTemperature = resolveWetAverage(wetBulkTemperatureSum, dryBulkTemperature);
    const float dryLiquidFraction = resolveDryAverage(dryLiquidFractionSum, wetLiquidFractionSum);
    const float wetLiquidFraction = resolveWetAverage(wetLiquidFractionSum, dryLiquidFraction);
    glm::vec3 dryAlbedo = dryWeightSum > 1.0e-9 ? (dryAlbedoSum / static_cast<float>(dryWeightSum))
                                                : (wetAlbedoSum / static_cast<float>(std::max(wetWeightSum, 1.0e-9)));
    const glm::vec3 wetAlbedo = wetWeightSum > 1.0e-9 ? (wetAlbedoSum / static_cast<float>(wetWeightSum)) : dryAlbedo;
    if (applyLiquidShorelineWetting && dryWeightSum > 1.0e-9 && wetWeightSum > 1.0e-9) {
        // Lekner & Dorf (1988) transient wetting of dry coastal rock immediately bordering active liquid water
        // (including surging tsunami run-up fronts), smoothly tapered to 0 as wetWeightSum -> 0 for C^0 continuity
        // across drawdown and stencil edges, and smoothly disabled below seawater freezing temperature.
        const double liquidShoreTemperatureWeight = static_cast<double>(smoothstepUnit(wetTemperature, 268.0f, 272.5f));
        const double wetProximityWeight = static_cast<double>(smoothstepUnit(wetFractionFloat, 0.0f, 0.42f));
        dryAlbedo = evaluateLeknerDorfWetRockAlbedoRgb(dryAlbedo, liquidShoreTemperatureWeight * wetProximityWeight);
    }
    const float resolvedWaterVelocityEast =
        (wetWeightSum > 1.0e-9 && activeWaterWeightSum > 1.0e-9)
            ? resolveBlendedSurfaceFlowVelocityComponentMetersPerSecond(
                  1.0, static_cast<float>(wetVelocityEastSum / activeWaterWeightSum))
            : 0.0f;
    const float resolvedWaterVelocitySouth =
        (wetWeightSum > 1.0e-9 && activeWaterWeightSum > 1.0e-9)
            ? resolveBlendedSurfaceFlowVelocityComponentMetersPerSecond(
                  1.0, static_cast<float>(wetVelocitySouthSum / activeWaterWeightSum))
            : 0.0f;
    const float resolvedVelocityEast =
        applyLiquidShorelineWetting ? resolvedWaterVelocityEast
                                    : resolveBlendedSurfaceFlowVelocityComponentMetersPerSecond(
                                          static_cast<double>(shorelineBlend), static_cast<float>(wetVelocityEastSum));
    const float resolvedVelocitySouth =
        applyLiquidShorelineWetting ? resolvedWaterVelocitySouth
                                    : resolveBlendedSurfaceFlowVelocityComponentMetersPerSecond(
                                          static_cast<double>(shorelineBlend), static_cast<float>(wetVelocitySouthSum));
    return BlendedShorelineOverlayAttributes{
        .temperatureKelvin = dryTemperature + shorelineBlend * (wetTemperature - dryTemperature),
        .bulkTemperatureKelvin = dryBulkTemperature + shorelineBlend * (wetBulkTemperature - dryBulkTemperature),
        .liquidMassFraction = dryLiquidFraction + shorelineBlend * (wetLiquidFraction - dryLiquidFraction),
        .mobileDepthMeters = resolvedMobileDepthMeters,
        .wetCornerWeight = static_cast<float>(activeWaterWeightSum),
        .surfaceVelocityEastMetersPerSecond = resolvedVelocityEast,
        .surfaceVelocitySouthMetersPerSecond = resolvedVelocitySouth,
        .matteAlbedoRgb = dryAlbedo + shorelineBlend * (wetAlbedo - dryAlbedo),
    };
}

bool hasValidAmbientMoltenSkinParameters(const LocalSurfaceFlowSnapshot& snapshot) noexcept {
    return snapshot.ambientSkinReferenceBulkKelvin > 0.0 && snapshot.ambientSkinTemperatureKelvin > 0.0 &&
           snapshot.ambientSkinLiquidusKelvin > snapshot.ambientSkinSolidusKelvin;
}

bool hasValidLocalSurfaceFlowSnapshot(const LocalSurfaceFlowSnapshot& snapshot) noexcept {
    const std::size_t expectedCells =
        static_cast<std::size_t>(snapshot.gridSideCells) * static_cast<std::size_t>(snapshot.gridSideCells);
    return snapshot.hasActiveMobileFlow && snapshot.gridSideCells >= 2U && snapshot.cellSpacingMeters > 0.0 &&
           snapshot.halfExtentMeters > 0.0 && snapshot.surfaceElevationMeters.size() == expectedCells &&
           snapshot.temperatureKelvin.size() == expectedCells && snapshot.matteAlbedoRgb.size() == expectedCells;
}

double resolveAmbientMoltenSkinReferenceTemperatureKelvin(const LocalSurfaceFlowSnapshot& snapshot) noexcept {
    if (snapshot.ambientSkinReferenceInitialKelvin > 0.0) {
        return std::min(snapshot.ambientSkinReferenceInitialKelvin, snapshot.ambientSkinReferenceBulkKelvin);
    }
    return snapshot.ambientSkinReferenceBulkKelvin;
}

void computeAmbientMoltenSkinGateKelvin(const LocalSurfaceFlowSnapshot& snapshot, double& meltGateStartKelvinOut,
                                        double& meltGateEndKelvinOut) noexcept {
    const double solidusKelvin = snapshot.ambientSkinSolidusKelvin;
    const double meltBandWidthKelvin = snapshot.ambientSkinLiquidusKelvin - solidusKelvin;
    double gateStartKelvin = solidusKelvin;
    double gateEndKelvin = solidusKelvin + std::max(1.0, 0.05 * meltBandWidthKelvin);
    const double referenceInitialSkinKelvin = snapshot.ambientSkinReferenceInitialKelvin;
    if (referenceInitialSkinKelvin > 0.0 && referenceInitialSkinKelvin < gateEndKelvin) {
        // Marginal ~40-42%-melt mobile ocean whose deep-time lid skin started right near or slightly below solidus:
        // ensure the active ocean's static skin reaches weight 1.0 while keeping cold solid crust untouched.
        gateEndKelvin = std::max(1.0, referenceInitialSkinKelvin - 10.0);
        gateStartKelvin =
            std::max(1.0, std::min(solidusKelvin, gateEndKelvin - std::max(40.0, 0.06 * meltBandWidthKelvin)));
    }
    meltGateStartKelvinOut = gateStartKelvin;
    meltGateEndKelvinOut = std::max(gateEndKelvin, gateStartKelvin + 1.0);
}

float evaluateAmbientQuiescentSkinTemperatureKelvin(const LocalSurfaceFlowSnapshot& snapshot,
                                                    float staticSurfaceTemperatureKelvin) noexcept {
    if (snapshot.fluidKind == SurfaceFlowFluidKind::Water || !hasValidAmbientMoltenSkinParameters(snapshot)) {
        return staticSurfaceTemperatureKelvin;
    }
    double meltGateStartKelvin = 0.0;
    double meltGateEndKelvin = 0.0;
    computeAmbientMoltenSkinGateKelvin(snapshot, meltGateStartKelvin, meltGateEndKelvin);
    const double surfaceTemperature = static_cast<double>(staticSurfaceTemperatureKelvin);
    if (!(surfaceTemperature > meltGateStartKelvin)) {
        return staticSurfaceTemperatureKelvin;
    }
    const double normalized = std::clamp(
        (surfaceTemperature - meltGateStartKelvin) / std::max(1.0, meltGateEndKelvin - meltGateStartKelvin), 0.0, 1.0);
    const double meltWeight = normalized * normalized * (3.0 - 2.0 * normalized);
    const double referenceTemperatureKelvin = resolveAmbientMoltenSkinReferenceTemperatureKelvin(snapshot);
    double targetSkinKelvin = surfaceTemperature;
    if (snapshot.ambientSkinTemperatureKelvin <= referenceTemperatureKelvin) {
        const double skinScale =
            std::clamp(snapshot.ambientSkinTemperatureKelvin / referenceTemperatureKelvin, 0.05, 1.0);
        targetSkinKelvin = (surfaceTemperature > referenceTemperatureKelvin)
                               ? (surfaceTemperature * skinScale)
                               : std::min(surfaceTemperature, snapshot.ambientSkinTemperatureKelvin);
    } else {
        const double warmingScale =
            std::clamp(snapshot.ambientSkinTemperatureKelvin / referenceTemperatureKelvin, 1.0, 4.0);
        const double warmedReferenceKelvin =
            std::min(snapshot.ambientSkinReferenceBulkKelvin, referenceTemperatureKelvin * warmingScale);
        if (surfaceTemperature <= referenceTemperatureKelvin) {
            targetSkinKelvin = std::min(snapshot.ambientSkinReferenceBulkKelvin, surfaceTemperature * warmingScale);
        } else {
            targetSkinKelvin = std::max(warmedReferenceKelvin, surfaceTemperature);
        }
    }
    return static_cast<float>(surfaceTemperature + meltWeight * (targetSkinKelvin - surfaceTemperature));
}

} // namespace derivean::engine::surfaceExplorer
