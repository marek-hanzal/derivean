#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"

#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::engine::surfaceExplorer {
namespace {

struct ShorelineCornerAccumulator {
    double weightSum = 0.0;
    double depthSum = 0.0;
    double temperatureSum = 0.0;
    double bulkTemperatureSum = 0.0;
    double liquidFractionSum = 0.0;
    double velocityEastSum = 0.0;
    double velocitySouthSum = 0.0;
    glm::vec3 albedoSum{0.0f, 0.0f, 0.0f};

    void accumulate(const ShorelineBlendCornerSample& corner, bool includeVelocity) noexcept {
        weightSum += corner.bilinearWeight;
        depthSum += corner.bilinearWeight * static_cast<double>(std::max(0.0f, corner.mobileDepthMeters));
        temperatureSum += corner.bilinearWeight * static_cast<double>(corner.temperatureKelvin);
        bulkTemperatureSum += corner.bilinearWeight * static_cast<double>(corner.bulkTemperatureKelvin);
        liquidFractionSum += corner.bilinearWeight * static_cast<double>(corner.liquidMassFraction);
        if (includeVelocity) {
            velocityEastSum += corner.bilinearWeight * static_cast<double>(corner.surfaceVelocityEastMetersPerSecond);
            velocitySouthSum += corner.bilinearWeight * static_cast<double>(corner.surfaceVelocitySouthMetersPerSecond);
        }
        albedoSum += static_cast<float>(corner.bilinearWeight) * corner.matteAlbedoRgb;
    }
};

} // namespace

BlendedShorelineOverlayAttributes blendFourCornerShorelineOverlayAttributes(
    const std::array<ShorelineBlendCornerSample, 4U>& corners, bool applyLiquidShorelineWetting) noexcept {
    double interpolatedMobileDepthMeters = 0.0;
    double interpolatedOccupiedThicknessMeters = 0.0;
    double activeWaterWeightSum = 0.0;
    bool allWet = true;
    bool allDry = true;
    ShorelineCornerAccumulator wetCorners{};
    ShorelineCornerAccumulator dryCorners{};
    for (const auto& corner : corners) {
        const float mobileMeters = std::max(0.0f, corner.mobileDepthMeters);
        const float occupiedThicknessMeters =
            mobileMeters + (applyLiquidShorelineWetting ? 0.0f : std::max(0.0f, corner.accretedBedThicknessMeters));
        interpolatedMobileDepthMeters += corner.bilinearWeight * static_cast<double>(mobileMeters);
        interpolatedOccupiedThicknessMeters += corner.bilinearWeight * static_cast<double>(occupiedThicknessMeters);
        const bool isWet = occupiedThicknessMeters > localSurfaceFlowWettingThresholdMeters;
        if (isWet) {
            wetCorners.accumulate(corner, true);
        } else {
            dryCorners.accumulate(corner, false);
        }
        if (isWet || corner.wasInitiallyWater) {
            activeWaterWeightSum += corner.bilinearWeight;
        }
        allWet = allWet && isWet;
        allDry = allDry && !isWet;
    }

    if (allWet || allDry) {
        const ShorelineCornerAccumulator& uniformCorners = allWet ? wetCorners : dryCorners;
        const float resolvedMobileDepthMeters =
            (applyLiquidShorelineWetting && allDry) ? 0.0f : static_cast<float>(interpolatedMobileDepthMeters);
        return BlendedShorelineOverlayAttributes{
            .temperatureKelvin = static_cast<float>(uniformCorners.temperatureSum),
            .bulkTemperatureKelvin = static_cast<float>(uniformCorners.bulkTemperatureSum),
            .liquidMassFraction = static_cast<float>(uniformCorners.liquidFractionSum),
            .mobileDepthMeters = resolvedMobileDepthMeters,
            .shorelineOccupancyBlend = allWet ? 1.0f : 0.0f,
            .wetCornerWeight = static_cast<float>(activeWaterWeightSum),
            .surfaceVelocityEastMetersPerSecond = allWet ? resolveBlendedSurfaceFlowVelocityComponentMetersPerSecond(
                                                               1.0, static_cast<float>(uniformCorners.velocityEastSum))
                                                         : 0.0f,
            .surfaceVelocitySouthMetersPerSecond = allWet
                                                       ? resolveBlendedSurfaceFlowVelocityComponentMetersPerSecond(
                                                             1.0, static_cast<float>(uniformCorners.velocitySouthSum))
                                                       : 0.0f,
            .matteAlbedoRgb = uniformCorners.albedoSum,
        };
    }

    const float wetFractionFloat = static_cast<float>(wetCorners.weightSum);
    const float shorelineBlend =
        computeShorelineOverlayOccupancyBlend(wetCorners.weightSum, interpolatedOccupiedThicknessMeters);
    // For Water patches, preserve wet-only mobile depth across the active-water footprint so sub-voxel shoreline
    // submergence is governed by exact 0.25 m bed geometry (pureLiquidWaterElevationMeters > solidBedElevationMeters)
    // instead of punching dry holes whenever wetFractionFloat falls below 0.42, while tapering smoothly to 0 across
    // drained initially-water neighbors (activeWaterWeightSum = wetWeightSum + drainedWaterWeightSum).
    const bool hasActiveWaterWeight = wetCorners.weightSum > 1.0e-9 && activeWaterWeightSum > 1.0e-9;
    const float resolvedMobileDepthMeters =
        applyLiquidShorelineWetting
            ? (hasActiveWaterWeight ? static_cast<float>(wetCorners.depthSum / activeWaterWeightSum) : 0.0f)
            : (shorelineBlend * static_cast<float>(interpolatedMobileDepthMeters));

    const auto resolveDryAverage = [&](double drySum, double wetSum) noexcept -> float {
        return dryCorners.weightSum > 1.0e-9 ? static_cast<float>(drySum / dryCorners.weightSum)
                                             : static_cast<float>(wetSum / std::max(wetCorners.weightSum, 1.0e-9));
    };
    const auto resolveWetAverage = [&](double wetSum, float fallbackDry) noexcept -> float {
        return wetCorners.weightSum > 1.0e-9 ? static_cast<float>(wetSum / wetCorners.weightSum) : fallbackDry;
    };
    const float dryTemperature = resolveDryAverage(dryCorners.temperatureSum, wetCorners.temperatureSum);
    const float wetTemperature = resolveWetAverage(wetCorners.temperatureSum, dryTemperature);
    const float dryBulkTemperature = resolveDryAverage(dryCorners.bulkTemperatureSum, wetCorners.bulkTemperatureSum);
    const float wetBulkTemperature = resolveWetAverage(wetCorners.bulkTemperatureSum, dryBulkTemperature);
    const float dryLiquidFraction = resolveDryAverage(dryCorners.liquidFractionSum, wetCorners.liquidFractionSum);
    const float wetLiquidFraction = resolveWetAverage(wetCorners.liquidFractionSum, dryLiquidFraction);
    glm::vec3 dryAlbedo = dryCorners.weightSum > 1.0e-9
                              ? (dryCorners.albedoSum / static_cast<float>(dryCorners.weightSum))
                              : (wetCorners.albedoSum / static_cast<float>(std::max(wetCorners.weightSum, 1.0e-9)));
    const glm::vec3 wetAlbedo =
        wetCorners.weightSum > 1.0e-9 ? (wetCorners.albedoSum / static_cast<float>(wetCorners.weightSum)) : dryAlbedo;
    if (applyLiquidShorelineWetting && dryCorners.weightSum > 1.0e-9 && wetCorners.weightSum > 1.0e-9) {
        // Lekner & Dorf (1988) transient wetting of dry coastal rock immediately bordering active liquid water
        // (including surging tsunami run-up fronts), smoothly tapered to 0 as wetWeightSum -> 0 for C^0 continuity
        // across drawdown and stencil edges, and smoothly disabled below seawater freezing temperature.
        const double liquidShoreTemperatureWeight =
            static_cast<double>(computeShorelineSmoothstepUnit(wetTemperature, 268.0f, 272.5f));
        const double wetProximityWeight =
            static_cast<double>(computeShorelineSmoothstepUnit(wetFractionFloat, 0.0f, 0.42f));
        dryAlbedo = evaluateLeknerDorfWetRockAlbedoRgb(dryAlbedo, liquidShoreTemperatureWeight * wetProximityWeight);
    }
    const auto resolveVelocity = [&](double velocitySum) noexcept -> float {
        if (applyLiquidShorelineWetting) {
            return hasActiveWaterWeight ? resolveBlendedSurfaceFlowVelocityComponentMetersPerSecond(
                                              1.0, static_cast<float>(velocitySum / activeWaterWeightSum))
                                        : 0.0f;
        }
        return resolveBlendedSurfaceFlowVelocityComponentMetersPerSecond(static_cast<double>(shorelineBlend),
                                                                         static_cast<float>(velocitySum));
    };
    return BlendedShorelineOverlayAttributes{
        .temperatureKelvin = dryTemperature + shorelineBlend * (wetTemperature - dryTemperature),
        .bulkTemperatureKelvin = dryBulkTemperature + shorelineBlend * (wetBulkTemperature - dryBulkTemperature),
        .liquidMassFraction = dryLiquidFraction + shorelineBlend * (wetLiquidFraction - dryLiquidFraction),
        .mobileDepthMeters = resolvedMobileDepthMeters,
        .shorelineOccupancyBlend = shorelineBlend,
        .wetCornerWeight = static_cast<float>(activeWaterWeightSum),
        .surfaceVelocityEastMetersPerSecond = resolveVelocity(wetCorners.velocityEastSum),
        .surfaceVelocitySouthMetersPerSecond = resolveVelocity(wetCorners.velocitySouthSum),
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
    const double targetSkinKelvin = [&]() noexcept -> double {
        if (snapshot.ambientSkinTemperatureKelvin <= referenceTemperatureKelvin) {
            const double skinScale =
                std::clamp(snapshot.ambientSkinTemperatureKelvin / referenceTemperatureKelvin, 0.05, 1.0);
            return (surfaceTemperature > referenceTemperatureKelvin)
                       ? (surfaceTemperature * skinScale)
                       : std::min(surfaceTemperature, snapshot.ambientSkinTemperatureKelvin);
        }
        const double warmingScale =
            std::clamp(snapshot.ambientSkinTemperatureKelvin / referenceTemperatureKelvin, 1.0, 4.0);
        const double warmedReferenceKelvin =
            std::min(snapshot.ambientSkinReferenceBulkKelvin, referenceTemperatureKelvin * warmingScale);
        if (surfaceTemperature <= referenceTemperatureKelvin) {
            return std::min(snapshot.ambientSkinReferenceBulkKelvin, surfaceTemperature * warmingScale);
        }
        return std::max(warmedReferenceKelvin, surfaceTemperature);
    }();
    return static_cast<float>(surfaceTemperature + meltWeight * (targetSkinKelvin - surfaceTemperature));
}

} // namespace derivean::engine::surfaceExplorer
