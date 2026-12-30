#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

#include "surface-relief/fn/InternalLocalFlowBilinearStencil.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer {

bool projectDirectionOntoLocalFlowPatch(const LocalSurfaceFlowSnapshot& patch, glm::dvec3 surfaceDirection,
                                        glm::dvec2& localMetersOut) noexcept {
    const double normalDot = glm::dot(surfaceDirection, patch.centerDirectionUnit);
    if (normalDot < patch.minimumNormalDot || normalDot <= 0.0) {
        return false;
    }
    const double scale = patch.planetRadiusMeters / normalDot;
    const double localEast = glm::dot(surfaceDirection, patch.eastAxisUnit) * scale;
    const double localSouth = glm::dot(surfaceDirection, patch.southAxisUnit) * scale;
    if (std::abs(localEast) >= patch.halfExtentMeters || std::abs(localSouth) >= patch.halfExtentMeters) {
        return false;
    }
    localMetersOut = {localEast, localSouth};
    return true;
}

bool chartBoundsOverlapLocalSurfaceFlow(const LocalSurfaceFlowSnapshot& patch, const SurfaceExplorer& explorer,
                                        double radiusMeters, glm::dvec2 minimumChartMeters,
                                        glm::dvec2 maximumChartMeters) noexcept {
    const double centerUpDot = glm::dot(patch.centerDirectionUnit, explorer.up);
    if (centerUpDot <= 0.2) {
        return false;
    }
    const double scale = radiusMeters / centerUpDot;
    const glm::dvec2 patchCenterChart{
        glm::dot(patch.centerDirectionUnit, explorer.east) * scale,
        glm::dot(patch.centerDirectionUnit, explorer.south) * scale,
    };
    const double deltaEast =
        patchCenterChart.x - std::clamp(patchCenterChart.x, minimumChartMeters.x, maximumChartMeters.x);
    const double deltaSouth =
        patchCenterChart.y - std::clamp(patchCenterChart.y, minimumChartMeters.y, maximumChartMeters.y);
    const double boundingRadiusMeters = patch.halfExtentMeters + 2.0 * patch.cellSpacingMeters;
    return (deltaEast * deltaEast + deltaSouth * deltaSouth) <= (boundingRadiusMeters * boundingRadiusMeters);
}

bool sampleLocalSurfaceFlowOverlay(
    const LocalSurfaceFlowSnapshot& patch, glm::dvec3 surfaceDirection, double baseElevationMeters,
    float baseTemperatureKelvin, glm::vec3 baseAlbedoRgb, double& outElevationMeters, float& outTemperatureKelvin,
    glm::vec3& outAlbedoRgb, double /*filterWidthMeters*/, bool /*photometricAreaAverageOnly*/,
    double* flowOverlayBlendWeightOut, glm::vec3* flowOverlayPatchAlbedoOut, float* blendedMobileDepthMetersOut,
    float* blendedWaveExposureFractionOut, float* blendedBreakingFoamFractionOut,
    float* blendedSurfaceVelocityEastMetersPerSecondOut, float* blendedSurfaceVelocitySouthMetersPerSecondOut,
    float* blendedMoltenPlateWeightOut, float* blendedMoltenBulkTemperatureKelvinOut,
    float* blendedMagmaLiquidMassFractionOut, bool* hasAuthoritativeMagmaLiquidFractionOut,
    double* patchOverlayBlendWeightOut, bool gateNonWaterByShorelineOccupancy) noexcept {
    detail::LocalFlowBilinearCellStencil stencil{};
    if (!detail::resolveLocalFlowBilinearCellStencil(patch, surfaceDirection, stencil)) {
        return false;
    }
    const std::size_t stride = stencil.stride;
    double patchElevation = 0.0;
    const BlendedShorelineOverlayAttributes blended =
        sampleLocalFlowGridAttributes(patch, stencil.firstRowIndex * stride + stencil.firstColumnIndex,
                                      stencil.firstRowIndex * stride + stencil.secondColumnIndex,
                                      stencil.secondRowIndex * stride + stencil.firstColumnIndex,
                                      stencil.secondRowIndex * stride + stencil.secondColumnIndex, stencil.weightEast,
                                      stencil.weightSouth, patchElevation);
    const float patchTemperature = blended.temperatureKelvin;
    const glm::vec3 patchAlbedo = blended.matteAlbedoRgb;
    const double radialClearance = patch.halfExtentMeters - stencil.radialDistanceMeters;
    double radialBlendWeight = 1.0;
    if (patch.edgeBlendMarginMeters > 0.0 && radialClearance < patch.edgeBlendMarginMeters) {
        const double normalized = std::clamp(radialClearance / patch.edgeBlendMarginMeters, 0.0, 1.0);
        radialBlendWeight =
            normalized * normalized * normalized * (10.0 - 15.0 * normalized + 6.0 * normalized * normalized);
    }
    const double blendWeight =
        (gateNonWaterByShorelineOccupancy && patch.fluidKind != SurfaceFlowFluidKind::Water)
            ? (radialBlendWeight * std::clamp(static_cast<double>(blended.shorelineOccupancyBlend), 0.0, 1.0))
            : resolveLocalFlowOverlayBlendWeight(patch, blended, radialBlendWeight);
    if (!(blendWeight > 0.0)) {
        return false;
    }
    const bool isDrainedWaterPatch = patch.fluidKind == SurfaceFlowFluidKind::Water &&
                                     patch.mobileDepthMeters.size() >= stride * stride &&
                                     !(blended.mobileDepthMeters > 0.0f);
    const double effectivePatchElevationMeters =
        isDrainedWaterPatch ? std::min(patchElevation, baseElevationMeters) : patchElevation;
    outElevationMeters = baseElevationMeters + blendWeight * (effectivePatchElevationMeters - baseElevationMeters);
    outTemperatureKelvin =
        baseTemperatureKelvin + static_cast<float>(blendWeight) * (patchTemperature - baseTemperatureKelvin);
    outAlbedoRgb = baseAlbedoRgb + static_cast<float>(blendWeight) * (patchAlbedo - baseAlbedoRgb);
    const auto assignOutput = [](auto* destination, auto value) noexcept {
        if (destination != nullptr) {
            *destination = value;
        }
    };
    assignOutput(flowOverlayBlendWeightOut, blendWeight);
    assignOutput(flowOverlayPatchAlbedoOut, patchAlbedo);
    assignOutput(blendedMobileDepthMetersOut, blended.mobileDepthMeters);
    assignOutput(blendedWaveExposureFractionOut, blended.waveExposureFraction);
    assignOutput(blendedBreakingFoamFractionOut, blended.shallowWaterBreakingFoamFraction);
    assignOutput(blendedSurfaceVelocityEastMetersPerSecondOut,
                 resolveBlendedSurfaceFlowVelocityComponentMetersPerSecond(blendWeight,
                                                                           blended.surfaceVelocityEastMetersPerSecond));
    assignOutput(blendedSurfaceVelocitySouthMetersPerSecondOut,
                 resolveBlendedSurfaceFlowVelocityComponentMetersPerSecond(
                     blendWeight, blended.surfaceVelocitySouthMetersPerSecond));
    assignOutput(blendedMoltenPlateWeightOut, 0.0f);
    assignOutput(blendedMoltenBulkTemperatureKelvinOut, 0.0f);
    const std::size_t expectedCells = stride * stride;
    const bool hasAuthoritativeMagmaLiquidFraction =
        patch.fluidKind == SurfaceFlowFluidKind::Magma && patch.liquidMassFraction.size() >= expectedCells;
    const float clampedMagmaLiquidFraction =
        (hasAuthoritativeMagmaLiquidFraction && std::isfinite(blended.liquidMassFraction))
            ? std::clamp(blended.liquidMassFraction, 0.0f, 1.0f)
            : 0.0f;
    assignOutput(blendedMagmaLiquidMassFractionOut, clampedMagmaLiquidFraction);
    assignOutput(hasAuthoritativeMagmaLiquidFractionOut, hasAuthoritativeMagmaLiquidFraction);
    assignOutput(patchOverlayBlendWeightOut, blendWeight);
    return true;
}

double sampleLocalSurfaceFlowMobileDepthMeters(const LocalSurfaceFlowSnapshot& patch,
                                               glm::dvec3 surfaceDirection) noexcept {
    if (!hasValidLocalSurfaceFlowSnapshot(patch) || patch.ambientOnly || patch.mobileDepthMeters.empty()) {
        return 0.0;
    }
    glm::dvec2 localMeters{};
    if (!projectDirectionOntoLocalFlowPatch(patch, surfaceDirection, localMeters)) {
        return 0.0;
    }
    const double sideLimit = static_cast<double>(patch.gridSideCells) - 1.000001;
    const std::size_t columnIndex = static_cast<std::size_t>(
        std::clamp((localMeters.x + patch.halfExtentMeters) / patch.cellSpacingMeters, 0.0, sideLimit));
    const std::size_t rowIndex = static_cast<std::size_t>(
        std::clamp((localMeters.y + patch.halfExtentMeters) / patch.cellSpacingMeters, 0.0, sideLimit));
    const std::size_t index = rowIndex * static_cast<std::size_t>(patch.gridSideCells) + columnIndex;
    return index < patch.mobileDepthMeters.size() ? static_cast<double>(patch.mobileDepthMeters[index]) : 0.0;
}

double sampleLocalSurfaceFlowNonWaterThicknessMeters(const LocalSurfaceFlowSnapshot& patch,
                                                     glm::dvec3 surfaceDirection) noexcept {
    if (!hasValidLocalSurfaceFlowSnapshot(patch) || patch.ambientOnly ||
        patch.fluidKind == SurfaceFlowFluidKind::Water) {
        return 0.0;
    }
    detail::LocalFlowBilinearCellStencil stencil{};
    if (!detail::resolveLocalFlowBilinearCellStencil(patch, surfaceDirection, stencil)) {
        return 0.0;
    }
    const std::size_t expectedCells = stencil.stride * stencil.stride;
    const bool hasMobileDepth = patch.mobileDepthMeters.size() >= expectedCells;
    const bool hasAccretedThickness = patch.accretedBedThicknessMeters.size() >= expectedCells;
    if (!hasMobileDepth && !hasAccretedThickness) {
        return 1.0;
    }
    const auto readCellThicknessMeters = [&](std::size_t row, std::size_t column) noexcept -> double {
        const std::size_t cellIndex = row * stencil.stride + column;
        const double mobileMeters = hasMobileDepth && std::isfinite(patch.mobileDepthMeters[cellIndex])
                                        ? std::max(0.0, static_cast<double>(patch.mobileDepthMeters[cellIndex]))
                                        : 0.0;
        const double accretedMeters =
            hasAccretedThickness && std::isfinite(patch.accretedBedThicknessMeters[cellIndex])
                ? std::max(0.0, static_cast<double>(patch.accretedBedThicknessMeters[cellIndex]))
                : 0.0;
        return mobileMeters + accretedMeters;
    };
    const std::array<double, 4U> cornerThicknessesMeters{{
        readCellThicknessMeters(stencil.firstRowIndex, stencil.firstColumnIndex),
        readCellThicknessMeters(stencil.firstRowIndex, stencil.secondColumnIndex),
        readCellThicknessMeters(stencil.secondRowIndex, stencil.firstColumnIndex),
        readCellThicknessMeters(stencil.secondRowIndex, stencil.secondColumnIndex),
    }};
    const std::array<double, 4U> cornerWeights{{
        (1.0 - stencil.weightEast) * (1.0 - stencil.weightSouth),
        stencil.weightEast * (1.0 - stencil.weightSouth),
        (1.0 - stencil.weightEast) * stencil.weightSouth,
        stencil.weightEast * stencil.weightSouth,
    }};
    double interpolatedThicknessMeters = 0.0;
    double occupiedWeightSum = 0.0;
    bool allOccupied = true;
    bool allEmpty = true;
    for (std::size_t cornerIndex = 0U; cornerIndex < 4U; ++cornerIndex) {
        const double thicknessMeters = cornerThicknessesMeters[cornerIndex];
        interpolatedThicknessMeters += cornerWeights[cornerIndex] * thicknessMeters;
        const bool isOccupied = thicknessMeters > static_cast<double>(localSurfaceFlowWettingThresholdMeters);
        if (isOccupied) {
            occupiedWeightSum += cornerWeights[cornerIndex];
        }
        allOccupied = allOccupied && isOccupied;
        allEmpty = allEmpty && !isOccupied;
    }
    if (allEmpty) {
        return 0.0;
    }
    if (allOccupied) {
        return interpolatedThicknessMeters;
    }
    const float occupancyBlend = computeShorelineOverlayOccupancyBlend(occupiedWeightSum, interpolatedThicknessMeters);
    return static_cast<double>(occupancyBlend) * interpolatedThicknessMeters;
}

} // namespace derivean::engine::surfaceExplorer
