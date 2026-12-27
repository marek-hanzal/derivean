#pragma once

#include "surface-relief/fn/InterpolateOceanWindWaveDecomposition.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/fn/ResolveHydrosphereWetBasin.hpp"
#include "surface-relief/schema/MultiscaleLandformEvaluation.hpp"
#include "surface-relief/schema/SurfaceHydrosphereReliefFields.hpp"
#include "surface-relief/schema/SurfaceProcessPointSample.hpp"
#include "surface-relief/schema/SurfaceProcessReliefFields.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <limits>
#include <span>

namespace derivean::engine::surfaceExplorer {

// Canonical input bundle for the shared Regional Physical Landscape Solver (and synthetic fallback cascade) coupled
// with Stage 3 coastal & aeolian surficial laws. filterWidthMeters defaults to 0.0 so all 3D chunks, volumetric
// terrain, Jolt collision, surface-flow patches, teleport, and inspector queries agree to < 1e-12 m, while coarse
// whole-globe overview tiles (>= 7.5 km) skip mesoscale relief cleanly.
struct MultiscaleLandformReliefInputs {
    const SurfaceProcessReliefFields* processFields = nullptr;
    std::span<const float> cellPlasticDamages{};
    std::span<const float> cellLiquidMassFractions{};
    const SurfaceHydrosphereReliefFields* hydrosphere = nullptr;
    bool hasAuthoritativeSurfaceWater = false;
    std::array<std::uint32_t, 3U> vertexCellIndices{};
    std::array<double, 3U> barycentricWeights{};
    glm::dvec3 surfaceDirectionUnit{0.0, 1.0, 0.0};
    double planetRadiusMeters = 6'371'000.0;
    std::uint64_t planetSeed = 0U;
    double surfaceTemperatureKelvin = 288.0;
    const std::array<SurfaceProcessPointSample, 3U>* cachedProcessCorners = nullptr;
    std::span<const core::Vector3Double> cellDirections{};
    double filterWidthMeters = 0.0;
};

// Returns true strictly when all 3 Delaunay vertices are wet and the MINIMUM corner water surface across the 3 wet
// corners lies > 510 m above bedElevationMeters, guaranteeing safe skipping even across disconnected basins (e.g.
// alpine lake + ocean on the same triangle).
[[nodiscard]] inline bool isDeepSubmergedAbyssalHydrosphereBed(const SurfaceHydrosphereReliefFields* hydrosphere,
                                                               bool hasAuthoritativeSurfaceWater,
                                                               const std::array<std::uint32_t, 3U>& vertexCellIndices,
                                                               const std::array<double, 3U>& /*barycentricWeights*/,
                                                               double bedElevationMeters) noexcept {
    if (!hasAuthoritativeSurfaceWater || hydrosphere == nullptr || !std::isfinite(bedElevationMeters)) {
        return false;
    }
    const auto& depths = hydrosphere->cellWaterDepthMeters;
    const auto& waterElevations = hydrosphere->cellWaterSurfaceElevationMeters;
    const std::size_t cellCount = depths.size();
    if (cellCount == 0U || waterElevations.size() != cellCount) {
        return false;
    }
    double minimumWaterElevation = std::numeric_limits<double>::infinity();
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t cellIndex = vertexCellIndices[corner];
        if (cellIndex >= cellCount || !(depths[cellIndex] > 0.0f)) {
            return false;
        }
        const double cornerWaterElevation = waterElevations[cellIndex];
        if (!std::isfinite(cornerWaterElevation)) {
            return false;
        }
        minimumWaterElevation = std::min(minimumWaterElevation, cornerWaterElevation);
    }
    constexpr double deepAbyssalCrustSkipDepthMeters = 510.0;
    return (minimumWaterElevation - bedElevationMeters) > deepAbyssalCrustSkipDepthMeters;
}

namespace detail {

[[nodiscard]] inline double evaluateBedrockRoughnessBurialScale(const SurfaceProcessPointSample& processSample,
                                                                bool hasAtmosphere,
                                                                bool hasSurfaceHydrosphere) noexcept {
    const auto smoothUnit = [](double lowerEdge, double upperEdge, double value) noexcept -> double {
        const double fraction = std::clamp((value - lowerEdge) / (upperEdge - lowerEdge), 0.0, 1.0);
        return fraction * fraction * (3.0 - 2.0 * fraction);
    };
    const double macroFlatness =
        1.0 - smoothUnit(0.004, 0.018, std::max<double>(0.0, processSample.macroSlopeMagnitude));
    const double sandBurial =
        hasAtmosphere ? smoothUnit(0.35, 0.72, std::clamp<double>(processSample.sandAccumulationPotential, 0.0, 1.0)) *
                            macroFlatness
                      : 0.0;
    const double evaporiteBurial =
        (hasAtmosphere && hasSurfaceHydrosphere)
            ? smoothUnit(0.20, 0.60, std::clamp<double>(processSample.closedBasinEvaporiteIndex, 0.0, 1.0))
            : 0.0;
    return 1.0 - 0.85 * std::max(sandBurial, evaporiteBurial);
}

[[nodiscard]] inline double interpolateClampedUnitTriangleField(
    std::span<const float> cellValues, const std::array<std::uint32_t, 3U>& vertexCellIndices,
    const std::array<double, 3U>& barycentricWeights) noexcept {
    return std::clamp(barycentricWeights[0U] * static_cast<double>(cellValues[vertexCellIndices[0U]]) +
                          barycentricWeights[1U] * static_cast<double>(cellValues[vertexCellIndices[1U]]) +
                          barycentricWeights[2U] * static_cast<double>(cellValues[vertexCellIndices[2U]]),
                      0.0, 1.0);
}

struct ResolvedMultiscaleBaseContext {
    SurfaceProcessPointSample processSample{};
    bool hasNearbyWater = false;
    double waterSurfaceElevationMeters = 0.0;
    double wetWeightSum = 0.0;
    double wetDomainWeight = 0.0;
    double significantWaveHeightMeters = 0.0;
};

[[nodiscard]] inline ResolvedMultiscaleBaseContext resolveMultiscaleBaseContext(
    const MultiscaleLandformReliefInputs& inputs, std::size_t cellCount,
    SurfaceProcessPointSample* resolvedProcessSampleOut, bool* resolvedProcessSampleValidOut) noexcept {
    ResolvedMultiscaleBaseContext context{};
    const bool hasCornerDirections = inputs.vertexCellIndices[0U] < inputs.cellDirections.size() &&
                                     inputs.vertexCellIndices[1U] < inputs.cellDirections.size() &&
                                     inputs.vertexCellIndices[2U] < inputs.cellDirections.size();
    std::array<glm::dvec3, 3U> cornerDirections{};
    if (hasCornerDirections) {
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            const auto& direction = inputs.cellDirections[inputs.vertexCellIndices[corner]];
            cornerDirections[corner] = {direction.coordinateX, direction.coordinateY, direction.coordinateZ};
        }
    }
    const auto* directionPointer = hasCornerDirections ? &inputs.surfaceDirectionUnit : nullptr;
    context.processSample =
        inputs.cachedProcessCorners != nullptr
            ? interpolateSurfaceProcessCornerSamples(*inputs.cachedProcessCorners, inputs.barycentricWeights, true,
                                                     hasCornerDirections ? &cornerDirections : nullptr,
                                                     directionPointer)
            : interpolateSurfaceProcessPoint(*inputs.processFields, inputs.cellPlasticDamages, inputs.vertexCellIndices,
                                             inputs.barycentricWeights, true, inputs.cellDirections, directionPointer);
    if (resolvedProcessSampleOut != nullptr) {
        *resolvedProcessSampleOut = context.processSample;
    }
    if (resolvedProcessSampleValidOut != nullptr) {
        *resolvedProcessSampleValidOut = true;
    }
    if (inputs.hasAuthoritativeSurfaceWater && inputs.hydrosphere != nullptr &&
        inputs.hydrosphere->cellWaterDepthMeters.size() == cellCount &&
        inputs.hydrosphere->cellWaterSurfaceElevationMeters.size() == cellCount) {
        const ResolvedHydrosphereWetBasin wetBasin =
            resolveHydrosphereWetBasin(*inputs.hydrosphere, inputs.vertexCellIndices, inputs.barycentricWeights, false);
        if (wetBasin.valid) {
            context.hasNearbyWater = true;
            context.waterSurfaceElevationMeters = wetBasin.localWaterSurfaceElevationMeters;
            context.wetWeightSum = wetBasin.wetWeightSum;
            context.wetDomainWeight = wetBasin.wetDomainWeight;
            context.significantWaveHeightMeters = interpolateWetCornerSignificantWaveHeightMeters(
                *inputs.hydrosphere, inputs.vertexCellIndices, wetBasin.activeBasinWeights, wetBasin.wetWeightSum);
        }
    }
    return context;
}

} // namespace detail

// Single-owner shared multiscale landform evaluator called identically by EvaluatePlanetaryCascadePoint,
// UnifiedAuthoritativeElevationSampler, and sampleAuthoritativeSurfaceDatum.
[[nodiscard]] MultiscaleLandformEvaluation applyMultiscaleLandformRelief(
    const MultiscaleLandformReliefInputs& inputs, double& elevationMetersInOut,
    SurfaceProcessPointSample* resolvedProcessSampleOut = nullptr,
    bool* resolvedProcessSampleValidOut = nullptr) noexcept;

} // namespace derivean::engine::surfaceExplorer
