#pragma once

#include "surface-relief/schema/MultiscaleLandformEvaluation.hpp"
#include "surface-relief/schema/SurfaceHydrosphereReliefFields.hpp"
#include "surface-relief/schema/SurfaceProcessPointSample.hpp"
#include "surface-relief/schema/SurfaceProcessReliefFields.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::engine::surfaceExplorer {

// Canonical resolution-independent input bundle for the shared 3-stage multiscale landform pipeline (T3A tectonic ->
// T3B fluvial/talus -> T3C coastal/aeolian). Deliberately omits any filter width or chunk spacing so voxels,
// heightfields, clipmaps, Jolt collision tiles, and authoritative datum queries agree to < 1e-12 m.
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
};

// Returns true strictly when all 3 Delaunay vertices are deep liquid ocean (> 510 m above bed), where all 3 landform
// stages (T3A <= -500 m, T3B <= 0 m, T3C <= -45 m) and abyssal basalt relief are identically zero or submerged beneath
// the equipotential ocean surface.
[[nodiscard]] inline bool isDeepSubmergedAbyssalHydrosphereBed(const SurfaceHydrosphereReliefFields* hydrosphere,
                                                               bool hasAuthoritativeSurfaceWater,
                                                               const std::array<std::uint32_t, 3U>& vertexCellIndices,
                                                               const std::array<double, 3U>& barycentricWeights,
                                                               double bedElevationMeters) noexcept {
    if (!hasAuthoritativeSurfaceWater || hydrosphere == nullptr) {
        return false;
    }
    const auto& depths = hydrosphere->cellWaterDepthMeters;
    const auto& waterElevations = hydrosphere->cellWaterSurfaceElevationMeters;
    const std::size_t cellCount = depths.size();
    if (cellCount == 0U || waterElevations.size() != cellCount) {
        return false;
    }
    double weightedWaterElevation = 0.0;
    double weightSum = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t cellIndex = vertexCellIndices[corner];
        if (cellIndex >= cellCount || !(depths[cellIndex] > 0.0f)) {
            return false;
        }
        const double weight = std::max(0.0, barycentricWeights[corner]);
        weightedWaterElevation += weight * waterElevations[cellIndex];
        weightSum += weight;
    }
    if (!(weightSum > 1.0e-9)) {
        return false;
    }
    constexpr double deepAbyssalCrustSkipDepthMeters = 510.0;
    return (weightedWaterElevation / weightSum) - bedElevationMeters > deepAbyssalCrustSkipDepthMeters;
}

// Single-owner shared multiscale landform evaluator called identically by EvaluatePlanetaryCascadePoint,
// UnifiedAuthoritativeElevationSampler, and sampleAuthoritativeSurfaceDatum.
[[nodiscard]] MultiscaleLandformEvaluation applyMultiscaleLandformRelief(
    const MultiscaleLandformReliefInputs& inputs, double& elevationMetersInOut,
    SurfaceProcessPointSample* resolvedProcessSampleOut = nullptr,
    bool* resolvedProcessSampleValidOut = nullptr) noexcept;

} // namespace derivean::engine::surfaceExplorer
