#pragma once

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
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>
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
    std::span<const core::Vector3Double> cellDirections{};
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

inline void applyAlluvialValleyFloorAggradation(double valleyFloorFlattening,
                                                const glm::dvec2& valleyFloorFlatteningGradient, bool hasNearbyWater,
                                                double elevationAboveWaterMeters,
                                                const glm::dvec2& macroGradientEastNorth, double aggradationAttenuation,
                                                double& tectonicElevationInOut,
                                                glm::dvec2& tectonicGradientInOut) noexcept {
    if (!(valleyFloorFlattening > 0.0)) {
        return;
    }
    double shoreValue = 1.0;
    double shoreSlope = 0.0;
    if (hasNearbyWater) {
        constexpr double lowerElevation = 18.0;
        constexpr double inverseSpan = 1.0 / (65.0 - lowerElevation);
        const double fraction = std::clamp((elevationAboveWaterMeters - lowerElevation) * inverseSpan, 0.0, 1.0);
        shoreValue = fraction * fraction * (3.0 - 2.0 * fraction);
        shoreSlope = (6.0 * fraction * (1.0 - fraction)) * inverseSpan;
    }
    const double weight = aggradationAttenuation * valleyFloorFlattening * shoreValue;
    const glm::dvec2 weightGradient =
        aggradationAttenuation *
        (shoreValue * valleyFloorFlatteningGradient + (valleyFloorFlattening * shoreSlope) * macroGradientEastNorth);
    const double originalElevation = tectonicElevationInOut;
    tectonicElevationInOut = (1.0 - weight) * originalElevation;
    tectonicGradientInOut = (1.0 - weight) * tectonicGradientInOut - originalElevation * weightGradient;
}

} // namespace detail

// Single-owner shared multiscale landform evaluator called identically by EvaluatePlanetaryCascadePoint,
// UnifiedAuthoritativeElevationSampler, and sampleAuthoritativeSurfaceDatum.
[[nodiscard]] MultiscaleLandformEvaluation applyMultiscaleLandformRelief(
    const MultiscaleLandformReliefInputs& inputs, double& elevationMetersInOut,
    SurfaceProcessPointSample* resolvedProcessSampleOut = nullptr,
    bool* resolvedProcessSampleValidOut = nullptr) noexcept;

} // namespace derivean::engine::surfaceExplorer
