#pragma once

#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

struct TileCraterSplatResult {
    std::vector<float> elevationDeltaMeters;
    std::vector<float> excavationDepthMeters;
    std::vector<float> ejectaOpacity;
    std::vector<float> excavatedEjectaStrataDepthMeters;
    std::vector<float> brecciaDamageBoost;
    std::vector<float> wallTalusFraction;
    std::uint32_t appliedCraterCount = 0U;
    bool hasAnyEjecta = false;
};

// Deterministically enumerates and bounding-box splats authoritative physical impact craters (macro and/or selected
// mesoscale bands) onto a 304 x 304 regional tile grid. Produces bitwise-identical results across thread counts.
[[nodiscard]] TileCraterSplatResult splatTileImpactCraters(
    const RegionalCrustSourceView& sourceView, std::uint8_t tileFaceIndex, std::uint32_t tileX, std::uint32_t tileY,
    std::uint32_t faceGridResolution, std::span<const core::Vector3Double> cellUnitDirections,
    std::span<const std::uint32_t> touchedVoronoiCells, bool includeMacroCraters, std::uint32_t beginMesoscaleBand,
    std::uint32_t endMesoscaleBand, core::WorkQueue* workQueue = nullptr, bool includeStageCMicroBands = false);

} // namespace derivean::engine::regionalCrustCascade
