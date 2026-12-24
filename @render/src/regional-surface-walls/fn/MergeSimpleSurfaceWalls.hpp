#pragma once

#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"
#include "regional-surface-walls/fn/WaterBoundaryWallHelpers.hpp"
#include "regional-surface-walls/schema/SurfaceChunkContinuousGrid.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

struct ActiveWallStrip {
    bool active = false;
    bool reverseEndpoints = false;
    bool insideOverhangCavity = false;
    int startSlot = 0;
    int endSlot = 0;
    std::int32_t bottomLayer = 0;
    std::int32_t topLayer = 0;
    float packedMatteAlbedo = 0.0f;
    float minimumTemperatureKelvin = 0.0f;
    float maximumTemperatureKelvin = 0.0f;
    float temperatureSumKelvin = 0.0f;
    int mergedSegmentCount = 0;
    engine::surfaceExplorer::SurfaceOpticalProperties opticalProperties{};
};

[[nodiscard]] inline ActiveWallStrip makeActiveWallStrip(
    bool reverseEndpoints, bool insideOverhangCavity, int startSlot, int endSlot, std::int32_t bottomLayer,
    std::int32_t topLayer, float packedMatteAlbedo, float temperatureKelvin,
    const engine::surfaceExplorer::SurfaceOpticalProperties& opticalProperties) noexcept {
    const int segmentCellCount = endSlot - startSlot;
    return ActiveWallStrip{
        .active = true,
        .reverseEndpoints = reverseEndpoints,
        .insideOverhangCavity = insideOverhangCavity,
        .startSlot = startSlot,
        .endSlot = endSlot,
        .bottomLayer = bottomLayer,
        .topLayer = topLayer,
        .packedMatteAlbedo = packedMatteAlbedo,
        .minimumTemperatureKelvin = temperatureKelvin,
        .maximumTemperatureKelvin = temperatureKelvin,
        .temperatureSumKelvin = temperatureKelvin * static_cast<float>(segmentCellCount),
        .mergedSegmentCount = segmentCellCount,
        .opticalProperties = opticalProperties,
    };
}

inline constexpr float maximumMergedWallTemperatureSpanKelvin = 1.0f;

[[nodiscard]] float readSurfaceCellPackedAlbedo(const SampledSurfaceCell& cell) noexcept;

[[nodiscard]] bool packedSurfaceAlbedosCompatible(float firstPacked, float secondPacked) noexcept;

void flushActiveWallStrip(std::vector<glm::vec4>& destination, glm::vec4 chunk, glm::ivec2 lineOrigin,
                          glm::ivec2 lineTangent, ActiveWallStrip& strip,
                          const SurfaceChunkContinuousGrid* continuousGrid = nullptr);

template <std::size_t stripCount>
inline void flushWallStripArray(std::vector<glm::vec4>& destination, glm::vec4 chunk, glm::ivec2 lineOrigin,
                                glm::ivec2 lineTangent, std::array<ActiveWallStrip, stripCount>& strips,
                                const SurfaceChunkContinuousGrid* continuousGrid = nullptr) {
    for (auto& strip : strips) {
        flushActiveWallStrip(destination, chunk, lineOrigin, lineTangent, strip, continuousGrid);
    }
}

void appendGreedySimpleInteriorSurfaceWalls(std::vector<glm::vec4>& destination, glm::vec4 chunk,
                                            const SampledChunkCells& cells, int maximumMergedCells,
                                            const SurfaceChunkContinuousGrid* continuousGrid = nullptr);

} // namespace derivean::render::world
