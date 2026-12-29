#pragma once

#include "planet-surface/schema/DynamicFlowAnchorIdentity.hpp"
#include "planet-surface/schema/SurfaceChunkBoundsKey.hpp"
#include "planet-surface/schema/SurfaceChunkCacheIdentity.hpp"
#include "planet-surface/schema/SurfaceChunkCacheKey.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

inline constexpr double maximumChartReanchorShiftMeters = 2.5 * engine::surfaceExplorer::reanchorDistanceMeters;

[[nodiscard]] inline std::uint64_t mixSurfaceChunkHash(std::uint64_t value) noexcept {
    value += 0x9e3779b97f4a7c15ULL;
    value = (value ^ (value >> 30U)) * 0xbf58476d1ce4e5b9ULL;
    value = (value ^ (value >> 27U)) * 0x94d049bb133111ebULL;
    return value ^ (value >> 31U);
}

struct SurfaceChunkCacheKeyHash {
    [[nodiscard]] std::size_t operator()(const SurfaceChunkCacheKey& key) const noexcept {
        std::uint64_t combined = mixSurfaceChunkHash(static_cast<std::uint32_t>(key.westMeters));
        combined ^= mixSurfaceChunkHash(static_cast<std::uint32_t>(key.northMeters) + combined);
        combined ^= mixSurfaceChunkHash((static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.edgeMeters)) << 8U) |
                                        static_cast<std::uint64_t>(key.encodedEdgeFlags));
        return static_cast<std::size_t>(mixSurfaceChunkHash(combined));
    }
};

struct SurfaceChunkBoundsKeyHash {
    [[nodiscard]] std::size_t operator()(const SurfaceChunkBoundsKey& key) const noexcept {
        std::uint64_t combined = mixSurfaceChunkHash(static_cast<std::uint32_t>(key.westMeters));
        combined ^= mixSurfaceChunkHash(static_cast<std::uint32_t>(key.northMeters) + combined);
        combined ^= mixSurfaceChunkHash(static_cast<std::uint32_t>(key.edgeMeters) + combined);
        return static_cast<std::size_t>(mixSurfaceChunkHash(combined));
    }
};

[[nodiscard]] inline SurfaceChunkCacheKey makeSurfaceChunkCacheKey(glm::vec4 chunk) noexcept {
    return SurfaceChunkCacheKey{
        .westMeters = static_cast<std::int32_t>(std::lround(chunk.x)),
        .northMeters = static_cast<std::int32_t>(std::lround(chunk.y)),
        .edgeMeters = static_cast<std::int32_t>(std::lround(chunk.z)),
        .encodedEdgeFlags = 0U,
    };
}

[[nodiscard]] inline glm::dvec3 computeSurfaceChartDirection(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                             glm::dvec2 positionMeters, double radiusMeters) noexcept {
    const glm::dvec2 slope = positionMeters / radiusMeters;
    return glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y}));
}

[[nodiscard]] inline SurfaceChunkCacheIdentity makeSurfaceChunkCacheIdentity(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    const engine::surfaceExplorer::SurfaceRelief* relief, std::uint64_t landingGeneration = 0U) noexcept {
    const auto* planetary = (relief != nullptr && relief->planetaryCells) ? relief->planetaryCells.get() : nullptr;
    return SurfaceChunkCacheIdentity{
        .hasRelief = relief != nullptr,
        .baseRevision = relief != nullptr ? relief->baseRevision : 0U,
        .planetSeed = planetary != nullptr ? planetary->planetSeed : 0U,
        .sourceRunIdentity = planetary != nullptr && planetary->sourceRunIdentity != 0U
                                 ? planetary->sourceRunIdentity
                                 : (relief != nullptr ? relief->sourceRunIdentity : 0U),
        .sourceMatterRevision = planetary != nullptr && planetary->sourceMatterRevision != 0U
                                    ? planetary->sourceMatterRevision
                                    : (relief != nullptr ? relief->sourceMatterRevision : 0U),
        .sourceCrustalSurfaceRevision = planetary != nullptr ? planetary->sourceCrustalSurfaceRevision : 0U,
        .landingGeneration = landingGeneration,
        .explorerUp = explorer.up,
        .explorerEast = explorer.east,
        .radiusMeters = radiusMeters,
    };
}

[[nodiscard]] inline DynamicFlowAnchorIdentity makeDynamicFlowAnchorIdentity(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow) noexcept {
    return DynamicFlowAnchorIdentity{
        .centerDirectionUnit = localFlow.centerDirectionUnit,
        .eastAxisUnit = localFlow.eastAxisUnit,
        .southAxisUnit = localFlow.southAxisUnit,
        .planetRadiusMeters = localFlow.planetRadiusMeters,
        .gridSideCells = localFlow.gridSideCells,
        .cellSpacingMeters = localFlow.cellSpacingMeters,
        .halfExtentMeters = localFlow.halfExtentMeters,
        .edgeBlendMarginMeters = localFlow.edgeBlendMarginMeters,
    };
}

[[nodiscard]] inline bool isChartReanchorIdentityTransition(const SurfaceChunkCacheIdentity& previous,
                                                            const SurfaceChunkCacheIdentity& current) noexcept {
    if (previous.hasRelief != current.hasRelief || previous.baseRevision != current.baseRevision ||
        previous.planetSeed != current.planetSeed || previous.sourceRunIdentity != current.sourceRunIdentity ||
        previous.sourceMatterRevision != current.sourceMatterRevision ||
        previous.sourceCrustalSurfaceRevision != current.sourceCrustalSurfaceRevision ||
        previous.landingGeneration != current.landingGeneration || previous.radiusMeters != current.radiusMeters) {
        return false;
    }
    const double normalDot = std::clamp(glm::dot(previous.explorerUp, current.explorerUp), -1.0, 1.0);
    const double shiftMeters = std::acos(normalDot) * std::max(current.radiusMeters, 1.0);
    return shiftMeters <= maximumChartReanchorShiftMeters;
}

} // namespace derivean::render::world
