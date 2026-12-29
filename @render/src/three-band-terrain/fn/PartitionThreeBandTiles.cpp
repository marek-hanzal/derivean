#include "three-band-terrain/fn/PartitionThreeBandTiles.hpp"

#include "breakline-meshlets/constant/ThreeBandTerrainBoundaryConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "three-band-terrain/constant/ThreeBandTerrainRenderConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::render::world {
namespace {

constexpr std::size_t maximumTrackedOwnershipEntries = 8'192U;

[[nodiscard]] double computeTileHorizontalDistanceMeters(glm::dvec2 observerChartMeters, double minimumEastMeters,
                                                         double maximumEastMeters, double minimumSouthMeters,
                                                         double maximumSouthMeters) noexcept {
    const double deltaEastMeters =
        std::max({minimumEastMeters - observerChartMeters.x, 0.0, observerChartMeters.x - maximumEastMeters});
    const double deltaSouthMeters =
        std::max({minimumSouthMeters - observerChartMeters.y, 0.0, observerChartMeters.y - maximumSouthMeters});
    return std::hypot(deltaEastMeters, deltaSouthMeters);
}

[[nodiscard]] bool isTileStrictlyOutsideBandCInnerSquare(double minimumEastMeters, double maximumEastMeters,
                                                         double minimumSouthMeters, double maximumSouthMeters,
                                                         glm::dvec2 ringCenterMeters,
                                                         double innerHalfExtentMeters) noexcept {
    const double relativeMinimumEast = minimumEastMeters - ringCenterMeters.x;
    const double relativeMaximumEast = maximumEastMeters - ringCenterMeters.x;
    const double relativeMinimumSouth = minimumSouthMeters - ringCenterMeters.y;
    const double relativeMaximumSouth = maximumSouthMeters - ringCenterMeters.y;
    return (relativeMaximumEast <= -innerHalfExtentMeters + 0.5) ||
           (relativeMinimumEast >= innerHalfExtentMeters - 0.5) ||
           (relativeMaximumSouth <= -innerHalfExtentMeters + 0.5) ||
           (relativeMinimumSouth >= innerHalfExtentMeters - 0.5);
}

[[nodiscard]] ThreeBandOwner resolveTileOwnerWithHysteresis(const SurfaceChunkBoundsKey& boundsKey,
                                                            double horizontalDistanceMeters,
                                                            bool strictlyOutsideBandCInnerSquare,
                                                            bool horizonRingActive,
                                                            const ThreeBandPartitionState& state) noexcept {
    using namespace engine::threeBandTerrain;
    using namespace engine::surfaceVolumetricTerrain;

    const bool bandAEdgeEligible =
        boundsKey.edgeMeters >= static_cast<std::int32_t>(volumetricMinimumBrickEdgeMeters) &&
        boundsKey.edgeMeters <= static_cast<std::int32_t>(volumetricMaximumBrickEdgeMeters);
    const bool bandBEdgeEligible = boundsKey.edgeMeters >= static_cast<std::int32_t>(bandBMinimumChunkEdgeMeters) &&
                                   boundsKey.edgeMeters <= static_cast<std::int32_t>(bandBMaximumChunkEdgeMeters);

    if (horizonRingActive && strictlyOutsideBandCInnerSquare) {
        return ThreeBandOwner::BandC;
    }

    const double bandARadius = canonicalBandAMaximumDistanceMeters;
    const double bandAPromoteRadius = bandARadius * canonicalBandHysteresisPromoteScale;
    const double bandADemoteRadius = bandARadius * canonicalBandHysteresisDemoteScale;

    const double bandBRadius = canonicalBandBMaximumDistanceMeters;
    const double bandBPromoteRadius = bandBRadius * canonicalBandHysteresisPromoteScale;
    const double bandBDemoteRadius = bandBRadius * canonicalBandHysteresisDemoteScale;

    const auto existingIterator = state.previousOwnerBand.find(boundsKey);
    if (existingIterator == state.previousOwnerBand.end()) {
        if (bandAEdgeEligible && horizontalDistanceMeters < bandARadius) {
            return ThreeBandOwner::BandA;
        }
        if (!horizonRingActive && horizontalDistanceMeters >= bandBRadius) {
            return ThreeBandOwner::BandC;
        }
        return bandBEdgeEligible ? ThreeBandOwner::BandB : ThreeBandOwner::BandC;
    }

    const ThreeBandOwner previousOwner = existingIterator->second;
    if (previousOwner == ThreeBandOwner::BandA) {
        if (bandAEdgeEligible && horizontalDistanceMeters <= bandADemoteRadius) {
            return ThreeBandOwner::BandA;
        }
        if (!horizonRingActive && horizontalDistanceMeters > bandBDemoteRadius) {
            return ThreeBandOwner::BandC;
        }
        return bandBEdgeEligible ? ThreeBandOwner::BandB : ThreeBandOwner::BandC;
    }
    if (previousOwner == ThreeBandOwner::BandB) {
        if (bandAEdgeEligible && horizontalDistanceMeters < bandAPromoteRadius) {
            return ThreeBandOwner::BandA;
        }
        if (!horizonRingActive && horizontalDistanceMeters > bandBDemoteRadius) {
            return ThreeBandOwner::BandC;
        }
        return bandBEdgeEligible ? ThreeBandOwner::BandB : ThreeBandOwner::BandC;
    }

    // Previous owner was BandC.
    if (bandAEdgeEligible && horizontalDistanceMeters < bandAPromoteRadius) {
        return ThreeBandOwner::BandA;
    }
    if (horizonRingActive) {
        return bandBEdgeEligible ? ThreeBandOwner::BandB : ThreeBandOwner::BandC;
    }
    if (bandBEdgeEligible && horizontalDistanceMeters < bandBPromoteRadius) {
        return ThreeBandOwner::BandB;
    }
    return ThreeBandOwner::BandC;
}

} // namespace

void partitionThreeBandTiles(std::span<const glm::vec4> culledVisibleChunks, glm::dvec2 observerChartMeters,
                             glm::dvec2 horizonRingCenterMeters, double horizonRingInnerHalfExtentMeters,
                             bool horizonRingActive, std::uint64_t chartIdentityHash,
                             ThreeBandPartitionState& stateInOut, ThreeBandPartitionResult& resultOut) {
    resultOut.bandAChunks.clear();
    resultOut.bandBChunks.clear();
    resultOut.bandCChunks.clear();
    resultOut.bandAOwnedKeys.clear();
    resultOut.bandBOwnedKeys.clear();
    resultOut.bandCOwnedKeys.clear();

    if (stateInOut.chartIdentityHash != chartIdentityHash) {
        stateInOut.previousOwnerBand.clear();
        stateInOut.chartIdentityHash = chartIdentityHash;
    }
    if (culledVisibleChunks.empty()) {
        return;
    }

    resultOut.bandAChunks.reserve(culledVisibleChunks.size());
    resultOut.bandBChunks.reserve(culledVisibleChunks.size());
    resultOut.bandCChunks.reserve(culledVisibleChunks.size());
    ThreeBandBoundsKeySet activeKeys;
    activeKeys.reserve(culledVisibleChunks.size() * 2U);

    for (const glm::vec4& chunkHeader : culledVisibleChunks) {
        const auto westMeters = static_cast<std::int32_t>(std::lround(chunkHeader.x));
        const auto northMeters = static_cast<std::int32_t>(std::lround(chunkHeader.y));
        const auto edgeMeters = static_cast<std::int32_t>(std::lround(chunkHeader.z));
        if (edgeMeters <= 0) {
            continue;
        }
        const SurfaceChunkBoundsKey boundsKey{westMeters, northMeters, edgeMeters};
        if (!activeKeys.insert(boundsKey).second) {
            continue;
        }

        const double minimumEastMeters = static_cast<double>(westMeters);
        const double maximumEastMeters = minimumEastMeters + static_cast<double>(edgeMeters);
        const double minimumSouthMeters = static_cast<double>(northMeters);
        const double maximumSouthMeters = minimumSouthMeters + static_cast<double>(edgeMeters);
        const double horizontalDistanceMeters = computeTileHorizontalDistanceMeters(
            observerChartMeters, minimumEastMeters, maximumEastMeters, minimumSouthMeters, maximumSouthMeters);
        const bool strictlyOutsideInner =
            horizonRingActive && isTileStrictlyOutsideBandCInnerSquare(
                                     minimumEastMeters, maximumEastMeters, minimumSouthMeters, maximumSouthMeters,
                                     horizonRingCenterMeters, horizonRingInnerHalfExtentMeters);

        const ThreeBandOwner owner = resolveTileOwnerWithHysteresis(
            boundsKey, horizontalDistanceMeters, strictlyOutsideInner, horizonRingActive, stateInOut);
        stateInOut.previousOwnerBand.insert_or_assign(boundsKey, owner);

        if (owner == ThreeBandOwner::BandA) {
            resultOut.bandAChunks.push_back(chunkHeader);
            resultOut.bandAOwnedKeys.insert(boundsKey);
        } else if (owner == ThreeBandOwner::BandB) {
            resultOut.bandBChunks.push_back(chunkHeader);
            resultOut.bandBOwnedKeys.insert(boundsKey);
        } else {
            resultOut.bandCChunks.push_back(chunkHeader);
            resultOut.bandCOwnedKeys.insert(boundsKey);
        }
    }

    if (stateInOut.previousOwnerBand.size() > maximumTrackedOwnershipEntries) {
        std::erase_if(stateInOut.previousOwnerBand, [&](const auto& entry) noexcept {
            return !activeKeys.contains(entry.first);
        });
    }
}

void buildBandBCandidatesWithZeroHoleHandoff(const ThreeBandPartitionResult& partitionResult,
                                             const ThreeBandBoundsKeySet& committedBandACoveredKeys,
                                             std::vector<glm::vec4>& effectiveBandBChunksOut) {
    effectiveBandBChunksOut.clear();
    effectiveBandBChunksOut.reserve(partitionResult.bandBChunks.size() + partitionResult.bandAChunks.size());
    effectiveBandBChunksOut.insert(effectiveBandBChunksOut.end(), partitionResult.bandBChunks.begin(),
                                   partitionResult.bandBChunks.end());
    for (const glm::vec4& bandAChunk : partitionResult.bandAChunks) {
        const SurfaceChunkBoundsKey boundsKey{
            .westMeters = static_cast<std::int32_t>(std::lround(bandAChunk.x)),
            .northMeters = static_cast<std::int32_t>(std::lround(bandAChunk.y)),
            .edgeMeters = static_cast<std::int32_t>(std::lround(bandAChunk.z)),
        };
        if (!committedBandACoveredKeys.contains(boundsKey)) {
            effectiveBandBChunksOut.push_back(bandAChunk);
        }
    }
}

} // namespace derivean::render::world
