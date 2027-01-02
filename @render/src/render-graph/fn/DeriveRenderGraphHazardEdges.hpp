#pragma once

#include "render-graph/constant/RenderGraphConstants.hpp"
#include "render-graph/schema/RenderGraphAsyncSchedule.hpp"
#include "render-graph/schema/RenderGraphDefinition.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <flat_map>
#include <utility>
#include <vector>

namespace derivean::render::renderGraph::detail {

struct DerivedRenderGraphDependencies {
    bool passTableValid = true;
    bool selfCycleDetected = false;
    std::uint32_t invalidReferenceCount = 0U;
    std::vector<const RenderGraphPassNode*> sortedPasses{};
    std::flat_map<std::uint32_t, std::uint32_t> passIndexToOrdinal{};
    std::vector<RenderGraphDependencyEdge> dependencyEdges{};
};

[[nodiscard]] inline std::uint8_t hazardKindPriority(RenderGraphHazardKind hazardKind) noexcept {
    switch (hazardKind) {
    case RenderGraphHazardKind::ReadAfterWrite:
        return 3U;
    case RenderGraphHazardKind::WriteAfterWrite:
        return 2U;
    case RenderGraphHazardKind::WriteAfterRead:
        return 1U;
    case RenderGraphHazardKind::ExplicitDependency:
        return 0U;
    }
    return 0U;
}

struct ResourceAccessHistory {
    std::uint32_t lastWriterOrdinal = invalidRenderGraphPassIndex;
    std::vector<std::uint32_t> readerOrdinalsSinceLastWrite{};
};

inline void recordDependencyEdge(std::flat_map<std::uint64_t, RenderGraphDependencyEdge>& deduplicatedEdges,
                                 const std::vector<const RenderGraphPassNode*>& sortedPasses,
                                 std::uint32_t producerOrdinal, std::uint32_t consumerOrdinal,
                                 RenderGraphHazardKind hazardKind) {
    const RenderGraphPassNode& producerPass = *sortedPasses[producerOrdinal];
    const RenderGraphPassNode& consumerPass = *sortedPasses[consumerOrdinal];
    const std::uint64_t edgeKey = (static_cast<std::uint64_t>(producerPass.passIndex) << 32U) |
                                  static_cast<std::uint64_t>(consumerPass.passIndex);
    const RenderGraphDependencyEdge candidateEdge{
        .producerPassIndex = producerPass.passIndex,
        .consumerPassIndex = consumerPass.passIndex,
        .hazardKind = hazardKind,
        .crossesQueueBoundary = producerPass.queueClass != consumerPass.queueClass,
    };
    const auto existingIterator = deduplicatedEdges.find(edgeKey);
    if (existingIterator == deduplicatedEdges.end()) {
        deduplicatedEdges.emplace(edgeKey, candidateEdge);
        return;
    }
    if (hazardKindPriority(candidateEdge.hazardKind) > hazardKindPriority(existingIterator->second.hazardKind)) {
        existingIterator->second = candidateEdge;
    }
}

inline void trackResourceDomainHazards(std::flat_map<std::uint32_t, ResourceAccessHistory>& histories,
                                       const std::vector<std::uint32_t>& readIdentifiers,
                                       const std::vector<std::uint32_t>& writeIdentifiers, std::uint32_t currentOrdinal,
                                       const std::vector<const RenderGraphPassNode*>& sortedPasses,
                                       std::flat_map<std::uint64_t, RenderGraphDependencyEdge>& deduplicatedEdges) {
    for (const std::uint32_t resourceIdentifier : readIdentifiers) {
        ResourceAccessHistory& history = histories[resourceIdentifier];
        if (history.lastWriterOrdinal != invalidRenderGraphPassIndex && history.lastWriterOrdinal != currentOrdinal) {
            recordDependencyEdge(deduplicatedEdges, sortedPasses, history.lastWriterOrdinal, currentOrdinal,
                                 RenderGraphHazardKind::ReadAfterWrite);
        }
        if (std::ranges::find(history.readerOrdinalsSinceLastWrite, currentOrdinal) ==
            history.readerOrdinalsSinceLastWrite.end()) {
            history.readerOrdinalsSinceLastWrite.push_back(currentOrdinal);
        }
    }
    for (const std::uint32_t resourceIdentifier : writeIdentifiers) {
        ResourceAccessHistory& history = histories[resourceIdentifier];
        if (history.lastWriterOrdinal != invalidRenderGraphPassIndex && history.lastWriterOrdinal != currentOrdinal) {
            recordDependencyEdge(deduplicatedEdges, sortedPasses, history.lastWriterOrdinal, currentOrdinal,
                                 RenderGraphHazardKind::WriteAfterWrite);
        }
        for (const std::uint32_t readerOrdinal : history.readerOrdinalsSinceLastWrite) {
            if (readerOrdinal != currentOrdinal) {
                recordDependencyEdge(deduplicatedEdges, sortedPasses, readerOrdinal, currentOrdinal,
                                     RenderGraphHazardKind::WriteAfterRead);
            }
        }
        history.lastWriterOrdinal = currentOrdinal;
        history.readerOrdinalsSinceLastWrite.clear();
    }
}

// Derives exact RAW, WAR, WAW, and explicit pass dependency edges across transient textures, transient buffers, and
// external/persistent GPU resources in canonical ascending pass-index order.
[[nodiscard]] inline DerivedRenderGraphDependencies deriveRenderGraphHazardEdges(
    const RenderGraphDefinition& definition) {
    DerivedRenderGraphDependencies derived{};
    const std::size_t passCount = definition.passes.size();
    derived.sortedPasses.reserve(passCount);
    for (const RenderGraphPassNode& passNode : definition.passes) {
        if (passNode.passIndex == invalidRenderGraphPassIndex) {
            derived.passTableValid = false;
        }
        derived.sortedPasses.push_back(&passNode);
    }
    std::ranges::stable_sort(derived.sortedPasses,
                             [](const RenderGraphPassNode* left, const RenderGraphPassNode* right) noexcept {
                                 return left->passIndex < right->passIndex;
                             });

    for (std::uint32_t ordinal = 0U; ordinal < static_cast<std::uint32_t>(derived.sortedPasses.size()); ++ordinal) {
        const std::uint32_t passIndex = derived.sortedPasses[ordinal]->passIndex;
        const auto [iterator, inserted] = derived.passIndexToOrdinal.emplace(passIndex, ordinal);
        static_cast<void>(iterator);
        if (!inserted) {
            derived.passTableValid = false;
        }
    }
    if (!derived.passTableValid) {
        return derived;
    }

    std::flat_map<std::uint32_t, ResourceAccessHistory> textureHistories;
    std::flat_map<std::uint32_t, ResourceAccessHistory> bufferHistories;
    std::flat_map<std::uint32_t, ResourceAccessHistory> externalHistories;
    std::flat_map<std::uint64_t, RenderGraphDependencyEdge> deduplicatedEdges;

    for (std::uint32_t ordinal = 0U; ordinal < static_cast<std::uint32_t>(derived.sortedPasses.size()); ++ordinal) {
        const RenderGraphPassNode& passNode = *derived.sortedPasses[ordinal];
        trackResourceDomainHazards(textureHistories, passNode.readTextureIdentifiers, passNode.writeTextureIdentifiers,
                                   ordinal, derived.sortedPasses, deduplicatedEdges);
        trackResourceDomainHazards(bufferHistories, passNode.readBufferIdentifiers, passNode.writeBufferIdentifiers,
                                   ordinal, derived.sortedPasses, deduplicatedEdges);
        trackResourceDomainHazards(externalHistories, passNode.readExternalResourceIdentifiers,
                                   passNode.writeExternalResourceIdentifiers, ordinal, derived.sortedPasses,
                                   deduplicatedEdges);
        for (const std::uint32_t explicitProducerPassIndex : passNode.explicitDependencyPassIndices) {
            const auto producerIterator = derived.passIndexToOrdinal.find(explicitProducerPassIndex);
            if (producerIterator == derived.passIndexToOrdinal.end()) {
                ++derived.invalidReferenceCount;
                continue;
            }
            if (producerIterator->second == ordinal) {
                derived.selfCycleDetected = true;
                continue;
            }
            recordDependencyEdge(deduplicatedEdges, derived.sortedPasses, producerIterator->second, ordinal,
                                 RenderGraphHazardKind::ExplicitDependency);
        }
    }

    derived.dependencyEdges.reserve(deduplicatedEdges.size());
    for (const auto& [edgeKey, edge] : deduplicatedEdges) {
        static_cast<void>(edgeKey);
        derived.dependencyEdges.push_back(edge);
    }
    return derived;
}

} // namespace derivean::render::renderGraph::detail
