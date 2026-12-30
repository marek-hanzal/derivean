#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeField.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeFluid.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorField.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorFluid.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionField.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionFluid.hpp"
#include "terrain-archetypes/schema/ArchetypeCachedPointSample.hpp"
#include "terrain-archetypes/schema/ArchetypeFluidSample.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cmath>
#include <cstdint>
#include <variant>

namespace derivean::engine::terrainArchetypes {

[[nodiscard]] inline bool regionalWeightsMayCarryTerrestrialChannelFluid(
    const RegionalArchetypeWeights& regionalWeights) noexcept {
    if (regionalWeights.isFallback) {
        return false;
    }
    return regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::CarbonateCascadeTerrace)] > 0.0f ||
           regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::StratifiedFluvialIncision)] > 0.0f ||
           regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::HumusCanopyFloor)] > 0.0f;
}

// Lightweight fluid-only evaluator matching EvaluateLocalFeatureArchetype bit-for-bit on terrestrial channel fluid
// without evaluating solid albedo/mineral matter or 3D detail, enabling fast ColumnContextClipmap fluid sampling.
[[nodiscard]] inline ArchetypeFluidSample evaluateTerrestrialArchetypeFluidFast(
    const core::Vector3Double& queryPositionMeters, const WorldArchetypeContext& worldContext,
    const RegionalArchetypeWeights& regionalWeights, double horizontalFilterWidthMeters,
    std::int32_t tileEdgeMeters) noexcept {
    if (!regionalWeightsMayCarryTerrestrialChannelFluid(regionalWeights)) {
        return ArchetypeFluidSample{.isFallback = regionalWeights.isFallback};
    }

    const core::Vector3Double unitDirection = detail::sanitizeUnitDirectionVector(
        core::finitePosition(queryPositionMeters) && core::computeVectorLength(queryPositionMeters) > 1.0
            ? queryPositionMeters
            : worldContext.unitDirection);
    const double safeFilterWidthMeters = detail::sanitizeNonNegativeDouble(horizontalFilterWidthMeters);
    ArchetypeFluidSample bestSample{.isFallback = regionalWeights.isFallback};
    float bestActiveWeight = 0.0f;
    float bestReferenceWeight = 0.0f;

    const auto considerCandidate = [&](float weight, const ArchetypeFluidSample& candidate) noexcept {
        if (candidate.hasFluid && weight > bestActiveWeight) {
            bestActiveWeight = weight;
            bestSample = candidate;
        } else if (bestActiveWeight <= 0.0f && weight > bestReferenceWeight &&
                   (candidate.opticalAbsorptionRgb.r + candidate.opticalAbsorptionRgb.g +
                    candidate.opticalAbsorptionRgb.b) > 1.0e-5f) {
            bestReferenceWeight = weight;
            bestSample = candidate;
        }
    };

    const float cascadeWeight =
        regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::CarbonateCascadeTerrace)];
    if (cascadeWeight > 0.0f && tileEdgeMeters <= 512) {
        const auto& basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x4341534341444531ULL);
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x4341534341444532ULL);
        const auto pointSample =
            detail::evaluateCarbonateCascadePoint(unitDirection, worldContext, safeFilterWidthMeters, basis, frames);
        considerCandidate(cascadeWeight, detail::buildCarbonateCascadeFluidSample(pointSample, worldContext));
    }

    const float stratifiedWeight =
        regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::StratifiedFluvialIncision)];
    if (stratifiedWeight > 0.0f && tileEdgeMeters <= 1'024) {
        const auto& basis = detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x5354524154494631ULL);
        const auto& frames = detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x5354524154494632ULL);
        const auto pointSample =
            detail::evaluateStratifiedIncisionPoint(unitDirection, worldContext, safeFilterWidthMeters, basis, frames);
        considerCandidate(stratifiedWeight, detail::buildStratifiedIncisionFluidSample(pointSample, worldContext));
    }

    const float humusWeight = regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::HumusCanopyFloor)];
    if (humusWeight > 0.0f && tileEdgeMeters <= 512) {
        const auto& basis =
            detail::buildGlobalSeededRotationBasis(worldContext.planetSeed ^ detail::humusCanopyFloorBasisSeedSalt);
        const auto& frames =
            detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ detail::humusCanopyFloorFrameSeedSalt);
        const auto pointSample =
            detail::evaluateHumusCanopyFloorPoint(unitDirection, worldContext, safeFilterWidthMeters, basis, frames);
        considerCandidate(humusWeight, detail::buildHumusCanopyFloorFluidSample(pointSample, worldContext));
    }

    return bestSample;
}

// Reuses a Pass-1 cached PointSample whenever canonical fluid evaluation is mathematically invariant to the Pass-1
// filter width (or guaranteed dry outside the channel corridor), avoiding duplicate fluid point evaluation.
[[nodiscard]] inline ArchetypeFluidSample evaluateTerrestrialArchetypeFluidFromCachedPoint(
    const core::Vector3Double& queryPositionMeters, const WorldArchetypeContext& worldContext,
    const RegionalArchetypeWeights& regionalWeights, double canonicalFilterWidthMeters, std::int32_t tileEdgeMeters,
    const ArchetypeCachedPointSample* cachedPoint) noexcept {
    if (!regionalWeightsMayCarryTerrestrialChannelFluid(regionalWeights)) {
        return ArchetypeFluidSample{.isFallback = regionalWeights.isFallback};
    }

    const ArchetypeIdentifier primary = regionalWeights.primaryIdentifier;
    const float primaryWeight = regionalWeights.weights[archetypeIdentifierIndex(primary)];
    if (cachedPoint != nullptr && cachedPoint->valid && cachedPoint->cachedIdentifier == primary &&
        primaryWeight > 0.995f) {
        switch (primary) {
        case ArchetypeIdentifier::CarbonateCascadeTerrace:
            if (tileEdgeMeters > 512) {
                return ArchetypeFluidSample{.isFallback = regionalWeights.isFallback};
            }
            if (cachedPoint->horizontalFilterWidthMeters <= 8.64) {
                if (const auto* pointSample = std::get_if<detail::CarbonateCascadePointSample>(&cachedPoint->payload)) {
                    return detail::buildCarbonateCascadeFluidSample(*pointSample, worldContext);
                }
            }
            break;
        case ArchetypeIdentifier::StratifiedFluvialIncision:
            if (tileEdgeMeters > 1'024) {
                return ArchetypeFluidSample{.isFallback = regionalWeights.isFallback};
            }
            if (const auto* pointSample = std::get_if<detail::StratifiedIncisionPointSample>(&cachedPoint->payload)) {
                if (pointSample->trunkNormalizedCoordinate >= 0.085) {
                    return ArchetypeFluidSample{.isFallback = regionalWeights.isFallback};
                }
                if (cachedPoint->horizontalFilterWidthMeters <= 3.96) {
                    return detail::buildStratifiedIncisionFluidSample(*pointSample, worldContext);
                }
            }
            break;
        case ArchetypeIdentifier::HumusCanopyFloor:
            if (tileEdgeMeters > 512) {
                return ArchetypeFluidSample{.isFallback = regionalWeights.isFallback};
            }
            if (const auto* pointSample = std::get_if<detail::HumusCanopyFloorPointSample>(&cachedPoint->payload)) {
                if (pointSample->lateralDistanceFromChannelMeters > 30.0) {
                    return ArchetypeFluidSample{.isFallback = regionalWeights.isFallback};
                }
                if (std::abs(cachedPoint->horizontalFilterWidthMeters - canonicalFilterWidthMeters) <= 1.0e-6) {
                    return detail::buildHumusCanopyFloorFluidSample(*pointSample, worldContext);
                }
            }
            break;
        default:
            break;
        }
    }

    return evaluateTerrestrialArchetypeFluidFast(queryPositionMeters, worldContext, regionalWeights,
                                                 canonicalFilterWidthMeters, tileEdgeMeters);
}

} // namespace derivean::engine::terrainArchetypes
