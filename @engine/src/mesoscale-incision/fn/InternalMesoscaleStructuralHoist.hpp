#pragma once

#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"
#include "brittle-discontinuity/fn/EvaluateBrittleDiscontinuityField.hpp"
#include "brittle-discontinuity/fn/EvaluateContinuumFoldsAndIntrusions.hpp"
#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"
#include "mesoscale-incision/fn/SolveMesoscaleIncisionTile.hpp"
#include "mesoscale-incision/schema/DifferentialIncisionTile.hpp"
#include "mesoscale-incision/schema/MesoscaleIncisionParameters.hpp"
#include "mesoscale-incision/schema/MesoscaleTileSolverWorkspace.hpp"

#include "work-queue/service/WorkQueue.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <limits>

namespace derivean::engine::mesoscaleIncision::detail {

[[nodiscard]] inline brittleDiscontinuity::TectonicStrainRegimeInput buildNodeStructuralQueryInput(
    const DifferentialIncisionTile& tile, const MesoscaleIncisionParameters& parameters, std::uint32_t rowIndex,
    std::uint32_t columnIndex, std::uint32_t nodeIndex, bool hasPerNodeRegimeInputs) noexcept {
    brittleDiscontinuity::TectonicStrainRegimeInput queryInput =
        hasPerNodeRegimeInputs ? tile.nodeRegimeInputs[nodeIndex] : tile.baseRegimeInput;
    if (!hasPerNodeRegimeInputs) {
        queryInput.crustMaterialOriginDirection =
            computeTileNodeOriginDirection(tile, rowIndex, columnIndex, parameters.planetRadiusMeters);
        queryInput.referenceDatumElevationMeters = tile.referenceDatumElevationMeters;
    }
    queryInput.elevationMeters = tile.surfaceElevationMeters[nodeIndex];
    queryInput.planetRadiusMeters = parameters.planetRadiusMeters;
    queryInput.worldSeed = parameters.worldSeed;
    return queryInput;
}

inline void prepareTileStructuralCachesAndFolds(const DifferentialIncisionTile& tile,
                                                const MesoscaleIncisionParameters& parameters,
                                                MesoscaleTileSolverWorkspace& workspace) {
    const std::uint32_t gridSide = tile.gridSide;
    const std::size_t nodeCount = static_cast<std::size_t>(gridSide) * static_cast<std::size_t>(gridSide);
    const bool hasPerNodeRegimeInputs = tile.nodeRegimeInputs.size() == nodeCount;
    const double safeRadiusMeters =
        std::max(parameters.planetRadiusMeters, brittleDiscontinuity::minimumPlanetRadiusMeters);
    const std::uint64_t baseSeed =
        parameters.worldSeed != 0U ? parameters.worldSeed : brittleDiscontinuity::defaultStructuralSeed;

    glm::dvec3 minimumWorldMeters{std::numeric_limits<double>::infinity()};
    glm::dvec3 maximumWorldMeters{-std::numeric_limits<double>::infinity()};
    for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
        const std::uint32_t rowBase = rowIndex * gridSide;
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowBase + columnIndex;
            const glm::dvec3 rawOrigin =
                hasPerNodeRegimeInputs ? tile.nodeRegimeInputs[nodeIndex].crustMaterialOriginDirection
                                       : computeTileNodeOriginDirection(tile, rowIndex, columnIndex, safeRadiusMeters);
            const glm::dvec3 shellPosition =
                brittleDiscontinuity::normalizeDirectionOrFallback(rawOrigin, glm::dvec3{0.0, 1.0, 0.0}) *
                safeRadiusMeters;
            minimumWorldMeters = glm::min(minimumWorldMeters, shellPosition);
            maximumWorldMeters = glm::max(maximumWorldMeters, shellPosition);
        }
    }

    workspace.foldShellCache.build(minimumWorldMeters, maximumWorldMeters,
                                   brittleDiscontinuity::foldLatticeSpacingMeters, safeRadiusMeters,
                                   baseSeed ^ brittleDiscontinuity::foldLatticeSeedSalt);
    workspace.intrusionShellCache.build(minimumWorldMeters, maximumWorldMeters,
                                        brittleDiscontinuity::intrusionLatticeSpacingMeters, safeRadiusMeters,
                                        baseSeed ^ brittleDiscontinuity::intrusionLatticeSeedSalt);
    workspace.preparedPlanes.clear();
    if (!parameters.explicitDiscontinuityPlanes.empty()) {
        workspace.preparedPlanes.reserve(parameters.explicitDiscontinuityPlanes.size());
        for (const auto& plane : parameters.explicitDiscontinuityPlanes) {
            workspace.preparedPlanes.push_back(brittleDiscontinuity::prepareShearDiscontinuityPlane(plane));
        }
    } else if (parameters.enableShellLatticeDiscontinuities) {
        workspace.macroShearShellCache.build(minimumWorldMeters, maximumWorldMeters,
                                             brittleDiscontinuity::macroShearLatticeSpacingMeters, safeRadiusMeters,
                                             baseSeed ^ brittleDiscontinuity::macroShearLatticeSeedSalt);
        workspace.mesoShearShellCache.build(minimumWorldMeters, maximumWorldMeters,
                                            brittleDiscontinuity::mesoShearLatticeSpacingMeters, safeRadiusMeters,
                                            baseSeed ^ brittleDiscontinuity::mesoShearLatticeSeedSalt);
    }

    // ContinuumFoldField is elevation-invariant: precompute once per node and reuse across all evolution steps.
    workspace.cachedFoldFields.resize(nodeCount);
    const auto computeFoldRow = [&](std::uint32_t rowIndex) noexcept {
        const std::uint32_t rowBase = rowIndex * gridSide;
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowBase + columnIndex;
            const auto queryInput = buildNodeStructuralQueryInput(tile, parameters, rowIndex, columnIndex, nodeIndex,
                                                                  hasPerNodeRegimeInputs);
            workspace.cachedFoldFields[nodeIndex] =
                brittleDiscontinuity::evaluateContinuumFoldFieldWithCache(queryInput, &workspace.foldShellCache);
        }
    };
    if (parameters.workQueue != nullptr && parameters.workQueue->threadCount() > 1U) {
        parameters.workQueue->runBatch(gridSide, [&](std::size_t rowIndex) {
            computeFoldRow(static_cast<std::uint32_t>(rowIndex));
        });
    } else {
        for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
            computeFoldRow(rowIndex);
        }
    }
}

inline void evaluateStructuralFieldRowWithWorkspace(std::uint32_t rowIndex, DifferentialIncisionTile& tile,
                                                    const MesoscaleIncisionParameters& parameters,
                                                    const MesoscaleTileSolverWorkspace& workspace) noexcept {
    const std::uint32_t gridSide = tile.gridSide;
    const std::uint32_t rowBaseIndex = rowIndex * gridSide;
    const bool hasPerNodeRegimeInputs = tile.nodeRegimeInputs.size() == static_cast<std::size_t>(gridSide) * gridSide;
    for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
        const std::uint32_t nodeIndex = rowBaseIndex + columnIndex;
        const auto queryInput =
            buildNodeStructuralQueryInput(tile, parameters, rowIndex, columnIndex, nodeIndex, hasPerNodeRegimeInputs);
        const brittleDiscontinuity::ContinuumFoldField* cachedFold = &workspace.cachedFoldFields[nodeIndex];

        if (!workspace.preparedPlanes.empty()) {
            tile.structuralEvaluations[nodeIndex] =
                brittleDiscontinuity::evaluateBrittleDiscontinuityFieldWithPreparedPlanes(
                    queryInput, workspace.preparedPlanes, cachedFold, &workspace.intrusionShellCache);
        } else if (parameters.enableShellLatticeDiscontinuities) {
            tile.structuralEvaluations[nodeIndex] = brittleDiscontinuity::evaluateBrittleDiscontinuityFieldWithCaches(
                queryInput, &workspace.macroShearShellCache, &workspace.mesoShearShellCache, cachedFold,
                &workspace.intrusionShellCache);
        } else {
            tile.structuralEvaluations[nodeIndex] =
                brittleDiscontinuity::evaluateBrittleDiscontinuityFieldWithPreparedPlanes(
                    queryInput, {}, cachedFold, &workspace.intrusionShellCache);
        }
    }
}

} // namespace derivean::engine::mesoscaleIncision::detail
