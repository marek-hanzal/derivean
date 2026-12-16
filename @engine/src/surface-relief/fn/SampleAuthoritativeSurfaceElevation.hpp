#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/EvaluateCrustalStratigraphyOptical.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::surfaceExplorer {

// Zero-allocation single-point evaluator returning the EXACT SAME continuous elevation as
// samplePlanetarySurfaceWithHint(PlanetarySurfaceRelief, ...) for a committed Snapshot.
// Used by LocalSurfaceFlowPatch initialization and neighborhood base overlays so rendering, explorer,
// Jolt collision, and local fluid beds sample the identical authoritative terrain everywhere.
struct UnifiedAuthoritativeElevationSampler {
    const planetRun::Snapshot* snapshot = nullptr;
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface = nullptr;
    std::shared_ptr<const world::voronoiSphere::VoronoiSphereGrid> surfaceGrid;
    std::shared_ptr<const simulation::sphericalMultigrid::MantleToSurfaceGridMapping> mantleMapping;
    double meanSurfaceRadiusMeters = 0.0;
    double characteristicCellSpacingMeters = 0.0;
    bool active = false;

    [[nodiscard]] static UnifiedAuthoritativeElevationSampler create(const planetRun::Snapshot& planetSnapshot) {
        UnifiedAuthoritativeElevationSampler sampler{};
        if (!hasUsableCrustalSurfaceState(planetSnapshot)) {
            return sampler;
        }
        const auto* crustal = findAuthoritativeCrustalSurfaceState(planetSnapshot);
        const auto& matter = *planetSnapshot.sample->matter;
        const auto hierarchy = simulation::sphericalMultigrid::acquireSphericalGridHierarchy(crustal->subdivisionLevel);
        const auto mapping = simulation::sphericalMultigrid::acquireMantleToSurfaceGridMapping(
            crustal->mantleSubdivisionLevel, crustal->subdivisionLevel);
        if (!hierarchy || !mapping || hierarchy->gridsByLevel.empty() ||
            hierarchy->gridsByLevel.back()->totalCellCount != crustal->cellCount ||
            mapping->surfaceCellCount != crustal->cellCount ||
            mapping->mantleColumnCount != matter.grid->totalCellCount) {
            return sampler;
        }
        sampler.snapshot = &planetSnapshot;
        sampler.crustalSurface = crustal;
        sampler.surfaceGrid = hierarchy->gridsByLevel.back();
        sampler.mantleMapping = mapping;
        sampler.meanSurfaceRadiusMeters = matter.reference.meanSurfaceRadiusMeters;
        sampler.characteristicCellSpacingMeters =
            sampler.meanSurfaceRadiusMeters *
            std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(crustal->cellCount));
        sampler.active = true;
        return sampler;
    }

    [[nodiscard]] double sampleElevationMeters(glm::dvec3 unitDirection,
                                               std::uint32_t& triangleHintInOut) const noexcept {
        if (!active) {
            return 0.0;
        }
        const auto& fields = *snapshot->sample->matter->fields;
        const core::Vector3Double direction{unitDirection.x, unitDirection.y, unitDirection.z};
        const auto location =
            world::voronoiSphere::locateDelaunayBarycentricWithHint(*surfaceGrid, direction, triangleHintInOut);

        const bool usePureCrustalElevation = crustalSurface->revision > 0U;
        std::array<double, 3U> vertexElevations{};
        std::array<double, 3U> vertexDamages{};
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            const std::uint32_t cellIndex = location.vertexCellIndices[corner];
            const double crustalAiryMeters =
                std::isfinite(crustalSurface->surfaceElevationMeters[cellIndex])
                    ? static_cast<double>(crustalSurface->surfaceElevationMeters[cellIndex])
                    : 0.0;
            if (usePureCrustalElevation) {
                vertexElevations[corner] = crustalAiryMeters;
            } else {
                const auto& stencilColumns = mantleMapping->barycentricMantleColumns[cellIndex];
                const auto& stencilWeights = mantleMapping->barycentricMantleWeights[cellIndex];
                const auto readAnomaly = [&](std::uint32_t mantleColumn) noexcept -> double {
                    const double rawAnomaly = fields.surfaceRadiusMeters[mantleColumn] - meanSurfaceRadiusMeters;
                    return std::isfinite(rawAnomaly) ? rawAnomaly : 0.0;
                };
                const double mantleAnomalyMeters = stencilWeights[0] * readAnomaly(stencilColumns[0]) +
                                                   stencilWeights[1] * readAnomaly(stencilColumns[1]) +
                                                   stencilWeights[2] * readAnomaly(stencilColumns[2]);
                vertexElevations[corner] = mantleAnomalyMeters + crustalAiryMeters;
            }
            vertexDamages[corner] =
                std::isfinite(crustalSurface->plasticDamage[cellIndex])
                    ? std::clamp(static_cast<double>(crustalSurface->plasticDamage[cellIndex]), 0.0, 1.0)
                    : 0.0;
        }

        return evaluateContinuousEscarpmentElevation(vertexElevations, vertexDamages, location.barycentricWeights,
                                                     characteristicCellSpacingMeters);
    }
};

} // namespace derivean::engine::surfaceExplorer
