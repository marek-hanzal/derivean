#include "planet-surface-map/fn/PopulateMantleFlowOverlays.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::render::world {

void populateMantleFlowOverlays(const simulation::sphere::VoronoiSphereGrid& grid,
                                std::span<const glm::vec3> mantleHorizontalVelocitiesMetersPerSecond,
                                std::span<const double> mantleUpwellingCentimetersPerYear,
                                PlanetSurfaceMap& surfaceMap) {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    surfaceMap.tangentVectorsAndStrengths.assign(cellCount, glm::vec4{0.0f});
    surfaceMap.edgeOverlayColorsAndWeights.assign(edgeCount, glm::vec4{0.0f});
    if (cellCount == 0U || mantleHorizontalVelocitiesMetersPerSecond.size() != cellCount ||
        mantleUpwellingCentimetersPerYear.size() != cellCount) {
        return;
    }

    float maximumHorizontalSpeed = 0.0f;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const float speed = glm::length(mantleHorizontalVelocitiesMetersPerSecond[cellIndex]);
        maximumHorizontalSpeed = std::max(maximumHorizontalSpeed, speed);
    }

    if (maximumHorizontalSpeed > 1.0e-18f) {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const glm::vec3 velocity = mantleHorizontalVelocitiesMetersPerSecond[cellIndex];
            const float speed = glm::length(velocity);
            const float normalizedStrength = speed / maximumHorizontalSpeed;
            if (normalizedStrength < 0.04f) {
                continue;
            }
            const glm::vec3 unitDirection = velocity / speed;
            surfaceMap.tangentVectorsAndStrengths[cellIndex] = glm::vec4{
                unitDirection.x,
                unitDirection.y,
                unitDirection.z,
                std::clamp(normalizedStrength, 0.0f, 1.0f),
            };
        }
    }

    double maximumUpwelling = 0.0;
    double maximumDownwelling = 0.0;
    for (const double upwelling : mantleUpwellingCentimetersPerYear) {
        if (upwelling > 0.0) {
            maximumUpwelling = std::max(maximumUpwelling, upwelling);
        } else {
            maximumDownwelling = std::max(maximumDownwelling, -upwelling);
        }
    }
    if (maximumUpwelling <= 1.0e-9 && maximumDownwelling <= 1.0e-9) {
        return;
    }

    // Highlight upwelling/downwelling zero-divergence boundaries (warm gold),
    // intense plume upwelling cores (coral-amber), and cold downwelling convergence troughs (cyan).
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const double firstUpwelling = mantleUpwellingCentimetersPerYear[edge.firstCellIndex];
        const double secondUpwelling = mantleUpwellingCentimetersPerYear[edge.secondCellIndex];
        const bool crossesZeroDivergence =
            (firstUpwelling > 0.0 && secondUpwelling <= 0.0) || (firstUpwelling <= 0.0 && secondUpwelling > 0.0);
        if (crossesZeroDivergence) {
            surfaceMap.edgeOverlayColorsAndWeights[edgeIndex] = glm::vec4{1.0f, 0.82f, 0.28f, 1.25f};
            continue;
        }
        const double meanUpwelling = 0.5 * (firstUpwelling + secondUpwelling);
        if (maximumUpwelling > 1.0e-9 && meanUpwelling >= 0.55 * maximumUpwelling) {
            const float strength =
                static_cast<float>(std::clamp((meanUpwelling / maximumUpwelling - 0.55) / 0.45, 0.0, 1.0));
            surfaceMap.edgeOverlayColorsAndWeights[edgeIndex] = glm::vec4{
                1.0f,
                0.42f + 0.18f * strength,
                0.20f,
                0.90f + 0.65f * strength,
            };
        } else if (maximumDownwelling > 1.0e-9 && -meanUpwelling >= 0.55 * maximumDownwelling) {
            const float strength =
                static_cast<float>(std::clamp((-meanUpwelling / maximumDownwelling - 0.55) / 0.45, 0.0, 1.0));
            surfaceMap.edgeOverlayColorsAndWeights[edgeIndex] = glm::vec4{
                0.24f + 0.30f * strength,
                0.82f + 0.14f * strength,
                1.0f,
                0.90f + 0.65f * strength,
            };
        }
    }
}

} // namespace derivean::render::world
