#include "plate-map/fn/PackPlateMap.hpp"

#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "plate-map/fn/PlateAppearance.hpp"
#include "world-grid/constant/Resolution.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <ranges>

namespace derivean::render::world {
namespace {

// The adjacency graph of connected patches on the sphere is planar. Remove
// regions with fewer neighbours than swatches, then color in reverse order.
// This keeps even stationary neighbours distinct, with no manufactured line.
bool colorRegions(const simulation::planet::PlateSurvey& survey, std::span<glm::vec4> records) {
    constexpr std::array palette{glm::vec3{0.11f, 0.39f, 0.55f}, glm::vec3{0.51f, 0.28f, 0.37f},
                                 glm::vec3{0.16f, 0.46f, 0.35f}, glm::vec3{0.33f, 0.26f, 0.55f},
                                 glm::vec3{0.55f, 0.37f, 0.18f}, glm::vec3{0.18f, 0.27f, 0.55f},
                                 glm::vec3{0.37f, 0.46f, 0.22f}, glm::vec3{0.48f, 0.22f, 0.51f}};
    const auto count = survey.columns.size();
    std::vector<std::vector<std::uint32_t>> neighbors(count);
    for (const auto& contact : survey.interfaces) {
        const auto first = survey.columns[contact.edge.first].region;
        const auto second = survey.columns[contact.edge.second].region;
        if (first && second && first != second) {
            neighbors[*first].push_back(*second);
            neighbors[*second].push_back(*first);
        }
    }
    std::vector<std::size_t> degree(count);
    std::vector<std::size_t> order;
    for (std::size_t cell = 0; cell < count; ++cell) {
        if (survey.columns[cell].region != cell) {
            continue;
        }
        auto& adjacent = neighbors[cell];
        std::ranges::sort(adjacent);
        degree[cell] = std::ranges::unique(adjacent).begin() - adjacent.begin();
        adjacent.resize(degree[cell]);
        if (degree[cell] < palette.size()) {
            order.push_back(cell);
        }
    }
    for (std::size_t index = 0; index < order.size(); ++index) {
        for (const auto other : neighbors[order[index]]) {
            if (degree[other] == palette.size()) {
                order.push_back(other);
            }
            --degree[other];
        }
    }
    std::vector<std::size_t> assigned(count, palette.size());
    for (const auto region : std::views::reverse(order)) {
        std::array<bool, palette.size()> used{};
        for (const auto other : neighbors[region]) {
            if (assigned[other] < palette.size()) {
                used[assigned[other]] = true;
            }
        }
        // Start from the component key so an unrelated split cannot shift every swatch.
        std::size_t next = region % palette.size();
        while (used[next]) {
            next = (next + 1) % palette.size();
        }
        assigned[region] = next;
    }
    for (std::size_t cell = 0; cell < count; ++cell) {
        const auto region = survey.columns[cell].region;
        if (region && assigned[*region] == palette.size()) {
            return false;
        }
        records[cell] = glm::vec4(region ? palette[assigned[*region]] : unassignedColor, 0.f);
    }
    return true;
}

} // namespace

bool packPlateMotion(const simulation::planet::PlateSurvey& survey, std::span<glm::vec4> arrows) {
    const auto count = survey.columns.size();
    if (count != arrows.size() || survey.layers.size() < count) {
        return false;
    }
    const auto surface = plateSurface(survey);
    const double peak = maximumPlateSpeed(survey);
    for (std::size_t cell = 0; cell < count; ++cell) {
        arrows[cell] = glm::vec4(0.f);
        const auto velocity = surface[cell].tangentVelocityMetersPerSecond;
        const double speed = computeVectorLength(velocity);
        if (!std::isfinite(speed)) {
            return false;
        }
        if (speed > 0.) {
            arrows[cell] = glm::vec4(velocity.coordinateX / speed, velocity.coordinateY / speed,
                                     velocity.coordinateZ / speed, std::sqrt(speed / peak));
        }
    }
    return true;
}

std::vector<glm::vec4> packPlateMap(const PlanetSurfaceMap& map) {
    if (!hasPlateSurvey(map) || map.grid->panelWidth > ::derivean::world::planetPanelWidth) {
        return {};
    }
    const auto& survey = *map.mantleFlow->plateSurvey;
    const auto count = survey.columns.size();
    // PlateMotion.slang reads three planes. The first retains height in w for intersectGlobeColumns.
    std::vector<glm::vec4> records(3 * count + plateBoundaryColors.size(), glm::vec4(0.f));
    for (std::size_t cell = 0; cell < count; ++cell) {
        const auto region = survey.columns[cell].region;
        if (region && (*region > cell || survey.columns[*region].region != region)) {
            return {};
        }
    }
    for (std::size_t index = 0; index < survey.interfaces.size(); ++index) {
        const auto& contact = survey.interfaces[index];
        const auto [first, second, firstSide, secondSide] = contact.edge;
        if (first >= count || second >= count || first == second || firstSide >= 4 || secondSide >= 4 ||
            survey.columns[first].interfaces[firstSide] != index ||
            survey.columns[second].interfaces[secondSide] != index ||
            !std::isfinite(contact.motion.separationMetersPerSecond) ||
            !std::isfinite(contact.motion.slidingMetersPerSecond)) {
            return {};
        }
        // Opposite panels need not agree on the side index or even the same local axis.
        const float stroke = static_cast<float>(plateBoundary(survey, contact));
        records[2 * count + first][firstSide] = stroke;
        records[2 * count + second][secondSide] = stroke;
    }
    if (!colorRegions(survey, records)) {
        return {};
    }
    for (std::size_t cell = 0; cell < count; ++cell) {
        records[cell].w = static_cast<float>(map.surfaceHeight.values[cell]);
    }
    if (!packPlateMotion(survey, std::span(records).subspan(count, count))) {
        return {};
    }
    for (std::size_t index = 0; index < plateBoundaryColors.size(); ++index) {
        records[3 * count + index] = glm::vec4(plateBoundaryColors[index], 1.f);
    }
    return records;
}

} // namespace derivean::render::world
