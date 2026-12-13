#include "plate-regions/fn/PlateRegions.hpp"

#include "mantle-exchange/fn/MixColumn.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <span>
#include <vector>

namespace derivean::simulation::planet {
namespace {

double magnitude(world::Vector3Double rotation) {
    return std::hypot(rotation.coordinateX, rotation.coordinateY, rotation.coordinateZ);
}

double intactFraction(const PlateColumn& column) {
    return column.connectedFraction * (1. - column.fracturedThicknessFraction);
}

std::uint32_t componentRoot(std::span<std::uint32_t> parents, std::uint32_t cell) {
    while (parents[cell] != cell) {
        parents[cell] = parents[parents[cell]];
        cell = parents[cell];
    }
    return cell;
}

} // namespace

bool identifyPlateRegions(PlateSurvey& survey) {
    const auto count = survey.columns.size();
    if (!count || count > std::numeric_limits<std::uint32_t>::max() / 2 ||
        survey.layers.size() != mantleLayers * count || survey.interfaces.size() != 2 * count) {
        return false;
    }

    const auto surface = std::span<const PlateLayerMotion>(survey.layers).last(count);
    for (std::size_t cell = 0; cell < count; ++cell) {
        const auto& column = survey.columns[cell];
        if (!(column.connectedFraction >= 0. && column.connectedFraction <= 1. &&
              column.fracturedThicknessFraction >= 0. && column.fracturedThicknessFraction <= 1. &&
              surface[cell].strainRatePerSecond >= 0.) ||
            !std::isfinite(surface[cell].strainRatePerSecond)) {
            return false;
        }
    }

    std::vector<std::uint32_t> parents(count);
    std::iota(parents.begin(), parents.end(), 0u);
    for (std::size_t index = 0; index < survey.interfaces.size(); ++index) {
        const auto& contact = survey.interfaces[index];
        const auto [first, second, firstSide, secondSide] = contact.edge;
        const double spacing = contact.geometry.separationMeters;
        if (first >= count || second >= count || first == second || firstSide >= 4 || secondSide >= 4 ||
            survey.columns[first].interfaces[firstSide] != index ||
            survey.columns[second].interfaces[secondSide] != index || !(spacing > 0.) || !std::isfinite(spacing)) {
            return false;
        }

        // Diagnostic convention in the planet frame. During one radian of common rotation
        // require less than one unit of deformation, relative rotation and contact travel
        // in units of local spacing. Compare rates directly (1/s), so rest never joins.
        const auto& left = surface[first];
        const auto& right = surface[second];
        const auto firstRotation = left.angularVelocityRadiansPerSecond;
        const auto secondRotation = right.angularVelocityRadiansPerSecond;
        const double commonRotationPerSecond = 0.5 * magnitude(world::addVectors(firstRotation, secondRotation));
        // Midpoint slip alone misses a difference of spin about the contact radius.
        // Conversely a common pole at the midpoint has zero speed but nonzero rotation.
        const double relativeRotationPerSecond = magnitude(world::subtractVectors(firstRotation, secondRotation));
        const double contactRatePerSecond =
            std::hypot(contact.motion.separationMetersPerSecond, contact.motion.slidingMetersPerSecond) / spacing;
        if (!std::isfinite(commonRotationPerSecond) || !std::isfinite(relativeRotationPerSecond) ||
            !std::isfinite(contactRatePerSecond)) {
            return false;
        }
        // The weaker intact section limits the shared motion. These are overlapping
        // measures of distortion, so test each separately without adding them.
        const double sharedFraction =
            std::min(intactFraction(survey.columns[first]), intactFraction(survey.columns[second]));
        if (sharedFraction * commonRotationPerSecond > std::max({left.strainRatePerSecond, right.strainRatePerSecond,
                                                                 relativeRotationPerSecond, contactRatePerSecond})) {
            const auto firstRoot = componentRoot(parents, first);
            const auto secondRoot = componentRoot(parents, second);
            parents[std::max(firstRoot, secondRoot)] = std::min(firstRoot, secondRoot);
        }
    }

    for (auto& column : survey.columns) {
        column.region.reset();
    }
    for (std::uint32_t cell = 0; cell < count; ++cell) {
        const auto label = componentRoot(parents, cell);
        if (cell != label) {
            survey.columns[cell].region = label;
            survey.columns[label].region = label;
        }
    }
    return true;
}

} // namespace derivean::simulation::planet
