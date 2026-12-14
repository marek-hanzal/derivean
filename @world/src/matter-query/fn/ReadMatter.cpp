#include "matter-query/fn/ReadMatter.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-query/fn/IntegrateVolume.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>

namespace derivean::world {
SpaceBox planetBox(SpaceBox localBox, Vector3Double localOriginMeters) {
    return {addVectors(localOriginMeters, localBox.lowerMeters), addVectors(localOriginMeters, localBox.upperMeters)};
}

namespace {
bool canIntegrate(const MatterView& view, SpaceBox box) {
    return view && view->fields && finitePosition(box.lowerMeters) && finitePosition(box.upperMeters) &&
           box.upperMeters.coordinateX > box.lowerMeters.coordinateX &&
           box.upperMeters.coordinateY > box.lowerMeters.coordinateY &&
           box.upperMeters.coordinateZ > box.lowerMeters.coordinateZ;
}

bool canEstimateSourceVolume(SpaceBox bounds, double volume) {
    const auto dimensions = subtractVectors(bounds.upperMeters, bounds.lowerMeters);
    // Keep every axis, pair and triple scale in the normal range with room for summation.
    // The error bound and the allowance for normalization are derived in docs/spatial-queries.md.
    constexpr double smallestAxisScale = 0x1p-338;
    constexpr double largestAxisScale = 0x1p+338;
    if (std::min({dimensions.coordinateX, dimensions.coordinateY, dimensions.coordinateZ}) < smallestAxisScale ||
        std::max({dimensions.coordinateX, dimensions.coordinateY, dimensions.coordinateZ}) > largestAxisScale) {
        return false;
    }
    const double enclosingVolume = dimensions.coordinateX * dimensions.coordinateY * dimensions.coordinateZ;
    constexpr double errorFactor = 64 * std::numeric_limits<double>::epsilon();
    constexpr double relativeNormalizationAllowance = 0.5e-10;
    return enclosingVolume * errorFactor <= volume * relativeNormalizationAllowance;
}

std::expected<VolumeReading, std::string> readUniformVolume(const MatterView& view, SpaceBox box) {
    if (!validBox(box)) {
        return integrateVolume(view, box, std::nullopt);
    }
    const auto& fields = *view->fields;
    VolumeReading result;
    result.fields = view->fields;
    result.box = box;
    result.queryCubicMeters = boxVolume(box);
    CompensatedSum volume, energy, horizontalMomentum, lateralMomentum, verticalMomentum;
    std::map<std::uint32_t, CompensatedSum> masses;
    for (const auto point : candidates(*view, box)) {
        const auto& extent = fields.extents[point];
        const auto bounds = volumeBounds(extent);
        if (!boxesOverlap(bounds, box, false)) {
            continue;
        }
        const double sourceVolume = materialVolumeCubicMeters(extent);
        if (!canEstimateSourceVolume(bounds, sourceVolume)) {
            return integrateVolume(view, box, std::nullopt);
        }
        const double intersection = intersectVolume(extent, box);
        if (intersection == 0) {
            continue;
        }
        const double fraction = intersection / sourceVolume;
        if (!std::isfinite(fraction) || fraction <= 0) {
            return std::unexpected("unrepresentable intersection fraction");
        }
        result.contributions.push_back({point, intersection, fraction});
        accumulate(volume, intersection);
        for (const auto& component : pointComponents(fields, point)) {
            const double amount = component.kilograms * fraction;
            if (component.kilograms > 0 && amount == 0) {
                return std::unexpected("component contribution underflow");
            }
            accumulate(masses[component.component], amount);
        }
        accumulate(energy, fields.internalEnergyJoules[point] * fraction);
        const auto momentum = scaleVector(fields.momentumKilogramMetersPerSecond[point], fraction);
        accumulate(horizontalMomentum, momentum.coordinateX);
        accumulate(lateralMomentum, momentum.coordinateY);
        accumulate(verticalMomentum, momentum.coordinateZ);
    }
    result.occupiedCubicMeters = combined(volume);
    result.internalEnergyJoules = combined(energy);
    result.momentumKilogramMetersPerSecond = {combined(horizontalMomentum), combined(lateralMomentum),
                                              combined(verticalMomentum)};
    for (const auto& [component, amount] : masses) {
        result.components.push_back({component, combined(amount)});
    }
    if (!finitePosition(result.momentumKilogramMetersPerSecond) || !std::isfinite(result.internalEnergyJoules) ||
        !std::isfinite(meanDensityKilogramsPerCubicMeter(result)) || !std::isfinite(result.occupiedCubicMeters)) {
        return std::unexpected("volume totals exceed numeric range");
    }
    return result;
}

} // namespace

std::expected<VolumeReading, std::string> readVolume(const MatterView& view, SpaceBox box) {
    if (!canIntegrate(view, box)) {
        return std::unexpected("volume query requires a committed state and a finite positive box");
    }
    if (hasMaterialFieldGradients(*view->fields)) {
        return integrateVolume(view, box, std::nullopt);
    }
    return readUniformVolume(view, box);
}

std::expected<VolumeReading, std::string> readVolume(const MatterView& view, SpaceBox box,
                                                     Vector3Double angularMomentumOriginMeters) {
    if (!canIntegrate(view, box) || !finitePosition(angularMomentumOriginMeters)) {
        return std::unexpected("volume query requires a committed state, a finite positive box and a finite origin");
    }
    return integrateVolume(view, box, angularMomentumOriginMeters);
}

std::expected<VolumeReading, std::string> readAnalyticVolume(const MatterView& view, SpaceBox box) {
    if (!canIntegrate(view, box)) {
        return std::unexpected("volume query requires a committed state and a finite positive box");
    }
    return integrateVolume(view, box, std::nullopt);
}

double totalMassKilograms(const VolumeReading& reading) {
    return componentMassKilograms(reading.components);
}

double meanDensityKilogramsPerCubicMeter(const VolumeReading& reading) {
    return totalMassKilograms(reading) / reading.queryCubicMeters;
}

std::optional<double> occupiedMeanDensityKilogramsPerCubicMeter(const VolumeReading& reading) {
    if (reading.occupiedCubicMeters <= 0) {
        return std::nullopt;
    }
    const auto density = totalMassKilograms(reading) / reading.occupiedCubicMeters;
    return std::isfinite(density) && density > 0 ? std::optional{density} : std::nullopt;
}

std::optional<double> massFraction(const VolumeReading& reading, std::uint32_t component) {
    const double mass = totalMassKilograms(reading);
    if (mass <= 0 || !std::isfinite(mass)) {
        return std::nullopt;
    }
    const auto found = std::ranges::lower_bound(reading.components, component, {}, &ComponentMass::component);
    if (found == reading.components.end() || found->component != component) {
        return 0.0;
    }
    const auto fraction = found->kilograms / mass;
    return fraction != 0 || found->kilograms == 0 ? std::optional{fraction} : std::nullopt;
}

std::optional<Vector3Double> bulkVelocityMetersPerSecond(const VolumeReading& reading) {
    const double mass = totalMassKilograms(reading);
    if (mass <= 0 || !std::isfinite(mass)) {
        return std::nullopt;
    }
    const auto momentum = reading.momentumKilogramMetersPerSecond;
    const Vector3Double velocity{momentum.coordinateX / mass, momentum.coordinateY / mass, momentum.coordinateZ / mass};
    if (!finitePosition(velocity) || (momentum.coordinateX != 0 && velocity.coordinateX == 0) ||
        (momentum.coordinateY != 0 && velocity.coordinateY == 0) ||
        (momentum.coordinateZ != 0 && velocity.coordinateZ == 0)) {
        return std::nullopt;
    }
    return velocity;
}
} // namespace derivean::world
