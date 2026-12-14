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
constexpr double smallestNormal = std::numeric_limits<double>::min();

bool needsAnalyticContribution(double source, double contribution) {
    // At the normal boundary, a smaller exact product can round up to the boundary value.
    return std::abs(contribution) <= smallestNormal && source != 0;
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

bool losesNonzeroComponent(Vector3Double original, Vector3Double scaled) {
    return (original.coordinateX != 0 && scaled.coordinateX == 0) ||
           (original.coordinateY != 0 && scaled.coordinateY == 0) ||
           (original.coordinateZ != 0 && scaled.coordinateZ == 0);
}

std::expected<VolumeReading, std::string> readUniformVolume(const MatterView& view, SpaceBox box) {
    const double queryVolume = boxVolume(box);
    if (!std::isfinite(queryVolume) || queryVolume <= smallestNormal) {
        return integrateVolume(view, box, std::nullopt);
    }
    const auto& fields = *view->fields;
    VolumeReading result;
    result.fields = view->fields;
    result.box = box;
    result.queryCubicMeters = queryVolume;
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
        if (intersection <= smallestNormal) {
            if (intersection == 0) {
                continue;
            }
            return integrateVolume(view, box, std::nullopt);
        }
        const double fraction = intersection / sourceVolume;
        if (!std::isfinite(fraction) || fraction <= smallestNormal) {
            return integrateVolume(view, box, std::nullopt);
        }
        const auto sourceEnergy = fields.internalEnergyJoules[point];
        const auto sourceMomentum = fields.momentumKilogramMetersPerSecond[point];
        const auto energyContribution = sourceEnergy * fraction;
        const auto momentum = scaleVector(sourceMomentum, fraction);
        if (needsAnalyticContribution(sourceEnergy, energyContribution) ||
            needsAnalyticContribution(sourceMomentum.coordinateX, momentum.coordinateX) ||
            needsAnalyticContribution(sourceMomentum.coordinateY, momentum.coordinateY) ||
            needsAnalyticContribution(sourceMomentum.coordinateZ, momentum.coordinateZ)) {
            return integrateVolume(view, box, std::nullopt);
        }
        result.contributions.push_back({point, intersection, fraction});
        accumulate(volume, intersection);
        for (const auto& component : pointComponents(fields, point)) {
            const double amount = component.kilograms * fraction;
            if (needsAnalyticContribution(component.kilograms, amount)) {
                return integrateVolume(view, box, std::nullopt);
            }
            accumulate(masses[component.component], amount);
        }
        accumulate(energy, energyContribution);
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
    if (view && view->fields && !hasMaterialFieldGradients(*view->fields)) {
        if (const auto error = volumeQueryError(view, box); !error.empty()) {
            return std::unexpected(std::string(error));
        }
        return readUniformVolume(view, box);
    }
    return integrateVolume(view, box, std::nullopt);
}

std::expected<VolumeReading, std::string> readVolume(const MatterView& view, SpaceBox box,
                                                     Vector3Double angularMomentumOriginMeters) {
    return integrateVolume(view, box, angularMomentumOriginMeters);
}

std::expected<VolumeReading, std::string> readAnalyticVolume(const MatterView& view, SpaceBox box) {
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
    if (!finitePosition(velocity) || losesNonzeroComponent(momentum, velocity)) {
        return std::nullopt;
    }
    return velocity;
}
} // namespace derivean::world
