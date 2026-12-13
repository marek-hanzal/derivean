#include "matter-query/fn/ReadMatter.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "world-time/fn/ExactSum.hpp"
#include <map>

namespace derivean::world {
namespace {

struct Accumulator {
    double sum = 0;
    double remainder = 0;
};

void accumulate(Accumulator& accumulator, double amount) {
    const auto [sum, roundoff] = exactSum(accumulator.sum, amount);
    accumulator.sum = sum;
    accumulator.remainder += roundoff;
}

double combined(Accumulator accumulator) {
    return accumulator.sum + accumulator.remainder;
}
} // namespace

SpaceBox planetBox(SpaceBox localBox, Vector3Double localOriginMeters) {
    return {addVectors(localOriginMeters, localBox.lowerMeters), addVectors(localOriginMeters, localBox.upperMeters)};
}

std::expected<PointReading, std::string> readPosition(const MatterView& view, Vector3Double positionMeters) {
    if (!view || !finitePosition(positionMeters)) {
        return std::unexpected("position query requires a committed state and finite coordinates");
    }
    const auto& fields = *view->fields;
    for (const auto point : candidates(*view, {positionMeters, positionMeters})) {
        if (containsPosition(fields.extents[point], positionMeters)) {
            return PointReading{view->fields, pointProperties(fields, point)};
        }
    }
    return PointReading{view->fields, std::nullopt};
}

std::expected<VolumeReading, std::string> readVolume(const MatterView& view, SpaceBox box) {
    if (!view || !validBox(box)) {
        return std::unexpected("volume query requires a committed state and a finite positive box");
    }
    const auto& fields = *view->fields;
    VolumeReading result;
    result.fields = view->fields;
    result.queryCubicMeters = boxVolume(box);
    Accumulator volume, energy, horizontalMomentum, lateralMomentum, verticalMomentum;
    std::map<std::uint32_t, Accumulator> masses;
    for (const auto point : candidates(*view, box)) {
        const auto& extent = fields.extents[point];
        const double intersection = intersectVolume(extent, box);
        if (intersection == 0) {
            continue;
        }
        const double fraction = intersection / materialVolumeCubicMeters(extent);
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

double totalMassKilograms(const VolumeReading& reading) {
    Accumulator total;
    for (const auto& component : reading.components) {
        accumulate(total, component.kilograms);
    }
    return combined(total);
}

double meanDensityKilogramsPerCubicMeter(const VolumeReading& reading) {
    return totalMassKilograms(reading) / reading.queryCubicMeters;
}
} // namespace derivean::world
