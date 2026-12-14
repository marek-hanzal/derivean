#include "DirectNeighborhoods.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "planet-run/RunExpectations.hpp"
#include <map>

namespace derivean::engine::test::planetChecks {
// Scan all extents in authoritative point order and use the separate S01 tetrahedron clipper.
// Do not use the spatial candidate index or the engine/S04 neighborhood implementation.
planetView::NeighborhoodReading directNeighborhood(const world::MatterView& matter,
                                                   const planetRun::MaterialColumn& material,
                                                   world::Vector3Double positionMeters, double halfWidthMeters) {
    require(std::isfinite(halfWidthMeters) && halfWidthMeters > 0, "expected a finite positive half width in meters");
    const world::Vector3Double halfWidths{halfWidthMeters, halfWidthMeters, halfWidthMeters};
    const world::SpaceBox box{world::subtractVectors(positionMeters, halfWidths),
                              world::addVectors(positionMeters, halfWidths)};
    const auto& fields = matter->fields;
    require(material.belongsTo(fields), "CPU reference requires current S04 cells");
    planetView::NeighborhoodReading result{};
    result.halfWidthMeters = halfWidthMeters;
    result.volume.fields = fields;
    result.volume.box = box;
    result.volume.queryCubicMeters = world::boxVolume(box);
    require(std::isfinite(result.volume.queryCubicMeters) && result.volume.queryCubicMeters > 0,
            "CPU reference requires a representable query volume");
    long double occupied = 0, internalEnergy = 0, mass = 0;
    long double temperatureIntegral = 0, pressureIntegral = 0, liquid = 0;
    std::map<std::uint32_t, long double> components, liquidComponents;
    for (std::uint32_t point = 0; point < fields->extents.size(); ++point) {
        const auto& extent = fields->extents[point];
        const double intersection = world::intersectVolume(extent, box);
        require(std::isfinite(intersection) && intersection >= 0, "invalid reference intersection volume");
        if (intersection == 0) {
            continue;
        }
        const auto properties = world::pointProperties(*fields, point);
        const auto& state = material.at(point);
        const long double fraction = static_cast<long double>(intersection) / properties.volumeCubicMeters;
        const long double intersectedMass = properties.massKilograms * fraction;
        result.volume.contributions.push_back({point, intersection, static_cast<double>(fraction)});
        occupied += intersection;
        internalEnergy += fields->internalEnergyJoules[point] * fraction;
        mass += intersectedMass;
        temperatureIntegral += intersectedMass * state.temperatureKelvin;
        pressureIntegral += static_cast<long double>(intersection) * state.pressurePascals;
        for (const auto& component : world::pointComponents(*fields, point)) {
            components[component.component] += component.kilograms * fraction;
            liquidComponents.try_emplace(component.component, 0);
        }
        for (const auto& phase : state.components) {
            const auto part = phase.liquidMassKilograms * fraction;
            liquidComponents[phase.component] += part;
            liquid += part;
        }
    }
    result.volume.occupiedCubicMeters = static_cast<double>(occupied);
    result.volume.internalEnergyJoules = static_cast<double>(internalEnergy);
    for (const auto& [component, kilograms] : components) {
        result.volume.components.push_back({component, static_cast<double>(kilograms)});
    }
    for (const auto& [component, kilograms] : liquidComponents) {
        result.liquidComponents.push_back({component, static_cast<double>(kilograms)});
    }
    if (occupied > 0) {
        result.massWeightedTemperatureKelvin = static_cast<double>(temperatureIntegral / mass);
        result.occupiedVolumeWeightedPressurePascals = static_cast<double>(pressureIntegral / occupied);
        result.liquidMassKilograms = static_cast<double>(liquid);
        result.liquidMassPercent = static_cast<double>(100 * liquid / mass);
    }
    return result;
}

void compareValue(double actual, double expected, std::string_view quantity, double relativeTolerance) {
    compare(actual, expected, quantity, relativeTolerance * std::abs(expected));
}

void compareNeighborhood(const planetView::NeighborhoodReading& actual, const planetView::NeighborhoodReading& expected,
                         double relativeTolerance) {
    const auto& volume = actual.volume;
    const auto& reference = expected.volume;
    require(actual.halfWidthMeters == expected.halfWidthMeters && volume.fields == reference.fields &&
                volume.box.lowerMeters == reference.box.lowerMeters &&
                volume.box.upperMeters == reference.box.upperMeters,
            "neighborhood identity, scale or bounds differ from the CPU reference");
    const auto compareScalar = [&](double measured, double target, std::string_view quantity) {
        compareValue(measured, target, quantity, relativeTolerance);
    };
    compareScalar(volume.queryCubicMeters, reference.queryCubicMeters, "query m³");
    compareScalar(volume.occupiedCubicMeters, reference.occupiedCubicMeters, "occupied m³");
    compareScalar(volume.internalEnergyJoules, reference.internalEnergyJoules, "internal J");
    const auto compareComponents = [&](const auto& measured, const auto& target, std::string_view quantity) {
        require(measured.size() == target.size(), std::format("{} count differs", quantity));
        for (std::size_t component = 0; component < measured.size(); ++component) {
            require(measured[component].component == target[component].component,
                    std::format("{} key differs", quantity));
            compareScalar(measured[component].kilograms, target[component].kilograms, quantity);
        }
    };
    compareComponents(volume.components, reference.components, "component kg");
    compareComponents(actual.liquidComponents, expected.liquidComponents, "liquid component kg");
    require(volume.contributions.size() == reference.contributions.size(), "number of intersections differs");
    for (std::size_t intersection = 0; intersection < reference.contributions.size(); ++intersection) {
        const auto& measured = volume.contributions[intersection];
        const auto& target = reference.contributions[intersection];
        require(measured.point == target.point, "intersections differ in owner or point order");
        compareScalar(measured.occupiedCubicMeters, target.occupiedCubicMeters, "intersection m³");
        compareScalar(measured.fractionOfPoint, target.fractionOfPoint, "intersection volume fraction");
    }
    const auto compareOptional = [&](std::optional<double> measured, std::optional<double> target,
                                     std::string_view quantity) {
        require(measured.has_value() == target.has_value(), std::format("{} presence differs", quantity));
        if (target) {
            compareScalar(*measured, *target, quantity);
        }
    };
    compareOptional(actual.massWeightedTemperatureKelvin, expected.massWeightedTemperatureKelvin, "mean temperature K");
    compareOptional(actual.occupiedVolumeWeightedPressurePascals, expected.occupiedVolumeWeightedPressurePascals,
                    "mean pressure Pa");
    compareOptional(actual.liquidMassKilograms, expected.liquidMassKilograms, "total liquid kg");
    compareOptional(actual.liquidMassPercent, expected.liquidMassPercent, "liquid mass %");
}
} // namespace derivean::engine::test::planetChecks
