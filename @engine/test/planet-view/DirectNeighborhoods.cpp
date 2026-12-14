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
} // namespace derivean::engine::test::planetChecks
