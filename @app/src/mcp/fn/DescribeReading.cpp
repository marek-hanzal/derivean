#include "mcp/fn/DescribeReading.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <algorithm>

namespace derivean::application {
namespace {
using nlohmann::json;

json composition(const engine::planetView::Reading& reading) {
    json components = json::array();
    const auto& volume = *reading.material;
    for (const auto& mass : world::pointComponents(*reading.reference.fields, volume.point)) {
        json component{{"component", mass.component},
                       {"massKilograms", mass.kilograms},
                       {"massFraction", mass.kilograms / volume.massKilograms}};
        if (mass.component == simulation::thermodynamics::ironComponent) {
            component["name"] = "iron";
        } else if (mass.component == simulation::thermodynamics::forsteriteComponent) {
            component["name"] = "forsterite";
        }
        if (reading.state) {
            const auto& phases = reading.state->components;
            const auto phase =
                std::ranges::find(phases, mass.component, &simulation::thermodynamics::ComponentPhases::component);
            if (phase != phases.end()) {
                component["solidMassKilograms"] = phase->solidMassKilograms;
                component["liquidMassKilograms"] = phase->liquidMassKilograms;
            }
        }
        components.push_back(std::move(component));
    }
    return components;
}

json crossings(const engine::planetView::Reading& reading) {
    json result = json::array();
    for (const auto& hit : reading.crossings) {
        result.push_back({{"positionMeters", coordinates(hit.positionMeters)},
                          {"distanceMeters", hit.distanceMeters},
                          {"signedHeightMeters", world::signedHeightMeters(reading.reference, hit.positionMeters)},
                          {"point", hit.point},
                          {"entering", hit.entering}});
    }
    return result;
}
} // namespace

nlohmann::json coordinates(world::Vector3Double position) {
    return {position.coordinateX, position.coordinateY, position.coordinateZ};
}

nlohmann::json describeReading(const engine::planetView::Reading& reading) {
    const auto& reference = reading.reference;
    json data{{"positionMeters", coordinates(reading.positionMeters)},
              {"occupied", reading.material.has_value()},
              {"signedHeightMeters", reading.signedHeightMeters},
              {"heightZero", "equalVolumeSphere"},
              {"centerOfMassMeters", coordinates(reference.centerOfMassMeters)},
              {"referenceRadiusMeters", reference.radiusMeters},
              {"depthMeters", reading.depthMeters},
              {"crossings", crossings(reading)},
              {"gravityMetersPerSecondSquared", reading.gravityMetersPerSecondSquared},
              {"accelerationMetersPerSecondSquared", coordinates(reading.gravity.accelerationMetersPerSecondSquared)},
              {"potentialJoulesPerKilogram", reading.gravity.potentialJoulesPerKilogram}};
    if (reading.material) {
        const auto& volume = *reading.material;
        data["point"] = volume.point;
        for (const auto& corner : reference.fields->extents.at(volume.point).cornersMeters) {
            data["cornersMeters"].push_back(coordinates(corner));
        }
        data["volumeCubicMeters"] = volume.volumeCubicMeters;
        data["massKilograms"] = volume.massKilograms;
        data["densityKilogramsPerCubicMeter"] = volume.densityKilogramsPerCubicMeter;
        data["internalEnergyJoules"] = reference.fields->internalEnergyJoules.at(volume.point);
        data["components"] = composition(reading);
        data["ironMassPercent"] = reading.ironMassPercent;
        data["liquidMassPercent"] = reading.liquidMassPercent;
        data["meanGravityMetersPerSecondSquared"] = reading.meanGravityMetersPerSecondSquared;
        data["temperatureKelvin"] = reading.state ? json(reading.state->temperatureKelvin) : json(nullptr);
        data["pressurePascals"] = reading.state ? json(reading.state->pressurePascals) : json(nullptr);
    }
    return data;
}
} // namespace derivean::application
