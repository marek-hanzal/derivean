#include "mcp/fn/DescribeReading.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "mcp/fn/DescribePlanetMotion.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>

namespace derivean::application {
namespace {
using nlohmann::json;

json describeComponent(world::ComponentMass mass, double totalMassKilograms) {
    json component{{"component", mass.component},
                   {"massKilograms", mass.kilograms},
                   {"massFraction", mass.kilograms / totalMassKilograms}};
    if (mass.component == simulation::thermodynamics::ironComponent) {
        component["name"] = "iron";
    } else if (mass.component == simulation::thermodynamics::forsteriteComponent) {
        component["name"] = "forsterite";
    }
    return component;
}

json composition(const engine::planetView::Reading& reading) {
    json components = json::array();
    const auto& volume = *reading.material;
    for (const auto& mass : world::pointComponents(*reading.reference.fields, volume.point)) {
        auto component = describeComponent(mass, volume.massKilograms);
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

json describeNeighborhood(const engine::planetView::NeighborhoodReading& reading) {
    const auto& volume = reading.volume;
    const double mass = world::totalMassKilograms(volume);
    json components = json::array();
    for (const auto& amount : volume.components) {
        auto component = describeComponent(amount, mass);
        const auto phase =
            std::ranges::lower_bound(reading.liquidComponents, amount.component, {}, &world::ComponentMass::component);
        if (phase != reading.liquidComponents.end() && phase->component == amount.component) {
            component["liquidMassKilograms"] = phase->kilograms;
            component["solidMassKilograms"] = amount.kilograms - phase->kilograms;
        }
        components.push_back(std::move(component));
    }
    json contributions = json::array();
    for (const auto& contribution : volume.contributions) {
        contributions.push_back({{"point", contribution.point},
                                 {"occupiedCubicMeters", contribution.occupiedCubicMeters},
                                 {"fractionOfPoint", contribution.fractionOfPoint}});
    }
    return {{"halfWidthMeters", reading.halfWidthMeters},
            {"lowerMeters", coordinates(volume.box.lowerMeters)},
            {"upperMeters", coordinates(volume.box.upperMeters)},
            {"queryCubicMeters", volume.queryCubicMeters},
            {"occupiedCubicMeters", volume.occupiedCubicMeters},
            {"massKilograms", mass},
            {"internalEnergyJoules", volume.internalEnergyJoules},
            {"linearMomentumKilogramMetersPerSecond", coordinates(volume.momentumKilogramMetersPerSecond)},
            {"occupiedMeanDensityKilogramsPerCubicMeter", world::occupiedMeanDensityKilogramsPerCubicMeter(volume)},
            {"massWeightedTemperatureKelvin", reading.massWeightedTemperatureKelvin},
            {"volumeWeightedPressurePascals", reading.occupiedVolumeWeightedPressurePascals},
            {"liquidMassKilograms", reading.liquidMassKilograms},
            {"liquidMassPercent", reading.liquidMassPercent},
            {"components", std::move(components)},
            {"contributions", std::move(contributions)}};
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
        data["linearMomentumKilogramMetersPerSecond"] =
            coordinates(reference.fields->momentumKilogramMetersPerSecond.at(volume.point));
        data["meanVelocityMetersPerSecond"] = coordinates(volume.velocityMetersPerSecond);
        data["velocityMetersPerSecond"] =
            reading.velocityMetersPerSecond ? coordinates(*reading.velocityMetersPerSecond) : json(nullptr);
        const auto& acceleration = reading.acceleration;
        data["pressureAccelerationMetersPerSecondSquared"] =
            acceleration ? coordinates(acceleration->pressureMetersPerSecondSquared) : json(nullptr);
        data["gravityAccelerationMetersPerSecondSquared"] =
            acceleration ? coordinates(acceleration->gravityMetersPerSecondSquared) : json(nullptr);
        data["resultantAccelerationMetersPerSecondSquared"] =
            reading.resultantMetersPerSecondSquared ? coordinates(*reading.resultantMetersPerSecondSquared)
                                                    : json(nullptr);
        data["components"] = composition(reading);
        data["ironMassPercent"] = reading.ironMassPercent;
        data["liquidMassPercent"] = reading.liquidMassPercent;
        data["meanGravityMetersPerSecondSquared"] = reading.meanGravityMetersPerSecondSquared;
        data["temperatureKelvin"] = reading.state ? json(reading.state->temperatureKelvin) : json(nullptr);
        data["pressurePascals"] = reading.state ? json(reading.state->pressurePascals) : json(nullptr);
    }
    return data;
}

void addTrackedMaterial(nlohmann::json& reply, const engine::planetView::Selection& selection,
                        const engine::planetView::Reading& reading) {
    const auto& start = selection.materialOrigin;
    if (!start || start->siteMeters != reading.positionMeters) {
        return;
    }
    const auto& end = reading.trackedMaterial;
    if (!end || start->runIdentity != end->runIdentity || start->revision > end->revision ||
        start->point != end->point || start->components != end->components) {
        reply["trackedMaterial"] = unavailableDiagnostic("materialOwnerChanged");
        return;
    }
    const auto sample = [](const engine::planetView::MaterialObservation& observation) {
        return json{{"revision", std::to_string(observation.revision)},
                    {"centroidMeters", coordinates(observation.centroidMeters)},
                    {"volumeCubicMeters", observation.volumeCubicMeters},
                    {"temperatureKelvin", observation.temperatureKelvin}};
    };
    json components = json::array();
    const auto mass = world::componentMassKilograms(end->components);
    for (const auto& component : end->components) {
        components.push_back(describeComponent(component, mass));
    }
    reply["trackedMaterial"] = {
        {"availability", "available"},
        {"runIdentity", std::to_string(end->runIdentity)},
        {"point", end->point},
        {"components", std::move(components)},
        {"start", sample(*start)},
        {"end", sample(*end)},
        {"displacementMeters", coordinates(world::subtractVectors(end->centroidMeters, start->centroidMeters))},
        {"volumeChangeCubicMeters", end->volumeCubicMeters - start->volumeCubicMeters},
        {"temperatureChangeKelvin", end->temperatureKelvin - start->temperatureKelvin}};
}

void addNeighborhoodReadings(nlohmann::json& reply, const engine::planetView::Reading& reading) {
    if (!reading.neighborhoods.empty()) {
        auto& neighborhoods = reply["neighborhoods"] = json::array();
        for (const auto& neighborhood : reading.neighborhoods) {
            neighborhoods.push_back(describeNeighborhood(neighborhood));
        }
    }
}
} // namespace derivean::application
