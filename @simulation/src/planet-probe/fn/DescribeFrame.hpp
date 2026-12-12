#pragma once
#include "planet-probe/fn/DescribeAddress.hpp"
#include "world-balance/fn/Encoding.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/Motion.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-body/fn/ReadFrame.hpp"

namespace derivean::simulation::planet {

inline nlohmann::json describePortionAddress(const world::PortionAddress& address) {
    if (const auto* root = std::get_if<world::VolumeAddress>(&address.owner)) {
        return {{"volume", describeAddress(*root)}, {"ordinal", address.ordinal}};
    }
    const auto part = std::get<world::PartIdentity>(address.owner);
    return {{"body", part.body}, {"part", part.part}, {"ordinal", address.ordinal}};
}

inline nlohmann::json describeCoordinates(world::Vector3Double value) {
    return {value.coordinateX, value.coordinateY, value.coordinateZ};
}

inline nlohmann::json describeColumns(const std::array<world::Vector3Double, 3>& columns) {
    return {describeCoordinates(columns[0]), describeCoordinates(columns[1]), describeCoordinates(columns[2])};
}

inline nlohmann::json describeFrame(const world::MaterialInventory& inventory, const world::MaterialRegion& region,
                                    const world::MetricCube& probe) {
    const auto reading = world::readFrame(inventory, region, probe);
    nlohmann::json result{
        {"originMeters", describeCoordinates(reading.frame.originMeters)},
        {"axes", describeColumns(reading.frame.axes)},
        {"localCenterMeters", describeCoordinates(reading.local.centerMeters)},
        {"localAxes", describeColumns(reading.local.axes)},
        {"roundTripErrorMeters", reading.roundTripErrorMeters},
        {"sameCenterMaterial", reading.sameCenterMaterial},
        {"localVolumeFraction", reading.localVolumeFraction ? nlohmann::json(*reading.localVolumeFraction) : nullptr}};
    const auto* key = std::get_if<world::PartIdentity>(&region.owners.front().owner);
    result["kind"] = key ? "part" : "root";
    if (key) {
        const auto& part = inventory.movingParts.at(*key);
        if (const auto motion = world::partMotion(part)) {
            auto momenta = nlohmann::json::array();
            for (const auto& owner : region.owners) {
                momenta.push_back(
                    {{"ordinal", owner.ordinal},
                     {"momentumKilogramMetersPerSecond",
                      describeCoordinates(motion->portionMomentaKilogramMetersPerSecond.at(owner.ordinal))}});
            }
            result["motion"] = {
                {"portionMomenta", std::move(momenta)},
                {"exactAngularMomentum", world::encodeAngularMomentum(part.angularMomentum)},
                {"centerOfMassMeters", describeCoordinates(motion->centerOfMassMeters)},
                {"massKilograms", motion->massKilograms},
                {"inertiaKilogramSquareMeters", describeColumns(motion->inertiaKilogramSquareMeters)},
                {"momentumKilogramMetersPerSecond", describeCoordinates(motion->momentumKilogramMetersPerSecond)},
                {"angularMomentumKilogramSquareMetersPerSecond",
                 describeCoordinates(world::angularMomentumKilogramSquareMetersPerSecond(part.angularMomentum))},
                {"angularVelocityRadiansPerSecond", describeCoordinates(motion->angularVelocityRadiansPerSecond)}};
        }
    }
    return result;
}
} // namespace derivean::simulation::planet
