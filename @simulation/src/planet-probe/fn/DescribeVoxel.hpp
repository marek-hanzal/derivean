#pragma once

#include "planet-probe/fn/DescribeMaterial.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-layout/fn/SampleMaterial.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"

namespace derivean::simulation::planet {

inline nlohmann::json describeRegion(const world::MaterialInventory& inventory, const world::MaterialRegion& region) {
    auto owners = nlohmann::json::array();
    for (const auto& owner : region.owners) {
        const auto view = world::materialAt(inventory, owner.volume);
        const auto& identity = world::definitionAt(view, owner.ordinal).identity;
        const auto& balance = view.portions[owner.ordinal].balance;
        owners.push_back(
            {{"volume", describeAddress(owner.volume)},
             {"ordinal", owner.ordinal},
             {"name", identity.name},
             {"version", identity.version},
             {"specificEnthalpyJoulesPerKilogram", world::enthalpyJoules(balance) / world::massKilograms(balance)}});
    }
    nlohmann::json result{{"state", materialStateName(region.state)}, {"owners", std::move(owners)}};
    if (region.unlocatedStock) {
        result["unlocatedStock"] = describeAddress(*region.unlocatedStock);
    }
    if (region.poreHost) {
        result["poreHost"] = {{"volume", describeAddress(region.poreHost->volume)},
                              {"ordinal", region.poreHost->ordinal}};
    }
    return result;
}

[[nodiscard]] inline nlohmann::json describeVoxel(const world::MaterialInventory& inventory,
                                                  const world::VolumePartition& partition,
                                                  const world::MetricCube& cube) {
    const auto sample = world::sampleMaterial(inventory, partition, cube);
    if (!sample) {
        return nullptr;
    }
    const auto& intersection = sample->geometry;
    const auto coordinates = [](const world::Vector3Double& vector) {
        return nlohmann::json::array({vector.coordinateX, vector.coordinateY, vector.coordinateZ});
    };
    const double volume = cube.edgeMeters * cube.edgeMeters * cube.edgeMeters;
    auto parts = nlohmann::json::array();
    for (const auto& part : intersection.parts) {
        parts.push_back({{"address", describeAddress(part.address)}, {"volumeCubicMeters", part.volumeCubicMeters}});
    }
    auto shares = nlohmann::json::array();
    for (const auto& share : sample->shares) {
        auto record = describeRegion(inventory, share.region);
        record["volumeCubicMeters"] = share.volumeCubicMeters;
        record["volumeFraction"] = share.volumeCubicMeters / volume;
        if (!share.region.owners.empty() || share.region.state == world::MaterialState::Empty) {
            record["projectedMassKilograms"] = share.massKilograms;
            record["projectedEnthalpyJoules"] = share.enthalpyJoules;
        }
        shares.push_back(std::move(record));
    }
    auto contacts = nlohmann::json::array();
    for (const auto& contact : sample->contacts) {
        contacts.push_back({{"firstShare", contact.first},
                            {"secondShare", contact.second},
                            {"firstComponent", contact.firstComponent},
                            {"secondComponent", contact.secondComponent},
                            {"areaSquareMeters", contact.areaSquareMeters},
                            {"areaVectorSquareMeters", coordinates(contact.areaVectorSquareMeters)}});
    }
    auto components = nlohmann::json::array();
    for (const auto& component : sample->components) {
        components.push_back({{"share", component.share}, {"boundarySquareMeters", component.boundarySquareMeters}});
    }
    return {{"centerMeters", coordinates(cube.centerMeters)},
            {"axes", {coordinates(cube.axes[0]), coordinates(cube.axes[1]), coordinates(cube.axes[2])}},
            {"edgeMeters", cube.edgeMeters},
            {"volumeCubicMeters", volume},
            {"parts", std::move(parts)},
            {"centerMaterial", describeRegion(inventory, world::materialAtPoint(inventory, cube.centerMeters))},
            {"minimumSpecificEnthalpyJoulesPerKilogram",
             sample->minimumSpecificEnthalpy ? nlohmann::json(*sample->minimumSpecificEnthalpy) : nullptr},
            {"maximumSpecificEnthalpyJoulesPerKilogram",
             sample->maximumSpecificEnthalpy ? nlohmann::json(*sample->maximumSpecificEnthalpy) : nullptr},
            {"shares", std::move(shares)},
            {"contacts", std::move(contacts)},
            {"components", std::move(components)},
            {"outsideCubicMeters", intersection.outsideCubicMeters},
            {"closureErrorCubicMeters", intersection.closureErrorCubicMeters}};
}

} // namespace derivean::simulation::planet
