#pragma once

#include "planet-probe/fn/DescribeMaterial.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-layout/fn/SampleMaterial.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"
#include <set>

namespace derivean::simulation::planet {

inline nlohmann::json describeRegion(const world::MaterialInventory& inventory, const world::MaterialRegion& region) {
    auto owners = nlohmann::json::array();
    for (const auto& owner : region.owners) {
        const auto& identity = world::identityAt(inventory, owner);
        const auto portion = world::portionAt(inventory, owner);
        const auto& balance = portion.balance;
        auto record = describePortionAddress(owner);
        record["identifier"] = std::to_string(portion.identifier);
        record["name"] = identity.name;
        record["version"] = identity.version;
        record["specificInternalEnergyJoulesPerKilogram"] =
            world::specificEnergyJoulesPerKilogram(balance.internalEnergy, balance.mass);
        owners.push_back(std::move(record));
    }
    nlohmann::json result{{"state", materialStateName(region.state)}, {"owners", std::move(owners)}};
    if (region.unlocatedStock) {
        result["unlocatedStock"] = describeAddress(*region.unlocatedStock);
    }
    if (region.poreHost) {
        result["poreHost"] = describePortionAddress(*region.poreHost);
    }
    return result;
}

[[nodiscard]] inline nlohmann::json describeVoxel(const world::MaterialInventory& inventory,
                                                  const world::VolumePartition& partition,
                                                  const world::MetricCube& cube, const world::MaterialRegion& center,
                                                  std::optional<double> internalEnergy) {
    const auto sample = world::sampleMaterial(inventory, partition, cube);
    if (!sample) {
        return nullptr;
    }
    const auto& intersection = sample->geometry;
    const double volume = cube.edgeMeters * cube.edgeMeters * cube.edgeMeters;
    auto parts = nlohmann::json::array();
    for (const auto& part : intersection.parts) {
        parts.push_back({{"address", describeAddress(part.address)}, {"volumeCubicMeters", part.volumeCubicMeters}});
    }
    // A portion may intersect multiple disconnected shares or calculation cells.
    // Count its entire stock once, independently of the projected voxel totals.
    std::set<world::PortionAddress> owners;
    auto shares = nlohmann::json::array();
    for (const auto& share : sample->shares) {
        auto record = describeRegion(inventory, share.region);
        if (!share.region.owners.empty()) {
            owners.insert(share.region.owners.begin(), share.region.owners.end());
            record["frame"] = describeFrame(inventory, share.region, cube);
        }
        record["volumeCubicMeters"] = share.volumeCubicMeters;
        record["volumeFraction"] = share.volumeCubicMeters / volume;
        if (!share.region.owners.empty() || share.region.state == world::MaterialState::Empty) {
            record["projectedMassKilograms"] = share.massKilograms;
            record["projectedInternalEnergyJoules"] = share.internalEnergyJoules;
        }
        shares.push_back(std::move(record));
    }
    auto stocks = nlohmann::json::array();
    for (const auto& owner : owners) {
        auto stock =
            describePortionStock(inventory, world::portionAt(inventory, owner), world::identityAt(inventory, owner));
        stock["owner"] = describePortionAddress(owner);
        stocks.push_back(std::move(stock));
    }
    auto contacts = nlohmann::json::array();
    for (const auto& contact : sample->contacts) {
        contacts.push_back({{"firstShare", contact.first},
                            {"secondShare", contact.second},
                            {"firstComponent", contact.firstComponent},
                            {"secondComponent", contact.secondComponent},
                            {"areaSquareMeters", contact.areaSquareMeters},
                            {"areaVectorSquareMeters", describeCoordinates(contact.areaVectorSquareMeters)}});
    }
    auto components = nlohmann::json::array();
    for (const auto& component : sample->components) {
        components.push_back({{"share", component.share}, {"boundarySquareMeters", component.boundarySquareMeters}});
    }
    return {
        {"centerMeters", describeCoordinates(cube.centerMeters)},
        {"centerSpecificInternalEnergyJoulesPerKilogram", internalEnergy ? nlohmann::json(*internalEnergy) : nullptr},
        {"axes", describeColumns(cube.axes)},
        {"edgeMeters", cube.edgeMeters},
        {"volumeCubicMeters", volume},
        {"parts", std::move(parts)},
        {"centerMaterial", describeRegion(inventory, center)},
        {"minimumSpecificInternalEnergyJoulesPerKilogram",
         sample->minimumSpecificInternalEnergy ? nlohmann::json(*sample->minimumSpecificInternalEnergy) : nullptr},
        {"maximumSpecificInternalEnergyJoulesPerKilogram",
         sample->maximumSpecificInternalEnergy ? nlohmann::json(*sample->maximumSpecificInternalEnergy) : nullptr},
        {"shares", std::move(shares)},
        {"ownerStocks", std::move(stocks)},
        {"contacts", std::move(contacts)},
        {"components", std::move(components)},
        {"outsideCubicMeters", intersection.outsideCubicMeters},
        {"closureErrorCubicMeters", intersection.closureErrorCubicMeters}};
}

// A player's foot probe starts in Cartesian space, with no prior depth cut.
[[nodiscard]] inline nlohmann::json describeVoxel(const world::MaterialInventory& inventory,
                                                  const world::VolumePartition& partition,
                                                  const world::MetricCube& cube) {
    const auto center = world::materialAtPoint(inventory, cube.centerMeters);
    return describeVoxel(inventory, partition, cube, center, world::specificInternalEnergyInRegion(inventory, center));
}

} // namespace derivean::simulation::planet
