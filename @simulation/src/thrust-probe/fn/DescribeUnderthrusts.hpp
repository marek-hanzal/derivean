#pragma once

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-probe/fn/DescribeFrame.hpp"
#include "planet/schema/PlanetMaterials.hpp"
#include "thrust-profile/fn/ThrustProfiles.hpp"
#include "world-balance/fn/Encoding.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"
#include "world-underthrust/fn/UnderthrustSection.hpp"

#include <nlohmann/json.hpp>

#include <cstdint>
#include <optional>
#include <utility>

namespace derivean::simulation::planet {

[[nodiscard]] inline nlohmann::json describeThrustTransfer(const ThrustTransfer& transfer, const MantleFlow& flow) {
    return {{"start", {{"epochSeconds", flow.start.epochSeconds}, {"localSeconds", flow.start.localSeconds}}},
            {"durationSeconds", flow.durationSeconds},
            {"sourceCellIndex", transfer.sourceCellIndex},
            {"hostCellIndex", transfer.hostCellIndex},
            {"hostSide", transfer.hostSide},
            {"massFractionBits", world::massFractionBits},
            {"massCounts", world::encodeCount(transfer.massCounts)},
            {"massKilograms", world::massKilograms({.mass = transfer.massCounts})},
            {"energyFractionBits", world::internalEnergyFractionBits},
            {"energyCounts", world::encodeCount(transfer.energyCounts)},
            {"energyJoules", world::internalEnergyJoules({.internalEnergy = transfer.energyCounts})},
            {"shorteningMeters", transfer.shorteningMeters},
            {"slidingMeters", transfer.slidingMeters},
            {"compressionPascals", transfer.compressionPascals},
            {"failureDepthMeters", transfer.failureDepthMeters},
            {"densityContrastKilogramsPerCubicMeter", transfer.densityContrastKilogramsPerCubicMeter},
            {"bendingResistanceNewtonsPerMeter", transfer.bendingResistanceNewtonsPerMeter}};
}

[[nodiscard]] inline nlohmann::json describeThrustProfile(const ThrustProfile& profile,
                                                          const world::MaterialInventory& inventory) {
    const auto& body = profile.body;
    const auto section = inventory.terrain ? world::underthrustSection(inventory, body) : std::nullopt;
    if (inventory.terrain && !section) {
        return nullptr;
    }
    auto stations = nlohmann::json::array();
    for (const auto& station : profile.stations) {
        const auto coordinates = sphere::computeGeographicCoordinatesDegrees(station.direction);
        stations.push_back({{"distanceMeters", station.distanceMeters},
                            {"topDepthMeters", station.topDepthMeters},
                            {"bottomDepthMeters", station.bottomDepthMeters},
                            {"directionUnit", describeCoordinates(station.direction)},
                            {"latitudeDegrees", coordinates.latitudeDegrees},
                            {"longitudeDegrees", coordinates.longitudeDegrees}});
        // Preserve the coarse bending profile used by Relief. The local
        // intervals are the same rock, ordered from shallowest to deepest.
        if (section) {
            const auto terrain = world::terrainColumn(*inventory.terrain, station.direction);
            const auto column = world::underthrustColumn(*section, station.distanceMeters, terrain);
            if (!column) {
                return nullptr;
            }
            const auto depths = [&](world::UnderthrustSpan span) {
                return nlohmann::json{{"topDepthMeters", section->referenceRadiusMeters - span.topRadiusMeters},
                                      {"bottomDepthMeters", section->referenceRadiusMeters - span.bottomRadiusMeters}};
            };
            auto spans = nlohmann::json::array({depths(column->outer)});
            if (column->inner) {
                spans.push_back(depths(*column->inner));
            }
            stations.back()["localSpans"] = std::move(spans);
        }
    }
    return {{"sourceCellIndex", body.sourceCellIndex},
            {"hostCellIndex", body.hostCellIndex},
            {"hostSide", body.hostSide},
            {"massCounts", world::encodeCount(body.massCounts)},
            {"massFractionBits", world::massFractionBits},
            {"massKilograms", profile.massKilograms},
            {"hostMassKilograms", profile.hostMassKilograms},
            {"sourceMassKilograms", profile.sourceMassKilograms},
            {"specificEnergyJoulesPerKilogram", profile.specificEnergyJoulesPerKilogram},
            {"normalForceNewtons", body.normalForceNewtons},
            {"sourcePressurePascals", profile.sourcePressurePascals},
            {"hostPressurePascals", profile.hostPressurePascals},
            {"sourceHeightMeters", profile.sourceHeightMeters},
            {"hostHeightMeters", profile.hostHeightMeters},
            {"footprintSquareMeters", body.footprintSquareMeters},
            {"bendRadiusMeters", profile.bendRadiusMeters},
            {"reachMeters", profile.reachMeters},
            {"stations", std::move(stations)}};
}

[[nodiscard]] inline bool appendUnderthrusts(nlohmann::json& volume, const PlanetMaterials& materials,
                                             std::uint32_t column, world::Vector3Double pointMeters) {
    const auto profiles = thrustProfiles(materials, column);
    if (!profiles) {
        return false;
    }
    if (profiles->empty()) {
        return true;
    }
    auto entries = nlohmann::json::array();
    bool hasHost = false;
    for (const auto& profile : *profiles) {
        auto entry = describeThrustProfile(profile, *materials.inventory);
        if (entry.is_null()) {
            return false;
        }
        if (profile.transfer) {
            entry["transfer"] = describeThrustTransfer(*profile.transfer, *materials.mantleFlow);
        }
        entries.push_back(std::move(entry));
        hasHost = hasHost || profile.body.hostCellIndex == column;
    }
    volume["underthrusts"] = std::move(entries);
    // Both columns see the profile. Only a point in the host can belong to it.
    if (hasHost) {
        if (const auto* body = world::underthrustAtPoint(*materials.inventory, pointMeters)) {
            volume["underthrustAtPoint"] = {{"sourceCellIndex", body->sourceCellIndex},
                                            {"hostCellIndex", body->hostCellIndex},
                                            {"hostSide", body->hostSide},
                                            {"pointMeters", describeCoordinates(pointMeters)}};
        }
    }
    return true;
}

} // namespace derivean::simulation::planet
