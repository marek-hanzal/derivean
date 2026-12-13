#pragma once

#include "planet-probe/fn/TransferHistory.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-layout/fn/SampleMaterial.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"

#include <array>
#include <format>
#include <set>

namespace derivean::application::ui {

inline std::string describeTransferRoute(const world::WorldGrid& grid, const world::MaterialTransferEvent& event) {
    const auto site = [&](const world::MetricCube& cube, std::uint64_t identifier) {
        if (cube.edgeMeters == 0.) {
            return std::format("Face #{}", identifier);
        }
        return std::format("{} / {:.3f} m #{}", world::locateSurfaceCell(grid, cube.centerMeters),
                           grid.planetRadiusMeters - world::computeVectorLength(cube.centerMeters), identifier);
    };
    return std::format("<br/>{} → {}<br/>{:.7g} kg · {:.7g} J · work {:+.6g} J",
                       site(event.source, event.sourceIdentifier), site(event.recipient, event.recipientIdentifier),
                       world::massKilograms(event.amount), world::internalEnergyJoules(event.amount),
                       event.externalWorkJoules);
}

// Always show both ends of the last exchange, even when the probe is elsewhere.
// Older exchanges are local to the selected position.
inline void publishTransferReading(Rml::ElementDocument& document, const render::world::PlanetSurfaceMap& map,
                                   std::size_t cellIndex) {
    const auto& inventory = *map.inventory;
    const auto latest = simulation::planet::latestMaterialTransfers(inventory);
    if (latest.empty() || !map.grid || map.grid != inventory.grid) {
        setDocumentElementText(document, "voxel-transfers", "");
        return;
    }
    const auto& last = latest.front();
    auto text = std::format("Transfer · {} + {} s · cell / depth #portion", last.epochSeconds, last.localSeconds);
    std::set<std::array<double, 3>> measured;
    for (const auto& event : latest) {
        text += describeTransferRoute(*map.grid, event);
        const auto center = event.recipient.centerMeters;
        if (event.recipient.edgeMeters <= 0. ||
            !measured.insert({center.coordinateX, center.coordinateY, center.coordinateZ}).second) {
            continue;
        }
        // The ordinary map probe is tangent to the planet. Measure the actual
        // recipient in its recorded orientation, including an inclined cut.
        const auto sample = world::sampleMaterial(inventory, inventory.partition, event.recipient);
        if (!sample) {
            text += "<br/>Recipient measurement unavailable";
            continue;
        }
        for (const auto& contact : sample->contacts) {
            text += std::format("<br/>Recipient contact · {:.7g} m²", contact.areaSquareMeters);
        }
    }
    if (cellIndex < map.grid->cellDirections.size() && inventory.history.size() > latest.size()) {
        const auto cube = world::probeCube(*map.grid, map.grid->cellDirections[cellIndex], map.volumeDepthMeters);
        simulation::planet::visitMaterialTransfers(inventory, cube.centerMeters, {}, [&](const auto& event) {
            if (event.epochSeconds != last.epochSeconds || event.localSeconds != last.localSeconds) {
                text += std::format("<br/>Here · {} + {} s", event.epochSeconds, event.localSeconds);
                text += describeTransferRoute(*map.grid, event);
            }
        });
    }
    setDocumentElementText(document, "voxel-transfers", text.c_str());
}
} // namespace derivean::application::ui
