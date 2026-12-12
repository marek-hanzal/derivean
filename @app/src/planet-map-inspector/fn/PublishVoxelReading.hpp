#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-layout/fn/SampleMaterial.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"
#include <RmlUi/Core/StringUtilities.h>
#include <format>

namespace derivean::application::ui {

inline std::string describeFill(const world::MaterialInventory& inventory, const world::MaterialRegion& region) {
    using enum world::MaterialState;
    if (region.state == Unavailable) {
        return "Material unavailable";
    }
    if (region.state == Empty) {
        return "Empty space";
    }
    if (region.state == Separate) {
        return "Placement unknown";
    }
    std::string text = region.poreHost ? "Pore · " : "";
    for (const auto& owner : region.owners) {
        const auto view = world::materialAt(inventory, owner.volume);
        const auto& balance = view.portions[owner.ordinal].balance;
        const auto& [first, second, third] = owner.volume.root;
        if (owner != region.owners.front()) {
            text += " + ";
        }
        text += std::format("{} · Block {} ({}, {}, {}) #{} · {:.6g} MJ/kg",
                            Rml::StringUtilities::EncodeRml(world::definitionAt(view, owner.ordinal).identity.name),
                            owner.volume.block, first, second, third, owner.ordinal,
                            world::enthalpyJoules(balance) / world::massKilograms(balance) * 1.e-6);
    }
    return text;
}

inline void publishVoxelReading(Rml::ElementDocument& document, const render::world::PlanetSurfaceMap& map,
                                std::size_t cellIndex) {
    const auto unavailable = [&] {
        setDocumentElementText(document, "voxel-summary", "Voxel intersection unavailable");
        setDocumentElementText(document, "voxel-parts", "");
        setDocumentElementText(document, "voxel-contacts", "");
    };
    if (!map.grid || !map.inventory || map.inventory->grid != map.grid ||
        cellIndex >= map.grid->cellDirections.size()) {
        return unavailable();
    }
    const auto cube = world::probeCube(*map.grid, map.grid->cellDirections[cellIndex], map.volumeDepthMeters);
    const auto sample = world::sampleMaterial(*map.inventory, {}, cube);
    if (!sample) {
        return unavailable();
    }
    const double volume = cube.edgeMeters * cube.edgeMeters * cube.edgeMeters;
    const auto count = sample->geometry.parts.size();
    setDocumentElementText(document, "voxel-summary",
                           std::format("Voxel · {:g} cm edge · {:.3f} cm³ · {} {}", cube.edgeMeters * 100.,
                                       volume * 1.e6, count, count == 1 ? "cell" : "cells")
                               .c_str());
    std::string shares, contacts;
    for (std::size_t index = 0; index < sample->shares.size(); ++index) {
        const auto& share = sample->shares[index];
        if (!shares.empty()) {
            shares += "<br/>";
        }
        shares += std::format("{} · {} · {:.5g}%", index + 1, describeFill(*map.inventory, share.region),
                              100. * share.volumeCubicMeters / volume);
    }
    if (sample->geometry.outsideCubicMeters > 0.) {
        shares += std::format("<br/>Outside · {:.5g}%", 100. * sample->geometry.outsideCubicMeters / volume);
    }
    for (const auto& contact : sample->contacts) {
        if (!contacts.empty()) {
            contacts += "<br/>";
        }
        contacts +=
            std::format("Contact {} / {} · {:.7g} m²", contact.first + 1, contact.second + 1, contact.areaSquareMeters);
    }
    setDocumentElementText(document, "voxel-parts", shares.c_str());
    setDocumentElementText(document, "voxel-contacts", contacts.c_str());
}
} // namespace derivean::application::ui
