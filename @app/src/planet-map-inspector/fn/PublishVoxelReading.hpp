#pragma once

#include "planet-map-inspector/fn/FormatMaterialReading.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-body/fn/ReadFrame.hpp"
#include "world-layout/fn/SampleMaterial.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"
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
        const auto& portion = world::portionAt(inventory, owner);
        const auto& balance = portion.balance;
        std::string location;
        if (const auto* root = std::get_if<world::VolumeAddress>(&owner.owner)) {
            const auto& [first, second, third] = root->root;
            location = std::format("Block {} ({}, {}, {})", root->block, first, second, third);
        } else {
            const auto key = std::get<world::PartIdentity>(owner.owner);
            location = std::format("Body {} · Part {}", key.body, key.part);
        }
        if (owner != region.owners.front()) {
            text += " + ";
        }
        text += std::format(
            "{} · {} #{} · {}", Rml::StringUtilities::EncodeRml(world::identityAt(inventory, owner).name), location,
            portion.identifier,
            formatSpecificInternalEnergy(world::specificEnergyJoulesPerKilogram(balance.internalEnergy, balance.mass)));
    }
    return text;
}

inline void publishVoxelReading(Rml::ElementDocument& document, const render::world::PlanetSurfaceMap& map,
                                std::size_t cellIndex) {
    const auto unavailable = [&] {
        setDocumentElementText(document, "voxel-summary", "Voxel intersection unavailable");
        setDocumentElementText(document, "voxel-parts", "");
        setDocumentElementText(document, "voxel-contacts", "");
        setDocumentElementText(document, "voxel-frames", "");
    };
    if (!map.grid || !map.inventory || map.inventory->grid != map.grid ||
        cellIndex >= map.grid->cellDirections.size()) {
        return unavailable();
    }
    const auto cube = world::probeCube(*map.grid, map.grid->cellDirections[cellIndex], map.volumeDepthMeters);
    const auto sample = world::sampleMaterial(*map.inventory, map.inventory->partition, cube);
    const auto leaf = world::sampleVolume(*map.grid, map.inventory->partition, map.grid->cellDirections[cellIndex],
                                          map.volumeDepthMeters);
    if (!sample || !leaf) {
        return unavailable();
    }
    const double volume = cube.edgeMeters * cube.edgeMeters * cube.edgeMeters;
    const auto count = sample->geometry.parts.size();
    setDocumentElementText(
        document, "voxel-summary",
        std::format("Voxel · {:g} cm edge · {:.3f} cm³ · {} {}<br/>Centre levels · horizontal {} · depth {}",
                    cube.edgeMeters * 100., volume * 1.e6, count, count == 1 ? "cell" : "cells",
                    leaf->address.horizontalLevel, leaf->address.depthLevel)
            .c_str());
    std::string shares, contacts, frames;
    for (std::size_t index = 0; index < sample->shares.size(); ++index) {
        const auto& share = sample->shares[index];
        if (!share.region.owners.empty()) {
            const auto reading = world::readFrame(*map.inventory, share.region, cube);
            const auto& center = reading.local.centerMeters;
            if (!frames.empty()) {
                frames += "<br/>";
            }
            const auto value = reading.localVolumeFraction && reading.sameCenterMaterial
                                   ? std::format("{:.5g}%", 100. * *reading.localVolumeFraction)
                                   : "Unresolved";
            frames += std::format("Local {} · ({:.5g}, {:.5g}, {:.5g}) m · {}", index + 1, center.coordinateX,
                                  center.coordinateY, center.coordinateZ, value);
            if (const auto* key = std::get_if<world::PartIdentity>(&share.region.owners.front().owner)) {
                const auto& rotation = map.inventory->movingParts.at(*key).orientation;
                const auto& vector = rotation.vector;
                frames += std::format("<br/>Rotation · ({:.4g}, {:.4g}, {:.4g}, {:.4g})", rotation.scalar,
                                      vector.coordinateX, vector.coordinateY, vector.coordinateZ);
            } else if (!map.inventory->layouts.contains(
                           std::get<world::VolumeAddress>(share.region.owners.front().owner))) {
                const auto axis = [](world::Vector3Double direction) {
                    const auto component = direction.coordinateX != 0. ? "X" : direction.coordinateY != 0. ? "Y" : "Z";
                    return std::format(
                        "{}{}", direction.coordinateX + direction.coordinateY + direction.coordinateZ > 0. ? "+" : "-",
                        component);
                };
                const auto& basis = reading.frame.axes;
                frames += std::format(" · {} {} {}", axis(basis[0]), axis(basis[1]), axis(basis[2]));
            }
        }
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
    setDocumentElementText(document, "voxel-frames", frames.c_str());
    setDocumentElementText(document, "voxel-parts", shares.c_str());
    setDocumentElementText(document, "voxel-contacts", contacts.c_str());
}
} // namespace derivean::application::ui
