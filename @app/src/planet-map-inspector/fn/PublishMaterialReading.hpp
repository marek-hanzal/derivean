#pragma once
#include "world-body/fn/Surface.hpp"
#include "world-volume/fn/Partition.hpp"

#include "planet-map-inspector/fn/PublishAdvectedMass.hpp"
#include "planet-map-inspector/fn/PublishSilicateProfile.hpp"
#include "planet-probe/fn/PortionOxygen.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"
#include "world-balance/fn/Resolution.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-volume/fn/Volume.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"

#include <algorithm>
#include <array>
#include <format>

namespace derivean::application::ui {

inline std::string formatMajorElements(const world::MaterialComposition& composition) {
    using Fraction = std::pair<std::string, double>;
    std::array<Fraction, 3> largest;
    const auto end = std::partial_sort_copy(composition.massFractions.begin(), composition.massFractions.end(),
                                            largest.begin(), largest.end(), [](const auto& left, const auto& right) {
                                                return left.second > right.second;
                                            });
    std::string text = "Top 3 by mass";
    for (auto entry = largest.begin(); entry != end; ++entry) {
        text += std::format(" · {} {:.1f}%", entry->first, 100. * entry->second);
    }
    return text;
}

inline void publishMaterialReading(Rml::ElementDocument& document, const render::world::PlanetSurfaceMap& map,
                                   std::size_t cellIndex, bool readingAvailable, bool showAdvectedMass) {
    const auto clearDetails = [&] {
        setDocumentElementText(document, "material-oxygen", "");
        clearSilicateProfile(document);
        setDocumentElementText(document, "material-composition", "");
        setDocumentElementText(document, "material-origin", "");
        setDocumentElementText(document, "material-resolution", "");
        setDocumentElementText(document, "material-remainders", "");
    };
    const auto unavailable = [&](const char* reason) {
        const auto depth = std::format("{} {:.3f} m", map.volumeDepthMeters < 0. ? "Height" : "Depth",
                                       std::abs(map.volumeDepthMeters));
        setDocumentElementText(document, "material-unavailable-depth", depth.c_str());
        setDocumentElementText(document, "material-unavailable-message", reason);
        setDocumentElementText(document, "material-summary", reason);
        clearDetails();
    };
    if (!map.grid || !map.inventory || map.inventory->grid != map.grid ||
        cellIndex >= map.grid->cellDirections.size()) {
        return unavailable("Material profile unavailable");
    }
    const auto sample = world::sampleVolume(*map.grid, map.inventory->partition, map.grid->cellDirections[cellIndex],
                                            map.volumeDepthMeters);
    if (!sample) {
        return unavailable("Sample outside grid");
    }
    const auto position =
        world::probeCube(*map.grid, map.grid->cellDirections[cellIndex], map.volumeDepthMeters).centerMeters;
    const auto root =
        world::displacedOwner(*map.inventory, world::baseVolume(sample->address), world::computeVectorLength(position));
    const auto view = world::materialAt(*map.inventory, root);
    if (view.state == world::MaterialState::Unavailable) {
        if (sample->outerRadiusOnRayMeters <= map.grid->sphericalRadiiMeters.front()) {
            return unavailable("Metal is known only as a total. Move outward to sample silicates.");
        }
        if (world::surfaceSide(*map.grid, root) < 0) {
            return unavailable("Gas is known per column only. Move inward to sample silicates.");
        }
        return unavailable("Material profile unavailable");
    }
    if (showAdvectedMass && readingAvailable) {
        return publishAdvectedMass(document, view);
    }
    const auto region = world::materialAtPoint(*map.inventory, position);
    if (region.state == world::MaterialState::Empty) {
        return unavailable("Empty volume");
    }
    if (!readingAvailable) {
        return unavailable("No material reading at this point");
    }
    if (region.owners.size() != 1) {
        setDocumentElementText(document, "material-summary",
                               std::format("{} · {} portions",
                                           region.state == world::MaterialState::Mixture ? "Mixture" : "Unresolved",
                                           region.owners.size())
                                   .c_str());
        clearDetails();
        return;
    }
    const auto& portion = world::portionAt(*map.inventory, region.owners.front());
    const auto& identity = world::identityAt(*map.inventory, region.owners.front());
    const auto summary =
        std::format("{} v{} #{} · {:.5g} kg · U {:.5g} J", identity.name, identity.version, portion.identifier,
                    world::massKilograms(portion.balance), world::internalEnergyJoules(portion.balance));
    publishSilicateProfile(document, map, view, region.owners.front());
    const auto& origin = portion.origin;
    const auto source =
        std::format("Origin · {} · block {} ({}, {}, {})", map.inventory->events.at(portion.originEvent), origin.block,
                    origin.root[0], origin.root[1], origin.root[2]);
    setDocumentElementText(document, "material-summary", summary.c_str());
    const auto& composition = map.inventory->compositions.at(portion.composition);
    setDocumentElementText(document, "material-composition", formatMajorElements(composition).c_str());
    if (const auto budget = simulation::planet::portionOxygenPerKilogram(identity, composition)) {
        constexpr double scale = simulation::chemistry::milligramsPerMoleOfOxygenAtoms;
        const auto text =
            std::format("O balance (mg/kg) · FeO {:+.2f} · Fe2O3 {:+.2f}", scale * budget->balanceWithFerrousIronMoles,
                        scale * budget->balanceWithFerricIronMoles);
        setDocumentElementText(document, "material-oxygen", text.c_str());
    } else {
        setDocumentElementText(document, "material-oxygen", "");
    }
    setDocumentElementText(document, "material-origin", source.c_str());
    const auto resolution =
        std::format("Mass step · stored {:.3g} kg · double {:.4g} kg", std::ldexp(1., -world::massFractionBits),
                    world::massProjectionStepKilograms(portion.balance));
    auto pending = std::format("Pending remainders · {}", std::ranges::distance(world::localRemainders(view)));
    setDocumentElementText(document, "material-resolution", resolution.c_str());
    if (map.inventory->backing) {
        const auto blocks = world::blockResidency(*map.inventory);
        pending += std::format(" · Blocks cached {}/{} · Modified {}", blocks.cached, blocks.stored, blocks.modified);
    }
    setDocumentElementText(document, "material-remainders", pending.c_str());
}

} // namespace derivean::application::ui
