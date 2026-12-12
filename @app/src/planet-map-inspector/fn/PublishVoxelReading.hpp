#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"

#include <algorithm>
#include <format>

namespace derivean::application::ui {

inline std::string voxelShares(const world::VoxelIntersection& intersection, double volume) {
    const auto& parts = intersection.parts;
    const auto percent = [volume](double fraction) {
        return 100. * fraction / volume;
    };
    if (parts.size() > 2) {
        const auto [smallest, largest] = std::ranges::minmax_element(parts, {}, &world::VoxelPart::volumeCubicMeters);
        return std::format("Cell shares · smallest {:.3g}% · largest {:.3g}% · outside {:.3g}%",
                           percent(smallest->volumeCubicMeters), percent(largest->volumeCubicMeters),
                           percent(intersection.outsideCubicMeters));
    }
    std::string shares;
    for (const auto& part : parts) {
        const auto& [first, second, third] = part.address.root;
        if (!shares.empty()) {
            shares += "   /   ";
        }
        shares += std::format("Block {} ({}, {}, {}) · {:.4g}%", part.address.block, first, second, third,
                              percent(part.volumeCubicMeters));
    }
    if (intersection.outsideCubicMeters > 0.) {
        shares += std::format("   /   Outside · {:.4g}%", percent(intersection.outsideCubicMeters));
    }
    return shares;
}

inline void publishVoxelReading(Rml::ElementDocument& document, const render::world::PlanetSurfaceMap& map,
                                std::size_t cellIndex) {
    if (!map.grid || cellIndex >= map.grid->cellDirections.size()) {
        return;
    }
    const auto cube = world::probeCube(*map.grid, map.grid->cellDirections[cellIndex], map.volumeDepthMeters);
    const auto intersection = world::intersectCube(*map.grid, {}, cube);
    if (!intersection) {
        setDocumentElementText(document, "voxel-summary", "Voxel intersection unavailable");
        setDocumentElementText(document, "voxel-parts", "");
        return;
    }
    const double volume = cube.edgeMeters * cube.edgeMeters * cube.edgeMeters;
    const auto count = intersection->parts.size();
    setDocumentElementText(document, "voxel-summary",
                           std::format("Voxel · {:g} cm edge · {:.3f} cm³ · {} {}", cube.edgeMeters * 100.,
                                       volume * 1.e6, count, count == 1 ? "cell" : "cells")
                               .c_str());
    setDocumentElementText(document, "voxel-parts", voxelShares(*intersection, volume).c_str());
}

} // namespace derivean::application::ui
