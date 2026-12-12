#pragma once

#include "planet/schema/MaterialAction.hpp"

#include <nlohmann/json.hpp>

#include <cmath>
#include <optional>

namespace derivean::simulation::planet {

// Both command surfaces address voxels at cell centres. The edge is the world voxel edge.
[[nodiscard]] inline std::optional<TransferSite> readTransferSite(const nlohmann::json& arguments,
                                                                  std::uint32_t cellCount) {
    if (!arguments.is_object() || !arguments.contains("cellIndex") || !arguments.contains("depthMeters")) {
        return {};
    }
    TransferSite site{};
    for (const auto& [key, value] : arguments.items()) {
        if (!value.is_number()) {
            return {};
        }
        const auto number = value.get<double>();
        if (!std::isfinite(number)) {
            return {};
        }
        if (key == "cellIndex") {
            if (number < 0. || number >= cellCount || number != std::trunc(number)) {
                return {};
            }
            site.cellIndex = static_cast<std::uint32_t>(number);
        } else if (key == "depthMeters") {
            site.depthMeters = number;
        } else if (key == "yawDegrees") {
            site.voxel.yawDegrees = number;
        } else if (key == "pitchDegrees") {
            site.voxel.pitchDegrees = number;
        } else if (key == "rollDegrees") {
            site.voxel.rollDegrees = number;
        } else {
            return {};
        }
    }
    return site;
}

[[nodiscard]] inline std::optional<MaterialTransfer> readMaterialTransfer(const nlohmann::json& arguments,
                                                                          std::uint32_t cellCount) {
    if (arguments.size() != 2 || !arguments.contains("first") || !arguments.contains("second")) {
        return {};
    }
    const auto first = readTransferSite(arguments.at("first"), cellCount);
    const auto second = readTransferSite(arguments.at("second"), cellCount);
    if (!first || !second) {
        return {};
    }
    return MaterialTransfer{*first, *second};
}

[[nodiscard]] inline std::optional<MaterialAction> readVolumeCoarsening(const nlohmann::json& arguments,
                                                                        std::uint32_t cellCount) {
    const auto site = readTransferSite(arguments, cellCount);
    if (!site || arguments.size() != 2) {
        return {};
    }
    return VolumeCoarsening{site->cellIndex, site->depthMeters};
}

} // namespace derivean::simulation::planet
