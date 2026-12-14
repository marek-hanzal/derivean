#include "planet-run/fn/RefinedPlanetLayers.hpp"
#include <format>

namespace derivean::engine::planetRun {
std::expected<void, std::string> extendPlanetLayers(std::vector<std::size_t>& layers,
                                                    std::span<const world::MatterPartitionChange> changes,
                                                    std::size_t count) {
    // Layer numbers label material origin. Only the private S09e remap may add owners.
    const auto previous = layers.size();
    layers.reserve(count);
    for (const auto& change : changes) {
        const auto parent = change.ancestorPoint;
        const auto& children = change.childPoints;
        if (parent >= previous || children.size() < 2 || children.size() > children.points.size() ||
            children[0] != parent) {
            return std::unexpected(std::format("Invalid material ancestry for point {}", parent));
        }
        for (std::size_t child = 1; child < children.size(); ++child) {
            if (children[child] != layers.size()) {
                return std::unexpected(std::format("Unordered material child {} of point {}", children[child], parent));
            }
            layers.push_back(layers[parent]);
        }
    }
    if (layers.size() != count) {
        return std::unexpected("Incomplete layer mapping after spatial repair");
    }
    return {};
}
} // namespace derivean::engine::planetRun
