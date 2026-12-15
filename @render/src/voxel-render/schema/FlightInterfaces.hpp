#pragma once
#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::engine::terrainDetail {
struct Region;
}

namespace derivean::render {
// Indexed like the entire S01 coverage, independently of camera culling.
struct FlightInterfaces {
    std::vector<std::weak_ptr<const engine::terrainDetail::Region>> regions;
    std::vector<std::vector<std::uint32_t>> sources;
};
} // namespace derivean::render
