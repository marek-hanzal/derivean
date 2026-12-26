#pragma once

#include <cstdint>

namespace derivean::simulation::columnClimate {

// Deterministic signature capturing active liquid ocean cells, wind-exposed open-water cells (below pack-ice blocking
// threshold), and quantized sea-ice cover on active ocean cells so intra-step cache reuse invalidates immediately
// whenever ocean extent changes, sea ice freezes/melts, or columns boil.
struct ActiveOceanMaskSignature {
    std::uint32_t activeCellCount = 0U;
    std::uint64_t maskHash = 0U;
    std::uint32_t openOceanCellCount = 0U;
    std::uint64_t openOceanMaskHash = 0U;
    std::uint64_t activeOceanIceHash = 0U;

    [[nodiscard]] bool operator==(const ActiveOceanMaskSignature&) const noexcept = default;
};

} // namespace derivean::simulation::columnClimate
