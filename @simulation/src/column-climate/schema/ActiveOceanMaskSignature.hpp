#pragma once

#include <cstdint>

namespace derivean::simulation::columnClimate {

// Deterministic signature capturing active liquid ocean cells, wind-exposed open-water cells (below pack-ice blocking
// threshold), and mean sea-ice cover on active ocean cells so intra-step cache reuse invalidates immediately on basin
// changes or significant sea-ice shifts while tolerating minor marginal-ice fluctuations within a single substep.
struct ActiveOceanMaskSignature {
    std::uint32_t activeCellCount = 0U;
    std::uint64_t maskHash = 0U;
    std::uint32_t openOceanCellCount = 0U;
    std::uint64_t openOceanMaskHash = 0U;
    std::uint64_t activeOceanIceHash = 0U;
    double meanActiveOceanIceFraction = 0.0;

    [[nodiscard]] bool operator==(const ActiveOceanMaskSignature&) const noexcept = default;
};

} // namespace derivean::simulation::columnClimate
