#pragma once
#include <cstdint>
#include <optional>
#include <string>

namespace derivean::simulation::refinement {
struct RefinementGroupInspection {
    std::uint64_t work = 0;
    std::optional<std::string> deferralReason{};
};
} // namespace derivean::simulation::refinement
