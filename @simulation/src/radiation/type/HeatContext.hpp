#pragma once

#include <array>
#include <cstddef>

namespace derivean::radiation {

// Controlled intercomparison radiative option (e.g. CHILI Protocol v1.0, Lichtenberg et al. 2026,
// DOI 10.3847/PSJ/ae593b: fixed Bond albedo with cloud radiative effects disabled). Passed explicitly
// via HeatContext::benchmark; inactive by default during normal planetary simulation.
struct RadiativeBenchmarkOverride {
    double fixedBondAlbedo{-1.0}; // >= 0 overrides planetary Bond albedo in [0, 1]
    bool disableClouds{false};    // true disables cloud SW/LW radiative effects
    bool operator==(const RadiativeBenchmarkOverride&) const = default;
};

struct HeatContext {
    static constexpr std::size_t AlbedoBins = 16;
    std::array<double, AlbedoBins> oceanShare{};
    std::array<double, AlbedoBins> basaltShare{};
    std::array<double, AlbedoBins> felsicShare{};
    std::array<double, AlbedoBins> magmaShare{};
    double freezeK{271.35};
    double crustalRadShare{};
    double mobileLidShare{1.0};
    double peakMantleAnomaly{};
    RadiativeBenchmarkOverride benchmark{};
};

} // namespace derivean::radiation
