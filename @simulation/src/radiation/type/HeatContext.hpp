#pragma once

#include <array>
#include <cstddef>

namespace derivean::radiation {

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
};

} // namespace derivean::radiation
