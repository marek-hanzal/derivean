#pragma once

#include "geometry/type/Vec3.hpp"

#include <cstdint>

namespace derivean::magmatism {

enum class ProvinceEruptionKind : uint8_t {
    SuperEruption = 0,
    LargeIgneousProvince = 1,
};

// Typed domain event for province-scale volcanic eruptions (LIPs & VEI-8 super-eruptions)
// with spatial/temporal clustering metadata for EventLedger merging.
struct ProvinceEruption {
    ProvinceEruptionKind kind{ProvinceEruptionKind::LargeIgneousProvince};
    double ageYears{};
    geometry::Vec3 unitDir{};
    double energyJoules{};
    double emittedMassKg{};
    double volumeKm3{};
    double minCosSeparation{};
    double maxTimeGapYears{};
    double minNewVolumeKm3{};
};

} // namespace derivean::magmatism
