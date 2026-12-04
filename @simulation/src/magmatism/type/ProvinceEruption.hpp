#pragma once

#include "geometry/type/Vec3.hpp"

#include <cstdint>

namespace derivean::magmatism {

enum class ProvinceEruptionKind : uint8_t {
    SuperEruption = 0,
    LargeIgneousProvince = 1,
};

// Typed domain event for province-scale volcanic eruptions (LIPs & VEI-8 super-eruptions).
struct ProvinceEruption {
    ProvinceEruptionKind kind{ProvinceEruptionKind::LargeIgneousProvince};
    double ageYears{};        // planetary age of latest eruption pulse (yr)
    geometry::Vec3 unitDir{}; // mass-weighted ECEF unit direction on S^2
    double thermalEnergyJ{};  // integrated volcanic thermal enthalpy (J)
    double eruptedMassKg{};   // integrated erupted rock mass (kg)
    double eruptedKm3{};      // integrated erupted volume (km^3)

    bool isLip() const { return kind == ProvinceEruptionKind::LargeIgneousProvince; }

    bool operator==(const ProvinceEruption& o) const {
        return kind == o.kind && ageYears == o.ageYears
            && unitDir.x == o.unitDir.x && unitDir.y == o.unitDir.y && unitDir.z == o.unitDir.z
            && thermalEnergyJ == o.thermalEnergyJ && eruptedMassKg == o.eruptedMassKg
            && eruptedKm3 == o.eruptedKm3;
    }
};

// Volcanic province pulse emitted by magmatism clustering with spatial/temporal merge metadata.
struct ProvinceEruptionPulse {
    ProvinceEruption eruption;
    double minCosSeparation{};
    double maxTimeGapYears{};
    double minNewVolumeKm3{};
};

} // namespace derivean::magmatism
