#pragma once

#include "geometry/type/Vec3.hpp"
#include "seismology/type/GeoEvents.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <unordered_map>
#include <vector>

namespace derivean::volcanism {

struct VolcanicAshPuff {
    geometry::Vec3 unitDir;
    double altitudeM{};
    double sigmaM{}; // horizontal Gaussian standard deviation
    double massKg{};
    uint64_t source{};
    uint8_t grain{};
};

inline constexpr size_t VolcanicFallLevels = 11;
inline constexpr size_t VolcanicFallPageWidth = 8;

struct VolcanicFallPage {
    std::array<double, VolcanicFallPageWidth * VolcanicFallPageWidth> doseKgM2{};
};

struct VolcanicFallLevel {
    std::unordered_map<uint64_t, std::shared_ptr<VolcanicFallPage>> pages;
};

struct VolcanicAir {
    double datumM{}; // altitude of the weather grid's datum above the spherical datum
    std::vector<seismology::GeoEvent> sources; // erupting sources at the most recent weather step
    std::vector<VolcanicAshPuff> puffs;
    // Settled mass accumulates once in a sparse grid matched to the cloud footprint. Snapshots
    // share pages. Further runs edit only the pages on which ash actually lands.
    std::array<std::shared_ptr<VolcanicFallLevel>, VolcanicFallLevels> fall;
    std::vector<double> gridOpticalDepth; // spectral-cell mean vertical optical depth
    double emittedKg{};
    double fallenKg{};
    uint64_t fallRevision{};
};

struct VolcanicCloud {
    geometry::Vec3 unitDir;
    double altitudeM{};
    double radiusM{};
    double thicknessM{};
    double opticalDepth{};
    uint64_t source{};
};

struct VolcanicAirSample {
    double opticalDepth{};
    double ashKgM3{};
};

struct VolcanicEffects {
    double temperatureDeltaK{};
    double humidityDelta{};
    double cloudDelta{};
};

} // namespace derivean::volcanism
