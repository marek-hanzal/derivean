#pragma once

#include "sphere/type/SpherePlanet.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace derivean::app {

enum class GeologyLandmarkKind : uint8_t {
    Peak = 0,
    Volcano,
    Rift,
    River,
    Lake,
    Arch,
    Coast,
};

struct GeologyLandmark {
    GeologyLandmarkKind kind{GeologyLandmarkKind::Peak};
    derivean::sim::Vec3 center{};
    std::string badge;
    std::string pinLabel;
    std::string detail;
};

struct GlobalGeologyDigest {
    uint64_t seed{};
    double ageMa{};
    float oceanPct{};
    float peakElevM{};
    float deepestM{};
    int volcanicCells{};
    int lakeCells{};
    std::vector<GeologyLandmark> landmarks;
};

// Scans the evolved icosahedral SpherePlanet once to discover notable geological landmarks
// (highest summit, volcanic arc, rift/basin, river canyon, highland lake, natural sandstone arch).
[[nodiscard]] GlobalGeologyDigest analyzeGlobalGeology(const derivean::sim::SpherePlanet& planet);

[[nodiscard]] const char* geologyLandmarkBadgeClass(GeologyLandmarkKind kind);
[[nodiscard]] const char* geologyLandmarkPinClass(GeologyLandmarkKind kind);

} // namespace derivean::app
