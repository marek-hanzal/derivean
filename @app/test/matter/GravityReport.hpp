#pragma once
#include "ThermalViews.hpp"
#include "matter-section/fn/ReadSection.hpp"
#include "section/fn/ProjectGravity.hpp"
#include <array>
#include <stdexcept>

namespace derivean::application::test {
[[nodiscard]] bool saveGravityCycle(const char* destination);

namespace gravity {
struct Panel {
    render::GravityProbe probe;
    double massPerBodyKilograms;
    double temperatureKelvin;
    std::size_t volumesPerBody;
};

// A fixed, brighter test light reveals the Fe facets against the emission at 2100 K.
inline constexpr render::ThermalLighting gravityLighting{sampleLighting.emissivity, 2400, sampleLighting.towardLight,
                                                         sampleLighting.halfResponseWattsPerSquareMeterSteradian};
inline constexpr int surfaceLeft = 454;
inline constexpr int sectionLeft = 918;
inline constexpr int viewportWidth = 420;
inline constexpr int viewportHeight = 336;
inline constexpr int pixelsPerHalfSeparation = 100;

inline constexpr int rowTop(std::size_t index) {
    return 156 + static_cast<int>(index) * 340;
}

template <typename Result> Result checked(std::expected<Result, std::string> result) {
    if (!result) {
        throw std::runtime_error(result.error());
    }
    return std::move(*result);
}

[[nodiscard]] std::string gravityLabels(const std::array<Panel, 2>& panels, double separationHalfMeters);
void checkGravityPixels(SDL_Surface* pixels, const std::array<Panel, 2>& panels, double separationHalfMeters,
                        double arrowScaleSecondsSquared);
void checkGravityControls(const world::MatterView& matter, const render::ThermalProjection& projection,
                          const world::SectionReading& section, const render::GravityProbe& probe,
                          double separationHalfMeters, double arrowScaleSecondsSquared);
} // namespace gravity
} // namespace derivean::application::test
