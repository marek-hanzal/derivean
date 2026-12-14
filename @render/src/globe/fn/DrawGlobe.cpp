#include "globe/fn/DrawGlobe.hpp"

#include "planet-view/schema/Projection.hpp"
#include "planet-view/schema/Source.hpp"
#include "section/fn/ProjectThermalSurface.hpp"
#include "section/fn/ThermalColor.hpp"
#include "sky/constant/ReflectionExposure.hpp"
#include "sky/fn/ProjectStar.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::render {
namespace {
using namespace engine::planetView;

std::expected<OpaqueSurface, std::string> projectCut(const Projection& projection, SDL_Rect viewport) {
    if (projection.valuesByPoint.size() != projection.fields->extents.size()) {
        return std::unexpected("missing field values for planet section");
    }
    std::vector<SDL_FColor> colors;
    colors.reserve(projection.valuesByPoint.size());
    for (double value : projection.valuesByPoint) {
        colors.push_back(sectionColor(projection.scale, value));
    }
    // Project in unit coordinates. SDL sets the drawable viewport and scissor in the opaque pass.
    const auto triangles = projectFieldSection(*projection.section, {0, 0, 1, 1}, *projection.fields, colors);
    if (!triangles) {
        return std::unexpected(triangles.error());
    }
    OpaqueSurface cut{viewport, {}};
    cut.triangles.reserve(triangles->size());
    for (const auto& vertex : *triangles) {
        cut.triangles.push_back({{2 * vertex.position.x - 1, 1 - 2 * vertex.position.y, 0.5f}, vertex.color});
    }
    return cut;
}

bool sameTemperatures(const Source& source, const GlobeCache& cache) {
    return cache.projection.fields == source.matter->fields &&
           std::ranges::equal(source.material, cache.temperaturesKelvin, [](const auto& state, double temperature) {
               return state.purpose == simulation::thermodynamics::EvaluationPurpose::occupiedVolume &&
                      state.temperatureKelvin == temperature;
           });
}

std::expected<OpaqueSurface, std::string> projectGlobe(const Source& source, const Camera& camera, SDL_Rect viewport,
                                                       const engine::planetaryLight::PlanetaryLight* daylight,
                                                       GlobeCache& cache) {
    if (!sameTemperatures(source, cache)) {
        auto projection = projectTemperatures(source.matter->fields, source.material);
        if (!projection) {
            return std::unexpected(projection.error());
        }
        cache.temperaturesKelvin.clear();
        cache.temperaturesKelvin.reserve(source.material.size());
        for (const auto& state : source.material) {
            cache.temperaturesKelvin.push_back(state.temperatureKelvin);
        }
        cache.projection = std::move(*projection);
    }
    // S08 camera response and grey surface assumption, docs/seeded-display.md.
    const ThermalLighting lighting{0.5, daylight ? daylight->irradianceWattsPerSquareMeter : 0,
                                   daylight ? daylight->towardStar : camera.towardCamera, 100000,
                                   stellarReflectionExposure};
    const OrthographicView view{camera.centerMeters, camera.towardCamera, camera.up, camera.heightMeters,
                                camera.depthMeters};
    auto surface = projectThermalSurface(cache.projection, lighting, view, viewport, &cache.boundary);
    if (surface && daylight) {
        if (const auto star = appendStar(*surface, camera, *daylight); !star) {
            return std::unexpected(star.error());
        }
    }
    return surface;
}

void markSelection(OpaqueSurface& surface, world::SectionCoordinate marker, float pixelDensity) {
    // The CPU projection withholds hidden sites. Draw a two-tone open ring in front of the visible site.
    const double centerAcross = 2 * marker.horizontal - 1;
    const double centerAbove = 1 - 2 * marker.vertical;
    const double horizontalScale = 2.0 * pixelDensity / surface.viewport.w;
    const double verticalScale = 2.0 * pixelDensity / surface.viewport.h;
    constexpr int segments = 48;
    const auto ring = [&](double inner, double outer, SDL_FColor color) {
        const auto vertex = [&](int step, double radius) {
            const double angle = 2 * std::numbers::pi * step / segments;
            const auto across = static_cast<float>(centerAcross + horizontalScale * radius * std::cos(angle));
            const auto above = static_cast<float>(centerAbove + verticalScale * radius * std::sin(angle));
            return OpaqueVertex{{across, above, 0}, color};
        };
        for (int step = 0; step < segments; ++step) {
            const auto first = vertex(step, inner);
            const auto last = vertex(step + 1, outer);
            surface.triangles.insert(surface.triangles.end(),
                                     {first, vertex(step, outer), last, first, last, vertex(step + 1, inner)});
        }
    };
    ring(5, 10, {0.03f, 0.05f, 0.08f, 1});
    ring(6.5, 8.5, {1, 1, 1, 1});
}
} // namespace

SDL_FColor sectionColor(const engine::planetView::Scale& scale, double value) {
    if (!(scale.maximum > scale.minimum) || !std::isfinite(value) || !std::isfinite(scale.minimum) ||
        !std::isfinite(scale.maximum)) {
        return {}; // Invalid, rejected for occupied patches by projectFieldSection.
    }
    // S08 iron and pressure palettes. Iron enhances small deviations from the initial bulk fraction.
    const double fraction = std::clamp(2 * (value - scale.minimum) / (scale.maximum - scale.minimum) - 1, -1.0, 1.0);
    const bool iron = scale.layer == engine::planetView::Layer::iron;
    const double weight = iron ? std::sqrt(std::abs(fraction)) : std::abs(fraction);
    const auto channel = [&](double low, double midpoint, double high) {
        return static_cast<float>(std::lerp(midpoint, fraction < 0 ? low : high, weight) / 255);
    };
    if (iron) {
        return {channel(28, 242, 202), channel(91, 240, 47), channel(188, 224, 27), 1};
    }
    return {channel(43, 39, 242), channel(27, 154, 242), channel(85, 165, 136), 1};
}

std::expected<OpaqueSurface, std::string> prepareGlobe(const engine::planetView::Source& source,
                                                       const engine::planetView::Projection& projection,
                                                       SDL_Rect viewport,
                                                       const engine::planetaryLight::PlanetaryLight* daylight,
                                                       float pixelDensity, GlobeCache& cache) {
    if (!source.matter || !projection.fields || projection.fields != source.matter->fields) {
        return std::unexpected("globe projection requires the same committed inventory as the source");
    }
    if (viewport.w <= 0 || viewport.h <= 0 || !(pixelDensity > 0) || !std::isfinite(pixelDensity)) {
        return std::unexpected("invalid planet viewport or pixel density");
    }
    auto surface = projection.section ? projectCut(projection, viewport)
                                      : projectGlobe(source, projection.camera, viewport, daylight, cache);
    if (surface && projection.marker) {
        markSelection(*surface, *projection.marker, pixelDensity);
    }
    return surface;
}
} // namespace derivean::render
