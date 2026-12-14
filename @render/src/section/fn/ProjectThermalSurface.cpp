#include "section/fn/ProjectThermalSurface.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "section/fn/ThermalColor.hpp"
#include <limits>

namespace derivean::render {
std::expected<OpaqueSurface, std::string> projectThermalSurface(const ThermalProjection& projection,
                                                                const ThermalLighting& lighting,
                                                                const OrthographicView& view, SDL_Rect viewport) {
    if (!projection.fields || projection.fields->extents.size() != projection.blackbodyRadiances.size()) {
        return std::unexpected("thermal projection needs one radiance per committed volume");
    }
    const auto towardCamera = world::normalizeVector(view.towardCamera);
    const auto right = world::normalizeVector(world::orientedAreaVector(view.up, view.towardCamera));
    const auto up = world::computeCrossProduct(towardCamera, right);
    if (!world::finitePosition(view.centerMeters) || !world::finitePosition(up) ||
        !(world::computeVectorLength(up) > 0) || viewport.w <= 0 || viewport.h <= 0 || !(view.heightMeters > 0) ||
        !std::isfinite(view.heightMeters) || !(view.depthMeters > 0) || !std::isfinite(view.depthMeters)) {
        return std::unexpected("expected an orthographic frame with independent axes and finite positive dimensions");
    }
    if (projection.blackbodyRadiances.empty()) {
        if (const auto incidence = thermalIncidenceCosine(lighting, towardCamera); !incidence) {
            return std::unexpected(incidence.error());
        }
    }
    const auto horizontal = world::scaleVector(right, (2.0 * viewport.h / viewport.w) / view.heightMeters);
    const auto vertical = world::scaleVector(up, 2 / view.heightMeters);
    const auto depth = world::scaleVector(towardCamera, 1 / view.depthMeters);

    OpaqueSurface surface{viewport, {}};
    for (std::size_t point = 0; point < projection.blackbodyRadiances.size(); ++point) {
        const auto& volume = projection.fields->extents[point];
        for (const auto& face : world::volumePlanes(volume)) {
            const auto outward = world::scaleVector(face.inward, -1.0);
            if (world::computeDotProduct(outward, towardCamera) <= 0) {
                continue;
            }
            const auto color = thermalColor(projection.blackbodyRadiances[point], lighting, outward);
            if (!color) {
                return std::unexpected(color.error());
            }
            for (const auto& corner : face.cornersMeters) {
                const auto relative = world::subtractVectors(corner, view.centerMeters);
                const double across = world::computeDotProduct(relative, horizontal);
                const double above = world::computeDotProduct(relative, vertical);
                const double distance = 0.5 - world::computeDotProduct(relative, depth);
                constexpr double limit = std::numeric_limits<float>::max();
                if (!(std::abs(across) <= limit && std::abs(above) <= limit && std::abs(distance) <= limit)) {
                    return std::unexpected("surface position outside representable clip coordinates");
                }
                surface.triangles.push_back(
                    {{static_cast<float>(across), static_cast<float>(above), static_cast<float>(distance)}, *color});
            }
        }
    }
    return surface;
}
} // namespace derivean::render
