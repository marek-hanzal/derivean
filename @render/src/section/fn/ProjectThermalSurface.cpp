#include "section/fn/ProjectThermalSurface.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "section/fn/OrthographicFrame.hpp"
#include "section/fn/ThermalBoundary.hpp"
#include "section/fn/ThermalColor.hpp"
#include "thermodynamic-graph/fn/UniformThermodynamicInput.hpp"
#include <limits>

namespace derivean::render {
std::expected<OpaqueSurface, std::string> projectThermalSurface(const ThermalProjection& projection,
                                                                const ThermalLighting& lighting,
                                                                const OrthographicView& view, SDL_Rect viewport,
                                                                ThermalBoundary* retainedBoundary) {
    if (!projection.fields || projection.fields->extents.size() != projection.blackbodyRadiances.size()) {
        return std::unexpected("thermal projection needs one radiance per committed volume");
    }
    if (simulation::thermal::hasThermodynamicFieldGradients(projection.fields->fieldGradients)) {
        return std::unexpected("Thermal surface requires uniform component and internal energy densities");
    }
    const auto frame = orthographicFrame(view, viewport);
    if (!frame) {
        return std::unexpected(frame.error());
    }
    const auto& [towardCamera, horizontal, vertical, depth] = *frame;
    if (projection.blackbodyRadiances.empty()) {
        if (const auto incidence = thermalIncidenceCosine(lighting, towardCamera); !incidence) {
            return std::unexpected(incidence.error());
        }
    }
    ThermalBoundary temporary;
    auto& boundary = retainedBoundary ? *retainedBoundary : temporary;
    if (boundary.fields != projection.fields) {
        boundary = thermalBoundary(projection.fields);
    }
    OpaqueSurface surface{viewport, {}};
    surface.triangles.reserve(3 * boundary.triangles.size());
    for (const auto& face : boundary.triangles) {
        const auto outward = face.outward;
        if (world::computeDotProduct(outward, towardCamera) <= 0) {
            continue;
        }
        const auto color = thermalColor(projection.blackbodyRadiances[face.point], lighting, outward);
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
    return surface;
}
} // namespace derivean::render
