#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "section/fn/ProjectThermalSurface.hpp"
#include "section/fn/ThermalColor.hpp"
#include "thermodynamic-graph/fn/UniformThermodynamicInput.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>

namespace derivean::render {
namespace {
bool validViewport(SDL_FRect viewport) {
    return viewport.w > 0 && viewport.h > 0 && std::isfinite(viewport.x) && std::isfinite(viewport.y) &&
           std::isfinite(viewport.x + viewport.w) && std::isfinite(viewport.y + viewport.h);
}

void appendPatch(std::vector<SDL_Vertex>& vertices, const world::SectionPatch& patch, SDL_FRect viewport,
                 SDL_FColor color) {
    // Each convex patch is in section coordinates. No sampling or grid rescaling of the matter.
    for (std::size_t corner = 2; corner < patch.polygon.size(); ++corner) {
        for (const auto vertex : {patch.polygon.front(), patch.polygon[corner - 1], patch.polygon[corner]}) {
            const auto horizontal = static_cast<float>(viewport.x + viewport.w * vertex.horizontal);
            const auto vertical = static_cast<float>(viewport.y + viewport.h * (1 - vertex.vertical));
            vertices.push_back({{horizontal, vertical}, color, {}});
        }
    }
}
} // namespace

std::expected<std::vector<SDL_Vertex>, std::string> projectThermalSection(const ThermalProjection& projection,
                                                                          const ThermalLighting& lighting,
                                                                          const world::SectionReading& section,
                                                                          SDL_FRect viewport) {
    if (!section.fields || projection.fields != section.fields ||
        projection.blackbodyRadiances.size() != section.fields->extents.size()) {
        return std::unexpected("thermal section must use the exact projected fields");
    }
    if (!validViewport(viewport)) {
        return std::unexpected("thermal section requires a finite viewport with positive dimensions");
    }
    if (simulation::thermal::hasThermodynamicFieldGradients(section.fields->fieldGradients)) {
        return std::unexpected("Thermal section requires uniform component and internal energy densities");
    }
    const auto& plane = section.plane;
    const auto normal = world::orientedAreaVector(plane.horizontalSpanMeters, plane.verticalSpanMeters);
    const auto outward = plane.positiveNormalSide ? world::scaleVector(normal, -1) : normal;
    if (section.patches.empty()) {
        if (const auto incidence = thermalIncidenceCosine(lighting, outward); !incidence) {
            return std::unexpected(incidence.error());
        }
    }
    std::vector<SDL_Vertex> vertices;
    for (const auto& patch : section.patches) {
        if (patch.point >= projection.blackbodyRadiances.size()) {
            return std::unexpected("unknown material point on thermal section");
        }
        const auto color = thermalColor(projection.blackbodyRadiances[patch.point], lighting, outward);
        if (!color) {
            return std::unexpected(color.error());
        }
        appendPatch(vertices, patch, viewport, *color);
    }
    return vertices;
}

std::expected<std::vector<SDL_Vertex>, std::string> projectSection(const world::SectionReading& section,
                                                                   SDL_FRect viewport,
                                                                   std::span<const SDL_FColor> colors) {
    if (!section.fields || !(viewport.w > 0 && viewport.h > 0)) {
        return std::unexpected("section projection requires a committed reading and positive dimensions");
    }
    if (std::ranges::contains(section.fields->fieldGradients, world::MaterialFieldQuantity::componentMass,
                              &world::MaterialFieldGradient::quantity)) {
        return std::unexpected("Diagnostic section colors require uniform component densities");
    }
    std::vector<SDL_Vertex> vertices;
    for (const auto& patch : section.patches) {
        const double mass = world::pointProperties(*section.fields, patch.point).massKilograms;
        double red = 0, green = 0, blue = 0;
        for (const auto& component : world::pointComponents(*section.fields, patch.point)) {
            if (component.component >= colors.size()) {
                return std::unexpected("missing diagnostic color for component " + std::to_string(component.component));
            }
            const auto color = colors[component.component];
            const double weight = component.kilograms / mass;
            red += color.r * weight;
            green += color.g * weight;
            blue += color.b * weight;
        }
        const SDL_FColor tint{static_cast<float>(red), static_cast<float>(green), static_cast<float>(blue), 1};
        appendPatch(vertices, patch, viewport, tint);
    }
    return vertices;
}

std::expected<std::vector<SDL_Vertex>, std::string> projectFieldSection(const world::SectionReading& section,
                                                                        SDL_FRect viewport,
                                                                        const world::MaterialFields& fields,
                                                                        std::span<const SDL_FColor> colorsByPoint) {
    if (section.fields.get() != &fields || colorsByPoint.size() != fields.extents.size()) {
        return std::unexpected("field section needs one color per point of the same committed fields");
    }
    if (world::hasMaterialFieldGradients(fields)) {
        return std::unexpected("Legacy field section colors require homogeneous material fields");
    }
    if (!validViewport(viewport)) {
        return std::unexpected("field section requires a finite viewport with positive dimensions");
    }
    std::vector<SDL_Vertex> vertices;
    for (const auto& patch : section.patches) {
        if (patch.point >= colorsByPoint.size()) {
            return std::unexpected("unknown material point on field section");
        }
        const auto color = colorsByPoint[patch.point];
        if (!(color.r >= 0 && color.r <= 1 && color.g >= 0 && color.g <= 1 && color.b >= 0 && color.b <= 1 &&
              color.a == 1)) {
            return std::unexpected("expected opaque field color in [0,1] at point " + std::to_string(patch.point));
        }
        appendPatch(vertices, patch, viewport, color);
    }
    return vertices;
}
} // namespace derivean::render
