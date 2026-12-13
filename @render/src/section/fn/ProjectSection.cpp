#include "section/fn/ProjectSection.hpp"
#include "matter/fn/MaterialFields.hpp"

namespace derivean::render {
std::expected<std::vector<SDL_Vertex>, std::string> projectSection(const world::SectionReading& section,
                                                                   SDL_FRect viewport,
                                                                   std::span<const SDL_FColor> colors) {
    if (!section.fields || !(viewport.w > 0 && viewport.h > 0)) {
        return std::unexpected("section projection requires a committed reading and positive dimensions");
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
        // Each convex patch is in section coordinates. No sampling or grid rescaling of the matter.
        for (std::size_t corner = 2; corner < patch.polygon.size(); ++corner) {
            for (const auto vertex : {patch.polygon.front(), patch.polygon[corner - 1], patch.polygon[corner]}) {
                const auto horizontal = static_cast<float>(viewport.x + viewport.w * vertex.horizontal);
                const auto vertical = static_cast<float>(viewport.y + viewport.h * (1 - vertex.vertical));
                vertices.push_back({{horizontal, vertical}, tint, {}});
            }
        }
    }
    return vertices;
}
} // namespace derivean::render
