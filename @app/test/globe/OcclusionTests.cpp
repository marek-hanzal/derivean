#include "../../../@simulation/test/matter/ControlVolumes.hpp"
#include "GpuContractTests.hpp"
#include "globe/Readback.hpp"
#include "hydrostatic-geometry/fn/HydrostaticGeometry.hpp"
#include <cstdio>
#include <format>
#include <numbers>

namespace derivean::application::test {
namespace globe {
namespace {
using namespace engine::planetView;

void checkInterior(Graphics& graphics) {
    // The S08 tessellation with four equal test volumes. Only the last tetrahedron
    // of each outer prism has an exposed face (docs/hydrostatic-geometry.md).
    constexpr std::array components{world::ComponentMass{0, 1e24}};
    const simulation::hydrostatic::GeometryLayer layer{components, 2.5e20, 1e28};
    const auto geometry =
        simulation::hydrostatic::buildHydrostaticGeometry(std::array{layer, layer, layer, layer}, 1, 0);
    if (!geometry) {
        throw std::runtime_error(geometry.error().reason);
    }
    const auto matter = checked(world::makeMatterView(geometry->points, 1, geometry->layout));
    std::vector<State> reference(geometry->points.size());
    for (auto& state : reference) {
        state.temperatureKelvin = 3206.33;
    }
    auto heated = reference;
    for (std::size_t point = 0; point < heated.size(); ++point) {
        if (geometry->layerByPoint[point] < 3 || (heated.size() - point) % 3 != 1) {
            heated[point].temperatureKelvin = 7000;
        }
    }
    const simulation::gravity::GravityMechanics mechanics{};
    const auto extent = 2.2 * geometry->maximumSurfaceRadiusMeters;
    Projection projection{};
    projection.fields = matter->fields;
    render::GlobeCache cache;
    const auto capture = [&](const auto& states) {
        const Source source{matter, states, mechanics, {{}, 1, matter->fields}};
        const auto surface = checked(render::prepareGlobe(source, projection, {0, 0, 721, 721}, nullptr, 1, cache));
        return draw(graphics, surface);
    };
    for (int step = 0; step < 16; ++step) {
        const double angle = std::numbers::pi * step / 16;
        projection.camera = {{}, {std::cos(angle), std::sin(angle), 0.17}, {}, {0, 0, 1}, extent, extent, 2 * extent};
        const auto first = capture(reference);
        comparePixel(first, 360, 360, {168, 124, 78});
        compareImages(first, capture(heated));
    }
}

void checkContact(Graphics& graphics, double shift, double upperBaseMeters) {
    auto layers = simulation::test::separatedLayers(true);
    std::vector<State> material;
    for (auto& layer : layers) {
        const bool upper = world::volumeCentroid(layer.extent).coordinateZ > 0.5;
        if (upper) {
            // Reflect the upper layer so its diagonal crosses the lower one.
            for (auto& vertex : layer.extent.cornersMeters) {
                vertex.coordinateX = 1 + shift - vertex.coordinateX;
                if (vertex.coordinateZ == 0.5) {
                    vertex.coordinateZ = upperBaseMeters;
                }
            }
        }
        State state{};
        state.temperatureKelvin = upper ? 3206.33 : 6000;
        material.push_back(std::move(state));
    }
    const auto matter = checked(world::makeMatterView(layers, 1, simulation::test::controlLayout));
    const simulation::gravity::GravityMechanics mechanics{};
    const Source source{matter, material, mechanics, {{}, 1, matter->fields}};
    render::GlobeCache cache;
    Projection projection{};
    projection.fields = matter->fields;
    projection.camera = {{0.5, 0.5, 0.5}, {0, 0, 1}, {1, 0, 0}, {0, 1, 0}, 2, 2, 3};
    const auto surface = checked(render::prepareGlobe(source, projection, {0, 0, 400, 400}, nullptr, 1, cache));
    const auto image = draw(graphics, surface);
    comparePixel(image, 250, 200, {168, 124, 78});
    require((pixel(image, 150, 200)[2] > 200) == (shift > 0), "partial contact changed the exposed lower surface");
    // In this view one square metre projects to one square clip unit. Only the two exposed areas may be submitted.
    double area = 0;
    for (std::size_t start = 0; start < surface.triangles.size(); start += 3) {
        const auto& first = surface.triangles[start].clipPosition;
        const auto& second = surface.triangles[start + 1].clipPosition;
        const auto& third = surface.triangles[start + 2].clipPosition;
        area += 0.5 * std::abs((second[0] - first[0]) * (third[1] - first[1]) -
                               (second[1] - first[1]) * (third[0] - first[0]));
    }
    // A one-spacing vacuum gap exposes both surfaces. D32 still selects the upper one for the image.
    // All projected areas in this control are binary fractions.
    const double expected = upperBaseMeters > 0.5 ? 2 : 1 + shift;
    require(area == expected, std::format("shift {} m, upper base {} m, projected area {} m², expected {} m²", shift,
                                          upperBaseMeters, area, expected));
}
} // namespace
} // namespace globe

bool verifyGlobeOcclusion(render::device::GraphicsDevice& graphics) try {
    globe::checkInterior(graphics);
    globe::checkContact(graphics, 0, 0.5);
    globe::checkContact(graphics, 0.5, 0.5);
    globe::checkContact(graphics, 0, std::nextafter(0.5, 1.0));
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "[globe-occlusion] %s\n", failure.what());
    return false;
}
} // namespace derivean::application::test
