#include "../../../@simulation/test/matter/ControlVolumes.hpp"
#include "GpuContractTests.hpp"
#include "globe/Readback.hpp"
#include "gravity/fn/Gravity.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <cstdio>
#include <format>
#include <limits>
#include <numbers>

namespace derivean::application::test {
namespace globe {
namespace {
using namespace engine::planetView;
namespace materialLaw = simulation::thermodynamics;
constexpr double radiusMeters = 10000;
constexpr SDL_Rect viewport{13, 11, 721, 721};
constexpr std::array horizontalMeters{0., 1200., 2400.};
constexpr std::array heightsMeters{-1200., 0., 300.};
constexpr std::array temperaturesKelvin{3206.33, 4000., 4800.};
constexpr std::array ironPercent{29.75, 30., 30.25};

double elevation(std::size_t index) {
    const double radial = radiusMeters + heightsMeters.at(index);
    return std::sqrt(radial * radial - horizontalMeters.at(index) * horizontalMeters.at(index));
}

world::MatterView basin(std::vector<State>& material) {
    // At Y=0 the three probe positions have radii 8800, 10000 and 10300 m.
    // The slope is linear across the middle probe. Prescribe temperature, pressure and mass fractions for the control.
    const std::array laws{materialLaw::ironLaw(), materialLaw::forsteriteLaw()};
    constexpr double pressurePascals = 50e9;
    simulation::test::ControlPoints points;
    const auto strip = [&](double left, double right, double first, double last, std::size_t index) {
        const double ironFraction = ironPercent.at(index) / 100;
        const std::array components{world::ComponentMass{materialLaw::ironComponent, ironFraction},
                                    world::ComponentMass{materialLaw::forsteriteComponent, 1 - ironFraction}};
        const auto specific = materialLaw::evaluateAtPressureAndTemperature(components, laws, pressurePascals,
                                                                            temperaturesKelvin.at(index));
        if (!specific) {
            throw std::runtime_error(specific.error().reason);
        }
        simulation::test::appendLayer(
            points, left, right - left,
            [](double) {
                return 7200.;
            },
            [&](double position) {
                return std::lerp(first, last, (position - left) / (right - left));
            },
            [&](world::MaterialVolume extent) {
                for (auto& vertex : extent.cornersMeters) {
                    vertex.coordinateY = 1000 * vertex.coordinateY - 500;
                }
                const double volumeCubicMeters = world::materialVolumeCubicMeters(extent);
                const double scale = volumeCubicMeters / specific->volumeCubicMeters;
                auto state = *specific;
                state.internalEnergyJoules *= scale;
                for (auto& phases : state.components) {
                    phases.solidMassKilograms *= scale;
                    phases.liquidMassKilograms *= scale;
                    phases.solidVolumeCubicMeters *= scale;
                    phases.liquidVolumeCubicMeters *= scale;
                }
                world::MaterialPointInput point{extent,
                                                {{components[0].component, components[0].kilograms * scale},
                                                 {components[1].component, components[1].kilograms * scale}},
                                                state.internalEnergyJoules,
                                                {}};
                material.push_back(std::move(state));
                return point;
            });
    };
    strip(-700, 700, elevation(0), elevation(0), 0);
    strip(700, 1100, elevation(0), elevation(1) - 40, 1);
    strip(1100, 1300, elevation(1) - 40, elevation(1) + 40, 1);
    strip(1300, 1700, elevation(1) + 40, elevation(2), 1);
    strip(1700, 3000, elevation(2), elevation(2), 2);
    const auto matter =
        checked(world::makeMatterView(points, 1, {{{-700, -500, 7200}, {3000, 500, 11000}}, 1000, 10000}));
    for (std::uint32_t point = 0; point < material.size(); ++point) {
        const auto properties = world::pointProperties(*matter->fields, point);
        material[point].volumeCubicMeters = properties.volumeCubicMeters;
        material[point].densityKilogramsPerCubicMeter = properties.densityKilogramsPerCubicMeter;
    }
    return matter;
}

void compareMeters(double actual, double expected) {
    // Includes trigonometry, inverse projection, exact ray intersection rounded to doubles and the final norm.
    constexpr double toleranceMeters = 64 * std::numeric_limits<double>::epsilon() * radiusMeters;
    require(std::abs(actual - expected) <= toleranceMeters,
            std::format("observed {} m, expected {} ± {} m", actual, expected, toleranceMeters));
}

Image capture(Graphics& graphics, const Source& source, const Projection& projection) {
    render::GlobeCache cache;
    return draw(graphics, checked(render::prepareGlobe(source, projection, viewport, nullptr, 1, cache)));
}

int column(const Camera& camera, std::size_t index) {
    return viewport.x + static_cast<int>(viewport.w * (0.5 + horizontalMeters.at(index) / camera.widthMeters));
}

void verifyBasin(Graphics& graphics) {
    std::vector<State> material;
    const auto matter = basin(material);
    const auto field = checked(simulation::gravity::assembleGravityField(matter->fields));
    const auto mechanics = checked(simulation::gravity::gravityMechanics(field));
    const engine::planetRun::MaterialColumn materialColumn{matter->fields, std::move(material)};
    const Source source{matter, materialColumn, mechanics, {{}, radiusMeters, matter->fields}};
    auto shifted = source;
    shifted.reference.radiusMeters += 200;

    View view{};
    view.longitudeRadians = -std::numbers::pi / 2;
    view.latitudeRadians = std::numbers::pi / 2;
    view.zoom = 3;
    const auto projection = checked(project(source, view, 1));
    const auto surface = capture(graphics, source, projection);
    compareImages(surface, capture(graphics, shifted, checked(project(shifted, view, 1))));
    std::array<double, 3> heights{};
    std::array<int, 3> blueChannels{};
    for (std::size_t index = 0; index < heights.size(); ++index) {
        const double horizontal = 0.5 + horizontalMeters.at(index) / projection.camera.widthMeters;
        const auto read = [&](const Source& inventory) {
            return checked(inspect(inventory, checked(pick(inventory, view, 1, horizontal, 0.5))));
        };
        const auto original = read(source);
        const auto changed = read(shifted);
        compareMeters(original.signedHeightMeters, heightsMeters.at(index));
        compareMeters(changed.signedHeightMeters, heightsMeters.at(index) - 200);
        compareMeters(original.positionMeters.coordinateZ, elevation(index));
        require(original.depthMeters == 0 && changed.depthMeters == 0 && original.material && changed.material &&
                    original.material->point == changed.material->point &&
                    original.positionMeters == changed.positionMeters && original.state &&
                    original.state->temperatureKelvin == temperaturesKelvin.at(index),
                "reference changed a surface hit, its material or depth");
        heights[index] = changed.signedHeightMeters;
        blueChannels[index] = pixel(surface, column(projection.camera, index), viewport.y + viewport.h / 2)[2];
    }
    compareMeters(heights.back() - heights.front(), 1500);
    require(blueChannels[0] > 70 && blueChannels[0] < blueChannels[1] && blueChannels[1] < blueChannels[2],
            "dry surface readings do not match the three visible temperatures");
    const auto vacuum = checked(inspect(source, Selection{{0, 0, 9400}}));
    compareMeters(vacuum.signedHeightMeters, -600);
    require(!vacuum.material && !vacuum.depthMeters && !vacuum.state, "material above the dry floor");

    view.selection = checked(pick(source, view, 1, 0.5, 0.5));
    view.section = checked(makeSection(source, view, 0));
    view.selection.reset();
    const auto cut = checked(project(source, view, 1));
    const auto image = capture(graphics, source, cut);
    compareImages(image, capture(graphics, shifted, checked(project(shifted, view, 1))));
    const auto row = [&](double height) {
        return viewport.y + static_cast<int>(viewport.h * (0.5 - height / cut.camera.heightMeters));
    };
    constexpr std::array colors{Color{28, 91, 188}, Color{242, 240, 224}, Color{202, 47, 27}};
    for (std::size_t index = 0; index < colors.size(); ++index) {
        const int across = column(cut.camera, index);
        comparePixel(image, across, row(elevation(index) - 80), colors[index]);
        comparePixel(image, across, row(elevation(index) + 80), {});
    }
    comparePixel(image, column(cut.camera, 0), row(9400), {});
    std::printf("Dry basin: -1200, 0, +300 m, shifted -1400, -200, +100 m. Surface and cut unchanged.\n");
}
} // namespace
} // namespace globe

bool verifyDryBasin(render::device::GraphicsDevice& graphics) try {
    globe::verifyBasin(graphics);
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "[dry-basin] %s\n", failure.what());
    return false;
}
} // namespace derivean::application::test
