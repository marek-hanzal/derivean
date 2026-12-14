#include "SectionReport.hpp"
#include "matter/ControlVolumes.hpp"
#include "section/fn/ProjectSection.hpp"
#include <limits>
#include <stdexcept>

namespace derivean::application::test {
using namespace simulation::test;

namespace {
void checkFieldProjection(world::SectionReading section, SDL_FRect viewport) {
    const auto& fields = *section.fields;
    const auto duplicate = fields;
    std::array colors{SDL_FColor{0, 0.5f, 1, 1}};
    const auto draw = [&] {
        return render::projectFieldSection(section, viewport, fields, colors);
    };
    const auto valid = draw().value();
    if (valid.size() != 3 || valid.front().color.g != 0.5f ||
        render::projectFieldSection(section, viewport, duplicate, colors) ||
        render::projectFieldSection(section, viewport, fields, {}) ||
        render::projectFieldSection(section, {}, fields, colors)) {
        throw std::runtime_error("field section must bind the exact inventory, point count and viewport");
    }
    colors.front().r = std::numeric_limits<float>::quiet_NaN();
    if (draw()) {
        throw std::runtime_error("field section accepted a nonfinite color");
    }
    colors.front().r = 0;
    colors.front().a = 0;
    if (draw()) {
        throw std::runtime_error("field section accepted a missing color on an exposed point");
    }
    colors.front().a = 1;
    section.patches.front().point = 1;
    if (draw()) {
        throw std::runtime_error("field section accepted an unknown point");
    }
}

void checkMovingProjection(const world::MaterialVolume& extent) {
    using world::MaterialFieldQuantity;
    ControlPoints points{{extent, {{1, 10}}, 100, {30, 40, 0}, {{MaterialFieldQuantity::momentumX, 0, {40, 0, 0}}}}};
    const SDL_FRect viewport{0, 0, 1, 1};
    const auto section = [](const ControlPoints& input) {
        const auto matter = world::makeMatterView(input, 1, controlLayout).value();
        return world::readSection(matter, frontSection(1, 0.125)).value();
    };
    checkFieldProjection(section(points), viewport);
    const std::array colors{SDL_FColor{0, 0.5f, 1, 1}};
    for (const auto quantity : {MaterialFieldQuantity::componentMass, MaterialFieldQuantity::internalEnergy}) {
        auto& gradient = points.front().fieldGradients.front();
        gradient = {quantity, quantity == MaterialFieldQuantity::componentMass ? 1u : 0u, {1, 0, 0}};
        const auto varying = section(points);
        if (render::projectFieldSection(varying, viewport, *varying.fields, colors)) {
            throw std::runtime_error("a nonuniform thermal field was painted as a single value");
        }
    }
}

} // namespace

void checkSectionProjection() {
    // Every component has the same color. Its projection must be independent
    // of the number of additions before conversion to a display channel.
    constexpr unsigned count = 138084;
    const world::MaterialVolume extent{{world::Vector3Double{}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    ControlPoints points{{extent, {}, 0, {}}};
    for (unsigned component = 0; component < count; ++component) {
        points.front().components.push_back({component, 1});
    }
    world::MatterView current;
    simulation::commitMatter(current, points, controlLayout).value();
    const auto full = world::readSection(current, frontSection(1, 0)).value();
    const std::vector<SDL_FColor> colors(count, {1, 1, 1, 1});
    const SDL_FRect viewport{0, 0, 1, 1};
    checkFieldProjection(full, viewport);
    checkMovingProjection(extent);
    const auto white = render::projectSection(full, viewport, colors).value();
    if (white.empty() || !std::ranges::all_of(white, [](const SDL_Vertex& vertex) {
            return vertex.color.r == 1 && vertex.color.g == 1 && vertex.color.b == 1;
        })) {
        throw std::runtime_error("uniform white mixture changed during section projection");
    }

    auto band = inclinedLayer();
    for (std::size_t index = 30; index < band.size(); ++index) {
        for (auto& corner : band[index].extent.cornersMeters) {
            corner.coordinateY = 1 - corner.coordinateY;
        }
    }
    simulation::commitMatter(current, band, controlLayout).value();
    const std::array palette{SDL_FColor{1, 0, 0, 1}, SDL_FColor{0, 1, 0, 1}};
    for (bool positive : {false, true}) {
        const auto section = world::readSection(current, {{1, 0, 0.4}, {1, 0, 0.25}, {0, 1, 0}, positive}).value();
        const auto projected = render::projectSection(section, viewport, palette).value();
        double red = 0;
        double green = 0;
        for (std::size_t index = 0; index < projected.size(); index += 3) {
            const auto first = projected[index].position;
            const auto second = projected.at(index + 1).position;
            const auto third = projected.at(index + 2).position;
            const double area =
                0.5 * std::abs((second.x - first.x) * (third.y - first.y) - (second.y - first.y) * (third.x - first.x));
            red += area * projected[index].color.r;
            green += area * projected[index].color.g;
        }
        // Projection rounds the unit viewport to binary32 before integration.
        if (std::abs(red - double(positive)) > 1e-6 || std::abs(green - double(!positive)) > 1e-6) {
            throw std::runtime_error("mirrored interface projected the wrong component");
        }
    }
}
} // namespace derivean::application::test
