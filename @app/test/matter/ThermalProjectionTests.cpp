#include "SectionImage.hpp"
#include "ThermalViews.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "matter/ControlVolumes.hpp"
#include "section/fn/ProjectThermalSurface.hpp"
#include "section/fn/ThermalColor.hpp"
#include <limits>

namespace derivean::application::test {
namespace {
using engine::test::require;
using simulation::material::blackbodyRadiance;

void checkEmptyGeometry(const world::MatterView& matter, const render::ThermalProjection& projection) {
    constexpr SDL_FRect rectangle{0, 0, 300, 300};
    const auto gap = world::readSection(matter, {{0, 0, 0.5}, {1, 0, 0}, {0, 1, 0}}).value();
    const auto empty = world::makeMatterView({}, 1, simulation::test::controlLayout).value();
    const render::ThermalProjection vacant{empty->fields, {}};
    const auto cut = render::projectThermalSection(projection, sampleLighting, gap, rectangle);
    const auto surface = render::projectThermalSurface(vacant, sampleLighting, obliqueView, {0, 0, 300, 300});
    require(gap.patches.empty() && cut && cut->empty() && surface && surface->triangles.empty(),
            "a valid gap and an empty inventory must produce empty geometry");

    auto badLighting = sampleLighting;
    badLighting.emissivity = -0.5;
    const auto invalidCut = render::projectThermalSection(projection, badLighting, gap, rectangle);
    badLighting = sampleLighting;
    badLighting.towardLight = {};
    const auto invalidSurface = render::projectThermalSurface(vacant, badLighting, obliqueView, {0, 0, 300, 300});
    auto invalidPlane = gap;
    invalidPlane.plane.verticalSpanMeters = invalidPlane.plane.horizontalSpanMeters;
    const auto parallel = render::projectThermalSection(projection, sampleLighting, invalidPlane, rectangle);
    invalidPlane.plane.verticalSpanMeters.coordinateY = std::numeric_limits<double>::infinity();
    const auto nonfinite = render::projectThermalSection(projection, sampleLighting, invalidPlane, rectangle);
    require(!invalidCut && !invalidSurface && !parallel && !nonfinite,
            std::format("empty geometry accepted invalid inputs: emissivity -0.5 {}, zero light direction {}, "
                        "parallel spans {}, infinite span {}",
                        invalidCut.has_value(), invalidSurface.has_value(), parallel.has_value(),
                        nonfinite.has_value()));
}

void checkRadiance() {
    // Independent 1 nm references, docs/thermal-rendering.md. Compare to the nearest 8-bit channel.
    const auto melt = blackbodyRadiance(1811).value();
    const auto checkColor = [&](double emissivity, world::Vector3Double outward, int red, int green, int blue) {
        auto lighting = sampleLighting;
        lighting.emissivity = emissivity;
        const auto color = render::thermalColor(melt, lighting, outward).value();
        const auto description = std::format("1811 K, emissivity {}, normal ({},{},{})", emissivity,
                                             outward.coordinateX, outward.coordinateY, outward.coordinateZ);
        engine::test::compare(color.r * 255, red, description + " red", 0.5);
        engine::test::compare(color.g * 255, green, description + " green", 0.5);
        engine::test::compare(color.b * 255, blue, description + " blue", 0.5);
    };
    checkColor(0.37, {0, -1, 0}, 166, 108, 83);
    checkColor(0.37, {1, 0, 0}, 154, 74, 0);
    checkColor(0.2, {1, 0, 0}, 125, 59, 0);
    checkColor(0.8, {1, 0, 0}, 189, 92, 0);
    checkColor(0, {1, 0, 0}, 0, 0, 0);
    auto dark = sampleLighting;
    dark.irradianceWattsPerSquareMeter = 0;
    const auto emission = render::thermalColor(melt, dark, {0, -1, 0}).value();
    engine::test::compare(emission.r * 255, 154, "1811 K without illumination, red", 0.5);
    engine::test::compare(emission.g * 255, 74, "1811 K without illumination, green", 0.5);
    for (double invalid : {-0.01, 1.01, std::numeric_limits<double>::quiet_NaN()}) {
        dark.emissivity = invalid;
        require(!render::thermalColor(melt, dark, {0, -1, 0}), "invalid emissivity was accepted");
    }
    auto invalid = sampleLighting;
    invalid.halfResponseWattsPerSquareMeterSteradian = 0;
    require(!render::thermalColor(melt, invalid, {1, 0, 0}), "zero response was accepted");
    require(!render::thermalColor(melt, sampleLighting, {}), "missing normal was accepted");
}
} // namespace

void checkThermalProjection() {
    checkRadiance();
    using namespace simulation::test;
    // Optical inputs only. No thermodynamic state or cycle inferred from the S01 control's energies.
    const auto matter = world::makeMatterView(separatedLayers(), 1, controlLayout).value();
    const auto duplicate = world::makeMatterView(separatedLayers(), 1, controlLayout).value();
    const auto section = world::readSection(matter, frontSection(1, 0.5)).value();
    const auto foreign = world::readSection(duplicate, section.plane).value();
    render::ThermalProjection projection{matter->fields, {}};
    for (const auto& extent : matter->fields->extents) {
        const double temperature = world::volumeCentroid(extent).coordinateZ > 0.5 ? 1300 : 2400;
        projection.blackbodyRadiances.push_back(blackbodyRadiance(temperature).value());
    }
    checkEmptyGeometry(matter, projection);
    constexpr SDL_FRect rectangle{80, 500, 300, 300};
    require(!render::projectThermalSection(projection, sampleLighting, foreign, rectangle),
            "equal revision number accepted for a different field object");
    require(!render::projectTemperatures({}), "missing thermal reading accepted");
    auto invalid = obliqueView;
    invalid.up = invalid.towardCamera;
    require(!render::projectThermalSurface(projection, sampleLighting, invalid, {0, 0, 300, 300}),
            "parallel camera axes accepted");

    SectionImage image;
    image.labels = "<rml><head></head><body></body></rml>";
    image.triangles = render::projectThermalSection(projection, sampleLighting, section, rectangle).value();
    image.surfaces.push_back(
        render::projectThermalSurface(projection, sampleLighting, obliqueView, {30, 40, 400, 320}).value());
    image.witnesses = {{185, 298, 245, 155, 69}, {319, 285, 245, 153, 62}, {319, 142, 11, 1, 0},
                       {185, 155, 100, 99, 99},  {173, 536, 100, 99, 99},  {173, 650, 12, 16, 21},
                       {173, 765, 245, 155, 69}};
    for (int left : {520, 960}) {
        auto top =
            render::projectThermalSurface(projection, sampleLighting, overheadView, {left, 40, 320, 320}).value();
        if (left == 960) {
            // Reverse draw order. A painter's algorithm now leaves the hot rear layer on top.
            std::ranges::reverse(top.triangles);
        }
        image.surfaces.push_back(std::move(top));
        for (int column : {10, 160, 310}) {
            for (int row : {10, 160, 310}) {
                image.witnesses.push_back({left + column, 40 + row, 100, 99, 99});
            }
        }
    }
    require(saveSectionImage(image, nullptr), "opaque surface calibration failed");
}
} // namespace derivean::application::test
