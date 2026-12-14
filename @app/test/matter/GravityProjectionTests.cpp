#include "GravityPixels.hpp"
#include "GravityReport.hpp"
#include "SectionImage.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "gravity/fn/Gravity.hpp"
#include <limits>

namespace derivean::application::test::gravity {
namespace {
using engine::test::require;
constexpr SDL_Rect plain{0, 0, viewportWidth, viewportHeight};
constexpr SDL_Rect hidden{440, 0, viewportWidth, viewportHeight};
constexpr SDL_Rect vertical{880, 0, viewportWidth, viewportHeight};
constexpr SDL_Rect zero{0, 450, viewportWidth, viewportHeight};
constexpr SDL_Rect front{440, 450, viewportWidth, viewportHeight};
constexpr SDL_Rect skew{880, 450, viewportWidth, viewportHeight};

void checkRejections(const render::ThermalProjection& projection, const world::SectionReading& section,
                     const render::GravityProbe& probe, const render::OrthographicView& camera) {
    auto otherProjection = projection;
    otherProjection.fields = std::make_shared<const world::MaterialFields>(*projection.fields);
    auto otherSection = section;
    otherSection.fields = otherProjection.fields;
    const auto rejects = [&](const render::ThermalProjection& thermal, const world::SectionReading& cut, double scale) {
        return !render::projectGravitySurface(thermal, gravityLighting, camera, plain, probe, scale) &&
               !render::projectGravitySection(thermal, gravityLighting, cut, plain, probe, scale);
    };
    require(rejects(otherProjection, otherSection, 1),
            "gravity projection accepted another field object with the same revision");
    require(!render::projectGravitySection(projection, gravityLighting, otherSection, plain, probe, 1),
            "gravity projection accepted a foreign material section");
    require(rejects(projection, section, 0) && rejects(projection, section, -1) &&
                rejects(projection, section, std::numeric_limits<double>::infinity()),
            "gravity projection accepted a zero, negative or infinite arrow scale");
    auto offPlane = section;
    offPlane.plane.originMeters.coordinateZ += 1;
    require(!render::projectGravitySection(projection, gravityLighting, offPlane, plain, probe, 1),
            "gravity projection put a probe one metre off the plane into the section");
    require(!render::projectGravitySection(projection, gravityLighting, section, plain, probe, 1e15),
            "oversized section arrow escaped its panel");
    require(!render::readGravityProbe({}, probe.positionMeters), "unavailable field reported a reading");
}

void appendZero(SectionImage& image, const world::MatterView& matter, const world::SectionPlane& plane) {
    const auto empty = checked(world::makeMatterView({}, matter->fields->revision, matter->layout));
    const auto field = checked(simulation::gravity::assembleGravityField(empty->fields));
    const auto probe = checked(render::readGravityProbe(field, {}));
    require(probe.magnitudeMetersPerSecondSquared == 0 &&
                probe.sample.accelerationMetersPerSecondSquared == world::Vector3Double{},
            "empty committed field has nonzero acceleration");
    const auto section = checked(world::readSection(empty, plane));
    image.triangles.append_range(
        checked(render::projectGravitySection({empty->fields, {}}, gravityLighting, section, zero, probe, 1)));
}
} // namespace

void checkGravityControls(const world::MatterView& matter, const render::ThermalProjection& projection,
                          const world::SectionReading& section, const render::GravityProbe& probe,
                          double separationHalfMeters, double arrowScaleSecondsSquared) {
    const double metersPerPixel = separationHalfMeters / pixelsPerHalfSeparation;
    const double height = viewportHeight * metersPerPixel;
    const double width = viewportWidth * metersPerPixel;
    const render::OrthographicView camera{{}, {0, -4, 1}, {0, 0, 1}, height, 4 * separationHalfMeters};
    checkRejections(projection, section, probe, camera);

    SectionImage image;
    image.labels = "<rml><head></head><body></body></rml>";
    appendZero(image, matter, section.plane);
    image.surfaces.push_back(checked(render::projectThermalSurface(projection, gravityLighting, camera, plain)));
    image.surfaces.push_back(checked(
        render::projectGravitySurface(projection, gravityLighting, camera, hidden, probe, arrowScaleSecondsSquared)));
    require(image.surfaces.back().triangles.size() > image.surfaces.front().triangles.size(),
            "occlusion control submitted no diagnostic geometry");

    // A second probe below the negative X body tests the signs of positive X and Z in a vertical section.
    const auto below =
        checked(render::readGravityProbe(probe.field, {-separationHalfMeters, 0, -separationHalfMeters}));
    const auto& acceleration = below.sample.accelerationMetersPerSecondSquared;
    require(acceleration.coordinateX > 0 && acceleration.coordinateZ > acceleration.coordinateX,
            "vertical control requires gravity toward positive X and Z");
    const auto cut = checked(world::readSection(matter, {{-width / 2, 0, -height / 2}, {width, 0, 0}, {0, 0, height}}));
    image.triangles.append_range(checked(
        render::projectGravitySection(projection, gravityLighting, cut, vertical, below, arrowScaleSecondsSquared)));
    const render::OrthographicView frontView{{}, {0, -1, 0}, {0, 0, 1}, height, 4 * separationHalfMeters};
    image.surfaces.push_back(checked(
        render::projectGravitySurface(projection, gravityLighting, frontView, front, below, arrowScaleSecondsSquared)));

    // X is sheared by half of Y. Each vertical metre must subtract half a horizontal metre in the cut.
    const auto shear = checked(world::readSection(
        matter, {{-width / 2 - height / 4, -height / 2, 0}, {width, 0, 0}, {height / 2, height, 0}}));
    image.triangles.append_range(checked(
        render::projectGravitySection(projection, gravityLighting, shear, skew, probe, arrowScaleSecondsSquared)));
    image.verifyPixels = [&](SDL_Surface* pixels) {
        checkOcclusion(pixels, plain, hidden);
        checkArrow(pixels, zero, viewportWidth * 0.5, viewportHeight * 0.5, 0, 0);
        const double vectorScale = arrowScaleSecondsSquared / metersPerPixel;
        for (const auto viewport : {vertical, front}) {
            checkArrow(pixels, viewport, viewportWidth * 0.5 - pixelsPerHalfSeparation,
                       viewportHeight * 0.5 + pixelsPerHalfSeparation, vectorScale * acceleration.coordinateX,
                       -vectorScale * acceleration.coordinateZ);
        }
        const auto& original = probe.sample.accelerationMetersPerSecondSquared;
        checkArrow(pixels, skew, viewportWidth * 0.5 + pixelsPerHalfSeparation * 0.5,
                   viewportHeight * 0.5 - pixelsPerHalfSeparation,
                   vectorScale * (original.coordinateX - original.coordinateY * 0.5),
                   -vectorScale * original.coordinateY);
    };
    require(saveSectionImage(image, nullptr), "gravity controls failed to render");
}
} // namespace derivean::application::test::gravity
