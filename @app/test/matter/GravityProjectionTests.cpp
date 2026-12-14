#include "GravityPixels.hpp"
#include "GravityReport.hpp"
#include "SectionImage.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "gravity/fn/Gravity.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <limits>
#include <span>
#include <utility>

namespace derivean::application::test::gravity {
namespace {
using engine::test::require;
constexpr SDL_Rect plain{0, 0, viewportWidth, viewportHeight};
constexpr SDL_Rect hidden{440, 0, viewportWidth, viewportHeight};
constexpr SDL_Rect vertical{880, 0, viewportWidth, viewportHeight};
constexpr SDL_Rect zero{0, 450, viewportWidth, viewportHeight};
constexpr SDL_Rect front{440, 450, viewportWidth, viewportHeight};
constexpr SDL_Rect skew{880, 450, viewportWidth, viewportHeight};

// SDL viewport rows grow downward. Check the real projected triangles even when culling is disabled.
void checkWinding(std::size_t count, const auto& pixelAt) {
    require(count == 81, "expected shaft, head and 24 marker triangles");
    for (std::size_t index = 0; index < count; index += 3) {
        const auto [firstColumn, firstRow] = pixelAt(index);
        const auto [secondColumn, secondRow] = pixelAt(index + 1);
        const auto [thirdColumn, thirdRow] = pixelAt(index + 2);
        const double twiceArea =
            (secondColumn - firstColumn) * (thirdRow - firstRow) - (secondRow - firstRow) * (thirdColumn - firstColumn);
        if (!(twiceArea > 0)) {
            throw std::runtime_error(
                std::format("gravity triangle {} has signed area {} px², expected positive", index / 3, twiceArea / 2));
        }
    }
}

void checkTranslatedSection(const world::MatterView& matter, const render::ThermalProjection& projection,
                            const simulation::gravity::GravityView& field) {
    constexpr world::SectionPlane plane{{1e6, 1e6, 1e6}, {10, 10, 0}, {0, 10, 10}};
    const auto section = checked(world::readSection(matter, plane));
    const auto project = [&](const world::SectionReading& reading, world::Vector3Double position) {
        const auto probe = checked(render::readGravityProbe(field, position));
        return render::projectGravitySection(projection, gravityLighting, reading, plain, probe, 1);
    };
    const auto position = world::sectionPosition(plane, {0.53, 0.53});
    const auto normal = world::normalizeVector({1, -1, 1});
    for (double distanceMeters : {-1e-5, 1e-5}) {
        const auto shifted = world::addVectors(position, world::scaleVector(normal, distanceMeters));
        require(!project(section, shifted),
                std::format("accepted a probe {} m off the tilted section", distanceMeters));
    }
    // A large translation along the plane cannot mask an error in the normal coordinate.
    constexpr world::SectionPlane horizontal{{1e6, 1e6, 0}, {10, 0, 0}, {0, 10, 0}};
    const auto level = checked(world::readSection(matter, horizontal));
    require(project(level, {1e6 + 5, 1e6 + 5, 0}).has_value(),
            "rejected the center of the translated horizontal section");
    require(!project(level, {1e6 + 5, 1e6 + 5, 1e-11}), "tangential translation hid a 1e-11 m normal offset");
    const auto tilted = project(section, position);
    const auto residual = world::computeDotProduct(normal, world::subtractVectors(position, plane.originMeters));
    require(tilted.has_value(), tilted ? ""
                                       : std::format("rejected tilted section at (0.53, 0.53), residual {:.12g} m: {}",
                                                     residual, tilted.error()));
}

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
    checkTranslatedSection(matter, projection, probe.field);

    SectionImage image;
    image.labels = "<rml><head></head><body></body></rml>";
    appendZero(image, matter, section.plane);
    image.surfaces.push_back(checked(render::projectThermalSurface(projection, gravityLighting, camera, plain)));
    image.surfaces.push_back(checked(
        render::projectGravitySurface(projection, gravityLighting, camera, hidden, probe, arrowScaleSecondsSquared)));
    const auto& surfaces = image.surfaces.back().triangles;
    const auto matterVertices = image.surfaces.front().triangles.size();
    require(surfaces.size() > matterVertices, "occlusion control submitted no diagnostic geometry");
    const auto glyph = std::span(surfaces).subspan(matterVertices);
    checkWinding(glyph.size(), [&](std::size_t index) {
        const auto& position = glyph[index].clipPosition;
        return std::pair{hidden.x + (1.0 + position[0]) * hidden.w * 0.5,
                         hidden.y + (1.0 - position[1]) * hidden.h * 0.5};
    });

    // A second probe below the negative X body tests the signs of positive X and Z in a vertical section.
    const auto below =
        checked(render::readGravityProbe(probe.field, {-separationHalfMeters, 0, -separationHalfMeters}));
    const auto& acceleration = below.sample.accelerationMetersPerSecondSquared;
    require(acceleration.coordinateX > 0 && acceleration.coordinateZ > acceleration.coordinateX,
            "vertical control requires gravity toward positive X and Z");
    const auto cut = checked(world::readSection(matter, {{-width / 2, 0, -height / 2}, {width, 0, 0}, {0, 0, height}}));
    const auto sectionVertices = checked(
        render::projectGravitySection(projection, gravityLighting, cut, vertical, below, arrowScaleSecondsSquared));
    const auto material = checked(render::projectThermalSection(projection, gravityLighting, cut,
                                                                {vertical.x, vertical.y, vertical.w, vertical.h}));
    require(sectionVertices.size() > material.size(), "vertical section submitted no diagnostic geometry");
    checkWinding(sectionVertices.size() - material.size(), [&](std::size_t index) {
        return sectionVertices[material.size() + index].position;
    });
    image.triangles.append_range(sectionVertices);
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
