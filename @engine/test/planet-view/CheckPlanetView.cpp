#include "DirectReading.hpp"
#include "ViewChecks.hpp"
#include "matter-section/fn/ReadSection.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "seeded-replay/SameMaterial.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <limits>
#include <numbers>

namespace derivean::engine::test::planetChecks {
namespace {
using namespace planetView;
constexpr double aspectRatio = 1.6;
constexpr double epsilon = std::numeric_limits<double>::epsilon();

void compareReading(const Reading& reading, const Reading& expected) {
    require(reading.reference.fields == expected.reference.fields &&
                reading.reference.centerOfMassMeters == expected.reference.centerOfMassMeters &&
                reading.reference.radiusMeters == expected.reference.radiusMeters &&
                reading.positionMeters == expected.positionMeters && reading.crossings == expected.crossings &&
                reading.depthMeters == expected.depthMeters,
            "inspector changed the queried position, depth, crossings or reference");
    compare(reading.signedHeightMeters, expected.signedHeightMeters, "signed height m");
    compare(reading.gravityMetersPerSecondSquared, expected.gravityMetersPerSecondSquared, "point gravity m/s^2");
    require(reading.gravity.accelerationMetersPerSecondSquared == expected.gravity.accelerationMetersPerSecondSquared &&
                reading.gravity.potentialJoulesPerKilogram == expected.gravity.potentialJoulesPerKilogram &&
                reading.meanGravityMetersPerSecondSquared == expected.meanGravityMetersPerSecondSquared,
            "inspector changed the S05 probe or volume mean");
    require(reading.velocityMetersPerSecond == expected.velocityMetersPerSecond &&
                reading.resultantMetersPerSecondSquared == expected.resultantMetersPerSecondSquared &&
                reading.acceleration.has_value() == expected.acceleration.has_value(),
            "motion read changed the site velocity, net acceleration or availability");
    if (expected.acceleration) {
        require(reading.acceleration->pressureMetersPerSecondSquared ==
                        expected.acceleration->pressureMetersPerSecondSquared &&
                    reading.acceleration->gravityMetersPerSecondSquared ==
                        expected.acceleration->gravityMetersPerSecondSquared,
                "pressure or gravity vector differs from the selected S10 volume");
    }
    if (!expected.material) {
        require(!reading.material && !reading.state && !reading.ironMassPercent && !reading.liquidMassPercent,
                "vacuum has a material reading");
        return;
    }
    const auto& volume = expected.material.value();
    require(reading.material && reading.material->point == volume.point &&
                reading.material->massKilograms == volume.massKilograms &&
                reading.material->volumeCubicMeters == volume.volumeCubicMeters &&
                reading.material->densityKilogramsPerCubicMeter == volume.densityKilogramsPerCubicMeter &&
                reading.material->velocityMetersPerSecond == volume.velocityMetersPerSecond && reading.state &&
                seededReplay::sameMaterial(*reading.state, expected.state.value()),
            std::format("inspector changed occupied volume {} or its phases", volume.point));
    compare(reading.ironMassPercent.value(), expected.ironMassPercent.value(), "Fe mass %",
            4 * epsilon * expected.ironMassPercent.value());
    compare(reading.liquidMassPercent.value(), expected.liquidMassPercent.value(), "liquid mass %",
            4 * epsilon * expected.liquidMassPercent.value());
}

double expectedValue(const Source& source, std::uint32_t point, Layer layer) {
    const auto& fields = *source.matter->fields;
    const auto material = world::pointProperties(fields, point);
    switch (layer) {
    case Layer::iron:
        return ironPercent(fields, point, material.massKilograms);
    case Layer::temperature:
        return source.material[point].temperatureKelvin;
    case Layer::pressure:
        return source.material[point].pressurePascals;
    case Layer::density:
        return material.densityKilogramsPerCubicMeter;
    case Layer::liquid:
        return liquidPercent(source.material[point], material.massKilograms);
    case Layer::gravity:
        return world::computeVectorLength(source.mechanics.volumes.at(point).meanAccelerationMetersPerSecondSquared);
    case Layer::pressureAcceleration:
        return world::computeVectorLength(source.motion()->acceleration.at(point).pressureMetersPerSecondSquared);
    case Layer::gravityAcceleration:
        return world::computeVectorLength(source.motion()->acceleration.at(point).gravityMetersPerSecondSquared);
    case Layer::resultantAcceleration: {
        const auto& [pressure, gravity] = source.motion()->acceleration.at(point);
        return world::computeVectorLength(world::addVectors(pressure, gravity));
    }
    case Layer::speed:
        return world::computeVectorLength(material.velocityMetersPerSecond);
    }
    throw std::runtime_error("unknown projection layer");
}

Selection checkMarker(const Source& source, const View& view, const Projection& cut) {
    const auto& selection = view.selection.value();
    const auto& plane = cut.section.value().plane;
    const auto& camera = cut.camera;
    const auto marker = *cut.marker;
    const auto picked = checked(pick(source, view, aspectRatio, marker.horizontal, marker.vertical));
    const auto separation =
        world::computeVectorLength(world::subtractVectors(picked.positionMeters, selection.positionMeters));
    compare(separation, 0, "marker round trip m", 128 * epsilon * camera.depthMeters);
    const auto mapped = world::sectionPosition(plane, {marker.horizontal, 1 - marker.vertical});
    compare(world::computeVectorLength(world::subtractVectors(mapped, selection.positionMeters)), 0,
            "S01 section marker m", 128 * epsilon * camera.depthMeters);
    return picked;
}

void checkSurfaceZoom(const Source& source, View view, const Selection& hit) {
    view.selection = hit;
    view.section = checked(makeSection(source, view, 0.75));
    const auto full = checked(project(source, view, aspectRatio));
    require(full.section && full.marker && full.marker->vertical < 0.25,
            "zoom control needs a selected surface near the edge of the full cut");
    for (double zoom : {2., maximumZoom, 4., 1.}) {
        const auto previous = view;
        view.section->zoom = zoom;
        adjustSectionZoom(source, previous, view);
        const auto cut = checked(project(source, view, aspectRatio));
        require(cut.section && !cut.section->patches.empty() && cut.marker &&
                    view.selection->positionMeters == hit.positionMeters,
                std::format("lost the surface selection at section zoom {}", zoom));
        compare(cut.camera.widthMeters * zoom, full.camera.widthMeters, "unscaled section width m");
        compare(cut.camera.heightMeters * zoom, full.camera.heightMeters, "unscaled section height m");
        compare(cut.marker->horizontal, full.marker->horizontal, "zoomed marker horizontal", 128 * epsilon);
        compare(cut.marker->vertical, full.marker->vertical, "zoomed marker vertical", 128 * epsilon);
        checkMarker(source, view, cut);
        if (zoom == 2) {
            // At double zoom the projected center mirrors the original surface marker.
            const double centerVertical = std::nextafter(1 - full.marker->vertical, 1.);
            const auto center = checked(pick(source, view, aspectRatio, 0.5, centerVertical));
            const auto top = checked(atDepth(source, center, 0));
            require(center.positionMeters == source.reference.centerOfMassMeters &&
                        checked(inspect(source, top)).material.value().point ==
                            checked(inspect(source, hit)).material.value().point,
                    "returning from the projected center changed the surface volume");
        }
        if (zoom == 1) {
            require(cut.camera.centerMeters == source.reference.centerOfMassMeters && cut.marker == full.marker &&
                        cut.section->patches == full.section->patches,
                    "returning to unit zoom changed the full cut or the surface marker");
        }
    }
}

void checkSection(const planetRun::Snapshot& snapshot, View view) {
    const Source source{snapshot};
    const auto& selection = view.selection.value();
    const auto reading = checked(inspect(source, selection));
    compareReading(reading, directReading(snapshot, selection));
    checkTracking(snapshot, selection, reading);
    require(source.motion(), "committed planet lacks endpoint accelerations");
    for (Layer layer :
         {Layer::iron, Layer::temperature, Layer::pressure, Layer::density, Layer::liquid, Layer::gravity,
          Layer::pressureAcceleration, Layer::gravityAcceleration, Layer::resultantAcceleration, Layer::speed}) {
        view.layer = layer;
        const auto cut = checked(project(source, view, aspectRatio));
        require(cut.fields == source.matter->fields && cut.section && cut.section->fields == cut.fields &&
                    !cut.section->patches.empty() && cut.marker && cut.valuesByPoint.size() == source.material.size() &&
                    cut.scale.layer == layer && !cut.scale.unit.empty() && cut.scale.minimum < cut.scale.maximum,
                "section geometry, scale or field does not belong to the selected revision");
        const auto& plane = cut.section->plane;
        require(cut.section->patches == checked(world::readSection(source.matter, plane)).patches,
                "projected cut did not use all S01 patches");
        const auto picked = checkMarker(source, view, cut);
        compareReading(checked(inspect(source, picked)), directReading(snapshot, picked));
        for (std::uint32_t point = 0; point < source.material.size(); ++point) {
            const auto expected = expectedValue(source, point, layer);
            // Allow rounding of the independent norm's products, additions and square root versus hypot.
            const bool rounded = layer == Layer::iron || layer == Layer::liquid || layer >= Layer::pressureAcceleration;
            const auto tolerance = rounded ? 4 * epsilon * expected : 0.;
            compare(cut.valuesByPoint[point], expected, std::format("section point {} {}", point, cut.scale.unit),
                    tolerance);
        }
    }
}

void checkTurning(const Source& source, View view) {
    constexpr world::SectionCoordinate cursor{0.61, 0.43};
    view.selection = checked(pick(source, view, aspectRatio, cursor.horizontal, cursor.vertical));
    const auto initial = *view.section;
    view.section = checked(makeSection(source, view, initial.angleRadians + 0.3));
    const auto turned = checked(project(source, view, aspectRatio));
    require(turned.marker && view.section->right != initial.right && view.section->zoom == initial.zoom,
            "turning a cut lost its selected site or magnification");
    compare(turned.marker->horizontal, cursor.horizontal, "turned section horizontal", 128 * epsilon);
    compare(turned.marker->vertical, cursor.vertical, "turned section vertical", 128 * epsilon);
    const auto restored = checked(makeSection(source, view, initial.angleRadians));
    require(restored.right == initial.right && restored.up == initial.up,
            "turning back changed the original section axes");
}

void enterSection(const planetRun::Snapshot& snapshot, View& view) {
    const Source source{snapshot};
    const auto unobserved = directReading(snapshot, {siteMeters});
    compareReading(checked(inspect(source, {siteMeters})), unobserved);
    const auto first = checked(project(source, view, aspectRatio));
    require(first.fields == source.matter->fields && !first.section && first.valuesByPoint.empty(),
            "globe projection includes stale section data");
    compareReading(checked(inspect(source, {siteMeters})), unobserved);
    const auto front = checked(pick(source, view, aspectRatio, 0.5, 0.5));
    view.longitudeRadians += std::numbers::pi;
    view.zoom = 1.5;
    view.selection = front;
    const auto reverse = checked(project(source, view, aspectRatio));
    require(!reverse.marker &&
                world::computeDotProduct(first.camera.towardCamera, reverse.camera.towardCamera) < -0.99 &&
                reverse.camera.widthMeters < first.camera.widthMeters,
            "the near face still shows after rotating and zooming to the far hemisphere");
    const auto hit = checked(pick(source, view, aspectRatio, 0.53, 0.44));
    const auto surface = checked(inspect(source, hit));
    compareReading(surface, directReading(snapshot, hit));
    require(surface.material && surface.depthMeters == 0 && surface.crossings.size() == 2,
            "expected one exposed entrance and exit on the seeded globe");
    checkSurfaceZoom(source, view, hit);
    const auto radiusMeters = surface.signedHeightMeters + surface.reference.radiusMeters;
    const auto middle = checked(atDepth(source, hit, radiusMeters / 2));
    const auto center = checked(atDepth(source, middle, radiusMeters));
    require(center.positionMeters == source.reference.centerOfMassMeters &&
                checked(atDepth(source, center, 0)).positionMeters == hit.positionMeters,
            "absolute depth did not preserve the original surface through the center");
    compareReading(checked(inspect(source, center)), directReading(snapshot, center));
    view.selection = middle;
    view.selection->materialOrigin = checked(inspect(source, middle)).trackedMaterial;
    require(!checked(project(source, view, aspectRatio)).marker, "buried selection is visible through the globe");
    view.section = checked(makeSection(source, view, 0));
    const auto original = view.section->right;
    view.section = checked(makeSection(source, view, 0.75));
    require(view.section->right != original, "rotating the section left its basis unchanged");
    view.layer = Layer::pressure;
    checkTurning(source, view);
}
} // namespace

void checkPlanetView(const planetRun::Snapshot& snapshot, planetView::View& view) {
    if (!view.section) {
        enterSection(snapshot, view);
    }
    checkSection(snapshot, view);
    const Source source{snapshot};
    const Source detached{source.matter, source.material, source.mechanics, source.reference};
    require(!inspect(detached, {siteMeters}) && !project(detached, view, aspectRatio),
            "equal S04 values without an inventory binding must not produce a physical reading");
    const auto opposite = world::scaleVector(siteMeters, -1);
    compareReading(checked(inspect(source, {opposite})), directReading(snapshot, {opposite}));
    const auto outside = world::scaleVector(siteMeters, 2);
    compareReading(checked(inspect(source, {outside})), directReading(snapshot, {outside}));
    auto globe = view;
    globe.section.reset();
    const auto restored = checked(project(source, globe, aspectRatio));
    require(!restored.section && !restored.marker && !pick(source, globe, aspectRatio, 0, 0),
            "restored globe exposed the interior or selected vacuum");
}
} // namespace derivean::engine::test::planetChecks
