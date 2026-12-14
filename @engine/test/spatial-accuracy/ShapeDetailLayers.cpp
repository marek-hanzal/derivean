#include "ShapeDetail.hpp"
#include "ShapeDetailAssertions.hpp"

#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-section/fn/ReadExactSection.hpp"
#include "matter-section/fn/ReadSection.hpp"
#include "matter-section/schema/SectionPlane.hpp"
#include "matter-section/schema/SectionReading.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <format>
#include <limits>

namespace derivean::engine::test::spatialAccuracy {
namespace {
constexpr double layerSlope = 0.25;
constexpr double layerBottomMeters = 0.1;
constexpr double verticalSeparationMeters = 0.05;
constexpr double interfaceToleranceMeters = 0.005;
constexpr double layerLengthMeters = 2;
constexpr double layerDensityKilogramsPerCubicMeter = 1000;
constexpr double cropLeftMeters = 0.375;
constexpr double cropRightMeters = 1.625;

world::SectionPlane frontCut(world::Vector3Double translation, double depthMeters, double leftMeters,
                             double rightMeters, double bottomMeters = 0, double topMeters = 1) {
    return {world::addVectors(translation, {leftMeters, depthMeters, bottomMeters}),
            {rightMeters - leftMeters, 0, 0},
            {0, 0, topMeters - bottomMeters},
            false};
}

bool isOnlyComponent(const world::MaterialFields& fields, std::uint32_t point, std::uint32_t component) {
    const auto components = world::pointComponents(fields, point);
    return components.size() == 1 && components.front().component == component;
}

double signedHeightAboveBandBottom(world::Vector3Double positionMeters, world::Vector3Double translation) {
    const auto local = world::subtractVectors(positionMeters, translation);
    return local.coordinateZ - (layerBottomMeters + layerSlope * local.coordinateX);
}

double layerInterfaceError(const world::MatterView& view, world::Vector3Double translation) {
    double maximumNormalError = 0;
    for (std::size_t point = 0; point < view->fields->extents.size(); ++point) {
        if (!isOnlyComponent(*view->fields, static_cast<std::uint32_t>(point), 1)) {
            continue;
        }
        // Every band corner belongs to its prescribed top or bottom plane. On each planar interface fragment
        // the signed distance to the intended interface is affine and its extrema occur at the corners.
        for (const auto& corner : view->fields->extents[point].cornersMeters) {
            const double height = signedHeightAboveBandBottom(corner, translation);
            const double verticalError = std::min(std::abs(height), std::abs(height - verticalSeparationMeters));
            maximumNormalError = std::max(maximumNormalError, verticalError / std::hypot(1, layerSlope));
        }
    }
    requireShapeBetween(maximumNormalError, 0, interfaceToleranceMeters, "inclined layer maximum interface error", "m");
    return maximumNormalError;
}

double layerArea(const world::MatterView& view, world::SectionPlane plane, world::Vector3Double translation,
                 double roundingTolerance) {
    const auto cut = shapeReading(world::readExactSection(view, plane), "S01 inclined layer section");
    requireShapeCondition(cut.fields == view->fields, "inclined section source identity");
    double area = 0;
    for (const auto& patch : cut.patches) {
        if (!isOnlyComponent(*cut.fields, patch.point, 1)) {
            continue;
        }
        area += patch.areaSquareMeters;
        for (const auto& corner : patch.polygon) {
            const auto position = world::sectionPosition(cut.plane, corner);
            requireShapeBetween(signedHeightAboveBandBottom(position, translation), -roundingTolerance,
                                verticalSeparationMeters + roundingTolerance, "inclined component in intended band",
                                "m");
        }
    }
    return area;
}

void checkInclinedInterfaces(const world::MatterView& view, world::Vector3Double translation,
                             double roundingTolerance) {
    for (const bool upper : {false, true}) {
        const double offsetMeters = upper ? verticalSeparationMeters : 0;
        // Use the two stored endpoint heights of the first metre. Translation can round each endpoint.
        const double startMeters = translation.coordinateZ + (layerBottomMeters + offsetMeters);
        const double endMeters = translation.coordinateZ + (layerBottomMeters + layerSlope + offsetMeters);
        for (const bool positiveSide : {false, true}) {
            const world::SectionPlane plane{{translation.coordinateX, translation.coordinateY, startMeters},
                                            {1, 0, endMeters - startMeters},
                                            {0, 1, 0},
                                            positiveSide};
            const auto cut = shapeReading(world::readExactSection(view, plane), "coincident inclined interface");
            const unsigned component = upper != positiveSide ? 1U : 0U;
            requireShapeCondition(cut.fields == view->fields, "inclined interface source identity");
            double area = 0;
            for (const auto& patch : cut.patches) {
                requireShapeCondition(isOnlyComponent(*cut.fields, patch.point, component),
                                      "coincident inclined interface retains the selected side");
                area += patch.areaSquareMeters;
            }
            requireShapeNear(area, std::hypot(1, endMeters - startMeters), roundingTolerance,
                             "full area of either side of the inclined interface", "m^2");
        }
    }
}

void checkInclinedLayer(const world::MatterView& view, world::Vector3Double translation, double roundingTolerance) {
    checkInclinedInterfaces(view, translation, roundingTolerance);
    const double positionError = layerInterfaceError(view, translation);
    const double fullArea =
        layerArea(view, frontCut(translation, 0.5, 0, layerLengthMeters), translation, roundingTolerance);
    const double cropArea =
        layerArea(view, frontCut(translation, 0.3125, cropLeftMeters, cropRightMeters), translation, roundingTolerance);
    double tiledArea = 0;
    constexpr std::array<double, 4> cuts{cropLeftMeters, 0.625, 1, cropRightMeters};
    for (std::size_t tile = 1; tile < cuts.size(); ++tile) {
        tiledArea +=
            layerArea(view, frontCut(translation, 0.3125, cuts[tile - 1], cuts[tile]), translation, roundingTolerance);
    }
    requireShapeNear(fullArea, layerLengthMeters * verticalSeparationMeters, roundingTolerance, "full layer area",
                     "m^2");
    requireShapeNear(cropArea, (cropRightMeters - cropLeftMeters) * verticalSeparationMeters, roundingTolerance,
                     "cropped layer area", "m^2");
    requireShapeNear(tiledArea, cropArea, roundingTolerance, "partitioned layer area", "m^2");
    for (const double coordinateX : {0.375, 0.875, 1.125, 1.625}) {
        const double lowerMeters = layerBottomMeters + layerSlope * coordinateX;
        for (const double offset : {-0.01, verticalSeparationMeters / 2, verticalSeparationMeters + 0.01}) {
            const auto position = world::addVectors(translation, {coordinateX, 0.375, lowerMeters + offset});
            const auto reading = shapeReading(world::readPosition(view, position), "point across inclined layer");
            const unsigned component = (0 < offset && offset < verticalSeparationMeters) ? 1U : 0U;
            requireShapeCondition(
                reading.fields == view->fields && reading.material &&
                    isOnlyComponent(*reading.fields, reading.material->point, component),
                std::format("inclined layer point at local x={:.3f} m, z={:.3f} m expected component {}", coordinateX,
                            lowerMeters + offset, component));
        }
    }
    const auto volume =
        shapeReading(world::readVolume(view, view->layout.coverage), "volume containing inclined layer");
    requireShapeCondition(volume.fields == view->fields && volume.components.size() == 2 &&
                              volume.components[1].component == 1,
                          "inclined layer volume has both components from the committed source");
    requireShapeNear(volume.components[1].kilograms,
                     layerLengthMeters * verticalSeparationMeters * layerDensityKilogramsPerCubicMeter, 1e-10,
                     "thin layer mass", "kg");
    std::printf("S09d inclined layer tiles at %.3f m cells: full %.12f m^2, crop %.12f m^2, tiled %.12f m^2; "
                "maximum normal displacement %.3g m\n",
                view->layout.cellWidthMeters, fullArea, cropArea, tiledArea, positionError);
}

void checkGap(const world::MatterView& view, world::Vector3Double translation, double roundingTolerance) {
    const auto position = world::addVectors(translation, {0.375, 0.625, 0.5});
    const auto gapBox = world::planetBox({{0, 0, 0.375}, {1, 1, 0.625}}, translation);
    const auto gapPlane = frontCut(translation, 0.625, 0, 1, 0.375, 0.625);
    const auto point = shapeReading(world::readPosition(view, position), "known vacuum in gap");
    const auto volume = shapeReading(world::readVolume(view, gapBox), "known vacuum box in gap");
    const auto section = shapeReading(world::readExactSection(view, gapPlane), "known vacuum section in gap");
    const auto beyondCoverageMeters = world::addVectors(view->layout.coverage.upperMeters, {1, 0, 0});
    const auto beyondCoverage =
        shapeReading(world::readPosition(view, beyondCoverageMeters), "known vacuum beyond the complete inventory");
    requireShapeCondition(beyondCoverage.fields == view->fields && !beyondCoverage.material,
                          "point beyond coverage is vacuum from the retained source");
    requireShapeCondition(point.fields == view->fields && volume.fields == view->fields &&
                              section.fields == view->fields && !point.material && !volume.occupiedCubicMeters &&
                              volume.components.empty() && section.patches.empty(),
                          "known gap answers are vacuum from the retained source");
    requireShapeNear(volume.queryCubicMeters, 0.25, roundingTolerance, "full gap query volume", "m^3");
    requireShapeCondition(!world::readPosition({}, position) && !world::readVolume({}, gapBox) &&
                              !world::readExactSection({}, gapPlane),
                          "unavailable source returns errors for the same point, volume and section");

    const auto full =
        shapeReading(world::readExactSection(view, frontCut(translation, 0.625, 0, 1)), "two layers and gap section");
    std::array<double, 2> layerAreas{};
    for (const auto& patch : full.patches) {
        requireShapeCondition(!patch.polygon.empty(), "gap slab section returns a polygon");
        const bool bottom =
            world::subtractVectors(world::sectionPosition(full.plane, patch.polygon.front()), translation).coordinateZ <
            0.5;
        const double floor = bottom ? 0 : 0.75;
        for (const auto& corner : patch.polygon) {
            const auto local = world::subtractVectors(world::sectionPosition(full.plane, corner), translation);
            requireShapeBetween(local.coordinateZ, floor - roundingTolerance, floor + 0.25 + roundingTolerance,
                                "section patch stays in one layer", "m");
        }
        layerAreas[bottom ? 0 : 1] += patch.areaSquareMeters;
    }
    for (const auto area : layerAreas) {
        requireShapeNear(area, 0.25, roundingTolerance, "gap adjacent slab section area", "m^2");
    }
    const auto ray =
        shapeReading(world::readSurfaceRay(view, world::addVectors(translation, {0.375, 0.625, -0.125}), {0, 0, 1}),
                     "ray across two separated S01 slabs");
    constexpr std::array<double, 4> crossings{0.125, 0.375, 0.875, 1.125};
    requireShapeCondition(ray.fields == view->fields && ray.crossings.size() == crossings.size(),
                          "gap ray retains four true boundaries and no index/subdivision walls");
    for (std::size_t crossing = 0; crossing < crossings.size(); ++crossing) {
        requireShapeNear(ray.crossings[crossing].distanceMeters, crossings[crossing], roundingTolerance,
                         "gap ray crossing", "m");
        requireShapeCondition(ray.crossings[crossing].entering == (crossing % 2 == 0),
                              "gap ray entry/exit orientation");
    }
    std::printf("S09d gap at %.3f m cells: %.2f m vacuum between two %.2f m^2 section slabs, %.2f m^3 box empty; "
                "missing source unavailable\n",
                view->layout.cellWidthMeters, ray.crossings[2].distanceMeters - ray.crossings[1].distanceMeters,
                layerAreas.front(), volume.queryCubicMeters);
}
} // namespace

void checkShapeDetailLayers() {
    for (const auto translation : {world::Vector3Double{}, world::Vector3Double{0.375, -0.25, 0.375},
                                   world::Vector3Double{6371000.375, -4567890.25, 2345678.375}}) {
        // Bound input rounding by the largest coordinate spacing around the entire fixture. The section area
        // perturbation is at most the length (<=2 m) times the vertical shifts of both interface traces. The
        // allowance covers those shifts, the slope times horizontal rounding and re-forming section vertices.
        const double coordinateScale =
            4 + std::max({std::abs(translation.coordinateX), std::abs(translation.coordinateY),
                          std::abs(translation.coordinateZ)});
        const double spacing =
            std::nextafter(coordinateScale, std::numeric_limits<double>::infinity()) - coordinateScale;
        const double roundingTolerance = 16 * spacing + 1e-12;
        const auto layer = makeShapeDetailThinLayer(translation);
        const auto gap = makeShapeDetailGap(translation);
        std::printf("S09d layer and gap translation (%.3f, %.3f, %.3f) m\n", translation.coordinateX,
                    translation.coordinateY, translation.coordinateZ);
        checkInclinedLayer(layer, translation, roundingTolerance);
        checkGap(gap, translation, roundingTolerance);
        auto layout = layer->layout;
        layout.cellWidthMeters = 0.375;
        const auto rebuiltLayer = shapeReading(world::rebuildIndex(layer, layout), "reindex thin layer");
        const auto rebuiltGap = shapeReading(world::rebuildIndex(gap, layout), "reindex gap");
        requireShapeCondition(rebuiltLayer->fields == layer->fields && rebuiltGap->fields == gap->fields &&
                                  rebuiltLayer->entries.size() != layer->entries.size() &&
                                  rebuiltGap->entries.size() != gap->entries.size(),
                              "changing index changes candidates and retains material authority and revision");
        checkInclinedLayer(rebuiltLayer, translation, roundingTolerance);
        checkGap(rebuiltGap, translation, roundingTolerance);
    }
}
} // namespace derivean::engine::test::spatialAccuracy
