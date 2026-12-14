#include "LayerCuts.hpp"

#include "../ShapeDetail.hpp"
#include "CutMarkup.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-section/schema/SectionPlane.hpp"
#include "matter-section/schema/SectionReading.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "matter/schema/CompensatedSum.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <cmath>
#include <format>
#include <ostream>
#include <stdexcept>

namespace derivean::engine::test::spatialAccuracy::cuts {
namespace {
constexpr int firstLayerCut = -4;
constexpr int lastLayerCut = cutsPerMeter + 4;
constexpr int initialLayerCut = cutsPerMeter / 2;
constexpr double verticalLayerThicknessMeters = 0.05;
constexpr double gapHeightMeters = 0.50;
// The two controls have metre-scale axes and at most a few dozen clipped polygons per cut.
constexpr double areaToleranceSquareMeters = 1e-12;

struct LayerAreas {
    double occupiedSquareMeters;
    double thinSquareMeters;
};

LayerAreas layerAreas(const world::SectionReading& reading) {
    world::CompensatedSum occupied;
    world::CompensatedSum thin;
    for (const auto& patch : reading.patches) {
        accumulate(occupied, patch.areaSquareMeters);
        const auto components = world::pointComponents(*reading.fields, patch.point);
        if (components.size() == 1 && components.front().component == 1) {
            accumulate(thin, patch.areaSquareMeters);
        }
    }
    return {combined(occupied), combined(thin)};
}

void requireArea(std::string_view fixture, double offset, double measured, double expected) {
    if (!(std::abs(measured - expected) <= areaToleranceSquareMeters)) {
        throw std::runtime_error(std::format("{} at Y = {:.17g} m: area {:.17g} m², expected {:.17g} m²", fixture,
                                             offset, measured, expected));
    }
}

void verifyLayerProbe(const world::MatterView& view, world::Vector3Double positionMeters, bool occupied,
                      bool thin = false) {
    const auto reading = world::readPosition(view, positionMeters);
    if (!reading || reading->fields != view->fields || reading->material.has_value() != occupied) {
        throw std::runtime_error("layer probe and section disagree on snapshot or occupancy");
    }
    if (thin) {
        const auto components = world::pointComponents(*reading->fields, reading->material->point);
        if (components.size() != 1 || components.front().component != 1) {
            throw std::runtime_error("layer probe and section disagree on thin-layer component");
        }
    }
}

void writeInclined(std::ostream& page, const world::MatterView& view) {
    for (int cut = firstLayerCut; cut <= lastLayerCut; ++cut) {
        const double offsetMeters = planeOffsetMeters(cut);
        const bool intersects = cut >= 0 && cut < cutsPerMeter;
        const auto plane = verticalCut(-0.125, 2.125, -0.125, 1.125, offsetMeters);
        const auto reading = checkedSection(view, plane);
        const auto areas = layerAreas(reading);
        requireArea("inclined layer", offsetMeters, areas.thinSquareMeters,
                    intersects ? 2 * verticalLayerThicknessMeters : 0);
        requireArea("inclined control", offsetMeters, areas.occupiedSquareMeters, intersects ? 2 : 0);
        for (double coordinateX : {0.975, 1.025}) {
            const double lowerMeters = 0.1 + 0.25 * coordinateX;
            verifyLayerProbe(view, {coordinateX, offsetMeters, lowerMeters + verticalLayerThicknessMeters / 2},
                             intersects, intersects);
        }
        beginCut(page, "inclined", view, plane,
                 std::format("Plocha tenké vrstvy {} m² · Obsazená plocha {} m²", decimal(areas.thinSquareMeters, 4),
                             decimal(areas.occupiedSquareMeters, 4)),
                 cut == initialLayerCut);
        page << "<template data-section>";
        beginPlot(page, plane, "Řez vrstvou vyznačenou okrem a hranicí indexu na X = 1 m");
        writePatches(page, reading, "matter", false);
        writePatches(page, reading, "thin", true);
        endPlot(page, plane, 1.0);
        page << "</template></template>\n";
    }
}

void writeGap(std::ostream& page, const world::MatterView& view) {
    for (int cut = firstLayerCut; cut <= lastLayerCut; ++cut) {
        const double offsetMeters = planeOffsetMeters(cut);
        const bool intersects = cut >= 0 && cut < cutsPerMeter;
        const auto plane = verticalCut(-0.125, 1.125, -0.125, 1.125, offsetMeters);
        const auto reading = checkedSection(view, plane);
        const auto areas = layerAreas(reading);
        requireArea("gap control", offsetMeters, areas.occupiedSquareMeters, intersects ? 1 - gapHeightMeters : 0);
        verifyLayerProbe(view, {0.49, offsetMeters, 0.125}, intersects);
        verifyLayerProbe(view, {0.51, offsetMeters, 0.875}, intersects);
        verifyLayerProbe(view, {0.49, offsetMeters, 0.5}, false);
        verifyLayerProbe(view, {0.51, offsetMeters, 0.5}, false);
        beginCut(page, "gap", view, plane, std::format("Obsazená plocha {} m²", decimal(areas.occupiedSquareMeters, 4)),
                 cut == initialLayerCut);
        page << "<template data-section>";
        beginPlot(page, plane, "Řez dvěma oddělenými vrstvami s prázdnou mezerou uprostřed");
        writePatches(page, reading, "matter");
        endPlot(page, plane, 0.5);
        page << "</template></template>\n";
    }
}
} // namespace

void writeLayerCuts(std::ostream& page) {
    writeInclined(page, makeShapeDetailThinLayer());
    writeGap(page, makeShapeDetailGap());
}
} // namespace derivean::engine::test::spatialAccuracy::cuts
