#include "SphereCuts.hpp"

#include "../ShapeDetail.hpp"
#include "CutMarkup.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-section/fn/ReadSection.hpp"
#include "matter-section/schema/SectionPlane.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "matter/schema/CompensatedSum.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <algorithm>
#include <cmath>
#include <format>
#include <numbers>
#include <ostream>
#include <stdexcept>

namespace derivean::engine::test::spatialAccuracy::cuts {
namespace {
constexpr double sphereRadiusMeters = 1.0;
constexpr double viewHalfWidthMeters = 1.125;
constexpr int lastSphereCut = 44;
constexpr int sparseSamplesPerAxis = 8;
constexpr int denseSamplesPerAxis = 24;

struct SamplePlot {
    std::string occupiedRuns;
    double estimatedSquareMeters;
};

// Reference disk x² + z² = 1 − y², evaluated only on the chosen plane.
void writeReference(std::ostream& page, double radiusMeters) {
    if (radiusMeters > 0) {
        page << std::format(R"(<circle class="reference" r="{}"/>)", radiusMeters);
    }
}

SamplePlot sampleSphere(const world::MatterView& view, const world::SectionPlane& plane, int samplesPerAxis) {
    const double cellFraction = 1.0 / samplesPerAxis;
    const double cellEdgeMeters = cellFraction * plane.horizontalSpanMeters.coordinateX;
    SamplePlot plot{};
    int occupied = 0;
    for (int row = 0; row < samplesPerAxis; ++row) {
        int runStart = 0;
        for (int column = 0; column <= samplesPerAxis; ++column) {
            bool filled = false;
            if (column < samplesPerAxis) {
                const auto center =
                    world::sectionPosition(plane, {(column + 0.5) * cellFraction, (row + 0.5) * cellFraction});
                const auto point = world::readPosition(view, center);
                if (!point || point->fields != view->fields) {
                    throw std::runtime_error(std::format("sphere sample at ({}, {}, {}) m did not read the snapshot",
                                                         center.coordinateX, center.coordinateY, center.coordinateZ));
                }
                filled = point->material.has_value();
            }
            if (filled) {
                ++occupied;
                continue;
            }
            if (column > runStart) {
                const auto corner = world::sectionPosition(plane, {runStart * cellFraction, row * cellFraction});
                plot.occupiedRuns +=
                    std::format("M{:.6f} {:.6f}h{:.6f}v-{:.6f}H{:.6f}Z", corner.coordinateX, -corner.coordinateZ,
                                (column - runStart) * cellEdgeMeters, cellEdgeMeters, corner.coordinateX);
            }
            runStart = column + 1;
        }
    }
    plot.estimatedSquareMeters = occupied * cellEdgeMeters * cellEdgeMeters;
    return plot;
}

void writeSamplePlot(std::ostream& page, const world::SectionPlane& plane, const SamplePlot& plot,
                     std::string_view kind, double referenceRadiusMeters, double geometryAreaSquareMeters) {
    const auto difference = plot.estimatedSquareMeters - geometryAreaSquareMeters;
    page << std::format(
        R"(<template data-sample="{}" data-measurement="Bodový odhad {} m² · Odhad minus přesný řez {} m²">)", kind,
        decimal(plot.estimatedSquareMeters, 5), decimal(difference, 5));
    beginPlot(page, plane, "Obsazenost buněk podle bodového dotazu v jejich středu");
    page << std::format(R"(<path class="matter" d="{}"/>)", plot.occupiedRuns);
    writeReference(page, referenceRadiusMeters);
    endPlot(page, plane);
    page << "</template>";
}
} // namespace

void writeSphereCuts(std::ostream& page) {
    const auto view = makeShapeDetailSphere();
    const auto volume = world::readVolume(view, view->layout.coverage);
    if (!volume || volume->fields != view->fields) {
        throw std::runtime_error("full sphere volume did not read the snapshot");
    }
    const double referenceCubicMeters =
        4 * std::numbers::pi * sphereRadiusMeters * sphereRadiusMeters * sphereRadiusMeters / 3;
    const auto volumeDifference = decimal(volume->occupiedCubicMeters - referenceCubicMeters, 8);
    double sparseAbsoluteError = 0;
    double denseAbsoluteError = 0;
    for (int cut = -lastSphereCut; cut <= lastSphereCut; ++cut) {
        const double offsetMeters = planeOffsetMeters(cut);
        const double referenceRadiusMeters =
            std::sqrt(std::max(0.0, sphereRadiusMeters * sphereRadiusMeters - offsetMeters * offsetMeters));
        const double referenceAreaSquareMeters = std::numbers::pi * referenceRadiusMeters * referenceRadiusMeters;
        const auto plane = verticalCut(-viewHalfWidthMeters, viewHalfWidthMeters, -viewHalfWidthMeters,
                                       viewHalfWidthMeters, offsetMeters);
        const auto reading = checkedSection(view, plane);
        world::CompensatedSum area;
        for (const auto& patch : reading.patches) {
            accumulate(area, patch.areaSquareMeters);
        }
        const double geometryAreaSquareMeters = combined(area);
        const auto sparse = sampleSphere(view, plane, sparseSamplesPerAxis);
        const auto dense = sampleSphere(view, plane, denseSamplesPerAxis);
        sparseAbsoluteError += std::abs(sparse.estimatedSquareMeters - geometryAreaSquareMeters);
        denseAbsoluteError += std::abs(dense.estimatedSquareMeters - geometryAreaSquareMeters);
        beginCut(page, "sphere", view, plane,
                 std::format("Plocha řezu {} m² · Kruh {} m² · Řez minus kruh {} m² · Rozdíl celkového objemu {} m³",
                             decimal(geometryAreaSquareMeters, 5), decimal(referenceAreaSquareMeters, 5),
                             decimal(geometryAreaSquareMeters - referenceAreaSquareMeters, 5), volumeDifference),
                 cut == 0);
        page << "<template data-section";
        if (referenceRadiusMeters > 0) {
            // Focus on the upper edge of the reference disk. The browser only changes the viewport.
            page << std::format(R"( data-detail-viewbox="-0.06 {} 0.12 0.04")", -referenceRadiusMeters - 0.02);
        }
        page << '>';
        beginPlot(page, plane, "Plocha řezu z produkčních polygonů a přesná kružnice jednotkové koule");
        writePatches(page, reading, "matter");
        writeReference(page, referenceRadiusMeters);
        endPlot(page, plane);
        page << "</template>";
        writeSamplePlot(page, plane, sparse, "sparse", referenceRadiusMeters, geometryAreaSquareMeters);
        writeSamplePlot(page, plane, dense, "dense", referenceRadiusMeters, geometryAreaSquareMeters);
        page << "</template>\n";
    }
    if (!(denseAbsoluteError < sparseAbsoluteError)) {
        throw std::runtime_error(std::format("dense sphere samples had total absolute area error {} m² vs {} m²",
                                             denseAbsoluteError, sparseAbsoluteError));
    }
}
} // namespace derivean::engine::test::spatialAccuracy::cuts
