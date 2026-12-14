#include "CutMarkup.hpp"

#include "matter-section/fn/ReadExactSection.hpp"
#include "matter-section/fn/ReadSection.hpp"
#include "matter-section/schema/SectionCoordinate.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/MaterialFields.hpp"
#include <algorithm>
#include <cmath>
#include <format>
#include <ostream>
#include <stdexcept>
#include <utility>

namespace derivean::engine::test::spatialAccuracy::cuts {
namespace {
constexpr double leftMarginMeters = 0.13;
constexpr double otherMarginMeters = 0.12;
constexpr double labelSizeMeters = 0.055;
constexpr double tickMeters = 0.5;

std::string cutRevision(const world::MatterView& view) {
#ifdef DERIVEAN_SPATIAL_DISPLAY_REVISION
    return std::format("Revize snímku {} · Git {}", view->fields->revision, DERIVEAN_SPATIAL_DISPLAY_REVISION);
#else
    return std::format("Revize snímku {} · Kontroly DeRiveanu #504", view->fields->revision);
#endif
}

void writeCrop(std::ostream& page, const world::SectionPlane& plane, std::string_view style) {
    page << std::format(R"(<rect class="{}" x="{}" y="{}" width="{}" height="{}"/>)", style,
                        plane.originMeters.coordinateX,
                        -plane.originMeters.coordinateZ - plane.verticalSpanMeters.coordinateZ,
                        plane.horizontalSpanMeters.coordinateX, plane.verticalSpanMeters.coordinateZ);
}
} // namespace

double planeOffsetMeters(int cut) {
    return static_cast<double>(cut) / cutsPerMeter;
}

std::string decimal(double value, int decimals) {
    auto formatted = std::format("{:.{}f}", value, decimals);
    std::ranges::replace(formatted, '.', ',');
    return formatted;
}

world::SectionPlane verticalCut(double minimumX, double maximumX, double minimumZ, double maximumZ,
                                double offsetMeters) {
    return {{minimumX, offsetMeters, minimumZ}, {maximumX - minimumX, 0, 0}, {0, 0, maximumZ - minimumZ}, false};
}

world::SectionReading checkedSection(const world::MatterView& view, const world::SectionPlane& plane) {
    // The exported cut uses exact geometry even when varying fields only exist elsewhere in the snapshot.
    auto reading = world::readExactSection(view, plane);
    if (!reading) {
        throw std::runtime_error(
            std::format("section at Y = {:.17g} m: {}", plane.originMeters.coordinateY, reading.error()));
    }
    if (reading->fields != view->fields) {
        throw std::runtime_error("section returned different snapshot fields");
    }
    const double areaScale = plane.horizontalSpanMeters.coordinateX * plane.verticalSpanMeters.coordinateZ;
    for (const auto& patch : reading->patches) {
        if (patch.polygon.size() < 3) {
            throw std::runtime_error("display section has a degenerate polygon");
        }
        double twiceArea = 0;
        auto previous = patch.polygon.back();
        for (auto vertex : patch.polygon) {
            twiceArea += previous.horizontal * vertex.vertical - previous.vertical * vertex.horizontal;
            previous = vertex;
        }
        // Independent shoelace check of the displayed vertices against the production area. Allow
        // 64 binary64 unit roundoffs on the whole query rectangle, including tiny clipped patches.
        if (!(std::abs(std::abs(twiceArea) * areaScale / 2 - patch.areaSquareMeters) <= 0x1p-47 * areaScale)) {
            throw std::runtime_error("display section polygon disagrees with production area");
        }
    }
    return std::move(*reading);
}

void beginCut(std::ostream& page, std::string_view fixture, const world::MatterView& view,
              const world::SectionPlane& plane, std::string_view measurement, bool initial) {
    const std::string offset = decimal(plane.originMeters.coordinateY, 3);
    const std::string planeLabel = std::format(
        "Y = {} m · X ∈ [{}, {}] m · Z ∈ [{}, {}] m · strana +Y", offset, decimal(plane.originMeters.coordinateX, 3),
        decimal(plane.originMeters.coordinateX + plane.horizontalSpanMeters.coordinateX, 3),
        decimal(plane.originMeters.coordinateZ, 3),
        decimal(plane.originMeters.coordinateZ + plane.verticalSpanMeters.coordinateZ, 3));
    page << std::format(
        R"(<template data-cut="{}" data-offset="{} m" data-plane="{}" data-snapshot="{}" data-measurement="{}"{}>)",
        fixture, offset, planeLabel, cutRevision(view), measurement, initial ? " data-initial" : "");
}

void beginPlot(std::ostream& page, const world::SectionPlane& plane, std::string_view title) {
    const double left = plane.originMeters.coordinateX - leftMarginMeters;
    const double top = -plane.originMeters.coordinateZ - plane.verticalSpanMeters.coordinateZ - otherMarginMeters;
    const double width = plane.horizontalSpanMeters.coordinateX + leftMarginMeters + otherMarginMeters;
    const double height = plane.verticalSpanMeters.coordinateZ + 2 * otherMarginMeters;
    page << std::format(
        R"(<svg role="img" aria-label="{}" viewBox="{} {} {} {}"><rect class="frame" x="{}" y="{}" width="{}" height="{}"/>)",
        title, left, top, width, height, left, top, width, height);
    writeCrop(page, plane, "known");
}

void endPlot(std::ostream& page, const world::SectionPlane& plane, std::optional<double> indexBoundaryMeters) {
    const double minimumX = plane.originMeters.coordinateX;
    const double maximumX = minimumX + plane.horizontalSpanMeters.coordinateX;
    const double minimumZ = plane.originMeters.coordinateZ;
    const double maximumZ = minimumZ + plane.verticalSpanMeters.coordinateZ;
    page << std::format(R"(<g font-size="{}">)", labelSizeMeters);
    for (int tick = static_cast<int>(std::ceil(minimumX / tickMeters)); tick <= maximumX / tickMeters; ++tick) {
        const double coordinateX = tick * tickMeters;
        page << std::format(
            R"(<path class="grid-line" d="M{} {}V{}"/><text x="{}" y="{}" text-anchor="middle">{}</text>)", coordinateX,
            -minimumZ, -maximumZ, coordinateX, -minimumZ + 0.078, decimal(coordinateX, 1));
    }
    for (int tick = static_cast<int>(std::ceil(minimumZ / tickMeters)); tick <= maximumZ / tickMeters; ++tick) {
        const double coordinateZ = tick * tickMeters;
        page << std::format(R"(<path class="grid-line" d="M{} {}H{}"/><text x="{}" y="{}" text-anchor="end">{}</text>)",
                            minimumX, -coordinateZ, maximumX, minimumX - 0.012, -coordinateZ + 0.018,
                            decimal(coordinateZ, 1));
    }
    page << std::format(
        R"(<text x="{}" y="{}" text-anchor="end">X</text><text x="{}" y="{}" text-anchor="end">Z</text></g>)", maximumX,
        -minimumZ + 0.078, minimumX - 0.012, -maximumZ - 0.028);
    if (indexBoundaryMeters) {
        page << std::format(R"(<path class="index-boundary" d="M{} {}V{}"/>)", *indexBoundaryMeters, -minimumZ,
                            -maximumZ);
    }
    writeCrop(page, plane, "crop-edge");
    page << "</svg>";
}

void writePatches(std::ostream& page, const world::SectionReading& reading, std::string_view style,
                  std::optional<bool> thinLayer) {
    // SVG 2, chapter 9.3. All subpaths trace production section polygons. The
    // plot rounds positions to micrometres; numeric area comes from the read.
    page << std::format(R"(<path class="{}" d=")", style);
    for (const auto& patch : reading.patches) {
        if (thinLayer) {
            const auto components = world::pointComponents(*reading.fields, patch.point);
            const bool thin = components.size() == 1 && components.front().component == 1;
            if (thin != *thinLayer) {
                continue;
            }
        }
        char command = 'M';
        for (const auto& vertex : patch.polygon) {
            const auto meters = world::sectionPosition(reading.plane, vertex);
            page << std::format("{}{:.6f} {:.6f}", command, meters.coordinateX, -meters.coordinateZ);
            command = 'L';
        }
        page << 'Z';
    }
    page << "\"/>";
}
} // namespace derivean::engine::test::spatialAccuracy::cuts
