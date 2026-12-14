#include "TerrainControls.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "terrain-detail/fn/SelectDetail.hpp"
#include <cmath>
#include <numbers>

namespace derivean::engine::test::terrainChecks {
namespace {
constexpr double altitude = 8192;
constexpr double spacing = 256;

// Committed geometry controls only. A continuous piecewise linear ridge and a detached
// pair move over a fixed floor. No interpolated position is supplied to the display.
ControlPoints ridge(double crest, bool present) {
    ControlPoints points;
    const auto height = [&](double column) {
        if (!present) {
            return 0.;
        }
        const auto offset = (column - crest) / spacing;
        if (offset == 0) {
            return 192.;
        }
        return offset == -1 ? 64. : offset == -2 ? -32. : 0.;
    };
    for (int index = -6; index < 6; ++index) {
        simulation::test::appendLayer(
            points, index * spacing, spacing,
            [](double) {
                return -128.;
            },
            height,
            [](world::MaterialVolume extent) {
                for (auto& vertex : extent.cornersMeters) {
                    vertex.coordinateY = vertex.coordinateY == 0 ? -512. : 512.;
                }
                return voxelControl::uniformMatter(extent, 0);
            });
    }
    if (present) {
        addBox(points, {crest - 32, 224, 448}, {crest + 32, 288, 512});
        addBox(points, {crest - 96, 224, 416}, {crest - 64, 256, 448});
    }
    return points;
}

camera::FlightView observe(const Coverage& coverage, double azimuth, double radius, double zoom) {
    const Vector3Double right{std::cos(azimuth), std::sin(azimuth), 0};
    const Vector3Double eye{radius * right.coordinateY, -radius * right.coordinateX, altitude};
    auto view = checked(camera::projectFlight({eye, right, {0, 0, 1}, -std::numbers::pi / 2}, coverage.source.revision,
                                              {0, 0, 1440, 900}));
    view.tangentHalfVertical /= zoom;
    return view;
}

double checkView(const Coverage& coverage, const camera::FlightView& view, double crest, bool present) {
    const auto selection = checked(terrainDetail::selectDetail(coverage, view));
    require(selection.nativeRegions.empty() && selection.surfaceTiles.empty(), "distant motion expanded native tiles");
    const auto checkRay = [&](Vector3Double target) {
        const auto projected = camera::clipPosition(view, target);
        require(projected && std::abs(projected->coordinateX) < 1 && std::abs(projected->coordinateY) < 1,
                "motion reference outside field of view");
        const auto travel = world::subtractVectors(target, view.eyeMeters);
        const auto direction = world::normalizeVector(travel);
        const double reference = firstSurface(coverage, view.eyeMeters, direction);
        // Well-conditioned intersections with metre-scale features, within 128 binary64 spacings at 8192 m.
        compare(reference, world::computeVectorLength(travel), "control range [m]", std::ldexp(128., -39));
        compare(selectedHit(coverage, selection, view.eyeMeters, direction), reference,
                "moving front or detached piece range [m]", std::ldexp(128., -39));
    };
    checkRay({crest + 8, 263, present ? 512. : 0.});
    checkRay({crest - 80, 233, present ? 448. : 0.});
    checkRay({crest + 64, -19, present ? 144. : 0.});
    checkRay({crest - 384, -31, present ? 16. : 0.});
    std::optional<double> front;
    for (const auto index : selection.visibleRegions) {
        for (const auto& triangle : coverage.regions[index]->triangles) {
            for (const auto vertex : triangle.cornersMeters) {
                if (vertex.coordinateZ == 192 && vertex.coordinateY == -512) {
                    compare(vertex.coordinateX, crest, "crest position [m]");
                    front = camera::clipPosition(view, vertex).value().coordinateX * view.viewport.widthPixels / 2;
                }
            }
        }
    }
    require(front.has_value() == present, "front did not follow committed presence");
    return front.value_or(0);
}
} // namespace

void checkMotion() {
    std::optional<Coverage> previous;
    std::uint64_t revision = 0;
    double previousPixel = 0, previousCrest = 0;
    for (const int step : {-3, -2, -1, 0, 1, 2, 3, 2, 1, 0, -1, -2, -3}) {
        const double crest = step * spacing;
        auto current = checked(
            terrainDetail::buildCoverage(makeSource(ridge(crest, true), ++revision), previous ? &*previous : nullptr));
        const auto fixed = observe(current, 0, 0, 1);
        const auto pixel = checkView(current, fixed, crest, true);
        const double pixelsPerMeter = fixed.viewport.heightPixels / (2 * fixed.tangentHalfVertical * (altitude - 192));
        // At most six rounded projection operations and subtraction at a scale below 256 px.
        compare(pixel, crest * pixelsPerMeter, "fixed-view front [px]", std::ldexp(16., -44));
        if (previous) {
            compare(pixel - previousPixel, (crest - previousCrest) * pixelsPerMeter, "travel [px/revision]",
                    std::ldexp(32., -44));
        }
        for (const auto zoom : {1., 2., 1.}) {
            checkView(current, observe(current, std::numbers::pi * revision / 6, 512, zoom), crest, true);
        }
        const auto paused = checked(terrainDetail::buildCoverage(current.source, &current));
        require(paused.regions == current.regions, "paused front changed coverage");
        compare(checkView(paused, fixed, crest, true), pixel, "paused front [px]");
        previous = std::move(current);
        previousPixel = pixel;
        previousCrest = crest;
    }
    const auto gone = checked(terrainDetail::buildCoverage(makeSource(ridge(0, false), ++revision), &*previous));
    checkView(gone, observe(gone, 0, 0, 1), previousCrest, false);
    std::puts("S10c | 13 moving revisions, orbit and zoom, reversal, pause and disappearance PASS");
}
} // namespace derivean::engine::test::terrainChecks
