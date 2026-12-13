#include "SimulationTestSupport.hpp"
#include "matter/ControlVolumes.hpp"

namespace derivean::simulation::test {
namespace {
using namespace world;

void checkSurface(int& failures, const MatterView& view, SectionPlane plane, bool exposed) {
    const double area = computeVectorLength(orientedAreaVector(plane.horizontalSpanMeters, plane.verticalSpanMeters));
    const auto full = readSection(view, plane).value();
    const double expectedFirst = plane.positiveNormalSide && !exposed ? area : 0;
    const double expectedSecond = plane.positiveNormalSide ? 0 : area;
    requireSimulationNear(failures, "upper material across interface", componentArea(full, 0), expectedFirst, 1e-13,
                          "m2");
    requireSimulationNear(failures, "lower material across interface", componentArea(full, 1), expectedSecond, 1e-13,
                          "m2");
    double first = 0;
    double second = 0;
    for (int column = 0; column < 8; ++column) {
        for (int row = 0; row < 8; ++row) {
            const SectionCoordinate lower{column / 8.0, row / 8.0};
            const SectionCoordinate upper{(column + 1) / 8.0, (row + 1) / 8.0};
            const auto part = clipSection(full, lower, upper).value();
            requireSimulationCondition(failures,
                                       part.fields == full.fields && part.plane.originMeters == plane.originMeters,
                                       "tile retains source revision and coordinates");
            for (const auto& patch : part.patches) {
                for (const auto vertex : patch.polygon) {
                    requireSimulationCondition(
                        failures,
                        vertex.horizontal >= lower.horizontal && vertex.horizontal <= upper.horizontal &&
                            vertex.vertical >= lower.vertical && vertex.vertical <= upper.vertical,
                        "clipped vertex stays in tile");
                }
            }
            const double upperArea = componentArea(part, 0);
            const double lowerArea = componentArea(part, 1);
            first += upperArea;
            second += lowerArea;
            requireSimulationNear(failures, "tile upper material", upperArea, expectedFirst / 64, 1e-14, "m2");
            requireSimulationNear(failures, "tile lower material", lowerArea, expectedSecond / 64, 1e-14, "m2");
        }
    }
    requireSimulationNear(failures, "partitioned upper material", first, expectedFirst, 1e-13, "m2");
    requireSimulationNear(failures, "partitioned lower material", second, expectedSecond, 1e-13, "m2");
}

void checkBothDirections(int& failures, const MatterView& view, double left, double bottom, double rise, bool exposed) {
    for (bool positive : {false, true}) {
        checkSurface(failures, view, {{left, 0, bottom}, {1, 0, rise}, {0, 1, 0}, positive}, exposed);
        checkSurface(failures, view, {{left + 1, 1, bottom + rise}, {-1, 0, -rise}, {0, -1, 0}, positive}, exposed);
    }
}

void checkBand(int& failures, const ControlPoints& points, bool exposed = false) {
    MatterView current;
    commitMatter(current, points, controlLayout).value();
    const double left = 0.1 + 0.25 + 0.05;
    const double right = 0.1 + 0.5 + 0.05;
    for (double width : {0.5, 0.27}) {
        auto layout = controlLayout;
        layout.cellWidthMeters = width;
        const auto view = rebuildIndex(current, layout).value();
        checkBothDirections(failures, view, 1, left, right - left, exposed);
        if (!exposed) {
            checkBothDirections(failures, view, 1, 0.4, 0.25, false);
            const auto totals = readVolume(view, {{1, 0, 0}, {2, 1, 1}}).value();
            requireSimulationNear(failures, "right cube A", totals.components.at(0).kilograms, 950, 1e-10, "kg");
            requireSimulationNear(failures, "right cube B", totals.components.at(1).kilograms, 50, 1e-10, "kg");
        }
    }
}

void checkFreeSurface(int& failures) {
    ControlPoints points;
    appendLayer(
        points, 0, 1,
        [](double) {
            return 0.;
        },
        [](double horizontal) {
            return horizontal == 0 ? 0.11 : 0.14;
        },
        [](MaterialVolume extent) {
            return MaterialPointInput{extent, {{1, 1000 * materialVolumeCubicMeters(extent)}}, 0, {}};
        });
    MatterView current;
    commitMatter(current, points, controlLayout).value();
    auto layout = controlLayout;
    for (double width : {0.5, 0.27}) {
        layout.cellWidthMeters = width;
        checkBothDirections(failures, rebuildIndex(current, layout).value(), 0, 0.11, 0.14 - 0.11, true);
    }
    const auto full = readSection(current, frontSection(1, 0)).value();
    requireSimulationCondition(failures,
                               !clipSection(full, {0, 0}, {1, 0}) && !clipSection(full, {-1, 0}, {1, 1}) &&
                                   !clipSection(full, {0, 0}, {1, 2}) && !clipSection({}, {0, 0}, {1, 1}),
                               "reject invalid section windows and absent state");
}

void checkAdjacentFaces(int& failures) {
    // Four pieces at the edge of a 12 by 12 partition. Rounding the inclined
    // heights creates distinct nearly parallel faces that meet along an edge.
    ControlPoints pieces;
    ControlPoints band;
    const auto lower = [](double) {
        return -0.0625;
    };
    const auto contact = [](double) {
        return 0.;
    };
    const auto upper = [](double) {
        return 0.25;
    };
    const auto material = [](unsigned component) {
        return [=](MaterialVolume extent) {
            return MaterialPointInput{extent, {{component, 1}}, 0, {}};
        };
    };
    appendLayer(band, 0, 1, lower, contact, material(1));
    appendLayer(band, 0, 1, contact, upper, material(0));
    for (int column : {0, 1}) {
        for (int row : {10, 11}) {
            for (auto piece : band) {
                for (auto& corner : piece.extent.cornersMeters) {
                    corner.coordinateX = (corner.coordinateX + column) / 12;
                    corner.coordinateY = (corner.coordinateY + row) / 12;
                    corner.coordinateZ =
                        corner.coordinateZ > 0 ? 1 : 0.5 + 0.25 * corner.coordinateX + corner.coordinateZ;
                }
                piece.components.front().kilograms = 1000 * materialVolumeCubicMeters(piece.extent);
                pieces.push_back(piece);
            }
        }
    }
    const double area = std::hypot(1., 0.25) / 144;
    for (int iteration = 0; iteration < 2; ++iteration) {
        MatterView view;
        commitMatter(view, pieces, controlLayout).value();
        for (bool positive : {false, true}) {
            const auto full = readSection(view, {{0, 0, 0.5}, {1, 0, 0.25}, {0, 1, 0}, positive}).value();
            requireSimulationNear(failures, "four adjacent pieces", componentArea(full, 0) + componentArea(full, 1),
                                  4 * area, 1e-14, "m2");
            for (int column : {0, 1}) {
                for (int row : {10, 11}) {
                    const auto tile =
                        clipSection(full, {column / 12., row / 12.}, {(column + 1) / 12., (row + 1) / 12.}).value();
                    requireSimulationNear(failures, "each shared piece counted once",
                                          componentArea(tile, 0) + componentArea(tile, 1), area, 1e-14, "m2");
                }
            }
        }
        std::ranges::reverse(pieces);
    }
}

void checkShallowSlope(int& failures) {
    for (const double rise : {0x1p-10, 0x1p-512, 0x1p-513, 0x1p-1000}) {
        ControlPoints points;
        appendLayer(
            points, 0, 1,
            [](double) {
                return -1.;
            },
            [=](double horizontal) {
                return rise * horizontal;
            },
            [](MaterialVolume extent) {
                return MaterialPointInput{extent, {{0, 1}}, 0, {}};
            });
        MatterView current;
        commitMatter(current, points, controlLayout).value();
        for (bool positive : {false, true}) {
            const auto cut = readSection(current, {{0, 0, rise / 2}, {1, 0, 0}, {0, 1, 0}, positive}).value();
            requireSimulationNear(failures, "free surface crossed at half width", componentArea(cut, 0), 0.5, 1e-14,
                                  "m2");
        }
    }
}
} // namespace

int runSectionInterfaceTests() {
    int failures = 0;
    checkBand(failures, inclinedLayer());
    for (const std::size_t start : {30, 24}) {
        auto mirrored = inclinedLayer();
        auto split = mirrored;
        const auto count = split.size();
        for (std::size_t index = start; index < count; ++index) {
            for (auto& corner : mirrored[index].extent.cornersMeters) {
                corner.coordinateY = 1 - corner.coordinateY;
            }
            auto half = split[index];
            half.components.front().kilograms /= 2;
            for (auto& corner : half.extent.cornersMeters) {
                corner.coordinateY /= 2;
            }
            split[index] = half;
            for (auto& corner : half.extent.cornersMeters) {
                corner.coordinateY += 0.5;
            }
            split.push_back(half);
        }
        checkBand(failures, mirrored);
        checkBand(failures, split);
    }
    auto exposed = inclinedLayer();
    exposed.resize(30);
    checkBand(failures, exposed, true);
    checkFreeSurface(failures);
    checkAdjacentFaces(failures);
    checkShallowSlope(failures);
    return failures;
}
} // namespace derivean::simulation::test
