#include "SimulationTestSupport.hpp"
#include "matter/ControlVolumes.hpp"

namespace derivean::simulation::test {
namespace {
// Independent integral of the length below a line clipped to a horizontal strip.
double expectedTile(double left, double bottom, double side) {
    const auto primitive = [](double horizontal, double start, double height) {
        const double excess = std::max(0.0, start + 0.25 * horizontal - height);
        return 2 * excess * excess;
    };
    const auto below = [&](double start) {
        const auto integral = [&](double height) {
            return primitive(left + side, start, height) - primitive(left, start, height);
        };
        return integral(bottom) - integral(bottom + side);
    };
    return below(0.15) - below(0.10);
}

void checkWall(int& failures, const world::MatterView& view, double left) {
    constexpr double side = 0.125;
    double areaFirst = 0;
    double areaSecond = 0;
    for (int column = 0; column < 8; ++column) {
        for (int row = 0; row < 8; ++row) {
            const double start = left + column * side;
            const double bottom = row * side;
            const auto tile = readSection(view, {{start, 0, bottom}, {side, 0, 0}, {0, 0, side}, false}).value();
            const auto first = componentArea(tile, 0);
            const auto second = componentArea(tile, 1);
            areaFirst += first;
            areaSecond += second;
            requireSimulationNear(failures, "minority coverage per tile", second, expectedTile(start, bottom, side),
                                  1e-14, "m2");
            requireSimulationNear(failures, "tile closure", first + second, side * side, 1e-14, "m2");
            requireSimulationCondition(failures, second < first, "B is never dominant in a tile");
        }
    }
    requireSimulationNear(failures, "wall A", areaFirst, 0.95, 1e-13, "m2");
    requireSimulationNear(failures, "wall B", areaSecond, 0.05, 1e-13, "m2");
    const auto top = readSection(view, {{left, 0, 1}, {1, 0, 0}, {0, 1, 0}, false}).value();
    requireSimulationNear(failures, "top A", componentArea(top, 0), 1, 1e-13, "m2");
    requireSimulationNear(failures, "top B", componentArea(top, 1), 0, 1e-13, "m2");
}

void checkPartition(int& failures, const world::MatterView& view, const world::SectionPlane& plane, bool above) {
    using namespace world;
    const double area = std::sqrt(1.0 + 0.25 * 0.25);
    for (const int count : {1, 8}) {
        const double width = 1.0 / count;
        double first = 0;
        double second = 0;
        for (int column = 0; column < count; ++column) {
            for (int row = 0; row < count; ++row) {
                const SectionPlane tile{sectionPosition(plane, {column * width, row * width}),
                                        scaleVector(plane.horizontalSpanMeters, width),
                                        scaleVector(plane.verticalSpanMeters, width), plane.positiveNormalSide};
                const auto reading = readSection(view, tile).value();
                const double coveredFirst = componentArea(reading, 0);
                const double coveredSecond = componentArea(reading, 1);
                first += coveredFirst;
                second += coveredSecond;
                if (count > 1) {
                    requireSimulationNear(failures, "upper interface tile A", coveredFirst,
                                          above ? area * width * width : 0, 1e-14, "m2");
                    requireSimulationNear(failures, "upper interface tile B", coveredSecond,
                                          above ? 0 : area * width * width, 1e-14, "m2");
                }
            }
        }
        requireSimulationNear(failures, "upper interface total A", first, above ? area : 0, 1e-13, "m2");
        requireSimulationNear(failures, "upper interface total B", second, above ? 0 : area, 1e-13, "m2");
    }
}

void checkUpperInterface(int& failures, const world::MatterView& view) {
    // At nominal contact choose the requested side. A resolved displacement
    // must pick its actual material regardless of the one-sided preference.
    for (double displacement : {-0x1p-40, 0.0, 0x1p-40}) {
        for (bool positive : {false, true}) {
            const bool above = displacement == 0 ? positive : displacement > 0;
            checkPartition(failures, view, {{1, 0, 0.4 + displacement}, {1, 0, 0.25}, {0, 1, 0}, positive}, above);
            checkPartition(failures, view, {{2, 1, 0.65 + displacement}, {-1, 0, -0.25}, {0, -1, 0}, positive}, above);
        }
    }
    // Crossing a binary64 exponent boundary changes the spacing of the Z coordinates.
    // These translated origins produce the same rounded far corner for every tile.
    for (const int steps : {-33, -17, -15, 15, 17, 33}) {
        const double height = 0.4 + std::ldexp(static_cast<double>(steps), -54);
        for (bool positive : {false, true}) {
            const world::SectionPlane plane{{1, 0, height}, {1, 0, 0.25}, {0, 1, 0}, positive};
            const auto corner = world::sectionPosition(plane, {1, 1});
            // The face rises 1/4 m. Its contact band spans eight steps at 0.65 m.
            // Rounding at the far corner maps 15, 17 and 33 near steps to 7, 9 and 17.
            const bool above = std::abs(steps) == 15 ? positive : steps > 0;
            checkPartition(failures, view, plane, above);
            checkPartition(failures, view, {corner, {-1, 0, -0.25}, {0, -1, 0}, positive}, above);
        }
    }
}

void checkBand(int& failures, const world::SectionReading& reading) {
    requireSimulationNear(failures, "continuous band", componentArea(reading, 1), 0.1, 1e-13, "m2");
    for (const double horizontal : {0.0, 1.0, 2.0}) {
        double lower = 1;
        double upper = 0;
        for (const auto& patch : reading.patches) {
            if (world::pointComponents(*reading.fields, patch.point).front().component != 1) {
                continue;
            }
            for (const auto& vertex : patch.polygon) {
                const auto position = world::sectionPosition(reading.plane, vertex);
                if (std::abs(position.coordinateX - horizontal) < 1e-13) {
                    lower = std::min(lower, position.coordinateZ);
                    upper = std::max(upper, position.coordinateZ);
                }
            }
        }
        requireSimulationNear(failures, "band lower edge", lower, 0.10 + horizontal * 0.25, 1e-13, "m");
        requireSimulationNear(failures, "band upper edge", upper, 0.15 + horizontal * 0.25, 1e-13, "m");
    }
}

void checkSectionNormal(int& failures, world::Vector3Double origin, world::Vector3Double base, world::Vector3Double tip,
                        world::Vector3Double span, double area) {
    using namespace world;
    const MaterialVolume lower{{origin, base, tip, Vector3Double{1, 0, 0}}};
    const MaterialVolume upper{{origin, base, tip, Vector3Double{0, 0, 1}}};
    const ControlPoints points{{lower, {{0, 1}}, 0, {}}, {upper, {{1, 1}}, 0, {}}};
    MatterView view;
    const auto accepted = commitMatter(view, points, controlLayout);
    if (!accepted) {
        requireSimulationCondition(failures, false, accepted.error().c_str());
        return;
    }
    for (const bool positive : {false, true}) {
        const auto face = readSection(view, {origin, span, {0, 1, 0}, positive}).value();
        requireSimulationNear(failures, "slanted contact below", componentArea(face, 0), positive ? 0 : area, 1e-14,
                              "m2");
        requireSimulationNear(failures, "slanted contact above", componentArea(face, 1), positive ? area : 0, 1e-14,
                              "m2");
    }
}

void checkSectionNormals(int& failures) {
    using namespace world;
    MatterView view;
    const auto accepted = commitMatter(view, separatedLayers(true), controlLayout);
    if (!accepted) {
        requireSimulationCondition(failures, false, accepted.error().c_str());
        return;
    }
    for (double width : {0.25, 0.3, 0.4, 0.45}) {
        // Z = X. The triangle has base sqrt(2) * width and perpendicular height one metre.
        checkSectionNormal(failures, {}, {width, 0, width}, {2 * width, 1, 2 * width}, {1, 0, 1},
                           width / std::sqrt(2.0));
        const Vector3Double direction{width, width, width};
        const auto line = readSection(view, {{}, direction, scaleVector(direction, 2), true});
        requireSimulationCondition(failures, !line, "proportional section spans have zero area");
    }
    // Z = 3X through a nonzero origin. Subtracting the origin rounds each edge independently.
    for (double offset : {0.03, 0.06, 0.12}) {
        checkSectionNormal(failures, {-offset, 0, -3 * offset}, {0.125, 0, 0.375}, {0.5, 1, 1.5}, {0.625, 0, 1.875},
                           (0.125 + offset) * std::sqrt(10.0) / 2);
    }
}
} // namespace

int runInclinedLayerTests() {
    using namespace world;
    int failures = 0;
    checkSectionNormals(failures);
    MatterView current;
    const auto accepted = commitMatter(current, inclinedLayer(), controlLayout);
    if (!accepted) {
        requireSimulationCondition(failures, false, accepted.error().c_str());
        return failures;
    }
    const auto section = readSection(current, frontSection(2, 0.5)).value();
    auto refined = controlLayout;
    refined.cellWidthMeters = 0.27;
    for (const auto& view : {current, rebuildIndex(current, refined).value()}) {
        checkUpperInterface(failures, view);
        for (const double left : {0.0, 1.0}) {
            const auto cube = readVolume(view, {{left, 0, 0}, {left + 1, 1, 1}}).value();
            double volume = 0;
            for (const auto& part : cube.contributions) {
                if (pointComponents(*cube.fields, part.point).front().component == 1) {
                    volume += part.occupiedCubicMeters;
                }
            }
            requireSimulationNear(failures, "thin layer", volume, 0.05, 1e-13, "m3");
            requireSimulationNear(failures, "thin layer mass", cube.components.at(1).kilograms, 50, 1e-11, "kg");
            const auto center = readPosition(view, {left + 0.5, 0.5, 0.5}).value();
            requireSimulationCondition(failures,
                                       center.material &&
                                           pointComponents(*center.fields, center.material->point).front().component ==
                                               (left == 0 ? 0U : 1U),
                                       left == 0 ? "left center in A" : "right center in B between 0.475 and 0.525 m");
            checkWall(failures, view, left);
        }
        for (double position : {std::nextafter(1.0, 0.0), 1.0, std::nextafter(1.0, 2.0)}) {
            const auto shared = readPosition(view, {position, 0.25, 0.375}).value();
            requireSimulationCondition(
                failures,
                shared.material && pointComponents(*shared.fields, shared.material->point).front().component == 1,
                "continuous B across shared face");
        }
        for (const bool positive : {false, true}) {
            const auto shared = readSection(view, {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}, positive}).value();
            requireSimulationNear(failures, "shared wall B, one-sided", componentArea(shared, 1), 0.05, 1e-13, "m2");
        }
        for (const bool above : {false, true}) {
            const auto face = readSection(view, {{0, 0, 0.10}, {2, 0, 0.5}, {0, 1, 0}, above}).value();
            requireSimulationNear(failures, "one-sided sloping contact B", componentArea(face, 1),
                                  above ? std::sqrt(4.25) : 0, 1e-13, "m2");
            requireSimulationNear(failures, "one-sided sloping contact A", componentArea(face, 0),
                                  above ? 0 : std::sqrt(4.25), 1e-13, "m2");
        }
        checkBand(failures, readSection(view, frontSection(2, 0)).value());
        const auto cut = readSection(view, section.plane).value();
        checkBand(failures, cut);
        requireSimulationCondition(failures, cut.patches == section.patches, "exact cut unchanged after reindex");
        const auto oblique = readSection(view, {{0, 0, 0}, {2, 1, 0}, {0, 0, 1}}).value();
        requireSimulationNear(failures, "diagonal slice B", componentArea(oblique, 1), std::sqrt(5.0) * 0.05, 1e-13,
                              "m2");
    }
    return failures;
}
} // namespace derivean::simulation::test
