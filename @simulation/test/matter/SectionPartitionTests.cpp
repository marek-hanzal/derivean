#include "SimulationTestSupport.hpp"
#include "matter/ControlVolumes.hpp"

namespace derivean::simulation::test {
namespace {
void checkPartition(int& failures, const world::MatterView& view, const world::SectionPlane& plane,
                    double firstFraction, double area = std::sqrt(1.0 + 0.25 * 0.25), bool firstAtLeft = true) {
    using namespace world;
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
                    const bool forward = plane.horizontalSpanMeters.coordinateX > 0;
                    const int physicalColumn = forward ? column : count - column - 1;
                    // In the inclined control A is above the band. In adjacentLayers A is below.
                    const int fromFirst = firstAtLeft ? physicalColumn : count - physicalColumn - 1;
                    const double coveredWidth = std::clamp(firstFraction - fromFirst * width, 0.0, width);
                    requireSimulationNear(failures, "partitioned interface tile A", coveredFirst,
                                          area * coveredWidth * width, 1e-14, "m2");
                    requireSimulationNear(failures, "partitioned interface tile B", coveredSecond,
                                          area * (width - coveredWidth) * width, 1e-14, "m2");
                }
            }
        }
        requireSimulationNear(failures, "partitioned interface total A", first, area * firstFraction, 1e-13, "m2");
        requireSimulationNear(failures, "partitioned interface total B", second, area * (1 - firstFraction), 1e-13,
                              "m2");
    }
}

void checkCrossing(int& failures, const world::MatterView& view, double left, double height, double firstFraction,
                   bool firstAtLeft) {
    constexpr double change = 0x1p-48;
    constexpr double slope = 0.25 + change;
    const double area = std::hypot(1.0, slope);
    for (bool positive : {false, true}) {
        const world::SectionPlane forward{{left, 0, height - change / 2}, {1, 0, slope}, {0, 1, 0}, positive};
        const world::SectionPlane reverse{sectionPosition(forward, {1, 1}), {-1, 0, -slope}, {0, -1, 0}, positive};
        checkPartition(failures, view, forward, firstFraction, area, firstAtLeft);
        checkPartition(failures, view, reverse, firstFraction, area, firstAtLeft);
    }
}

void checkUpperInterface(int& failures, const world::MatterView& view) {
    // The stored left corner is one unit of 2^-54 below 0.4. The cut starts
    // 31 units below the face and ends 32 above it. A covers the last 32/63.
    checkCrossing(failures, view, 1, 0.4, 32.0 / 63, false);
    // The two rounded upper faces can lie on different sides of the contact
    // tolerance. Joining the rectangles must preserve both individual answers.
    for (int steps : {4, -5}) {
        const double height = (0.65 - 0.5) + steps * 0x1p-53;
        const world::SectionPlane plane{{0, 0, height}, {2, 0, 0.5}, {0, 1, 0}, steps < 0};
        const auto left = readSection(view, {{0, 0, height}, {1, 0, 0.25}, {0, 1, 0}, steps < 0}).value();
        const auto right = readSection(view, {{1, 0, height + 0.25}, {1, 0, 0.25}, {0, 1, 0}, steps < 0}).value();
        const auto whole = readSection(view, plane).value();
        for (unsigned component : {0, 1}) {
            requireSimulationNear(failures, "joined interface area", componentArea(whole, component),
                                  componentArea(left, component) + componentArea(right, component), 1e-13, "m2");
        }
    }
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
            const bool above = steps > 0;
            checkPartition(failures, view, plane, above);
            checkPartition(failures, view, {corner, {-1, 0, -0.25}, {0, -1, 0}, positive}, above);
        }
    }
}

template <typename Contact> ControlPoints adjacentLayers(double width, int upperPieces, Contact contact) {
    const auto material = [](std::uint32_t component) {
        return [=](world::MaterialVolume extent) {
            return world::MaterialPointInput{extent, {{component, 1}}, 0, {}};
        };
    };
    ControlPoints points;
    appendLayer(
        points, 0, width,
        [](double) {
            return -0.75;
        },
        contact, material(0));
    const double pieceWidth = width / upperPieces;
    for (int piece = 0; piece < upperPieces; ++piece) {
        appendLayer(
            points, piece * pieceWidth, pieceWidth, contact,
            [](double) {
                return 0.75;
            },
            material(1));
    }
    return points;
}

void checkThirds(int& failures, const world::MatterView& view) {
    // All corners are dyadic. Dividing the normal components to get a slope
    // of 1/3 before projection loses the exact coincidence of the planes.
    for (double offset : {-0x1p-49, -0x1p-50, 0.0, 0x1p-50, 0x1p-49}) {
        for (bool positive : {false, true}) {
            const bool below = std::abs(offset) <= 0x1p-50 ? !positive : offset < 0;
            checkPartition(failures, view, {{0, 0, -0.25 + offset}, {1.5, 0, 0.5}, {0, 1, 0}, positive}, below,
                           std::sqrt(2.5));
            checkPartition(failures, view, {{1.5, 1, 0.25 + offset}, {-1.5, 0, -0.5}, {0, -1, 0}, positive}, below,
                           std::sqrt(2.5));
        }
    }
}

void checkTranslatedThirds(int& failures) {
    // At large coordinates the rounding of a tile origin depends on its absolute
    // position even if the supporting plane passes nearly through zero.
    for (double left : {-6371000.0, -33.0, 0.0, 32.0, 6371000.0}) {
        const double height = left / 3;
        const double rise = (left + 1) / 3 - height;
        auto points = adjacentLayers(1, 1, [=](double horizontal) {
            return horizontal * rise;
        });
        const world::Vector3Double translation{left, 0, height};
        for (auto& point : points) {
            for (auto& corner : point.extent.cornersMeters) {
                corner = addVectors(corner, translation);
            }
        }
        auto layout = controlLayout;
        layout.coverage = planetBox(layout.coverage, translation);
        world::MatterView current;
        const auto accepted = commitMatter(current, points, layout);
        if (!accepted) {
            requireSimulationCondition(failures, false, accepted.error().c_str());
            continue;
        }
        for (double spacing : {0.5, 0.27}) {
            layout.cellWidthMeters = spacing;
            const auto view = rebuildIndex(current, layout).value();
            for (bool positive : {false, true}) {
                const double area = std::hypot(1.0, rise);
                checkPartition(failures, view, {translation, {1, 0, rise}, {0, 1, 0}, positive}, !positive, area);
                checkPartition(failures, view, {{left + 1, 1, height + rise}, {-1, 0, -rise}, {0, -1, 0}, positive},
                               !positive, area);
            }
        }
    }
}

double nearCellBoundary(double horizontal) {
    return 0.5 + (horizontal - 1) * 0x1p-50;
}

void checkSmallSlopes(int& failures, const world::MatterView& view) {
    for (bool positive : {false, true}) {
        checkPartition(failures, view, {{0, 0, 0.25 + 0x1p-53}, {1, 0, 0}, {0, 1, 0}, positive}, !positive, 1);
    }
}

void checkCellBoundary(int& failures, const world::MatterView& view) {
    // At a half-metre cell wall the lower material ends in the preceding cell.
    // The thin tilted rectangle can lie entirely in the next one within the contact band.
    for (double offset : {0x1p-51, 0x1p-50, 0x1p-48}) {
        for (bool positive : {false, true}) {
            // Three epsilons over one metre plus half a spacing at Z=0.5
            // covers 2^-51 m. At 2^-50 m the section is inside the upper layer.
            const bool below = offset == 0x1p-51 && !positive;
            checkPartition(failures, view, {{0, 0, nearCellBoundary(0) + offset}, {1, 0, 0x1p-50}, {0, 1, 0}, positive},
                           below, 1);
            checkPartition(failures, view,
                           {{1, 1, nearCellBoundary(1) + offset}, {-1, 0, -0x1p-50}, {0, -1, 0}, positive}, below, 1);
        }
    }
}

void checkUnequalFaces(int& failures, const world::MatterView& view) {
    // The same supporting plane bounds a two-metre layer and two one-metre pieces.
    for (double offset : {-0x1.8p-50, 0.0, 0x1.8p-50}) {
        for (bool positive : {false, true}) {
            const bool below = offset == 0 ? !positive : offset < 0;
            checkPartition(failures, view, {{0, 0, offset}, {2, 0, 0.5}, {0, 1, 0}, positive}, below, std::sqrt(4.25));
        }
    }
}
} // namespace

int runSectionPartitionTests() {
    int failures = 0;
    const auto check = [&](const ControlPoints& points, auto verify) {
        world::MatterView current;
        const auto accepted = commitMatter(current, points, controlLayout);
        if (!accepted) {
            requireSimulationCondition(failures, false, accepted.error().c_str());
            return;
        }
        for (double spacing : {0.5, 0.27}) {
            auto layout = controlLayout;
            layout.cellWidthMeters = spacing;
            verify(failures, rebuildIndex(current, layout).value());
        }
    };
    check(inclinedLayer(), checkUpperInterface);
    check(adjacentLayers(1, 1,
                         [](double horizontal) {
                             return 0.25 + horizontal * 0x1p-52;
                         }),
          checkSmallSlopes);
    check(adjacentLayers(1, 1, nearCellBoundary), checkCellBoundary);
    check(adjacentLayers(1, 1,
                         [](double horizontal) {
                             return horizontal / 4;
                         }),
          [](int& failureCount, const world::MatterView& view) {
              checkCrossing(failureCount, view, 0, 0, 0.5, true);
          });
    checkTranslatedThirds(failures);
    check(adjacentLayers(1.5, 1,
                         [](double horizontal) {
                             return horizontal / 3 - 0.25;
                         }),
          checkThirds);
    check(adjacentLayers(2, 2,
                         [](double horizontal) {
                             return horizontal / 4;
                         }),
          checkUnequalFaces);
    return failures;
}
} // namespace derivean::simulation::test
