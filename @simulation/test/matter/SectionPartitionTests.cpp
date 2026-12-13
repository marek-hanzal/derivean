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

void checkAlignedFace(int& failures) {
    // The aligned triangle has a small area from cancellation in the normal.
    // The height comparison still has the full precision of the Z coordinate.
    using namespace world;
    const MaterialVolume lower{{Vector3Double{0, 0, 0.25}, Vector3Double{0.5, 0.5, 0.25},
                                Vector3Double{1, 1 + 1.0 / 64, 0.25}, Vector3Double{0, 0, -0.5}}};
    MatterView view;
    const auto accepted = commitMatter(view, ControlPoints{{lower, {{0, 1}}, 0, {}}}, controlLayout);
    if (!accepted) {
        requireSimulationCondition(failures, false, accepted.error().c_str());
        return;
    }
    for (bool positive : {false, true}) {
        for (double height : {std::nextafter(0.25, 0.0), 0.25, std::nextafter(0.25, 1.0)}) {
            const auto reading = readSection(view, {{0, 0, height}, {1, 0, 0}, {0, 1.25, 0}, positive}).value();
            const bool inside = height < 0.25 || (height == 0.25 && !positive);
            requireSimulationNear(failures, "aligned triangle adjacent height", componentArea(reading, 0),
                                  inside ? 1.0 / 256 : 0, 1e-14, "m2");
        }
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

void checkOriginThird(int& failures, const world::MatterView& view, double width, double rise) {
    // Dividing the span then rounding a tile origin can displace the intercept
    // of a nominal plane through the origin by a fraction of a metre's last bit.
    for (bool positive : {false, true}) {
        checkPartition(failures, view, {{0, 0, 0}, {width, 0, rise}, {0, 1, 0}, positive}, !positive,
                       std::hypot(width, rise));
        checkPartition(failures, view, {{width, 1, rise}, {-width, 0, -rise}, {0, -1, 0}, positive}, !positive,
                       std::hypot(width, rise));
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
    checkAlignedFace(failures);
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
                             return horizontal / 4;
                         }),
          [](int& failureCount, const world::MatterView& view) {
              checkCrossing(failureCount, view, 0, 0, 0.5, true);
          });
    check(adjacentLayers(1, 1,
                         [](double horizontal) {
                             return horizontal / 3;
                         }),
          [](int& failureCount, const world::MatterView& view) {
              checkOriginThird(failureCount, view, 1, 1.0 / 3);
          });
    check(adjacentLayers(1.5, 3,
                         [](double horizontal) {
                             return -horizontal / 3;
                         }),
          [](int& failureCount, const world::MatterView& view) {
              checkOriginThird(failureCount, view, 1.5, -0.5);
          });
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
