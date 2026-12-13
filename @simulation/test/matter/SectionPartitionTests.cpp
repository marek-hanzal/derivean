#include "SimulationTestSupport.hpp"
#include "matter/ControlVolumes.hpp"

namespace derivean::simulation::test {
namespace {
void checkPartition(int& failures, const world::MatterView& view, const world::SectionPlane& plane, bool exposesFirst,
                    double area = std::sqrt(1.0 + 0.25 * 0.25)) {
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
                    requireSimulationNear(failures, "partitioned interface tile A", coveredFirst,
                                          exposesFirst ? area * width * width : 0, 1e-14, "m2");
                    requireSimulationNear(failures, "partitioned interface tile B", coveredSecond,
                                          exposesFirst ? 0 : area * width * width, 1e-14, "m2");
                }
            }
        }
        requireSimulationNear(failures, "partitioned interface total A", first, exposesFirst ? area : 0, 1e-13, "m2");
        requireSimulationNear(failures, "partitioned interface total B", second, exposesFirst ? 0 : area, 1e-13, "m2");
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
