#include "SpatialFixture.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-body/fn/Placement.hpp"
#include "world-body/fn/ReadFrame.hpp"

namespace derivean::simulation::test {
namespace {
using namespace spatial;
constexpr PartIdentity shell{1, 1}, contents{2, 1};
constexpr Quaternion rotation{.75, {.25, -.5, .125}};

void cavity(int& failures) {
    auto inventory = stock();
    MovingPart hollow{{portion(middle, 26., 52.), portion(middle, 1., 3.)}, {}, {}, {}};
    // A three-by-three open channel with one contrasting vein along a side.
    for (int across = -1; across <= 1; ++across) {
        for (int up = -1; up <= 1; ++up) {
            if (!across && !up) {
                continue;
            }
            for (int depth = -1; depth <= 1; ++depth) {
                const std::size_t ordinal = across == 1 && !up ? 1 : 0;
                hollow.layout.patches.push_back({{double(across), double(up), double(depth)}, 1., {{ordinal}}});
            }
        }
    }
    const MovingPart inside{{portion(middle, 2., 5., true)}, {{}, axes, {}, {{{}, .125, {{0}}}}}, {}, {}};
    requireSimulationCondition(failures,
                               assignMaterial(inventory, middle, {}) && assignPart(inventory, shell, hollow) &&
                                   assignPart(inventory, contents, inside),
                               "Independent contents in open channel");
    for (const auto& orientation : {Quaternion{}, rotation, Quaternion{}}) {
        requireSimulationCondition(failures, placePart(inventory, shell, {}, orientation),
                                   "Turn shell around free stock");
        const auto frame = ownerFrame(inventory, shell);
        const auto vein = materialAtPoint(inventory, planetPosition(frame, {1., 0., 0.}));
        requireSimulationCondition(failures,
                                   vein.owners == std::vector{PortionAddress{shell, 1}} &&
                                       materialAtPoint(inventory, {}).owners ==
                                           std::vector{PortionAddress{contents, 0}} &&
                                       inventory.movingParts.at(contents).orientation.scalar == 1.,
                                   "Vein turns but cavity contents keep their frame");
        const auto probe = planetCube(frame, {{}, axes, 3.});
        const auto sample = sampleMaterial(inventory, {}, probe);
        if (!sample) {
            requireSimulationCondition(failures, false, "Rotated tunnel query");
            continue;
        }
        double mass = 0., energy = 0.;
        bool passage = false;
        for (std::size_t index = 0; index < sample->shares.size(); ++index) {
            const auto& share = sample->shares[index];
            mass += share.massKilograms;
            energy += share.internalEnergyJoules;
            if (share.region.state == MaterialState::Empty) {
                passage = hasPassage(*sample, index, 4, 5);
            }
        }
        requireSimulationCondition(failures, passage, "Channel still connects both ends");
        requireSimulationNear(failures, "Shell, vein and contents", mass, 29., 1.e-10, "kg");
        requireSimulationNear(failures, "Energy across frames", energy, 60., 1.e-10, "J");
    }
}

void narrowCorner(int& failures) {
    auto inventory = stock(2);
    const auto crossed = intersectCube(*inventory.grid, {}, {{0., 3., 3.}, axes, 4.}).value();
    for (const auto& root : crossed.parts) {
        requireSimulationCondition(failures, assignMaterial(inventory, root.address, {}), "Free space at a join");
    }
    auto frame = bodyFrame({}, unitRotation(rotation).value());
    frame.originMeters = {1.e-5 - planetVector(frame, {.5, -.5, -.5}).coordinateX, 3., 3.};
    const auto point = planetPosition(frame, {.5 - 2.5e-6, -.5 + 2.5e-6, -.5 + 2.5e-6});
    const VolumeAddress origin{centerBlock, {0, 1, 1}};
    MovingPart part{{portion(origin)}, {frame.originMeters, axes, {}, {{{}, 1., {{0}}}}}, rotation, {}};
    requireSimulationCondition(failures,
                               assignPart(inventory, shell, part) &&
                                   materialAtPoint(inventory, point).owners == std::vector{PortionAddress{shell, 0}},
                               "A corner enters a second root below the large probe volume threshold");
    const auto probe = sampleMaterial(inventory, {}, {point, axes, 1.e-6}).value();
    requireSimulationCondition(failures,
                               probe.shares.size() == 1 && probe.shares[0].region == materialAtPoint(inventory, point),
                               "Microscopic probe resolves the whole corner");
    part.layout.originMeters = point;
    part.layout.patches.front().edgeMeters = 1.e-6;
    part.orientation = {};
    requireSimulationCondition(failures, !assignPart(inventory, contents, part), "No stock inside the occupied corner");
}

void curvedBoundary(int& failures) {
    const Vector3Double position{radius, 0., 0.};
    const MetricCube probe{position, axes, 4.};
    auto empty = stock();
    const auto roots = intersectCube(*empty.grid, {}, probe).value();
    for (const auto& root : roots.parts) {
        requireSimulationCondition(failures, assignMaterial(empty, root.address, {}), "Open spherical boundary");
    }
    MovingPart part{{portion(roots.parts.front().address, 6.)}, {position, axes, {}, {}}, {}, {}};
    for (double across : {-.5, .5}) {
        for (double up : {-.5, .5}) {
            for (double depth : {-.5, .5}) {
                part.layout.patches.push_back({{across, up, depth}, 1., {{0}}});
            }
        }
    }
    for (const auto& orientation : {rotation, Quaternion{1., {0., .25, 0.}}, Quaternion{1., {.25, .25, .25}}}) {
        auto inventory = empty;
        part.orientation = orientation;
        requireSimulationCondition(failures, assignPart(inventory, shell, part), "Turn across a curved root");
        const auto sample = sampleMaterial(inventory, {}, probe).value();
        requireSimulationCondition(failures, sample.components.size() == 2 && sample.shares.size() == 2,
                                   "A curved auxiliary cut leaves one connected part and one exterior");
        requireSimulationNear(failures, "No internal faces", areaOf(sample), 24., 1.e-9, "m^2");
    }
}

void frameAgreement(int& failures) {
    auto inventory = stock();
    MovingPart part{{portion(middle)}, {{}, axes, {}, {{{}, 1., {{0}}}}}, {1., {12., 7., 11.}}, {}};
    requireSimulationCondition(failures, assignMaterial(inventory, middle, {}) && assignPart(inventory, shell, part),
                               "General material orientation");
    const auto reading = readFrame(inventory, materialAtPoint(inventory, {}), {{}, axes, .125});
    requireSimulationCondition(failures,
                               reading.sameCenterMaterial && reading.localVolumeFraction &&
                                   std::abs(*reading.localVolumeFraction - 1.) < 1.e-12,
                               "The reconstructed cube remains orthonormal");
    const auto frame = ownerFrame(inventory, shell);
    const auto edge = planetCube(frame, {{.5, 0., 0.}, axes, .125});
    const auto sample = sampleMaterial(inventory, {}, edge).value();
    for (const auto& share : sample.shares) {
        if (share.region.owners.empty()) {
            continue;
        }
        const auto local = readFrame(inventory, share.region, edge);
        requireSimulationNear(failures, "Half a local patch", local.localVolumeFraction.value(), .5, 1.e-12,
                              "fraction");
        requireSimulationNear(failures, "Local and planet clips agree", local.localVolumeFraction.value(),
                              share.volumeCubicMeters * 512., 1.e-12, "fraction");
    }
}

void seam(int& failures) {
    auto inventory = stock();
    const double coordinate = radius / std::sqrt(2.);
    const Vector3Double position{coordinate, coordinate, 0.};
    const MetricCube envelope{position, axes, 2.};
    const auto crossed = intersectCube(*inventory.grid, {}, envelope).value();
    VolumePartition refined;
    for (const auto& root : crossed.parts) {
        requireSimulationCondition(failures, assignMaterial(inventory, root.address, {}),
                                   "Empty space across panel and radial seam");
    }
    requireSimulationCondition(
        failures,
        assignMaterial(inventory, middle, {}) &&
            splitVolume(*inventory.grid, refined, crossed.parts.front().address, Division::Horizontal),
        "One side refined");
    MovingPart specimen{{portion(middle, 5., 13.)}, {{}, axes, {}, {{{}, .5, {{0}}}}}, {}, {}};
    requireSimulationCondition(failures,
                               assignPart(inventory, shell, specimen) &&
                                   placePart(inventory, shell, position, rotation) &&
                                   !inventory.partIndex.contains(middle),
                               "Reindex only actual occupancy");
    const auto& balance = portionAt(inventory, {shell, 0}).balance;
    const auto frame = ownerFrame(inventory, shell);
    const auto probe = planetCube(frame, {{}, axes, .5});
    for (const auto& partition : {VolumePartition{}, refined}) {
        const auto sample = sampleMaterial(inventory, partition, probe);
        if (!sample || sample->shares.size() != 1) {
            requireSimulationCondition(failures, false, "One owner at crossing");
            continue;
        }
        const auto& parts = sample->geometry.parts;
        const auto first = parts.front().address;
        const bool panel = std::ranges::any_of(parts, [&](const auto& piece) {
            return piece.address.block != first.block;
        });
        const bool radial = std::ranges::any_of(parts, [&](const auto& piece) {
            return piece.address.root[2] != first.root[2];
        });
        requireSimulationCondition(failures,
                                   sample->contacts.empty() && sample->components.size() == 1 && panel && radial,
                                   "No contact or fragmentation at an auxiliary cut");
        requireSimulationNear(failures, "Same mass on both grids", sample->shares.front().massKilograms, 5., 1.e-8,
                              "kg");
    }
    double mass = 0., energy = 0.;
    for (double across : {-.25, .25}) {
        for (double up : {-.25, .25}) {
            for (double outward : {-.25, .25}) {
                const auto child =
                    sampleMaterial(inventory, refined, {{coordinate + across, coordinate + up, outward}, axes, .5})
                        .value();
                for (const auto& share : child.shares) {
                    mass += share.massKilograms;
                    energy += share.internalEnergyJoules;
                }
            }
        }
    }
    requireSimulationNear(failures, "Eight disjoint probes partition one stock", mass, 5., 1.e-8, "kg");
    requireSimulationNear(failures, "Internal energy across two panels", energy, 13., 3.e-8, "J");
    requireSimulationCondition(failures,
                               balance == specimen.portions.front().portion.balance &&
                                   placePart(inventory, shell, {}, Quaternion{}) && inventory.partIndex.size() == 1 &&
                                   portionAt(inventory, {shell, 0}).balance ==
                                       specimen.portions.front().portion.balance &&
                                   materialAtPoint(inventory, position).state == MaterialState::Empty,
                               "Return with unchanged counts and no stale pieces");
}
} // namespace

int runMovingGeometryTests() {
    int failures = 0;
    cavity(failures);
    seam(failures);
    narrowCorner(failures);
    curvedBoundary(failures);
    frameAgreement(failures);
    return failures;
}
} // namespace derivean::simulation::test
