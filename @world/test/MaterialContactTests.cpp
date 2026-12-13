#include "SpatialFixture.hpp"
#include "StratumBandChecks.hpp"

namespace derivean::simulation::test {
namespace {
using namespace spatial;

void checkInterface(int& failures, MetricCube cube, double expected, const char* description, unsigned width = 3) {
    auto inventory = stock(width);
    requireSimulationCondition(failures, fillRoots(inventory, cube), "Assign actual crossed roots");
    const auto sample = sampleMaterial(inventory, {}, cube);
    if (!sample || sample->contacts.size() != 1 || sample->shares.size() != 2) {
        requireSimulationCondition(failures, false, description);
        return;
    }
    const auto& contact = sample->contacts[0];
    const auto& first = sample->shares.at(contact.first);
    const auto& second = sample->shares.at(contact.second);
    requireSimulationCondition(failures,
                               first.region.owners != second.region.owners && first.region.owners.size() == 1 &&
                                   second.region.owners.size() == 1,
                               "Same identity, two owners");
    requireSimulationNear(failures, description, contact.areaSquareMeters, expected, 2.e-10, "m^2");
}

void checkLocalInterfaces(int& failures) {
    auto inventory = stock();
    const auto owners = std::array{portion(middle), portion(middle, 2., 4.)};
    const MaterialLayout layout{{}, axes, {{0}}, {{{.25, 0., 0.}, .5, {{1}}}, {{-.25, 0., 0.}, .5, {{0}}}}};
    requireSimulationCondition(failures,
                               assignMaterial(inventory, middle, owners) && assignLayout(inventory, middle, layout),
                               "Place two adjacent portions of one material");
    const double diagonal = std::sqrt(.5);
    const MetricCube cube{
        {}, {Vector3Double{diagonal, diagonal, 0.}, Vector3Double{-diagonal, diagonal, 0.}, axes[2]}, .125};
    const auto sample = sampleMaterial(inventory, {}, cube).value();
    requireSimulationCondition(failures,
                               sample.contacts.size() == 1 && sample.shares.size() == 2 &&
                                   materialAtPoint(inventory, {}).owners.front().ordinal == 1,
                               "Half-open shared plane has one point owner");
    requireSimulationNear(failures, "Local diagonal", areaOf(sample), std::sqrt(2.) / 64., 1.e-12, "m^2");
    double totalMass = 0., totalEnergy = 0.;
    for (const auto& share : sample.shares) {
        totalMass += share.massKilograms;
        totalEnergy += share.internalEnergyJoules;
    }
    for (double across : {-1., 1.}) {
        for (double up : {-1., 1.}) {
            for (double outward : {-1., 1.}) {
                auto child = cube;
                child.edgeMeters *= .5;
                child.centerMeters =
                    scaleVector(addVectors(addVectors(scaleVector(cube.axes[0], across), scaleVector(cube.axes[1], up)),
                                           scaleVector(cube.axes[2], outward)),
                                cube.edgeMeters * .25);
                const auto nested = sampleMaterial(inventory, {}, child).value();
                for (const auto& share : nested.shares) {
                    totalMass -= share.massKilograms;
                    totalEnergy -= share.internalEnergyJoules;
                }
            }
        }
    }
    requireSimulationNear(failures, "Nested projected mass", totalMass, 0., 1.e-12, "kg");
    requireSimulationNear(failures, "Nested projected energy", totalEnergy, 0., 1.e-12, "J");
}

void checkDisjoint(int& failures) {
    auto inventory = stock();
    const MaterialLayout layout{{}, axes, {{0}}, {{{-.25, -.25, -.25}, .5, {}}, {{.25, .25, .25}, .5, {}}}};
    requireSimulationCondition(failures,
                               assignMaterial(inventory, middle, std::array{portion(middle)}) &&
                                   assignLayout(inventory, middle, layout),
                               "Two voids with only a shared corner");
    const auto sample = sampleMaterial(inventory, {}, {{}, axes, 1.}).value();
    const auto empty = sample.shares.front().region.state == MaterialState::Empty ? 0u : 1u;
    requireSimulationCondition(failures, !hasPassage(sample, empty, 4, 5) && sample.components.size() == 3,
                               "Separate pockets meeting opposite faces cannot form a passage");
    for (const auto& contact : sample.contacts) {
        requireSimulationCondition(failures,
                                   sample.components.at(contact.firstComponent).share == contact.first &&
                                       sample.components.at(contact.secondComponent).share == contact.second,
                                   "Contact endpoints retain component identity");
    }
    requireSimulationNear(failures, "No corner contact", areaOf(sample), 1.5, 1.e-12, "m^2");
}

void checkSeam(int& failures) {
    auto inventory = stock();
    const double coordinate = radius / std::sqrt(2.);
    const MetricCube cube{{coordinate, coordinate, 0.}, axes, .125};
    requireSimulationCondition(failures, fillRoots(inventory, cube), "Four stocks at radial seam");
    const auto sample = sampleMaterial(inventory, {}, cube).value();
    requireSimulationCondition(failures, sample.shares.size() == 4 && sample.contacts.size() == 4,
                               "Seam splits both walls once without diagonal contact");
    requireSimulationNear(failures, "Two crossing walls", areaOf(sample), 2. * std::sqrt(2.) / 64., 1.e-9, "m^2");
    for (const auto& component : sample.components) {
        Vector3Double closure{};
        for (unsigned side = 0; side < 6; ++side) {
            closure = addVectors(closure, scaleVector(cube.axes[side / 2],
                                                      component.boundarySquareMeters[side] * (side % 2 ? 1. : -1.)));
        }
        for (const auto& contact : sample.contacts) {
            if (contact.first == component.share) {
                closure = addVectors(closure, contact.areaVectorSquareMeters);
            }
            if (contact.second == component.share) {
                closure = subtractVectors(closure, contact.areaVectorSquareMeters);
            }
        }
        requireSimulationNear(failures, "Oriented closure", computeVectorLength(closure), 0., 1.e-10, "m^2");
    }
}

void checkCavityAcrossWall(int& failures) {
    auto inventory = stock();
    const MetricCube cube{{radius, 0., 0.}, axes, .25};
    const auto roots = intersectCube(*inventory.grid, {}, cube).value();
    requireSimulationCondition(failures, fillRoots(inventory, cube) && roots.parts.size() == 2,
                               "Two owners at one wall");
    for (const auto& part : roots.parts) {
        const MaterialLayout layout{cube.centerMeters, axes, {{0}}, {{{}, .125, {}}}};
        requireSimulationCondition(failures, assignLayout(inventory, part.address, layout),
                                   "Carve one half of a cavity");
    }
    const auto sample = sampleMaterial(inventory, {}, cube);
    if (!sample || sample->shares.size() != 3 || sample->components.size() != 3) {
        requireSimulationCondition(failures, false, "One continuous cavity joins across a curved wall");
        return;
    }
    double wall = 0.;
    for (const auto& contact : sample->contacts) {
        if (!sample->shares[contact.first].region.owners.empty() &&
            !sample->shares[contact.second].region.owners.empty()) {
            wall += contact.areaSquareMeters;
        }
    }
    requireSimulationNear(failures, "Opening removed from wall", wall, .25 * .25 - .125 * .125, 1.e-10, "m^2");
    requireSimulationNear(failures, "One complete cavity", areaOf(*sample) - wall, 6. * .125 * .125, 1.e-10, "m^2");
}

void checkGrazingPaths(int& failures) {
    for (double offset : {.08, .15}) {
        auto inventory = stock();
        const MetricCube cube{{radius - .5 - offset / radius, 0., 0.}, axes, 1.};
        const auto roots = intersectCube(*inventory.grid, {}, cube).value();
        const auto inner = roots.parts.at(0).address;
        const auto outer = roots.parts.at(1).address;
        requireSimulationCondition(failures,
                                   assignMaterial(inventory, inner, std::array{portion(inner)}) &&
                                       assignMaterial(inventory, outer, {}),
                                   "Hollow outer shell");
        const auto sample = sampleMaterial(inventory, {}, cube).value();
        // On the outer face, the ball blocks both midlines as soon as
        // y² + z² = (R - x)(R + x) exceeds 0.25 at the circle.
        const double face = cube.centerMeters.coordinateX + .5;
        const bool open = (radius - face) * (radius + face) < .25;
        const auto expected = open ? 1u : 4u;
        requireSimulationCondition(failures,
                                   sample.components.size() == 1 + expected && sample.contacts.size() == expected &&
                                       hasPassage(sample, 1, 2, 3) == open && hasPassage(sample, 1, 4, 5) == open,
                                   "Separate corners from an open annulus");
        std::vector<bool> visited(sample.components.size());
        for (const auto& contact : sample.contacts) {
            requireSimulationCondition(failures,
                                       !visited.at(contact.secondComponent) &&
                                           sample.components.at(contact.secondComponent).share == 1,
                                       "Distinct outer contact endpoint");
            visited[contact.secondComponent] = true;
        }
    }
}

void checkCuts(int& failures) {
    auto inventory = stock();
    const MetricCube cube{{}, axes, 1.};
    requireSimulationCondition(failures, fillRoots(inventory, cube), "Fill central volume");
    for (auto first : {Division::Horizontal, Division::Depth}) {
        VolumePartition partition;
        requireSimulationCondition(failures, splitVolume(*inventory.grid, partition, middle, first), "First cut");
        const auto other = first == Division::Horizontal ? Division::Depth : Division::Horizontal;
        for (unsigned child = 0; child < (first == Division::Horizontal ? 4u : 2u); ++child) {
            requireSimulationCondition(
                failures, splitVolume(*inventory.grid, partition, childVolume(middle, first, child), other),
                "Second cut");
        }
        auto read = sampleMaterial(inventory, partition, cube).value();
        requireSimulationCondition(failures,
                                   read.geometry.parts.size() == 8 && read.shares.size() == 1 &&
                                       read.shares[0].volumeCubicMeters == 1. && read.contacts.empty(),
                                   "Eight private leaves create zero contacts");
    }
}
} // namespace

int runMaterialContactTests() {
    int failures = 0;
    strata::checkStack(failures);
    strata::checkEntryBands(failures);
    strata::checkTurnoverBands(failures);
    strata::checkJunction(failures);
    strata::checkInserts(failures);
    strata::checkUnresolved(failures);
    strata::checkVanishingAngularFront(failures);
    checkCuts(failures);
    checkCavityAcrossWall(failures);
    checkGrazingPaths(failures);
    checkLocalInterfaces(failures);
    checkDisjoint(failures);
    checkSeam(failures);
    checkInterface(failures, {{radius, 0., 0.}, axes, .125}, 1. / 64., "Spherical wall");
    const double angle = std::numbers::pi / 6.;
    const auto rotated = probeCube(*stock().grid, {1., 0., 0.}, 0., {.edgeMeters = .125, .pitchDegrees = 30.});
    checkInterface(failures, rotated, 1. / (64. * std::cos(angle)), "Inclined spherical wall");
    const double center = radius + 0.5 - .029 / radius;
    checkInterface(failures, {{center, .25, .25}, axes, 1.}, 2. * std::numbers::pi * radius * ((radius - center) + .5),
                   "Offset spherical cap");
    const auto grid = stock().grid;
    const double transition = grid->centerHalfWidthMeters + (radius / 2. - grid->centerHalfWidthMeters) / 3.;
    checkInterface(failures, {{transition, 0., 0.}, axes, .125}, 1. / 64., "Blended radial wall");
    checkInterface(failures, {{grid->centerHalfWidthMeters, 0., 0.}, axes, .125}, 1. / 64., "Central join");
    checkInterface(failures, {{.6 * radius, .6 * radius, 0.}, axes, .125}, std::sqrt(2.) / 64., "Panel seam");
    return failures;
}
} // namespace derivean::simulation::test
