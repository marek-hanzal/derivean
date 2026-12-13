#include "SpatialFixture.hpp"
#include "world-body/fn/Ownership.hpp"

namespace derivean::simulation::test {
namespace {
using namespace spatial;

void checkUniformSample(int& failures) {
    auto inventory = stock();
    auto rock = portion(middle);
    // Exact 4 MJ/kg in one stock. Separate rounding of the energy and mass
    // would put the point sample outside its own voxel's energy range.
    constexpr QuantityCount massAtEnergyResolution = (UnsignedCount{10} << 96u) + (UnsignedCount{340} << 44u);
    rock.portion.balance = {massAtEnergyResolution * 262'144, massAtEnergyResolution * 4'000'000};
    requireSimulationCondition(failures, assignMaterial(inventory, middle, std::array{rock}), "Uniform voxel owner");
    const auto sample = sampleMaterial(inventory, {}, {{}, axes, .125}).value();
    const auto center = specificInternalEnergyAtPoint(inventory, {});
    requireSimulationCondition(failures,
                               center == 4'000'000. && sample.minimumSpecificInternalEnergy == center &&
                                   sample.maximumSpecificInternalEnergy == center,
                               "Uniform voxel extrema match its center exactly");
}

void checkCavity(int& failures, bool tunnel) {
    auto inventory = stock();
    const double rootVolume = volumeCubicMeters(*inventory.grid, middle);
    const auto solid = portion(middle, rootVolume - 8. / 512., 2. * (rootVolume - 8. / 512.));
    requireSimulationCondition(failures, assignMaterial(inventory, middle, std::array{solid}), "Single solid stock");
    MaterialLayout layout{{}, axes, {{0}}, {}};
    const auto remove = [&](int row, int depth) {
        layout.patches.push_back({{-.0625, (row - 3.5) / 8., (depth - 3.5) / 8.}, .125, {}});
    };
    for (int depth = 1; depth <= 6; ++depth) {
        remove(3, depth);
    }
    remove(tunnel ? 3 : 2, tunnel ? 0 : 3);
    remove(tunnel ? 3 : 4, tunnel ? 7 : 4);
    requireSimulationCondition(failures, assignLayout(inventory, middle, layout), "Store only eight holes");
    const MetricCube cube{{}, axes, 1.};
    VolumePartition privateCuts;
    requireSimulationCondition(
        failures,
        splitVolume(*inventory.grid, privateCuts, middle, Division::Horizontal) &&
            splitVolume(*inventory.grid, privateCuts, childVolume(middle, Division::Horizontal, 0), Division::Depth),
        "Local cuts");
    for (const auto& partition : {privateCuts, VolumePartition{}}) {
        const auto sample = sampleMaterial(inventory, partition, cube);
        if (!sample || sample->shares.size() != 2) {
            requireSimulationCondition(failures, false, "One solid and one empty share");
            return;
        }
        const unsigned empty = sample->shares[0].region.state == MaterialState::Empty ? 0 : 1;
        const auto& rock = sample->shares[1 - empty];
        requireSimulationNear(failures, "Occupied volume", rock.volumeCubicMeters, 504. / 512., 1.e-12, "m^3");
        requireSimulationNear(failures, "Projected mass", rock.massKilograms, 504. / 512., 1.e-12, "kg");
        requireSimulationNear(failures, "Internal contact", areaOf(*sample), tunnel ? .5 : .53125, 1.e-12, "m^2");
        requireSimulationCondition(failures, hasPassage(*sample, empty, 4, 5) == tunnel,
                                   "Face-connected path after coarsening");
    }
    Vector3Double center;
    unsigned count = 0;
    for (int column = 0; column < 8; ++column) {
        for (int row = 0; row < 8; ++row) {
            for (int depth = 0; depth < 8; ++depth) {
                const Vector3Double point{(column - 3.5) / 8., (row - 3.5) / 8., (depth - 3.5) / 8.};
                if (materialAtPoint(inventory, point).state == MaterialState::Empty) {
                    center = addVectors(center, point);
                    ++count;
                }
            }
        }
    }
    requireSimulationCondition(
        failures, count == 8 && center.coordinateX == -.5 && center.coordinateY == -.5 && center.coordinateZ == 0.,
        "Eight empty voxels with identical first moments");
    requireSimulationCondition(failures,
                               materialAt(inventory, middle).portions[0].balance.mass == solid.portion.balance.mass &&
                                   inventory.layouts.at(middle).patches.size() == 8,
                               "Queries preserve stock and sparse detail");
}

void checkDecimalWalls(int& failures) {
    for (double width : {.1, .25}) {
        for (double gap : {0., 1.e-9, -1.e-9}) {
            auto inventory = stock();
            const auto owners = std::array{portion(middle), portion(middle)};
            const MaterialLayout layout{
                {}, axes, {}, {{{.04, 0., 0.}, width, {{0}}}, {{.04 + width + gap, 0., 0.}, width, {{1}}}}};
            const bool accepted = assignMaterial(inventory, middle, owners) && assignLayout(inventory, middle, layout);
            requireSimulationCondition(failures, accepted == (gap >= 0.),
                                       "Resolve identical decimal walls before overlap checks");
            if (!accepted) {
                continue;
            }
            const auto sample = sampleMaterial(inventory, {}, {{}, axes, 1.}).value();
            double shared = 0.;
            for (const auto& contact : sample.contacts) {
                if (!sample.shares[contact.first].region.owners.empty() &&
                    !sample.shares[contact.second].region.owners.empty()) {
                    shared += contact.areaSquareMeters;
                }
            }
            requireSimulationNear(failures, "A real gap separates adjacent owners", shared,
                                  gap == 0. ? width * width : 0., 1.e-12, "m^2");
        }
    }
}

void checkTangentExtreme(int& failures) {
    auto inventory = stock();
    const auto owners = std::array{portion(middle), portion(middle, 1., 800.)};
    const MaterialLayout layout{{}, axes, {{0}}, {{{.25, .25, 0.}, .5, {{1}}}}};
    requireSimulationCondition(failures,
                               assignMaterial(inventory, middle, owners) && assignLayout(inventory, middle, layout),
                               "Locate a hot corner");
    const double diagonal = std::sqrt(.5);
    const Vector3Double across{diagonal, diagonal, 0.};
    for (double offset : {-1.e-8, 0., 1.e-8}) {
        const MetricCube cube{
            scaleVector(across, -.125 + offset), {across, Vector3Double{-diagonal, diagonal, 0.}, axes[2]}, .25};
        const auto sample = sampleMaterial(inventory, {}, cube).value();
        requireSimulationCondition(failures,
                                   sample.maximumSpecificInternalEnergy == (offset > 0. ? 800. : 1.) &&
                                       sample.shares.size() == (offset > 0. ? 2u : 1u),
                                   "Only positive penetration carries a hot extreme");
    }
}

void checkThinStock(int& failures) {
    const MetricCube cube{{radius, 0., 0.}, axes, .5};
    for (double overlap : {1.e-3, 1.e-8, 1.e-9, 1.e-10, 1.e-11}) {
        auto inventory = stock();
        const auto roots = intersectCube(*inventory.grid, {}, cube).value();
        const auto root = roots.parts.front().address;
        const MaterialLayout layout{cube.centerMeters, axes, {}, {{{.0625 - overlap, 0., 0.}, .125, {{0}}}}};
        requireSimulationCondition(failures,
                                   assignMaterial(inventory, root, std::array{portion(root)}) &&
                                       assignLayout(inventory, root, layout),
                                   "Locate a thin stock under the cap");
        const auto mass = [&](const MetricCube& query) {
            const auto sample = sampleMaterial(inventory, {}, query).value();
            requireSimulationCondition(failures, sample.maximumSpecificInternalEnergy == 1.,
                                       "Partial stock retains its extreme");
            double total = 0.;
            for (const auto& share : sample.shares) {
                total += share.massKilograms;
            }
            return total;
        };
        requireSimulationNear(failures, "Full support", mass(cube), 1., 1.e-12, "kg");
        double sum = 0.;
        for (double north : {-.125, .125}) {
            for (double east : {-.125, .125}) {
                sum += mass({{radius, north, east}, axes, .25});
            }
        }
        // At sub-nanometre overlaps, binary64 rounding in the local metre-scale coordinates is significant.
        requireSimulationNear(failures, "Partitioned stock", sum, 1., overlap < 1.e-9 ? 5.e-7 : 1.e-9, "kg");
    }
}

void checkLocalMixture(int& failures) {
    auto inventory = stock();
    const std::array owners{portion(middle, 1., 2.), portion(middle, 1., 8., true)};
    MaterialLayout layout{{}, axes, {}, {{{}, .5, {{0, 1}}}, {{.5, 0., 0.}, .5, {{1}}}}};
    requireSimulationCondition(
        failures,
        assignMaterial(inventory, middle, owners) && portionSupportCubicMeters(inventory, {middle, 0}) == 0. &&
            assignLayout(inventory, middle, layout) && portionSupportCubicMeters(inventory, {middle, 2}) == 0.,
        "Only located portions have a physical support");
    requireSimulationNear(failures, "Mixed patch", portionSupportCubicMeters(inventory, {middle, 0}), .125, 1.e-12,
                          "m^3");
    requireSimulationNear(failures, "Mixed and single patches", portionSupportCubicMeters(inventory, {middle, 1}), .25,
                          1.e-12, "m^3");
    // All 2 J of the first owner, half of the 8 J of the second, in 1.5 kg.
    const auto sample = sampleMaterial(inventory, {}, {{}, axes, .25}).value();
    const auto& share = sample.shares.at(0);
    requireSimulationNear(failures, "Local energy of both owners", specificInternalEnergyAtPoint(inventory, {}).value(),
                          4., 1.e-12, "J/kg");
    requireSimulationNear(failures, "Subvolume of the same mixture", share.internalEnergyJoules / share.massKilograms,
                          4., 1.e-12, "J/kg");
    requireSimulationCondition(failures,
                               sample.contacts.empty() && sample.shares.size() == 1 &&
                                   specificInternalEnergyAtPoint(inventory, {.5, 0., 0.}) == 8.,
                               "An overlapping fill has no internal interface and a remote patch has no second owner");
}

void checkStates(int& failures) {
    auto inventory = stock();
    const MetricCube cube{{}, axes, 1.};
    const auto unavailable = sampleMaterial(inventory, {}, cube).value();
    requireSimulationCondition(
        failures, unavailable.shares[0].region.state == MaterialState::Unavailable && unavailable.components.empty(),
        "Missing is not empty");
    const std::array contributions{portion(middle), portion(middle, 1., 800., true), portion(middle, 2., 5., true)};
    requireSimulationCondition(failures, assignMaterial(inventory, middle, contributions), "Distinct balances");
    const auto unresolved = sampleMaterial(inventory, {}, cube).value();
    requireSimulationCondition(failures,
                               unresolved.shares[0].region.state == MaterialState::Separate &&
                                   unresolved.shares[0].region.unlocatedStock == middle &&
                                   unresolved.shares[0].region.owners.empty() && unresolved.components.empty(),
                               "Unlocated separate owners");
    MaterialLayout layout{{}, axes, {{0}}, {{{0., 0., 0.}, .125, {{1, 2}, 0}}}};
    auto invalid = layout;
    invalid.patches.push_back(layout.patches[0]);
    requireSimulationCondition(failures, !assignLayout(inventory, middle, invalid) && inventory.layouts.empty(),
                               "Overlapping placements rejected atomically");
    requireSimulationCondition(failures, assignLayout(inventory, middle, layout), "Explicit mixture in a pore");
    const auto sample = sampleMaterial(inventory, {}, cube).value();
    const auto pore = materialAtPoint(inventory, {});
    requireSimulationCondition(
        failures,
        pore.state == MaterialState::Mixture && pore.owners.size() == 2 && pore.poreHost == PortionAddress{middle, 0} &&
            sample.maximumSpecificInternalEnergy == 800. && sample.minimumSpecificInternalEnergy == 1.,
        "Rare hot portion, mixture, and host survive coarsening");
    requireSimulationNear(failures, "Mixture boundary counted once", areaOf(sample), 6. / 64., 1.e-12, "m^2");
    const auto inner = sampleMaterial(inventory, {}, {{}, axes, .125}).value();
    requireSimulationNear(failures, "Mixture uses the pore once", inner.shares.at(0).massKilograms, 3., 1.e-12, "kg");
    requireSimulationNear(failures, "Mixture retains both energies", inner.shares.at(0).internalEnergyJoules, 805.,
                          1.e-12, "J");
}
} // namespace

int runMaterialLayoutTests() {
    int failures = 0;
    checkUniformSample(failures);
    checkCavity(failures, true);
    checkCavity(failures, false);
    checkStates(failures);
    checkLocalMixture(failures);
    checkThinStock(failures);
    checkDecimalWalls(failures);
    checkTangentExtreme(failures);
    return failures;
}
} // namespace derivean::simulation::test
