#pragma once
#include "CheckpointOwnershipChecks.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-volume/fn/Volume.hpp"
#include <limits>

namespace derivean::simulation::test::checkpoint {

inline void checkSurfaceStep(int& failures, double shift) {
    auto inventory = stock();
    const auto& grid = *inventory.grid;
    const auto normal = panelDirection(0, 1., 1.5, 3);
    const auto tangent = normalizeVector(computeCrossProduct(normal, {0., 0., 1.}));
    constexpr double edge = .125;
    const MetricCube cube{scaleVector(normal, radius), {normal, tangent, computeCrossProduct(normal, tangent)}, edge};
    const auto shape = intersectCube(grid, {}, cube).value();
    inventory.surfaceDisplacementsMeters.resize(grid.totalCellCount);
    for (const auto& part : shape.parts) {
        const auto& root = part.address;
        if (surfaceSide(grid, root) > 0) {
            requireSimulationCondition(failures, assignMaterial(inventory, root, std::array{portion(root)}),
                                       "Column below the interface");
            inventory.surfaceDisplacementsMeters[surfaceIndex(3, 0, root.root[0], 1)] =
                root.root[0] == 0 ? shift : -shift;
        }
    }
    const auto interior = sampleMaterial(inventory, {}, cube).value();
    // Bound curvature and rounding of planet-fixed coordinates by 2 nm along the cut.
    requireSimulationNear(failures, "Shorter column limits shared area", areaOf(interior),
                          edge * (edge * .5 - std::abs(shift)), edge * 2.e-9, "m^2");
    for (const auto& part : shape.parts) {
        const auto& root = part.address;
        if (surfaceSide(grid, root) < 0) {
            requireSimulationCondition(failures,
                                       assignMaterial(inventory, root, std::array{portion(root, 1., 1., true)}),
                                       "Column above the interface");
        }
    }
    const auto filled = sampleMaterial(inventory, {}, cube).value();
    // Two radial contacts plus the three segments of the stepped vertical contact.
    requireSimulationCondition(failures, filled.contacts.size() == 5,
                               "Opposite materials meet along the step between columns");
    if (!filled.contacts.empty()) {
        requireSimulationNear(
            failures, "Area of the step",
            std::ranges::min(filled.contacts, {}, &MaterialContact::areaSquareMeters).areaSquareMeters,
            2. * edge * std::abs(shift), edge * 2.e-9, "m^2");
    }
}

inline void checkSurface(int& failures, const Path& path) {
    checkSurfaceStep(failures, -.01);
    checkSurfaceStep(failures, .01);
    auto inventory = stock();
    const auto& grid = *inventory.grid;
    const auto index = locateSurfaceCell(grid, axes[0]);
    const auto lower = sampleVolume(grid, {}, axes[0], 1.).value().address;
    const auto upper = sampleVolume(grid, {}, axes[0], -1.).value().address;
    const double original = volumeCubicMeters(grid, lower);
    requireSimulationCondition(failures,
                               assignMaterial(inventory, lower, std::array{portion(lower, original, original)}) &&
                                   portionSupportCubicMeters(inventory, {lower, 0}) == original &&
                                   inventory.surfaceDisplacementsMeters.empty(),
                               "Reference support requires no allocated displacement field");
    inventory.surfaceDisplacementsMeters.resize(grid.totalCellCount);
    for (double shift : {-.25, .25}) {
        inventory.surfaceDisplacementsMeters[index] = shift;
        const double interfaceRadius = radius + shift;
        const double correction = surfaceVolumeChangeCubicMeters(inventory, lower);
        // Integral of A (1 + z/R)^2 dz over the shifted interval.
        const double relative = shift / radius;
        const double expected = grid.cellAreasSquareMeters[index] * shift * (1. + relative * (1. + relative / 3.));
        requireSimulationNear(failures, "Displaced spherical sector", correction, expected, 1.e-14 * std::abs(expected),
                              "m^3");
        requireSimulationCondition(failures,
                                   surfaceVolumeChangeCubicMeters(inventory, upper) == -correction &&
                                       portionSupportCubicMeters(inventory, {lower, 0}) == original + correction &&
                                       specificInternalEnergyAtPoint(inventory, {interfaceRadius - .01, 0., 0.}) ==
                                           1. &&
                                       !specificInternalEnergyAtPoint(inventory, {interfaceRadius + .01, 0., 0.}),
                                   "Either displacement sign remaps points across the fixed grid cut");
        const auto inspect = [&](double offset) {
            return sampleMaterial(inventory, {}, {{interfaceRadius + offset, 0., 0.}, axes, .125}).value();
        };
        const auto below = inspect(-.125);
        const auto above = inspect(.125);
        const auto straddling = inspect(0.);
        requireSimulationCondition(
            failures,
            below.shares.size() == 1 && below.shares[0].region.owners == std::vector{PortionAddress{lower, 0}} &&
                above.shares.size() == 1 && above.shares[0].region.state == MaterialState::Unavailable &&
                !above.maximumSpecificInternalEnergy && straddling.shares.size() == 2 && straddling.contacts.empty(),
            "No silicate or false contact in uninitialized exterior space");
        double occupied = 0.;
        for (const auto& share : straddling.shares) {
            if (!share.region.owners.empty()) {
                occupied += share.volumeCubicMeters;
            }
        }
        // Integrate x = sqrt(R²-y²-z²) to second order. The omitted
        // fourth-order curvature term is below 1e-23 m³ at this radius.
        const double edge = .125;
        requireSimulationNear(failures, "Subvoxel curvature", occupied,
                              edge * edge * edge * (.5 - edge / (12. * interfaceRadius)), 1.e-13, "m^3");
    }
    saveInventory(path, inventory);
    requireSimulationCondition(failures,
                               loadInventory(path, inventory.definitions, 1).first.surfaceDisplacementsMeters ==
                                   inventory.surfaceDisplacementsMeters,
                               "Checkpoint preserves physical surface across cold start");
    for (double invalid : {grid.outerRadiusMeters - radius, -radius / 2., std::numeric_limits<double>::quiet_NaN()}) {
        inventory.surfaceDisplacementsMeters[index] = invalid;
        requireSimulationCondition(failures, rejected([&] {
                                       saveInventory(path, inventory);
                                   }),
                                   "The surface must remain strictly inside the pair of neighboring intervals");
    }
    inventory.surfaceDisplacementsMeters.pop_back();
    requireSimulationCondition(failures, !validSurfaceDisplacements(inventory), "Reject a missing surface column");
}
} // namespace derivean::simulation::test::checkpoint
