#pragma once

#include "SimulationTestSupport.hpp"
#include "mantle-exchange/fn/MixColumn.hpp"
#include "mantle-flow/schema/MantleFlow.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "mantle-transport/schema/MantleWorkspace.hpp"
#include "silicate-strength/constant/ShearStrength.hpp"
#include "silicate-strength/constant/StrengthReference.hpp"
#include "world-grid/schema/WorldGrid.hpp"
#include "world-material/schema/MaterialInventory.hpp"
#include "world-underthrust/schema/UnderthrustSection.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <cmath>
#include <numbers>

namespace derivean::simulation::test::thrust {

inline constexpr unsigned width = 7;
inline constexpr unsigned count = world::surfaceCellCount(width);
inline constexpr unsigned host = 27; // +X, side 1 meets +Y, side 3.
inline constexpr unsigned source = 143;
inline constexpr auto surface = (planet::mantleLayers - 1) * count;
inline constexpr auto upperWalls = 2 * surface;
inline constexpr double seconds = 2.e12;

// Symmetry across Z = 0 eliminates spin and shear. Divide each wall integral by its chord
// and reference mass per steradian. The two cuts normal to north give rotation and north strain.
// The +Z cut then determines the transverse strain without the production stencil.
inline void checkMechanics(int& failures, const world::MaterialInventory& inventory,
                           const planet::MantleNetwork& network, const planet::MantleWorkspace& workspace,
                           const planet::MantleFlow& flow, const world::UnderthrustSection& section) {
    using namespace planet;
    const auto& grid = *inventory.grid;
    const auto& walls = network.edgeBySide[host];
    const double radius = grid.planetRadiusMeters;
    const double base = grid.sphericalRadiiMeters[mantleLayers - 1];
    const double massPerSteradian =
        network.densityKilogramsPerCubicMeter * (std::pow(radius, 3) - std::pow(base, 3)) / 3.;
    const auto angle = [&](unsigned edge) {
        const double arc = network.plateContactGeometry[edge].lengthMeters / radius;
        return world::massKilograms(flow.transfers.at(upperWalls + edge)) /
               (massPerSteradian * 2. * std::sin(arc / 2.));
    };
    const double left = angle(walls[0]);
    const double right = -angle(network.edgeBySide[source][2]);
    const double through = angle(walls[1]);
    const double rotation = (left + through) / 2.;
    const double northStrain = (through - left) / std::sin(std::numbers::pi / (2. * width));
    const auto& cut = network.plateContactGeometry[walls[3]];
    const auto center = grid.cellDirections[host];
    const world::Vector3Double north{-center.coordinateY, center.coordinateX, 0.};
    const double projection = world::computeDotProduct(north, cut.normal) * world::computeDotProduct(north, cut.up);
    const double transverse = (angle(walls[3]) - rotation * cut.strike.coordinateZ - northStrain * projection) /
                              (cut.normal.coordinateZ * cut.up.coordinateZ);
    // England & McKenzie (1983), equations 3–6. The warmer host limits compression.
    const double viscosity = workspace.plate.sections[host].viscosityPascalSeconds;
    const double pressure = -2. * viscosity * (2. * northStrain + transverse) / seconds;
    const auto& entry = flow.thrustTransfers.front();
    // Allow relative 1e-12 for the constrained fit and projections on rotated panel axes.
    const double shortening = radius * (left - right) / 2.;
    requireSimulationNear(failures, "143/27 accepted convergence", entry.shorteningMeters, shortening,
                          1.e-12 * shortening, "m");
    requireSimulationNear(failures, "143/27 mirror symmetry", entry.slidingMeters, 0., 1.e-12 * shortening, "m");
    requireSimulationNear(failures, "27 normal stress relative to vertical", entry.compressionPascals, pressure,
                          1.e-12 * pressure, "Pa");
    const double contact = workspace.plate.sections[host].strength.shearModulusPascals / intactShearModulusPascals;
    const double weight = network.densityKilogramsPerCubicMeter * network.gravityMetersPerSecondSquared;
    const double depth = (pressure / (2. * contact) - silicate::cohesionPascals) / (silicate::pressureSlope * weight);
    requireSimulationCondition(failures, depth > 0. && pressure < 2. * silicate::cohesionPascals,
                               "Compression exceeds the connected strength but remains below intact onset");
    requireSimulationNear(failures, "27 rising strength branch", entry.failureDepthMeters, depth, 1.e-11 * depth, "m");

    // Equal opening levels engage the entire failed depth. Allow rounding of the closing radii.
    requireSimulationNear(failures, "Published volume per footprint", section.equivalentThicknessMeters, depth,
                          1.e-11 * depth, "m");
    const auto& body = inventory.underthrusts.front();
    // Li & Gurnis (2023), equation 3, with two linear curvature changes over one bend radius each.
    const double speed = section.reachMeters / seconds;
    const double resistance = 2. * workspace.plate.sections[source].viscosityPascalSeconds * speed *
                              std::pow(section.equivalentThicknessMeters / section.radiusMeters, 3) / 3.;
    requireSimulationNear(failures, "Viscous resistance at the measured advance",
                          entry.bendingResistanceNewtonsPerMeter, resistance, 3.e-11 * resistance, "N/m");
    const double drop = section.reachMeters * section.reachMeters / (2. * section.radiusMeters);
    // With no slip and a linear strength profile the excess is triangular. This case is
    // work-limited. Bound the amplified error of the reconstructed depth and cubic resistance.
    const double excess = (0.5 * pressure - contact * silicate::cohesionPascals) * depth;
    const double driving = pressure * depth;
    const double spent =
        driving * section.reachMeters / (contact * shortening) + resistance + weight * drop * drop / 2.;
    requireSimulationNear(failures, "Work per metre of advance and width", spent, excess, 1.e-10 * excess, "N/m");
    // In this shallow strip, mean depression is one third of tip depression.
    const double force = body.footprintSquareMeters * contact * weight * drop / 3.;
    requireSimulationNear(failures, "Integrated parabolic load", body.normalForceNewtons, force, 1.e-12 * force, "N");
}

} // namespace derivean::simulation::test::thrust
