#include "SimulationTestSupport.hpp"
#include "plate-contact/fn/PlateContact.hpp"
#include "plate-traction/fn/PlateTraction.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-vector/fn/GeographicTangents.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

using namespace planet;
using world::Vector3Double;

constexpr double viscosityPascalSeconds = 2.e21;
constexpr double volumeCubicMeters = 4.e15;
constexpr SurfaceStrain frame{.up = {0., 0., 1.}, .east = {1., 0., 0.}, .north = {0., 1., 0.}};

// Independent Newtonian reference. The velocity gradient in 10⁻¹⁵/s is
// [-4, 5, 0; -1, 1, 0; 0, 0, 3]. Viscosity times the gradient plus its
// transpose gives [-16, 8, 0; 8, 4, 0; 0, 0, 12] MPa before adding pressure.
constexpr SurfaceStrain rate{.up = frame.up,
                             .east = frame.east,
                             .north = frame.north,
                             .eastStrain = -4.e-15,
                             .northStrain = 1.e-15,
                             .eastNorthStrain = 2.e-15};

void checkCompression(int& failures, const char* inputs, const PlateResistance& resistance, const SurfaceStrain& motion,
                      Vector3Double faceUp, Vector3Double normal, double expectedPascals) {
    // Allow 32 binary64 roundoffs at the largest normal difference for transport and contraction.
    constexpr double tolerancePascals = 32. * std::numeric_limits<double>::epsilon() * 28.e6;
    const auto actual = plateCompressionPascals(resistance, motion, volumeCubicMeters, faceUp, normal);
    requireSimulationNear(failures, inputs, actual.value_or(NAN), expectedPascals, tolerancePascals, "Pa");
}

void checkTensor(int& failures, const PlateResistance& intact) {
    checkCompression(failures, "East vs vertical", intact, rate, rate.up, rate.east, 28.e6);
    checkCompression(failures, "North extends more slowly than vertical", intact, rate, rate.up, rate.north, 8.e6);
    checkCompression(failures, "No connected material", {}, rate, rate.up, rate.east, 0.);
    auto motion = frame;
    motion.rotationRadians = {1.e-15, 2.e-15, 3.e-15};
    checkCompression(failures, "Rigid rotation", intact, motion, rate.up, rate.east, 0.);
    motion.eastNorthStrain = 2.e-15;
    const double diagonal = std::sqrt(0.5);
    checkCompression(failures, "Shear in the axis frame", intact, motion, rate.up, rate.east, 0.);
    checkCompression(failures, "Shear tension at +45 degrees", intact, motion, rate.up, {diagonal, diagonal, 0.},
                     -8.e6);
    checkCompression(failures, "Shear compression at -45 degrees", intact, motion, rate.up, {diagonal, -diagonal, 0.},
                     8.e6);

    // Re-express the same physical gradient in axes turned by atan(4/3).
    constexpr SurfaceStrain rotated{.up = rate.up,
                                    .east = {0.6, 0.8, 0.},
                                    .north = {-0.8, 0.6, 0.},
                                    .eastStrain = 1.12e-15,
                                    .northStrain = -4.12e-15,
                                    .eastNorthStrain = 1.84e-15};
    checkCompression(failures, "Rotated components at fixed normal", intact, rotated, rate.up, rate.east, 28.e6);

    // From +X to +Z the great circle carries -Z to +X and leaves +Y fixed.
    // The arriving (3,4,0)/5 sees 12 - (-16*9 + 2*8*12 + 4*16)/25 MPa.
    checkCompression(failures, "Oblique normal over a quarter circle", intact, rate, rate.east, {0., 0.8, -0.6},
                     7.52e6);

    // An open through-cut has only the along-strike work 3 eta V Dtt².
    // Its corresponding tensile stress along (3,4,0)/5 is 3 eta * 1.12e-15.
    PlateResistance cut;
    const FaultMarker marker{.normal = rotated.north, .response = {.openingMeters = 1., .fractured = true}};
    const SilicateStrength strength{viscosityPascalSeconds, intactShearModulusPascals, 1.e6, 40.e6};
    requireSimulationCondition(
        failures, addPlateContactResistance(cut, marker, strength, rate, viscosityPascalSeconds, volumeCubicMeters),
        "Prepare oblique open cut");
    checkCompression(failures, "Across open cut", cut, rate, rate.up, rotated.north, 0.);
    checkCompression(failures, "Along open cut", cut, rate, rate.up, rotated.east, -6.72e6);
}

void checkSeam(int& failures, const PlateResistance& intact) {
    const auto grid = world::buildWorldGrid(1, std::array{2., 4.}, 4.);
    if (!grid) {
        throw std::runtime_error("Cannot build the single-cell panel seam");
    }
    const auto forward = plateContactGeometry(*grid, {0, 2, 1, 3}).value();
    const auto reverse = plateContactGeometry(*grid, {2, 0, 3, 1}).value();
    // In the geographic frames of both +X and +Y, the normal carried from
    // the seam points north. Reversing the face changes both factors of n.
    for (unsigned cell : {0u, 2u}) {
        auto motion = rate;
        motion.up = grid->cellDirections[cell];
        world::computeGeographicEastNorthTangents(motion.up, motion.east, motion.north);
        checkCompression(failures, cell == 0 ? "Seam at +X" : "Seam at +Y", intact, motion, forward.up, forward.normal,
                         8.e6);
        const auto compression = [&](const PlateContactGeometry& face) {
            return plateCompressionPascals(intact, motion, volumeCubicMeters, face.up, face.normal);
        };
        requireSimulationCondition(failures, compression(forward) == compression(reverse),
                                   "Seam reversal is symmetric");
    }
}

void checkRejections(int& failures, const PlateResistance& intact) {
    const auto rejects = [&](double volume, Vector3Double up, Vector3Double normal) {
        return !plateCompressionPascals(intact, rate, volume, up, normal);
    };
    requireSimulationCondition(failures, rejects(0., rate.up, rate.east), "Reject zero volume");
    requireSimulationCondition(failures,
                               rejects(-1., rate.up, rate.east) && rejects(INFINITY, rate.up, rate.east) &&
                                   rejects(NAN, rate.up, rate.east),
                               "Reject negative or nonfinite volume");
    requireSimulationCondition(
        failures,
        rejects(volumeCubicMeters, {}, rate.east) && rejects(volumeCubicMeters, rate.up, rate.up) &&
            rejects(volumeCubicMeters, rate.up, {2., 0., 0.}) && rejects(volumeCubicMeters, rate.up, {0., NAN, 0.}),
        "Reject invalid face axes");
    requireSimulationCondition(failures, rejects(volumeCubicMeters, {0., 0., -1.}, rate.east),
                               "Reject antipodal contact");
    const auto invalid = [&](const PlateResistance& resistance, const SurfaceStrain& motion) {
        return !plateCompressionPascals(resistance, motion, volumeCubicMeters, rate.up, rate.east);
    };
    auto motion = rate;
    motion.north = rate.east;
    requireSimulationCondition(failures, invalid(intact, motion), "Reject collapsed tangent basis");
    motion.north = {0., -1., 0.};
    requireSimulationCondition(failures, invalid(intact, motion), "Reject reflected tangent basis");
    motion = rate;
    motion.eastNorthStrain = NAN;
    requireSimulationCondition(failures, invalid(intact, motion), "Reject nonfinite shear rate");
    motion.eastNorthStrain = std::numeric_limits<double>::max();
    requireSimulationCondition(failures, invalid(intact, motion), "Reject overflowing stress");
    requireSimulationCondition(failures, invalid({.northShear = INFINITY}, rate), "Reject nonfinite resistance");
}

} // namespace

int runPlateTractionTests() {
    int failures{};
    planet::PlateResistance intact;
    planet::addIntactPlateResistance(intact, viscosityPascalSeconds * volumeCubicMeters);
    checkTensor(failures, intact);
    checkSeam(failures, intact);
    checkRejections(failures, intact);
    return failures;
}

} // namespace derivean::simulation::test
