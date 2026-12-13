#include "interior/fn/SettleProfile.hpp"
#include "gravity/fn/GravityAt.hpp"
#include "interior/fn/MantleHydrostatics.hpp"
#include "interior/fn/MantleThermodynamics.hpp"
#include "interior/fn/ShellGeometry.hpp"
#include "interior/fn/ShellGravity.hpp"
#include <cmath>
#include <numbers>

namespace derivean::simulation::interior {

bool settleProfile(MantleProfile& trial, const MantleProfile& initial, double radiusMeters, double coreMassKilograms,
                   double surfacePressurePascals) noexcept {
    if (initial.shells.size() < 2 || trial.shells.size() != initial.shells.size()) {
        return false;
    }
    const double base = initial.shells.back().innerRadiusMeters;
    const auto& top = initial.shells.front();
    // Keep the first interval's physical thickness. Stretch the remaining grading
    // continuously so iteration cannot change the number of volumes.
    const double scale =
        (radiusMeters - (top.outerRadiusMeters - top.innerRadiusMeters) - base) / (top.innerRadiusMeters - base);
    if (!(scale > 0. && std::isfinite(scale))) {
        return false;
    }
    constexpr double solidAngle = 4. * std::numbers::pi;
    double mass = coreMassKilograms;
    for (std::size_t index = trial.shells.size(); index-- > 0;) {
        auto& shell = trial.shells[index];
        shell.innerRadiusMeters = index + 1 == trial.shells.size() ? base : trial.shells[index + 1].outerRadiusMeters;
        shell.outerRadiusMeters = index == 0   ? radiusMeters
                                  : index == 1 ? radiusMeters - (top.outerRadiusMeters - top.innerRadiusMeters)
                                               : base + scale * (initial.shells[index].outerRadiusMeters - base);
        const double inner = shell.innerRadiusMeters, outer = shell.outerRadiusMeters;
        if (!(outer > inner)) {
            return false;
        }
        shell.volumeCubicMeters = world::sectorVolumeCubicMeters(solidAngle, inner, outer);
        const double sample = radialCentroidMeters(outer, inner);
        shell.sampleRadiusMeters = sample;
        shell.gravityMetersPerSecondSquared =
            gravity::gravityAt(sample, mass + shell.referenceDensityKilogramsPerCubicMeter *
                                                  world::sectorVolumeCubicMeters(solidAngle, inner, sample));
        shell.samplePressurePascals =
            shell.referenceDensityKilogramsPerCubicMeter * shellPotentialDifference(shell, mass, sample, outer);
        shell.innerPressurePascals =
            shell.referenceDensityKilogramsPerCubicMeter * shellPotentialDifference(shell, mass, inner, outer);
        mass += shell.referenceDensityKilogramsPerCubicMeter * shell.volumeCubicMeters;
    }

    // Compress the same entropy reference at the newly integrated pressures.
    auto reference = surfaceState(mass, 0., trial.referencePotentialTemperatureKelvin);
    if (!(reference.densityKilogramsPerCubicMeter > 0.)) {
        return false;
    }
    const auto surface = evaluateMelt(reference.densityKilogramsPerCubicMeter, reference.temperatureKelvin);
    double outerPressure = surfacePressurePascals, previousPressure = 0.;
    for (auto& shell : trial.shells) {
        shell.outerPressurePascals = outerPressure;
        shell.samplePressurePascals += outerPressure;
        shell.innerPressurePascals += outerPressure;
        if (!(shell.innerPressurePascals > shell.samplePressurePascals && shell.samplePressurePascals > outerPressure &&
              shell.innerPressurePascals <= 140.e9)) {
            return false;
        }
        reference = compressReference(reference, shell.samplePressurePascals - previousPressure);
        if (!(reference.densityKilogramsPerCubicMeter > 0. && reference.temperatureKelvin > 0.)) {
            return false;
        }
        const auto properties = evaluateMelt(reference.densityKilogramsPerCubicMeter, reference.temperatureKelvin);
        shell.referenceTemperatureKelvin = reference.temperatureKelvin;
        shell.temperatureResponseToPotentialTemperature =
            reference.temperatureKelvin / trial.referencePotentialTemperatureKelvin *
            surface.heatCapacityJoulesPerKilogramKelvin / properties.heatCapacityJoulesPerKilogramKelvin;
        shell.thermalExpansionPerKelvin = properties.thermalExpansionPerKelvin;
        if (!(shell.temperatureResponseToPotentialTemperature > 0. && shell.thermalExpansionPerKelvin > 0.)) {
            return false;
        }
        previousPressure = shell.samplePressurePascals;
        outerPressure = shell.innerPressurePascals;
    }
    return true;
}
} // namespace derivean::simulation::interior
