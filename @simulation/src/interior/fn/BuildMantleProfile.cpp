#include "interior/fn/BuildMantleProfile.hpp"

#include "gravity/fn/GravityAt.hpp"
#include "interior/fn/MantleHydrostatics.hpp"
#include "interior/fn/MantleThermodynamics.hpp"
#include "interior/fn/ShellGeometry.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::interior {
namespace {

constexpr double fullSolidAngle = 4.0 * std::numbers::pi;

MantleProfile layoutShells(double surfaceRadiusMeters, double coreRadiusMeters, std::uint32_t referenceColumnCount) {
    // Resolve the first few kilometres independently of the surface tessellation.
    // Once the radial spacing reaches the reference cell width, distribute the
    // remainder uniformly in log(radius) so there is no sliver at the core.
    constexpr double upperThicknessMeters = 1500.0;
    constexpr double thicknessGrowth = 1.4;
    const double angularWidth = std::sqrt(fullSolidAngle / referenceColumnCount);
    MantleProfile profile{};
    double outer = surfaceRadiusMeters;
    double thickness = upperThicknessMeters;
    while (outer > coreRadiusMeters) {
        const double extent = std::log(outer / coreRadiusMeters);
        if (!std::isfinite(extent) || !(extent > 0.0)) {
            return {};
        }
        const double remaining = std::ceil(extent / angularWidth);
        const double inner =
            std::max(outer - thickness, remaining == 1.0 ? coreRadiusMeters : outer * std::exp(-extent / remaining));
        if (!(inner < outer && inner >= coreRadiusMeters)) {
            return {};
        }
        auto& shell = profile.shells.emplace_back();
        shell.outerRadiusMeters = outer;
        shell.innerRadiusMeters = inner;
        shell.sampleRadiusMeters = radialCentroidMeters(outer, inner);
        shell.volumeCubicMeters = world::sectorVolumeCubicMeters(fullSolidAngle, inner, outer);
        outer = inner;
        thickness *= thicknessGrowth;
    }
    return profile;
}

} // namespace

std::optional<MantleProfile> buildMantleProfile(double surfaceRadiusMeters, double coreRadiusMeters,
                                                double coreMassKilograms, double mantleMassKilograms,
                                                double surfacePressurePascals, double potentialTemperature,
                                                std::uint32_t referenceColumnCount) {
    if (!(surfaceRadiusMeters > coreRadiusMeters && coreRadiusMeters > 0.0 && coreMassKilograms > 0.0 &&
          mantleMassKilograms > 0.0 && surfacePressurePascals >= 0.0) ||
        !std::isfinite(surfaceRadiusMeters) || !std::isfinite(coreMassKilograms + mantleMassKilograms) ||
        !std::isfinite(surfacePressurePascals) || referenceColumnCount == 0) {
        return std::nullopt;
    }
    auto profile = layoutShells(surfaceRadiusMeters, coreRadiusMeters, referenceColumnCount);
    const double surfaceMass = coreMassKilograms + mantleMassKilograms;
    profile.referencePotentialTemperatureKelvin = potentialTemperature;
    const auto reference = surfaceState(surfaceMass, 0.0, potentialTemperature);
    const auto referenceMelt = evaluateMelt(reference.densityKilogramsPerCubicMeter, potentialTemperature);
    auto outer = surfaceState(surfaceMass, surfacePressurePascals, potentialTemperature);
    double pressure = surfacePressurePascals;
    for (auto& shell : profile.shells) {
        const auto sample = descend(outer, shell.outerRadiusMeters, shell.sampleRadiusMeters);
        const auto inner = descend(sample, shell.sampleRadiusMeters, shell.innerRadiusMeters);
        const auto melt = evaluateMelt(sample.densityKilogramsPerCubicMeter, sample.temperatureKelvin);
        shell.outerPressurePascals = pressure;
        shell.innerPressurePascals =
            evaluateMelt(inner.densityKilogramsPerCubicMeter, inner.temperatureKelvin).pressurePascals;
        shell.samplePressurePascals = melt.pressurePascals;
        shell.gravityMetersPerSecondSquared =
            gravity::gravityAt(shell.sampleRadiusMeters, sample.enclosedMassKilograms);
        shell.referenceDensityKilogramsPerCubicMeter =
            (outer.enclosedMassKilograms - inner.enclosedMassKilograms) / shell.volumeCubicMeters;
        shell.referenceTemperatureKelvin = sample.temperatureKelvin;
        shell.thermalExpansionPerKelvin = melt.thermalExpansionPerKelvin;
        // The entropy perturbation cp dT/T is identical at zero and local pressure.
        shell.temperatureResponseToPotentialTemperature = sample.temperatureKelvin / potentialTemperature *
                                                          referenceMelt.heatCapacityJoulesPerKilogramKelvin /
                                                          melt.heatCapacityJoulesPerKilogramKelvin;
        if (!(shell.innerPressurePascals > shell.samplePressurePascals &&
              shell.samplePressurePascals > shell.outerPressurePascals &&
              shell.referenceDensityKilogramsPerCubicMeter > 0.0 && shell.gravityMetersPerSecondSquared > 0.0 &&
              melt.isothermalBulkModulusPascals > 0.0 && shell.thermalExpansionPerKelvin > 0.0 &&
              shell.temperatureResponseToPotentialTemperature > 0.0)) {
            return std::nullopt;
        }
        pressure = shell.innerPressurePascals;
        outer = inner;
    }
    // The independent radius solve and this quadrature split at different radii.
    if (profile.shells.empty() ||
        !(std::abs(outer.enclosedMassKilograms - coreMassKilograms) <= 1.0e-11 * mantleMassKilograms)) {
        return std::nullopt;
    }
    return profile;
}

} // namespace derivean::simulation::interior
