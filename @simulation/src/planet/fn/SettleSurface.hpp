#pragma once
#include "atmosphere/fn/GasColumnMoles.hpp"
#include "gravity/fn/GravityAt.hpp"
#include "planet/schema/PlanetInterior.hpp"
#include "surface-contact/fn/SurfaceContact.hpp"
#include "surface-contact/fn/SurfaceEnthalpy.hpp"
#include <numbers>

namespace derivean::simulation::planet {

// Rebuild the undisturbed gas from the step -1 partition, never from a previous
// trial's result. The latter supplies only starting guesses for the root solve.
inline atmosphere::SurfacePair inheritedPair(const PlanetInterior& solution,
                                             const atmosphere::InitialAtmosphere& inherited, double mass,
                                             double specificEnthalpy) noexcept {
    atmosphere::SurfacePair pair;
    const auto& source = solution.silicates.inheritedElements;
    const double scale = mass / atmosphere::totalKilograms(source);
    for (std::size_t index = 0; index < source.size(); ++index) {
        pair.rockElements[index] = source[index] * scale;
    }
    pair.rockEnthalpyJoules = mass * specificEnthalpy;
    const double radius = solution.radiusMeters;
    const double area = 4. * std::numbers::pi * radius * radius;
    const double molesPerPascal = atmosphere::totalKilograms(inherited.elements) /
                                  (area * inherited.surfacePressurePascals * inherited.meanMolarMassKilogramsPerMole);
    for (std::size_t index = 0; index < atmosphere::gasCount; ++index) {
        pair.column.gasMoles[index] = inherited.partialPressuresPascals[index] * molesPerPascal;
    }
    pair.column.contactTemperatureKelvin = inherited.equilibrationTemperatureKelvin;
    return pair;
}

inline void storeColumn(atmosphere::AtmosphereColumn& column, double area) noexcept {
    for (double& quantity : column.gasMoles) {
        quantity *= area;
    }
    for (double& mass : column.vaporElements) {
        mass *= area;
    }
    column.gasEnthalpyJoules *= area;
    column.massFromRockKilograms *= area;
    column.dissolvedCorrectionChangeJoules *= area;
    column.energyFromRockJoules *= area;
    column.energyResidualJoules *= area;
}

inline double surfaceGravity(const PlanetInterior& solution) noexcept {
    return gravity::gravityAt(solution.radiusMeters,
                              solution.preImpact.target.massKilograms + solution.preImpact.impactor.massKilograms);
}

// The outer density iteration also solves for the rock mass before contact.
// Only its final mass fills the volume. The collision heated its initial mass.
inline bool settleSurface(PlanetInterior& solution, const atmosphere::InitialAtmosphere& inherited, std::size_t index,
                          double volume, double area, double& specificEnthalpy, double& trialMass) noexcept {
    auto& settled = solution.silicates;
    const auto& shell = settled.profile.shells.front();
    auto& column = solution.atmosphere.columns[index];
    const auto& deposit = settled.deposits[index];
    trialMass = deposit.massKilograms > 0. ? deposit.massKilograms + column.massFromRockKilograms
                                           : volume * shell.referenceDensityKilogramsPerCubicMeter;
    const auto pair = inheritedPair(solution, inherited, trialMass / area, specificEnthalpy);
    const double reference = settled.profile.referencePotentialTemperatureKelvin;
    const auto phase = magma::evaluateReferenceSilicate(1., specificEnthalpy);
    if (!phase) {
        return false;
    }
    const double gradient =
        (shell.referenceTemperatureKelvin - reference +
         (shell.temperatureResponseToPotentialTemperature - 1.) * (phase->potentialTemperatureKelvin - reference)) /
        shell.samplePressurePascals;
    const auto result =
        atmosphere::surfaceContact(pair, surfaceGravity(solution), gradient, column.contactTemperatureKelvin);
    if (!result) {
        return false;
    }
    settled.surfaceElements[index] = result->rockElements;
    specificEnthalpy = result->rockEnthalpyJoules / atmosphere::totalKilograms(result->rockElements);
    column = result->column;
    storeColumn(column, area);
    return true;
}
} // namespace derivean::simulation::planet
