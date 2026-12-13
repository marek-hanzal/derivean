#pragma once

#include "fault-history/schema/FaultMarker.hpp"
#include "fault-response/fn/FaultFriction.hpp"
#include "plate-balance/schema/PlateResistance.hpp"
#include "surface-strain/schema/SurfaceStrain.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <array>

namespace derivean::simulation::planet {

// England & McKenzie (1983), equations 1–6, with the invariant convention
// of Foley & Becker (2009), equations 7–9. Vertical strain closes the trace.
[[nodiscard]] inline double plateStrainRate(const SurfaceStrain& rate) noexcept {
    const double east = rate.eastStrain;
    const double north = rate.northStrain;
    const double shear = rate.eastNorthStrain;
    return std::sqrt(east * east + north * north + east * north + shear * shear);
}

[[nodiscard]] inline double plateViscosity(double viscosityPascalSeconds, const SilicateStrength& strength,
                                           const SurfaceStrain& trial) noexcept {
    const double connected = strength.shearModulusPascals / intactShearModulusPascals;
    const double viscosity = connected * viscosityPascalSeconds;
    if (connected == 0.) {
        return 0.;
    }
    return viscosity / (1. + 2. * viscosity * plateStrainRate(trial) / strength.shearStrengthPascals);
}

inline void addIntactPlateResistance(PlateResistance& resistance, double viscosityVolume) noexcept {
    const double factor = 2. * viscosityVolume;
    resistance.eastEast += 2. * factor;
    resistance.eastNorth += factor;
    resistance.northNorth += 2. * factor;
    resistance.shearShear += 2. * factor;
}

// In axes along and across the fracture the squared strain norm is
// 3/2 along² + 2 (across + along/2)² + 2 shear². An open section can
// relax across and in shear. Its along-strike stiffness remains intact.
// Sum retained squares directly. Subtracting the relaxed modes from an
// intact tensor loses the small entries of an oblique rank-one remainder.
[[nodiscard]] inline bool addPlateContactResistance(PlateResistance& resistance, const FaultMarker& marker,
                                                    const SilicateStrength& strength, const SurfaceStrain& trial,
                                                    double viscosityPascalSeconds,
                                                    double affectedCubicMeters) noexcept {
    const double east = world::computeDotProduct(marker.normal, trial.east);
    const double north = world::computeDotProduct(marker.normal, trial.north);
    const double squared = east * east + north * north;
    if (!(squared > 0.)) {
        return false;
    }
    const double eastSquared = east * east / squared;
    const double northSquared = north * north / squared;
    const double product = east * north / squared;
    const double viscosityVolume = viscosityPascalSeconds * affectedCubicMeters;
    const auto retain = [&](double first, double second, double shear, double weight) {
        resistance.eastEast += weight * first * first;
        resistance.eastNorth += weight * first * second;
        resistance.eastShear += weight * first * shear;
        resistance.northNorth += weight * second * second;
        resistance.northShear += weight * second * shear;
        resistance.shearShear += weight * shear * shear;
    };
    retain(northSquared, eastSquared, -2. * product, 3. * viscosityVolume);
    const auto& response = marker.response;
    const double first = eastSquared + 0.5 * northSquared;
    const double second = northSquared + 0.5 * eastSquared;
    const double normalRate = first * trial.eastStrain + second * trial.northStrain + product * trial.eastNorthStrain;
    const double friction =
        std::min(strength.shearStrengthPascals, fault::frictionPascals(response, FaultLoading{.strength = strength}));
    if (response.openingMeters > 0. || (friction == 0. && normalRate > 0.)) {
        return true;
    }
    // A closed crack carries compression even without tangential resistance.
    retain(first, second, product, 4. * viscosityVolume);
    if (friction == 0.) {
        return true;
    }
    const double difference = eastSquared - northSquared;
    const double shearRate = product * (trial.northStrain - trial.eastStrain) + difference * trial.eastNorthStrain;
    const double shearStress = std::abs(2. * viscosityPascalSeconds * shearRate);
    // Secant approximation about the opening load.
    const double clamped = friction / (friction + shearStress);
    retain(-product, product, difference, 4. * viscosityVolume * clamped);
    return true;
}

// Kd/V gives (east − vertical, north − vertical, twice shear).
// Return the two normal differences and the tensor shear, all in Pa.
[[nodiscard]] inline std::array<double, 3> plateStressComponentsPascals(const PlateResistance& resistance,
                                                                        const SurfaceStrain& rate,
                                                                        double volumeCubicMeters) noexcept {
    const auto load = [&](double east, double north, double shear) {
        return (east * rate.eastStrain + north * rate.northStrain + shear * rate.eastNorthStrain) / volumeCubicMeters;
    };
    const double east = load(resistance.eastEast, resistance.eastNorth, resistance.eastShear);
    const double north = load(resistance.eastNorth, resistance.northNorth, resistance.northShear);
    const double shear = 0.5 * load(resistance.eastShear, resistance.northShear, resistance.shearShear);
    return {east, north, shear};
}

// Remove the hydrostatic part before measuring the second invariant.
[[nodiscard]] inline double plateStressPascals(const PlateResistance& resistance, const SurfaceStrain& rate,
                                               double volumeCubicMeters) noexcept {
    const auto [east, north, shear] = plateStressComponentsPascals(resistance, rate, volumeCubicMeters);
    return std::sqrt((east * east + north * north - east * north) / 3. + shear * shear);
}

} // namespace derivean::simulation::planet
