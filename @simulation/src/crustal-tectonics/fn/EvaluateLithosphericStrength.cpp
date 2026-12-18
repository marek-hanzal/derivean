// Cohesive lithospheric brittle-ductile strength envelope integrator (~262 lines): evaluates Byerlee (1978) / Hubbert
// & Rubey (1959) effective-stress friction with optional pore-pressure ratio lambda against Karato & Wu (1993) creep
// along either an explicit 2D mechanical lithosphere [0, H_lith] or the 3D Stefan conductive geotherm.
#include "crustal-tectonics/fn/EvaluateLithosphericStrength.hpp"

#include "rheology/fn/ShearViscosity.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::simulation::crustalTectonics {
namespace {

constexpr int crustalSegmentSampleCount = 8;
constexpr double referenceDuctileStrainRatePerSecond = 1.0e-15;
constexpr double nominalRadiativeEquilibriumTemperatureKelvin = 260.0;
constexpr double maximumLithosphericCreepViscosityPascalSeconds = 1.0e25;

[[nodiscard]] double computeLocalConductiveCrustThicknessMeters(double cellThicknessMeters,
                                                                double cellTemperatureKelvin, double liquidFraction,
                                                                double percolationThreshold,
                                                                double lockupTemperatureKelvin,
                                                                double specificHeatCapacity, double latentHeatOfFusion,
                                                                double skinTemperatureKelvin) noexcept {
    const double halfThickness = 0.5 * cellThicknessMeters;
    if (!(lockupTemperatureKelvin > skinTemperatureKelvin) || !(specificHeatCapacity > 0.0)) {
        return halfThickness;
    }
    const double stefanScale =
        0.5 * specificHeatCapacity * std::max(lockupTemperatureKelvin - skinTemperatureKelvin, 1.0) +
        latentHeatOfFusion * percolationThreshold;
    const double lockupEnthalpy =
        specificHeatCapacity * lockupTemperatureKelvin + latentHeatOfFusion * percolationThreshold;
    const double cellEnthalpy = specificHeatCapacity * cellTemperatureKelvin + latentHeatOfFusion * liquidFraction;
    const double deficit = std::max(0.0, lockupEnthalpy - cellEnthalpy);
    const double crustFraction = std::clamp(deficit / std::max(stefanScale, 1.0), 0.0, 1.0);
    return std::clamp(cellThicknessMeters * crustFraction, 0.0, halfThickness);
}

[[nodiscard]] double evaluateLocalGeothermTemperatureKelvin(double depthMeters, double cellThicknessMeters,
                                                            double conductiveCrustThicknessMeters,
                                                            double skinTemperatureKelvin, double cellTemperatureKelvin,
                                                            double lockupTemperatureKelvin,
                                                            double upperMantleTemperatureKelvin) noexcept {
    const double halfThickness = 0.5 * cellThicknessMeters;
    if (conductiveCrustThicknessMeters > 0.0 && conductiveCrustThicknessMeters < 0.99 * halfThickness) {
        if (depthMeters <= conductiveCrustThicknessMeters) {
            const double fraction = depthMeters / conductiveCrustThicknessMeters;
            return skinTemperatureKelvin + fraction * (lockupTemperatureKelvin - skinTemperatureKelvin);
        }
        const double lowerSpan = std::max(cellThicknessMeters - conductiveCrustThicknessMeters, 1.0);
        const double fraction = std::clamp((depthMeters - conductiveCrustThicknessMeters) / lowerSpan, 0.0, 1.0);
        const double baseTemperature = std::max(lockupTemperatureKelvin, upperMantleTemperatureKelvin);
        return lockupTemperatureKelvin + fraction * (baseTemperature - lockupTemperatureKelvin);
    }
    if (depthMeters <= halfThickness) {
        const double fraction = halfThickness > 0.0 ? (depthMeters / halfThickness) : 0.0;
        return skinTemperatureKelvin + fraction * (cellTemperatureKelvin - skinTemperatureKelvin);
    }
    const double fraction = halfThickness > 0.0 ? ((depthMeters - halfThickness) / halfThickness) : 1.0;
    const double baseTemperature = std::max(cellTemperatureKelvin, upperMantleTemperatureKelvin);
    return cellTemperatureKelvin + std::clamp(fraction, 0.0, 1.0) * (baseTemperature - cellTemperatureKelvin);
}

} // namespace

std::expected<LithosphericStrengthProfile, std::string> evaluateLithosphericStrengthProfile(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, std::uint32_t /*columnIndex*/, std::uint32_t surfaceCellIndex,
    std::uint32_t upperMantleCellIndex, double surfaceGravityMetersPerSecondSquared,
    double strainRateInvariantPerSecond, double surfaceSkinTemperatureKelvin, double explicitLithosphereThicknessMeters,
    double porePressureRatio) {
    const auto& surfaceState = states[surfaceCellIndex];
    const auto& mantleState = states[upperMantleCellIndex];
    const double cellThickness =
        std::max(fields.outerRadiusMeters[surfaceCellIndex] - fields.innerRadiusMeters[surfaceCellIndex], 1.0);
    const bool useExplicitLithosphereDepth = explicitLithosphereThicknessMeters > 0.0;
    const double integrationDepthMeters =
        useExplicitLithosphereDepth ? std::max(explicitLithosphereThicknessMeters, 1.0) : cellThickness;
    const double effectiveStressFactor = 1.0 - std::clamp(porePressureRatio, 0.0, 0.99);

    double totalVolume = 0.0;
    double liquidVolume = 0.0;
    double totalMass = 0.0;
    double weightedFriction = 0.0;
    double weightedCohesion = 0.0;
    double weightedPercolation = 0.0;
    double weightedSpecificHeat = 0.0;
    double weightedLatentHeat = 0.0;
    double weightedLockupTemperature = 0.0;

    for (const auto& phase : surfaceState.components) {
        const auto* equation = thermodynamics::findMaterialEquationOfState(laws, phase.component);
        if (equation == nullptr) {
            return std::unexpected(
                std::format("Crustal tectonics missing equation of state for component {} at cell {}", phase.component,
                            surfaceCellIndex));
        }
        const double speciesVolume = phase.solidVolumeCubicMeters + phase.liquidVolumeCubicMeters;
        const double speciesMass = phase.solidMassKilograms + phase.liquidMassKilograms;
        if (!(speciesVolume > 0.0)) {
            continue;
        }
        const double solidus = thermodynamics::solidusTemperatureKelvin(*equation, surfaceState.pressurePascals);
        const double liquidus = thermodynamics::liquidusTemperatureKelvin(*equation, surfaceState.pressurePascals);
        const double lockup = solidus + equation->meltPercolationThreshold * std::max(0.0, liquidus - solidus);
        totalVolume += speciesVolume;
        liquidVolume += phase.liquidVolumeCubicMeters;
        totalMass += speciesMass;
        weightedFriction += speciesVolume * equation->internalFrictionCoefficient;
        weightedCohesion += speciesVolume * equation->cohesionPascals;
        weightedPercolation += speciesVolume * equation->meltPercolationThreshold;
        weightedSpecificHeat += speciesMass * equation->specificHeatCapacityJoulesPerKilogramKelvin;
        weightedLatentHeat += speciesMass * equation->latentHeatOfFusionJoulesPerKilogram;
        weightedLockupTemperature += speciesMass * lockup;
    }

    if (!(totalVolume > 0.0) || !(totalMass > 0.0)) {
        return LithosphericStrengthProfile{};
    }

    const double liquidFraction = std::clamp(liquidVolume / totalVolume, 0.0, 1.0);
    const double percolationThreshold = std::clamp(weightedPercolation / totalVolume, 0.0, 1.0);
    const double frictionCoefficient = weightedFriction / totalVolume;
    const double cohesionPascals = weightedCohesion / totalVolume;
    const double specificHeat = weightedSpecificHeat / totalMass;
    const double latentHeat = weightedLatentHeat / totalMass;
    const double lockupTemperature = weightedLockupTemperature / totalMass;
    const double fluidMobility = rheology::computeSmoothFluidMobilityFactor(liquidFraction, percolationThreshold);
    const double solidFraction = std::clamp(1.0 - fluidMobility, 0.0, 1.0);
    const bool isMolten = fluidMobility >= 0.5;

    // Smoothly blend outer radiating skin temperature and conductive lid across Costa (2009) solid fraction
    // (1 - fluidMobility) so there is zero discontinuous jump at liquidFraction == percolationThreshold.
    const double nominalSkinTemperature = surfaceSkinTemperatureKelvin > 0.0
                                              ? surfaceSkinTemperatureKelvin
                                              : nominalRadiativeEquilibriumTemperatureKelvin;
    const double solidSkinTemperature = std::min(surfaceState.temperatureKelvin, nominalSkinTemperature);
    const double skinTemperature =
        solidSkinTemperature + fluidMobility * (surfaceState.temperatureKelvin - solidSkinTemperature);
    if (!(solidFraction > 1.0e-6)) {
        return LithosphericStrengthProfile{
            .frictionCoefficient = frictionCoefficient,
            .cohesionPascals = cohesionPascals,
            .fluidMobilityFactor = fluidMobility,
            .conductiveCrustThicknessMeters = 0.0,
            .brittleDuctileTransitionDepthMeters = 0.0,
            .intactYieldStressPascals = cohesionPascals,
            .peakLithosphericStrengthPascals = cohesionPascals,
            .depthAveragedCreepViscosityPascalSeconds = 0.0,
            .estimatedSurfaceSkinTemperatureKelvin = skinTemperature,
            .isMolten = true,
        };
    }

    const double rawConductiveCrustThickness = computeLocalConductiveCrustThicknessMeters(
        cellThickness, surfaceState.temperatureKelvin, liquidFraction, percolationThreshold, lockupTemperature,
        specificHeat, latentHeat, skinTemperature);
    const double conductiveCrustThickness = rawConductiveCrustThickness * solidFraction;
    const double referenceStrainRate = std::max(strainRateInvariantPerSecond, referenceDuctileStrainRatePerSecond);
    const double density = std::max(surfaceState.densityKilogramsPerCubicMeter, 1.0);
    const double gravity = std::max(surfaceGravityMetersPerSecondSquared, 0.0);

    // Split quadrature at the Stefan chill-crust base (or midpoint when integrating explicit 2D H_lith or mature lid)
    // so thin hot rifts (~3-8 km) and thick cold cratons (~30-60 km) both resolve the exact Byerlee / Karato & Wu
    // brittle-ductile peak.
    const double splitDepth = (!useExplicitLithosphereDepth && conductiveCrustThickness > 100.0 &&
                               conductiveCrustThickness < 0.99 * integrationDepthMeters)
                                  ? conductiveCrustThickness
                                  : (0.5 * integrationDepthMeters);
    const double segmentBounds[3] = {0.0, splitDepth, integrationDepthMeters};
    const double explicitBaseTemperatureKelvin = (lockupTemperature > skinTemperature)
                                                     ? std::min(mantleState.temperatureKelvin, lockupTemperature)
                                                     : mantleState.temperatureKelvin;

    double integratedStrengthPascalsMeters = 0.0;
    double integratedCreepViscosityMeters = 0.0;
    double peakStrengthPascals = cohesionPascals;
    double brittleTransitionDepthMeters = 0.0;
    bool crossedIntoDuctile = false;

    for (int segment = 0; segment < 2; ++segment) {
        const double segmentStart = segmentBounds[segment];
        const double segmentLength = segmentBounds[segment + 1] - segmentStart;
        if (!(segmentLength > 0.0)) {
            continue;
        }
        const double sliceThickness = segmentLength / static_cast<double>(crustalSegmentSampleCount);
        for (int sliceIndex = 0; sliceIndex < crustalSegmentSampleCount; ++sliceIndex) {
            const double depthMeters = segmentStart + (static_cast<double>(sliceIndex) + 0.5) * sliceThickness;
            const double localPressure = density * gravity * depthMeters;
            const double localTemperature =
                useExplicitLithosphereDepth
                    ? (skinTemperature + (depthMeters / integrationDepthMeters) *
                                             std::max(explicitBaseTemperatureKelvin - skinTemperature, 0.0))
                    : evaluateLocalGeothermTemperatureKelvin(depthMeters, cellThickness, conductiveCrustThickness,
                                                             skinTemperature, surfaceState.temperatureKelvin,
                                                             lockupTemperature, mantleState.temperatureKelvin);
            const double brittleStress = cohesionPascals + frictionCoefficient * effectiveStressFactor * localPressure;

            double weightedLogViscosity = 0.0;
            double viscosityVolume = 0.0;
            for (const auto& phase : surfaceState.components) {
                const double speciesVolume = phase.solidVolumeCubicMeters + phase.liquidVolumeCubicMeters;
                if (!(speciesVolume > 0.0)) {
                    continue;
                }
                const auto* equation = thermodynamics::findMaterialEquationOfState(laws, phase.component);
                if (equation == nullptr) {
                    continue;
                }
                const double creepViscosity =
                    rheology::computeSolidCreepViscosityFromEquationOfState(*equation, localPressure, localTemperature);
                if (creepViscosity > 0.0 && std::isfinite(creepViscosity)) {
                    weightedLogViscosity += speciesVolume * std::log(creepViscosity);
                    viscosityVolume += speciesVolume;
                }
            }
            const double localCreepViscosity =
                viscosityVolume > 0.0 ? std::exp(weightedLogViscosity / viscosityVolume) : 1.0e30;
            const double ductileStress = 2.0 * localCreepViscosity * referenceStrainRate;
            const double localEnvelope = std::min(brittleStress, ductileStress);
            integratedStrengthPascalsMeters += localEnvelope * sliceThickness;
            integratedCreepViscosityMeters +=
                std::min(localCreepViscosity, maximumLithosphericCreepViscosityPascalSeconds) * sliceThickness;
            peakStrengthPascals = std::max(peakStrengthPascals, localEnvelope);

            if (!crossedIntoDuctile) {
                if (ductileStress < brittleStress) {
                    crossedIntoDuctile = true;
                } else {
                    brittleTransitionDepthMeters = depthMeters;
                }
            }
        }
    }

    const double rawDepthAveragedYieldStress =
        std::max(1.0e5, integratedStrengthPascalsMeters / integrationDepthMeters);
    const double depthAveragedYieldStress =
        cohesionPascals + solidFraction * (rawDepthAveragedYieldStress - cohesionPascals);
    const double blendedPeakStrength = cohesionPascals + solidFraction * (peakStrengthPascals - cohesionPascals);
    // Parallel thin-viscous-sheet depth average of intact creep viscosity capped at the geophysical lithospheric
    // ceiling (1e25 Pa*s) so cold shallow slices neither peg at 1e30 Pa*s nor pre-yield intact plates to sigma_y.
    const double depthAveragedCreepViscosity = std::max(1.0, integratedCreepViscosityMeters / integrationDepthMeters);
    return LithosphericStrengthProfile{
        .frictionCoefficient = frictionCoefficient,
        .cohesionPascals = cohesionPascals,
        .fluidMobilityFactor = fluidMobility,
        .conductiveCrustThicknessMeters = conductiveCrustThickness,
        .brittleDuctileTransitionDepthMeters = brittleTransitionDepthMeters * solidFraction,
        .intactYieldStressPascals = std::max(1.0e5, depthAveragedYieldStress),
        .peakLithosphericStrengthPascals = std::max(1.0e5, blendedPeakStrength),
        .depthAveragedCreepViscosityPascalSeconds = depthAveragedCreepViscosity,
        .estimatedSurfaceSkinTemperatureKelvin = skinTemperature,
        .isMolten = isMolten,
    };
}

} // namespace derivean::simulation::crustalTectonics
