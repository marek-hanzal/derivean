#include "crustal-tectonics/fn/EvaluateVolcanicColumnRate.hpp"

#include "crustal-tectonics/fn/EvaluateVolcanicConduit.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::crustalTectonics {
namespace {

struct SurfaceLidThermalUpdate {
    double solidFraction = 1.0;
    double conductiveLidThicknessMeters = 0.0;
};

[[nodiscard]] SurfaceLidThermalUpdate probeLiveSurfaceLidState(const world::MaterialFields& fields,
                                                               std::span<const thermodynamics::ComponentLaw> laws,
                                                               std::uint32_t surfaceCell, double surfacePressurePascals,
                                                               double initialConductiveLidThicknessMeters) {
    SurfaceLidThermalUpdate update{.solidFraction = 1.0,
                                   .conductiveLidThicknessMeters = initialConductiveLidThicknessMeters};
    const auto snapshot = loadCellSpeciesSnapshot(fields, laws, surfaceCell, surfacePressurePascals);
    if (!(snapshot.totalMassKilograms > 0.0)) {
        return update;
    }
    const double pressure = std::max(0.0, surfacePressurePascals);
    const double temperature = snapshot.temperatureKelvin;
    double totalVolume = 0.0;
    double liquidVolume = 0.0;
    double weightedPercolation = 0.0;
    double weightedSpecificHeat = 0.0;
    double weightedLatentHeat = 0.0;
    double weightedLockup = 0.0;
    for (std::size_t index = 0U; index < snapshot.equations.size(); ++index) {
        const auto* equation = snapshot.equations[index];
        if (equation == nullptr) {
            continue;
        }
        const auto phase = thermodynamics::evaluateMaterialProperties(*equation, pressure, temperature);
        const double speciesMass = snapshot.massesKilograms[index];
        const double speciesVolume =
            speciesMass * (phase.solidVolumeCubicMetersPerKilogram + phase.liquidVolumeCubicMetersPerKilogram);
        const double solidus = thermodynamics::solidusTemperatureKelvin(*equation, pressure);
        const double liquidus = thermodynamics::liquidusTemperatureKelvin(*equation, pressure);
        const double lockup = solidus + equation->meltPercolationThreshold * std::max(0.0, liquidus - solidus);
        totalVolume += speciesVolume;
        liquidVolume += speciesMass * phase.liquidVolumeCubicMetersPerKilogram;
        weightedPercolation += speciesVolume * equation->meltPercolationThreshold;
        weightedSpecificHeat += speciesMass * equation->specificHeatCapacityJoulesPerKilogramKelvin;
        weightedLatentHeat += speciesMass * equation->latentHeatOfFusionJoulesPerKilogram;
        weightedLockup += speciesMass * lockup;
    }
    if (!(totalVolume > 0.0)) {
        return update;
    }
    const double liquidFraction = std::clamp(liquidVolume / totalVolume, 0.0, 1.0);
    const double percolationThreshold = std::clamp(weightedPercolation / totalVolume, 0.0, 1.0);
    const double mobility = rheology::computeSmoothFluidMobilityFactor(liquidFraction, percolationThreshold);
    update.solidFraction = std::clamp(1.0 - mobility, 0.0, 1.0);
    if (liquidFraction >= percolationThreshold) {
        update.conductiveLidThicknessMeters = 0.0;
        return update;
    }
    if (initialConductiveLidThicknessMeters > 0.0) {
        const double halfThickness =
            0.5 * std::max(fields.outerRadiusMeters[surfaceCell] - fields.innerRadiusMeters[surfaceCell], 1.0);
        const double specificHeat = weightedSpecificHeat / snapshot.totalMassKilograms;
        const double latentHeat = weightedLatentHeat / snapshot.totalMassKilograms;
        const double lockupTemperature = weightedLockup / snapshot.totalMassKilograms;
        const double skinTemperature = std::min(temperature, 260.0);
        const double stefanScale =
            0.5 * specificHeat * std::max(lockupTemperature - skinTemperature, 1.0) + latentHeat * percolationThreshold;
        const double deficit = std::max(0.0, (specificHeat * lockupTemperature + latentHeat * percolationThreshold) -
                                                 (specificHeat * temperature + latentHeat * liquidFraction));
        update.conductiveLidThicknessMeters =
            std::clamp(halfThickness * std::clamp(deficit / std::max(stefanScale, 1.0), 0.0, 1.0), 0.0, halfThickness);
    }
    return update;
}

} // namespace

VolcanicRateSample evaluateVolcanicColumnRate(const world::MaterialFields& fields,
                                              std::span<const thermodynamics::ThermodynamicState> states,
                                              std::span<const thermodynamics::ComponentLaw> laws,
                                              const TectonicColumnDiagnostics& columnDiagnostics,
                                              const VolcanicColumnContext& context,
                                              const CrustalTectonicsConfiguration& configuration,
                                              double minimumLocalSourceVolumeCubicMeters, bool updateSurfaceLid) {
    VolcanicRateSample sample{};
    // Strict adjacent-layer exchange: extract melt solely from layer K-2 directly beneath surface layer K-1.
    const std::uint32_t sourceCell = context.primarySourceCellIndex;
    if (!(fields.volumeCubicMeters[sourceCell] > minimumLocalSourceVolumeCubicMeters)) {
        return sample;
    }

    double activeConductiveLid = context.conductiveCrustThicknessMeters;
    double activeSolidFraction = context.surfaceSolidFraction;
    if (updateSurfaceLid && context.conductiveCrustThicknessMeters > 0.0) {
        const auto liveLid = probeLiveSurfaceLidState(fields, laws, context.surfaceCellIndex,
                                                      states[context.surfaceCellIndex].pressurePascals,
                                                      context.conductiveCrustThicknessMeters);
        activeSolidFraction = liveLid.solidFraction;
        activeConductiveLid = liveLid.conductiveLidThicknessMeters;
        if (activeSolidFraction <= 0.5 || !(activeConductiveLid > 0.0)) {
            return sample;
        }
    }

    sample.meltProbe = probeUpperMantlePartialMelt(fields, laws, sourceCell, states[sourceCell].pressurePascals);
    const auto& meltProbe = sample.meltProbe;
    if (!(meltProbe.liquidMassFraction > meltProbe.percolationThreshold) || !(meltProbe.liquidMassKilograms > 0.0) ||
        !(meltProbe.liquidVolumeCubicMeters > 0.0) || !(meltProbe.meltDensityContrastKilogramsPerCubicMeter > 0.0)) {
        return sample;
    }

    constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    const double excessMeltFraction = meltProbe.liquidMassFraction - meltProbe.percolationThreshold;
    const double sourceMidpointRadius =
        0.5 * (fields.innerRadiusMeters[sourceCell] + fields.outerRadiusMeters[sourceCell]);
    const double sourceThickness =
        std::max(fields.outerRadiusMeters[sourceCell] - fields.innerRadiusMeters[sourceCell], 1.0);
    const double surfaceOuterRadius = fields.outerRadiusMeters[context.surfaceCellIndex];
    const double surfaceCentroidRadius =
        world::columnCellCentroidRadiusMeters(fields.innerRadiusMeters[context.surfaceCellIndex], surfaceOuterRadius);
    const double halfLithosphereThickness = std::max(surfaceOuterRadius - surfaceCentroidRadius, 1.0);
    const double solidLidThickness =
        activeConductiveLid > 0.0 ? std::min(activeConductiveLid, halfLithosphereThickness) : halfLithosphereThickness;
    // Buoyant dike overpressure acts across the actual solid conductive lid thickness (Lister & Kerr 1991),
    // bounded by available segregated partial melt height in layer K-2 (zero dike head on a thin magma-ocean skin).
    const double buoyantMeltColumnHeight = std::min(solidLidThickness, sourceThickness * excessMeltFraction);
    const double sourceGravity = gravitationalConstant * context.totalPlanetMassKilograms /
                                 std::max(sourceMidpointRadius * sourceMidpointRadius, 1.0);
    const double magmaOverpressurePascals =
        meltProbe.meltDensityContrastKilogramsPerCubicMeter * sourceGravity * buoyantMeltColumnHeight;
    const double dynamicUpwellingPressurePascals =
        (context.radialUpwellingSpeedMetersPerSecond > 0.0 && context.sourceViscosityPascalSeconds > 0.0)
            ? ((context.sourceViscosityPascalSeconds * context.radialUpwellingSpeedMetersPerSecond) / sourceThickness)
            : 0.0;

    const double dikeBarrierStrengthPascals = context.peakLithosphericStrengthPascals > 0.0
                                                  ? context.peakLithosphericStrengthPascals
                                                  : columnDiagnostics.yieldStressPascals;
    sample.conduitTransmittance = computeVolcanicConduitTransmittance(LocalVolcanicConduitInputs{
        .horizontalDivergencePerSecond = columnDiagnostics.horizontalDivergencePerSecond,
        .shearStrainRatePerSecond = columnDiagnostics.shearStrainRatePerSecond,
        .drivingStressPascals = context.drivingStressPascals,
        .yieldStressPascals = columnDiagnostics.yieldStressPascals,
        .dikeBarrierStrengthPascals = dikeBarrierStrengthPascals,
        .cohesionPascals = context.cohesionPascals,
        .accumulatedPlasticStrain = context.accumulatedPlasticStrain,
        .magmaOverpressurePascals = magmaOverpressurePascals,
        .dynamicUpwellingPressurePascals = dynamicUpwellingPressurePascals,
    });
    if (!(sample.conduitTransmittance > 0.0)) {
        return sample;
    }

    const double permeabilitySquareMeters = (meltProbe.meanDropletDiameterMeters * meltProbe.meanDropletDiameterMeters *
                                             excessMeltFraction * excessMeltFraction * excessMeltFraction) /
                                            std::max(configuration.kozenyCarmanPermeabilityDenominator, 1.0);
    const double effectiveDikeViscosity =
        std::max(meltProbe.meanLiquidViscosityPascalSeconds, 1.0) * configuration.lithosphericDikeResistanceFactor;
    const double solidCoupling = std::clamp(activeSolidFraction, 0.0, 1.0);
    const double darcySpeed =
        solidCoupling * sample.conduitTransmittance *
        ((permeabilitySquareMeters * meltProbe.meltDensityContrastKilogramsPerCubicMeter * sourceGravity) /
         std::max(effectiveDikeViscosity, 1.0));
    if (!(darcySpeed > 0.0) || !std::isfinite(darcySpeed)) {
        return sample;
    }

    sample.darcyEruptionSpeedMetersPerSecond = darcySpeed;
    sample.excessMeltVolumeCubicMeters =
        meltProbe.liquidMassFraction > 0.0
            ? (meltProbe.liquidVolumeCubicMeters * (excessMeltFraction / meltProbe.liquidMassFraction))
            : 0.0;
    return sample;
}

} // namespace derivean::simulation::crustalTectonics
