#include "crustal-tectonics/fn/EvaluateBuoyantMeltColumnRate.hpp"

#include "crustal-tectonics/fn/EvaluateBuoyantMeltConduit.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/ColumnGeometry.hpp"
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

[[nodiscard]] SurfaceLidThermalUpdate probeDenseLiveSurfaceLidState(
    const world::MaterialFields& fields, const BuoyantMeltSpeciesCatalog& catalog,
    std::span<const double> surfaceSpeciesMassesKilograms, std::uint32_t surfaceCell, double surfacePressurePascals,
    double initialConductiveLidThicknessMeters, double surfaceSkinTemperatureKelvin,
    BuoyantMeltColumnScratch& scratch) {
    SurfaceLidThermalUpdate update{
        .solidFraction = 1.0,
        .conductiveLidThicknessMeters = initialConductiveLidThicknessMeters,
    };
    const auto snapshot =
        solveDenseCellTemperatureSnapshot(catalog, surfaceSpeciesMassesKilograms, surfacePressurePascals,
                                          fields.internalEnergyJoules[surfaceCell], scratch);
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
    for (std::size_t index = 0U; index < scratch.snapshotEquations.size(); ++index) {
        const auto* equation = scratch.snapshotEquations[index];
        if (equation == nullptr) {
            continue;
        }
        const auto phase = thermodynamics::evaluateMaterialProperties(*equation, pressure, temperature);
        const double speciesMass = scratch.snapshotMassesKilograms[index];
        const double speciesVolume =
            speciesMass * (phase.solidVolumeCubicMetersPerKilogram + phase.liquidVolumeCubicMetersPerKilogram);
        const auto [solidus, liquidus] = thermodynamics::solidusAndLiquidusTemperaturesKelvin(*equation, pressure);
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
    if (initialConductiveLidThicknessMeters > 0.0) {
        const double cellThickness =
            std::max(fields.outerRadiusMeters[surfaceCell] - fields.innerRadiusMeters[surfaceCell], 1.0);
        const double halfThickness = 0.5 * cellThickness;
        const double specificHeat = weightedSpecificHeat / snapshot.totalMassKilograms;
        const double latentHeat = weightedLatentHeat / snapshot.totalMassKilograms;
        const double lockupTemperature = weightedLockup / snapshot.totalMassKilograms;
        const double solidSkinTemperature = surfaceSkinTemperatureKelvin > 0.0
                                                ? std::min(temperature, surfaceSkinTemperatureKelvin)
                                                : std::min(temperature, 260.0);
        const double skinTemperature = solidSkinTemperature + mobility * (temperature - solidSkinTemperature);
        const double stefanScale =
            0.5 * specificHeat * std::max(lockupTemperature - skinTemperature, 1.0) + latentHeat * percolationThreshold;
        const double deficit = std::max(0.0, (specificHeat * lockupTemperature + latentHeat * percolationThreshold) -
                                                 (specificHeat * temperature + latentHeat * liquidFraction));
        const double rawLiveThickness =
            stefanScale > 0.0 ? std::clamp(cellThickness * (deficit / stefanScale), 0.0, halfThickness) : 0.0;
        const double liveThickness = rawLiveThickness * update.solidFraction;
        update.conductiveLidThicknessMeters = std::min(initialConductiveLidThicknessMeters, liveThickness);
    }
    return update;
}

} // namespace

BuoyantMeltRateSample evaluateDenseBuoyantMeltColumnRate(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    const BuoyantMeltSpeciesCatalog& catalog, std::span<const double> sourceSpeciesMassesKilograms,
    std::span<const double> surfaceSpeciesMassesKilograms, const TectonicColumnDiagnostics& columnDiagnostics,
    const BuoyantMeltColumnContext& context, const CrustalTectonicsConfiguration& configuration,
    double minimumLocalSourceVolumeCubicMeters, bool updateSurfaceLid, BuoyantMeltColumnScratch& scratch) {
    BuoyantMeltRateSample sample{};
    // Strict adjacent-layer exchange: extract melt solely from layer K-2 directly beneath surface layer K-1.
    const std::uint32_t sourceCell = context.primarySourceCellIndex;
    if (!(fields.volumeCubicMeters[sourceCell] > minimumLocalSourceVolumeCubicMeters)) {
        return sample;
    }

    double activeSolidFraction = std::clamp(context.surfaceSolidFraction, 0.0, 1.0);
    double activeConductiveLid = context.conductiveCrustThicknessMeters;
    if (updateSurfaceLid && activeConductiveLid > 0.0) {
        const auto liveLid =
            probeDenseLiveSurfaceLidState(fields, catalog, surfaceSpeciesMassesKilograms, context.surfaceCellIndex,
                                          states[context.surfaceCellIndex].pressurePascals, activeConductiveLid,
                                          context.surfaceSkinTemperatureKelvin, scratch);
        activeSolidFraction = liveLid.solidFraction;
        activeConductiveLid = liveLid.conductiveLidThicknessMeters;
    }
    const double surfaceOuterRadius = fields.outerRadiusMeters[context.surfaceCellIndex];
    const double surfaceCentroidRadius =
        world::columnCellCentroidRadiusMeters(fields.innerRadiusMeters[context.surfaceCellIndex], surfaceOuterRadius);
    const double halfLithosphereThickness = std::max(surfaceOuterRadius - surfaceCentroidRadius, 1.0);
    const double solidLidThickness = std::clamp(activeConductiveLid, 0.0, halfLithosphereThickness);
    if (!(activeSolidFraction > 1.0e-4) || !(solidLidThickness > 0.0)) {
        return sample;
    }

    // Ryan (1987) crustal neutral-buoyancy trap & McKenzie & Bickle (1988) lithospheric lid effect: basaltic mantle
    // melts ascend freely through thin oceanic crust (<= 5.5 km at mid-ocean ridges and young rifts), then attenuate
    // smoothly with lithostatic crustal overburden (2.5 km e-folding scale) using authoritative 2D crustal column
    // thickness (falling back to 3D K-1 buoyant crust when 2D surface is inactive) so flood volcanism cannot stack
    // 15+ km basalt slabs while preserving smooth Strang dt-convergence across 1-2 Myr.
    double effectiveOverlyingCrustThicknessMeters = 0.0;
    if (context.authoritativeCrustThicknessMeters >= 0.0) {
        effectiveOverlyingCrustThicknessMeters = context.authoritativeCrustThicknessMeters;
    } else {
        double referenceMantleDensity = 3300.0;
        for (const auto& entry : catalog.entries) {
            if (entry.equation != nullptr && entry.equation->partialMeltProductComponent != 0U &&
                entry.equation->metamorphicProductComponent == 0U) {
                referenceMantleDensity = std::max(referenceMantleDensity, entry.referenceDensityKilogramsPerCubicMeter);
            }
        }
        const double surfaceArea = world::radialFaceAreaSquareMeters(
            fields.grid->cellSolidAnglesSteradians[context.columnIndex], surfaceOuterRadius);
        double overlyingBuoyantCrustVolume = 0.0;
        const std::size_t catalogCount = std::min(catalog.entries.size(), surfaceSpeciesMassesKilograms.size());
        for (std::size_t slot = 0U; slot < catalogCount; ++slot) {
            const auto& entry = catalog.entries[slot];
            const double mass = surfaceSpeciesMassesKilograms[slot];
            if (mass > 0.0 && !entry.isCondensableVolatile && entry.referenceDensityKilogramsPerCubicMeter > 0.0 &&
                entry.referenceDensityKilogramsPerCubicMeter < referenceMantleDensity) {
                overlyingBuoyantCrustVolume += mass / entry.referenceDensityKilogramsPerCubicMeter;
            }
        }
        effectiveOverlyingCrustThicknessMeters = surfaceArea > 0.0 ? (overlyingBuoyantCrustVolume / surfaceArea) : 0.0;
    }
    constexpr double volcanicCrustTrapOnsetMeters = 5500.0;
    constexpr double volcanicCrustTrapScaleHeightMeters = 2500.0;
    const double excessCrustOverburdenMeters =
        std::max(0.0, effectiveOverlyingCrustThicknessMeters - volcanicCrustTrapOnsetMeters);
    const double crustalTrapTransmittance = std::exp(-excessCrustOverburdenMeters / volcanicCrustTrapScaleHeightMeters);
    if (!(crustalTrapTransmittance > 1.0e-6)) {
        return sample;
    }

    sample.meltProbe = probeDenseUpperMantlePartialMelt(catalog, sourceSpeciesMassesKilograms, sourceCell,
                                                        states[sourceCell].pressurePascals,
                                                        fields.internalEnergyJoules[sourceCell], scratch);
    const auto& meltProbe = sample.meltProbe;
    if (!(meltProbe.liquidVolumeFraction > meltProbe.percolationThreshold) || !(meltProbe.liquidMassKilograms > 0.0) ||
        !(meltProbe.liquidVolumeCubicMeters > 0.0) || !(meltProbe.meltDensityContrastKilogramsPerCubicMeter > 0.0)) {
        return sample;
    }

    constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    const double excessMeltFraction = meltProbe.liquidVolumeFraction - meltProbe.percolationThreshold;
    const double sourceMidpointRadius =
        0.5 * (fields.innerRadiusMeters[sourceCell] + fields.outerRadiusMeters[sourceCell]);
    const double sourceThickness =
        std::max(fields.outerRadiusMeters[sourceCell] - fields.innerRadiusMeters[sourceCell], 1.0);
    // Lister & Kerr (1991) buoyant dike overpressure acts across the continuous Stefan solid conductive lid thickness,
    // smoothly approaching zero as the lid melts back into a convecting magma ocean (zero cliff at 0 m or
    // mobility=0.5).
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
    sample.conduitTransmittance = computeBuoyantMeltConduitTransmittance(LocalBuoyantMeltConduitInputs{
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
    const double darcySpeed =
        activeSolidFraction * crustalTrapTransmittance * sample.conduitTransmittance *
        ((permeabilitySquareMeters * meltProbe.meltDensityContrastKilogramsPerCubicMeter * sourceGravity) /
         std::max(effectiveDikeViscosity, 1.0));
    if (!(darcySpeed > 0.0) || !std::isfinite(darcySpeed)) {
        return sample;
    }

    sample.darcyEruptionSpeedMetersPerSecond = darcySpeed;
    sample.excessMeltVolumeCubicMeters =
        meltProbe.liquidVolumeFraction > 0.0
            ? (meltProbe.liquidVolumeCubicMeters * (excessMeltFraction / meltProbe.liquidVolumeFraction))
            : 0.0;
    return sample;
}

} // namespace derivean::simulation::crustalTectonics
