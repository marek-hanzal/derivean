#pragma once

#include "matter/fn/MaterialTotals.hpp"

namespace derivean::simulation::columnAtmosphere::detail {

struct SurfaceTotalsSample {
    double solidAngle = 0.0;
    double area = 0.0;
    double mantleMass = 0.0;
    double mantleEnergy = 0.0;
    double basaltMass = 0.0;
    double spatialWaterMass = 0.0;
    double crustalPoreFluidMass = 0.0;
    double spatialEvaporiteMass = 0.0;
    double crustalPoreCarbonateSoluteMass = 0.0;
    double crustalPoreSilicaSoluteMass = 0.0;
    double crustalPoreHaliteSoluteMass = 0.0;
    double spatialIceMass = 0.0;
    double spatialVegetationCarbonMass = 0.0;
    double crustEnergy = 0.0;
    double crustHeatCapacity = 0.0;
    double weightedSurfaceTemperature = 0.0;
    double weightedCrustTemperature = 0.0;
    double weightedMantleTemperature = 0.0;
    double weightedLiquidFraction = 0.0;
    double weightedAlbedo = 0.0;
    double insolationSolidAngle = 0.0;
    double weightedEmissivity = 0.0;
    double weightedBasalHeatFlux = 0.0;
    double continentalSolidAngle = 0.0;
    double continentalBioticActivitySolidAngle = 0.0;
    double minimumSurfaceTemperatureKelvin = 1.0e30;
};

struct SurfaceTotalsAccumulator {
    world::CompensatedSum solidAngle{};
    world::CompensatedSum area{};
    world::CompensatedSum mantleMass{};
    world::CompensatedSum mantleEnergy{};
    world::CompensatedSum basaltMass{};
    world::CompensatedSum spatialWaterMass{};
    world::CompensatedSum crustalPoreFluidMass{};
    world::CompensatedSum spatialEvaporiteMass{};
    world::CompensatedSum crustalPoreCarbonateSoluteMass{};
    world::CompensatedSum crustalPoreSilicaSoluteMass{};
    world::CompensatedSum crustalPoreHaliteSoluteMass{};
    world::CompensatedSum spatialIceMass{};
    world::CompensatedSum spatialVegetationCarbonMass{};
    world::CompensatedSum crustEnergy{};
    world::CompensatedSum crustHeatCapacity{};
    world::CompensatedSum weightedSurfaceTemperature{};
    world::CompensatedSum weightedCrustTemperature{};
    world::CompensatedSum weightedMantleTemperature{};
    world::CompensatedSum weightedLiquidFraction{};
    world::CompensatedSum weightedAlbedo{};
    world::CompensatedSum insolationSolidAngle{};
    world::CompensatedSum weightedEmissivity{};
    world::CompensatedSum weightedBasalHeatFlux{};
    world::CompensatedSum continentalSolidAngle{};
    world::CompensatedSum continentalBioticActivitySolidAngle{};
    double minimumSurfaceTemperatureKelvin = 1.0e30;
};

inline void accumulateSurfaceTotals(SurfaceTotalsAccumulator& accumulator, const SurfaceTotalsSample& sample) noexcept {
    world::accumulate(accumulator.solidAngle, sample.solidAngle);
    world::accumulate(accumulator.area, sample.area);
    world::accumulate(accumulator.mantleMass, sample.mantleMass);
    world::accumulate(accumulator.mantleEnergy, sample.mantleEnergy);
    world::accumulate(accumulator.basaltMass, sample.basaltMass);
    world::accumulate(accumulator.spatialWaterMass, sample.spatialWaterMass);
    if (sample.crustalPoreFluidMass != 0.0) {
        world::accumulate(accumulator.crustalPoreFluidMass, sample.crustalPoreFluidMass);
    }
    if (sample.spatialEvaporiteMass != 0.0) {
        world::accumulate(accumulator.spatialEvaporiteMass, sample.spatialEvaporiteMass);
    }
    if (sample.crustalPoreCarbonateSoluteMass != 0.0) {
        world::accumulate(accumulator.crustalPoreCarbonateSoluteMass, sample.crustalPoreCarbonateSoluteMass);
    }
    if (sample.crustalPoreSilicaSoluteMass != 0.0) {
        world::accumulate(accumulator.crustalPoreSilicaSoluteMass, sample.crustalPoreSilicaSoluteMass);
    }
    if (sample.crustalPoreHaliteSoluteMass != 0.0) {
        world::accumulate(accumulator.crustalPoreHaliteSoluteMass, sample.crustalPoreHaliteSoluteMass);
    }
    if (sample.spatialIceMass != 0.0) {
        world::accumulate(accumulator.spatialIceMass, sample.spatialIceMass);
    }
    if (sample.spatialVegetationCarbonMass != 0.0) {
        world::accumulate(accumulator.spatialVegetationCarbonMass, sample.spatialVegetationCarbonMass);
    }
    world::accumulate(accumulator.crustEnergy, sample.crustEnergy);
    world::accumulate(accumulator.crustHeatCapacity, sample.crustHeatCapacity);
    world::accumulate(accumulator.weightedSurfaceTemperature, sample.weightedSurfaceTemperature);
    world::accumulate(accumulator.weightedCrustTemperature, sample.weightedCrustTemperature);
    world::accumulate(accumulator.weightedMantleTemperature, sample.weightedMantleTemperature);
    if (sample.weightedLiquidFraction != 0.0) {
        world::accumulate(accumulator.weightedLiquidFraction, sample.weightedLiquidFraction);
    }
    world::accumulate(accumulator.weightedAlbedo, sample.weightedAlbedo);
    world::accumulate(accumulator.insolationSolidAngle, sample.insolationSolidAngle);
    world::accumulate(accumulator.weightedEmissivity, sample.weightedEmissivity);
    world::accumulate(accumulator.weightedBasalHeatFlux, sample.weightedBasalHeatFlux);
    if (sample.continentalSolidAngle != 0.0) {
        world::accumulate(accumulator.continentalSolidAngle, sample.continentalSolidAngle);
    }
    if (sample.continentalBioticActivitySolidAngle != 0.0) {
        world::accumulate(accumulator.continentalBioticActivitySolidAngle, sample.continentalBioticActivitySolidAngle);
    }
    if (sample.minimumSurfaceTemperatureKelvin < accumulator.minimumSurfaceTemperatureKelvin) {
        accumulator.minimumSurfaceTemperatureKelvin = sample.minimumSurfaceTemperatureKelvin;
    }
}

[[nodiscard]] inline SurfaceTotalsSample combineSurfaceTotals(const SurfaceTotalsAccumulator& accumulator) noexcept {
    return SurfaceTotalsSample{
        .solidAngle = world::combined(accumulator.solidAngle),
        .area = world::combined(accumulator.area),
        .mantleMass = world::combined(accumulator.mantleMass),
        .mantleEnergy = world::combined(accumulator.mantleEnergy),
        .basaltMass = world::combined(accumulator.basaltMass),
        .spatialWaterMass = world::combined(accumulator.spatialWaterMass),
        .crustalPoreFluidMass = world::combined(accumulator.crustalPoreFluidMass),
        .spatialEvaporiteMass = world::combined(accumulator.spatialEvaporiteMass),
        .crustalPoreCarbonateSoluteMass = world::combined(accumulator.crustalPoreCarbonateSoluteMass),
        .crustalPoreSilicaSoluteMass = world::combined(accumulator.crustalPoreSilicaSoluteMass),
        .crustalPoreHaliteSoluteMass = world::combined(accumulator.crustalPoreHaliteSoluteMass),
        .spatialIceMass = world::combined(accumulator.spatialIceMass),
        .spatialVegetationCarbonMass = world::combined(accumulator.spatialVegetationCarbonMass),
        .crustEnergy = world::combined(accumulator.crustEnergy),
        .crustHeatCapacity = world::combined(accumulator.crustHeatCapacity),
        .weightedSurfaceTemperature = world::combined(accumulator.weightedSurfaceTemperature),
        .weightedCrustTemperature = world::combined(accumulator.weightedCrustTemperature),
        .weightedMantleTemperature = world::combined(accumulator.weightedMantleTemperature),
        .weightedLiquidFraction = world::combined(accumulator.weightedLiquidFraction),
        .weightedAlbedo = world::combined(accumulator.weightedAlbedo),
        .insolationSolidAngle = world::combined(accumulator.insolationSolidAngle),
        .weightedEmissivity = world::combined(accumulator.weightedEmissivity),
        .weightedBasalHeatFlux = world::combined(accumulator.weightedBasalHeatFlux),
        .continentalSolidAngle = world::combined(accumulator.continentalSolidAngle),
        .continentalBioticActivitySolidAngle = world::combined(accumulator.continentalBioticActivitySolidAngle),
        .minimumSurfaceTemperatureKelvin = accumulator.minimumSurfaceTemperatureKelvin,
    };
}

} // namespace derivean::simulation::columnAtmosphere::detail
