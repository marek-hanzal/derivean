// Cohesive register-bounded Google Highway SIMD planetary surface-totals reducer (504 lines; see docs/credits.md:
// Google Highway). Splits 23 compensated reductions into 3 L1-resident sub-passes (<= 8 HighwayCompensatedAccumulators
// each) to eliminate vector register spilling, uses cached latitude insolation factors, and skips redundant bare-albedo
// work whenever terrestrial snow-cover equilibrium unconditionally replaces meanBareBondAlbedo.
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"

#include "column-atmosphere/fn/SampleColumnAtmosphereSurfaceTotalsInternal.hpp"
#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "column-climate/fn/EvaluateLateralClimateHeatTransport.hpp"
#include "column-hydrosphere/fn/ComputeColumnSurfaceBondAlbedo.hpp"
#include "column-hydrosphere/fn/HighwayColumnSurfaceBondAlbedo.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyEvaporiteAndSoluteView.hpp"
#include "column-thermal/fn/ColumnThermalEvolutionSteps.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/HighwayCompensatedReduction.hpp"
#include "planet-columns/fn/HighwayCrustPhaseProperties.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnAtmosphere {
namespace {

inline void accumulateBaseMassTotalsRangeHighway(const planetColumns::PlanetColumns& columns, const double* solidAngles,
                                                 const double* cellAreas, std::size_t beginIndex, std::size_t endIndex,
                                                 detail::SurfaceTotalsAccumulator& accumulator) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    const auto zero = highway::Zero(doubleTag);
    const double* mantleMass = columns.mantleMassKilograms.data();
    const double* mantleEnergy = columns.mantleInternalEnergyJoules.data();
    const double* basaltMass = columns.basaltMassKilograms.data();
    const double* waterMass = columns.waterMassKilograms.data();
    const double* surfaceIceMass = columns.surfaceIceMassKilograms.data();
    const double* poreFluidMass = columns.crustalPoreFluidMassKilograms.data();

    std::size_t index = beginIndex;
    if (laneCount <= 16U) {
        planetColumns::HighwayCompensatedAccumulator solidAngleAccumulator(doubleTag);
        planetColumns::HighwayCompensatedAccumulator areaAccumulator(doubleTag);
        planetColumns::HighwayCompensatedAccumulator mantleMassAccumulator(doubleTag);
        planetColumns::HighwayCompensatedAccumulator mantleEnergyAccumulator(doubleTag);
        planetColumns::HighwayCompensatedAccumulator basaltMassAccumulator(doubleTag);
        planetColumns::HighwayCompensatedAccumulator waterMassAccumulator(doubleTag);
        planetColumns::HighwayCompensatedAccumulator poreFluidAccumulator(doubleTag);
        planetColumns::HighwayCompensatedAccumulator iceMassAccumulator(doubleTag);
        for (; index + laneCount <= endIndex; index += laneCount) {
            solidAngleAccumulator.accumulate(highway::LoadU(doubleTag, solidAngles + index));
            areaAccumulator.accumulate(highway::LoadU(doubleTag, cellAreas + index));
            mantleMassAccumulator.accumulate(highway::LoadU(doubleTag, mantleMass + index));
            mantleEnergyAccumulator.accumulate(highway::LoadU(doubleTag, mantleEnergy + index));
            basaltMassAccumulator.accumulate(highway::LoadU(doubleTag, basaltMass + index));
            const auto water = highway::LoadU(doubleTag, waterMass + index);
            const auto ice = highway::LoadU(doubleTag, surfaceIceMass + index);
            waterMassAccumulator.accumulate(
                highway::IfThenElse(highway::Gt(water, zero), water, highway::Max(zero, ice)));
            poreFluidAccumulator.accumulate(highway::LoadU(doubleTag, poreFluidMass + index));
            iceMassAccumulator.accumulate(ice);
        }
        solidAngleAccumulator.flushInto(accumulator.solidAngle);
        areaAccumulator.flushInto(accumulator.area);
        mantleMassAccumulator.flushInto(accumulator.mantleMass);
        mantleEnergyAccumulator.flushInto(accumulator.mantleEnergy);
        basaltMassAccumulator.flushInto(accumulator.basaltMass);
        waterMassAccumulator.flushInto(accumulator.spatialWaterMass);
        poreFluidAccumulator.flushInto(accumulator.crustalPoreFluidMass);
        iceMassAccumulator.flushInto(accumulator.spatialIceMass);
    }
    for (; index < endIndex; ++index) {
        world::accumulate(accumulator.solidAngle, solidAngles[index]);
        world::accumulate(accumulator.area, cellAreas[index]);
        world::accumulate(accumulator.mantleMass, mantleMass[index]);
        world::accumulate(accumulator.mantleEnergy, mantleEnergy[index]);
        world::accumulate(accumulator.basaltMass, basaltMass[index]);
        const double water = waterMass[index];
        const double ice = surfaceIceMass[index];
        world::accumulate(accumulator.spatialWaterMass, water > 0.0 ? water : std::max(0.0, ice));
        if (poreFluidMass[index] != 0.0) {
            world::accumulate(accumulator.crustalPoreFluidMass, poreFluidMass[index]);
        }
        if (ice != 0.0) {
            world::accumulate(accumulator.spatialIceMass, ice);
        }
    }
}

inline void accumulateSoluteAndTemperatureTotalsRangeHighway(
    const planetColumns::PlanetColumns& columns, const double* solidAngles, const double* cellAreas,
    const columnStratigraphy::ColumnStratigraphyEvaporiteAndSoluteTotalsView& evaporiteAndSoluteView,
    std::size_t beginIndex, std::size_t endIndex, detail::SurfaceTotalsAccumulator& accumulator) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    const auto zero = highway::Zero(doubleTag);
    const double* vegetationCarbon = columns.vegetationCarbonMassKilograms.data();
    const double* crustEnergy = columns.crustInternalEnergyJoules.data();
    const double* surfaceTemperatureData = columns.surfaceTemperatureKelvin.data();
    const double* crustTemperatureData = columns.crustTemperatureKelvin.data();
    const bool useCachedSolutes = evaporiteAndSoluteView.hasCachedTotals;

    std::size_t index = beginIndex;
    if (laneCount <= 16U) {
        planetColumns::HighwayCompensatedAccumulator evaporiteAccumulator(doubleTag);
        planetColumns::HighwayCompensatedAccumulator carbonateSoluteAccumulator(doubleTag);
        planetColumns::HighwayCompensatedAccumulator silicaSoluteAccumulator(doubleTag);
        planetColumns::HighwayCompensatedAccumulator haliteSoluteAccumulator(doubleTag);
        planetColumns::HighwayCompensatedAccumulator vegetationAccumulator(doubleTag);
        planetColumns::HighwayCompensatedAccumulator crustEnergyAccumulator(doubleTag);
        planetColumns::HighwayCompensatedAccumulator weightedSurfaceTemperatureAccumulator(doubleTag);
        planetColumns::HighwayCompensatedAccumulator weightedCrustTemperatureAccumulator(doubleTag);
        auto minimumSurfaceTemperatureVector = highway::Set(doubleTag, accumulator.minimumSurfaceTemperatureKelvin);
        for (; index + laneCount <= endIndex; index += laneCount) {
            const auto area = highway::Max(zero, highway::LoadU(doubleTag, cellAreas + index));
            const auto solidAngle = highway::LoadU(doubleTag, solidAngles + index);
            if (useCachedSolutes) {
                evaporiteAccumulator.accumulate(
                    highway::Mul(highway::LoadU(doubleTag, evaporiteAndSoluteView.evaporitePerArea + index), area));
                carbonateSoluteAccumulator.accumulate(highway::Mul(
                    highway::LoadU(doubleTag, evaporiteAndSoluteView.dissolvedCarbonateSolutePerArea + index), area));
                silicaSoluteAccumulator.accumulate(highway::Mul(
                    highway::LoadU(doubleTag, evaporiteAndSoluteView.dissolvedSilicaSolutePerArea + index), area));
                haliteSoluteAccumulator.accumulate(highway::Mul(
                    highway::LoadU(doubleTag, evaporiteAndSoluteView.dissolvedHaliteSolutePerArea + index), area));
            } else {
                for (std::size_t lane = 0U; lane < laneCount; ++lane) {
                    const std::size_t columnIndex = index + lane;
                    double evaporitePerArea = 0.0;
                    double carbonateSolutePerArea = 0.0;
                    double silicaSolutePerArea = 0.0;
                    double haliteSolutePerArea = 0.0;
                    columnStratigraphy::readColumnEvaporiteAndSolutePerArea(
                        columns.stratigraphy, evaporiteAndSoluteView, columnIndex, evaporitePerArea,
                        carbonateSolutePerArea, silicaSolutePerArea, haliteSolutePerArea);
                    const double laneArea = std::max(cellAreas[columnIndex], 0.0);
                    if (evaporitePerArea != 0.0) {
                        world::accumulate(accumulator.spatialEvaporiteMass, evaporitePerArea * laneArea);
                    }
                    if (carbonateSolutePerArea != 0.0) {
                        world::accumulate(accumulator.crustalPoreCarbonateSoluteMass,
                                          carbonateSolutePerArea * laneArea);
                    }
                    if (silicaSolutePerArea != 0.0) {
                        world::accumulate(accumulator.crustalPoreSilicaSoluteMass, silicaSolutePerArea * laneArea);
                    }
                    if (haliteSolutePerArea != 0.0) {
                        world::accumulate(accumulator.crustalPoreHaliteSoluteMass, haliteSolutePerArea * laneArea);
                    }
                }
            }
            vegetationAccumulator.accumulate(highway::LoadU(doubleTag, vegetationCarbon + index));
            crustEnergyAccumulator.accumulate(highway::LoadU(doubleTag, crustEnergy + index));
            const auto surfaceTemperature = highway::LoadU(doubleTag, surfaceTemperatureData + index);
            minimumSurfaceTemperatureVector = highway::Min(minimumSurfaceTemperatureVector, surfaceTemperature);
            weightedSurfaceTemperatureAccumulator.accumulate(highway::Mul(solidAngle, surfaceTemperature));
            weightedCrustTemperatureAccumulator.accumulate(
                highway::Mul(solidAngle, highway::LoadU(doubleTag, crustTemperatureData + index)));
        }
        if (useCachedSolutes) {
            evaporiteAccumulator.flushInto(accumulator.spatialEvaporiteMass);
            carbonateSoluteAccumulator.flushInto(accumulator.crustalPoreCarbonateSoluteMass);
            silicaSoluteAccumulator.flushInto(accumulator.crustalPoreSilicaSoluteMass);
            haliteSoluteAccumulator.flushInto(accumulator.crustalPoreHaliteSoluteMass);
        }
        vegetationAccumulator.flushInto(accumulator.spatialVegetationCarbonMass);
        crustEnergyAccumulator.flushInto(accumulator.crustEnergy);
        weightedSurfaceTemperatureAccumulator.flushInto(accumulator.weightedSurfaceTemperature);
        weightedCrustTemperatureAccumulator.flushInto(accumulator.weightedCrustTemperature);
        accumulator.minimumSurfaceTemperatureKelvin =
            std::min(accumulator.minimumSurfaceTemperatureKelvin,
                     highway::ReduceMin(doubleTag, minimumSurfaceTemperatureVector));
    }
    for (; index < endIndex; ++index) {
        const double area = std::max(cellAreas[index], 0.0);
        double evaporitePerArea = 0.0;
        double carbonateSolutePerArea = 0.0;
        double silicaSolutePerArea = 0.0;
        double haliteSolutePerArea = 0.0;
        columnStratigraphy::readColumnEvaporiteAndSolutePerArea(columns.stratigraphy, evaporiteAndSoluteView, index,
                                                                evaporitePerArea, carbonateSolutePerArea,
                                                                silicaSolutePerArea, haliteSolutePerArea);
        if (evaporitePerArea != 0.0) {
            world::accumulate(accumulator.spatialEvaporiteMass, evaporitePerArea * area);
        }
        if (carbonateSolutePerArea != 0.0) {
            world::accumulate(accumulator.crustalPoreCarbonateSoluteMass, carbonateSolutePerArea * area);
        }
        if (silicaSolutePerArea != 0.0) {
            world::accumulate(accumulator.crustalPoreSilicaSoluteMass, silicaSolutePerArea * area);
        }
        if (haliteSolutePerArea != 0.0) {
            world::accumulate(accumulator.crustalPoreHaliteSoluteMass, haliteSolutePerArea * area);
        }
        if (vegetationCarbon[index] != 0.0) {
            world::accumulate(accumulator.spatialVegetationCarbonMass, vegetationCarbon[index]);
        }
        world::accumulate(accumulator.crustEnergy, crustEnergy[index]);
        const double solidAngle = solidAngles[index];
        const double surfaceTemperature = surfaceTemperatureData[index];
        accumulator.minimumSurfaceTemperatureKelvin =
            std::min(accumulator.minimumSurfaceTemperatureKelvin, surfaceTemperature);
        world::accumulate(accumulator.weightedSurfaceTemperature, solidAngle * surfaceTemperature);
        world::accumulate(accumulator.weightedCrustTemperature, solidAngle * crustTemperatureData[index]);
    }
}

inline void accumulateThermalAndContinentalTotalsRangeHighway(const planetColumns::PlanetColumns& columns,
                                                              const double* solidAngles, const double* cellAreas,
                                                              std::size_t beginIndex, std::size_t endIndex,
                                                              detail::SurfaceTotalsAccumulator& accumulator) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    const auto zero = highway::Zero(doubleTag);
    const auto one = highway::Set(doubleTag, 1.0);
    const auto two = highway::Set(doubleTag, 2.0);
    const auto three = highway::Set(doubleTag, 3.0);
    const auto landLower = highway::Set(doubleTag, 3000.0);
    const auto inverseLandSpan = highway::Set(doubleTag, 1.0 / 9000.0);
    const auto basaltEmissivity =
        highway::Set(doubleTag, thermodynamics::basaltEquationOfState.surfaceThermalEmissivity);
    const auto felsicEmissivity =
        highway::Set(doubleTag, thermodynamics::felsicEquationOfState.surfaceThermalEmissivity);
    const auto ironEmissivity = highway::Set(doubleTag, thermodynamics::ironEquationOfState.surfaceThermalEmissivity);
    const auto basaltLatentHeat = highway::Set(doubleTag, planetColumns::basaltLatentHeatOfFusionJoulesPerKilogram);
    const auto felsicLatentHeat = highway::Set(doubleTag, planetColumns::felsicLatentHeatOfFusionJoulesPerKilogram);
    const auto ironLatentHeat =
        highway::Set(doubleTag, thermodynamics::ironEquationOfState.latentHeatOfFusionJoulesPerKilogram);

    const double* basaltMassData = columns.basaltMassKilograms.data();
    const double* felsicMassData = columns.felsicMassKilograms.data();
    const double* ironMassData = columns.surfaceIronMassKilograms.data();
    const double* crustTemperatureData = columns.crustTemperatureKelvin.data();
    const double* mantleTemperatureData = columns.mantleTemperatureKelvin.data();
    const double* surfaceLiquidData = columns.surfaceLiquidFraction.data();
    const double* basalHeatFluxData = columns.basalHeatFluxWattsPerSquareMeter.data();
    const double* felsicThicknessData = columns.felsicThicknessMeters.data();
    const double* vegetationCarbonData = columns.vegetationCarbonMassKilograms.data();

    std::size_t index = beginIndex;
    if (laneCount <= 16U) {
        planetColumns::HighwayCompensatedAccumulator mantleTemperatureAccumulator(doubleTag);
        planetColumns::HighwayCompensatedAccumulator liquidFractionAccumulator(doubleTag);
        planetColumns::HighwayCompensatedAccumulator basalHeatFluxAccumulator(doubleTag);
        planetColumns::HighwayCompensatedAccumulator emissivityAccumulator(doubleTag);
        planetColumns::HighwayCompensatedAccumulator crustHeatCapacityAccumulator(doubleTag);
        planetColumns::HighwayCompensatedAccumulator continentalSolidAngleAccumulator(doubleTag);
        for (; index + laneCount <= endIndex; index += laneCount) {
            const auto solidAngle = highway::LoadU(doubleTag, solidAngles + index);
            mantleTemperatureAccumulator.accumulate(
                highway::Mul(solidAngle, highway::LoadU(doubleTag, mantleTemperatureData + index)));
            liquidFractionAccumulator.accumulate(
                highway::Mul(solidAngle, highway::LoadU(doubleTag, surfaceLiquidData + index)));
            basalHeatFluxAccumulator.accumulate(
                highway::Mul(solidAngle, highway::LoadU(doubleTag, basalHeatFluxData + index)));

            const auto basalt = highway::LoadU(doubleTag, basaltMassData + index);
            const auto felsic = highway::LoadU(doubleTag, felsicMassData + index);
            const auto iron = highway::LoadU(doubleTag, ironMassData + index);
            const auto crustMass = highway::Add(highway::Add(basalt, felsic), iron);
            const auto hasCrust = highway::Gt(crustMass, zero);
            const auto safeCrustMass = highway::IfThenElse(hasCrust, crustMass, one);
            const auto felsicFraction =
                highway::IfThenElseZero(hasCrust, highway::Clamp(highway::Div(felsic, safeCrustMass), zero, one));
            const auto ironFraction =
                highway::IfThenElseZero(hasCrust, highway::Clamp(highway::Div(iron, safeCrustMass), zero, one));
            const auto basaltFraction =
                highway::Max(zero, highway::Sub(highway::Sub(one, felsicFraction), ironFraction));
            const auto emissivity = highway::MulAdd(
                ironFraction, ironEmissivity,
                highway::MulAdd(felsicFraction, felsicEmissivity, highway::Mul(basaltFraction, basaltEmissivity)));
            emissivityAccumulator.accumulate(highway::Mul(solidAngle, emissivity));

            const auto phase = planetColumns::detail::evaluateCrustPhasePropertiesHighway(felsicFraction, ironFraction);
            const auto crustTemperature = highway::LoadU(doubleTag, crustTemperatureData + index);
            const auto inMeltBand = highway::And(highway::Gt(crustTemperature, phase.solidusTemperatureKelvin),
                                                 highway::Lt(crustTemperature, phase.liquidusTemperatureKelvin));
            auto effectiveSpecificHeat = phase.specificHeatJoulesPerKilogramKelvin;
            if (!highway::AllFalse(doubleTag, inMeltBand)) {
                const auto latentHeat =
                    highway::MulAdd(ironFraction, ironLatentHeat,
                                    highway::MulAdd(phase.clampedFelsicFraction, felsicLatentHeat,
                                                    highway::Mul(phase.clampedBasaltFraction, basaltLatentHeat)));
                const auto meltingSpan =
                    highway::Max(highway::Sub(phase.liquidusTemperatureKelvin, phase.solidusTemperatureKelvin), one);
                effectiveSpecificHeat = highway::IfThenElse(
                    inMeltBand,
                    highway::Add(phase.specificHeatJoulesPerKilogramKelvin, highway::Div(latentHeat, meltingSpan)),
                    phase.specificHeatJoulesPerKilogramKelvin);
            }
            crustHeatCapacityAccumulator.accumulate(highway::Mul(crustMass, effectiveSpecificHeat));

            const auto normalizedLand = highway::Clamp(
                highway::Mul(highway::Sub(highway::LoadU(doubleTag, felsicThicknessData + index), landLower),
                             inverseLandSpan),
                zero, one);
            const auto landWeight = highway::Mul(highway::Mul(normalizedLand, normalizedLand),
                                                 highway::NegMulAdd(two, normalizedLand, three));
            const auto continentalAngle = highway::Mul(solidAngle, landWeight);
            continentalSolidAngleAccumulator.accumulate(continentalAngle);

            const auto vegetationCarbon = highway::LoadU(doubleTag, vegetationCarbonData + index);
            if (!highway::AllFalse(doubleTag,
                                   highway::And(highway::Gt(vegetationCarbon, zero), highway::Gt(landWeight, zero)))) {
                for (std::size_t lane = 0U; lane < laneCount; ++lane) {
                    const std::size_t columnIndex = index + lane;
                    const double carbon = vegetationCarbonData[columnIndex];
                    const double area = std::max(cellAreas[columnIndex], 0.0);
                    if (carbon > 0.0 && area > 0.0) {
                        const double laneLandWeight =
                            math::evaluateSmoothStep(3000.0, 12000.0, felsicThicknessData[columnIndex]);
                        if (laneLandWeight > 0.0) {
                            const auto traits = columnBiosphere::evaluateColumnVegetationTraits(carbon / area);
                            const double bioticActivity =
                                0.5 * (traits.rootCohesionFraction + traits.canopyCoverFraction);
                            world::accumulate(accumulator.continentalBioticActivitySolidAngle,
                                              solidAngles[columnIndex] * laneLandWeight * bioticActivity);
                        }
                    }
                }
            }
        }
        mantleTemperatureAccumulator.flushInto(accumulator.weightedMantleTemperature);
        liquidFractionAccumulator.flushInto(accumulator.weightedLiquidFraction);
        basalHeatFluxAccumulator.flushInto(accumulator.weightedBasalHeatFlux);
        emissivityAccumulator.flushInto(accumulator.weightedEmissivity);
        crustHeatCapacityAccumulator.flushInto(accumulator.crustHeatCapacity);
        continentalSolidAngleAccumulator.flushInto(accumulator.continentalSolidAngle);
    }
    for (; index < endIndex; ++index) {
        const double solidAngle = solidAngles[index];
        const double basaltMass = basaltMassData[index];
        const double felsicMass = felsicMassData[index];
        const double surfaceIronMass = ironMassData[index];
        const double crustMass = basaltMass + felsicMass + surfaceIronMass;
        const double felsicFraction = crustMass > 0.0 ? std::clamp(felsicMass / crustMass, 0.0, 1.0) : 0.0;
        const double ironFraction = crustMass > 0.0 ? std::clamp(surfaceIronMass / crustMass, 0.0, 1.0) : 0.0;
        const double basaltFraction = std::max(0.0, 1.0 - felsicFraction - ironFraction);
        const double emissivity = basaltFraction * thermodynamics::basaltEquationOfState.surfaceThermalEmissivity +
                                  felsicFraction * thermodynamics::felsicEquationOfState.surfaceThermalEmissivity +
                                  ironFraction * thermodynamics::ironEquationOfState.surfaceThermalEmissivity;
        const auto phase = planetColumns::computeCrustPhaseProperties(felsicFraction, ironFraction);
        const double crustTemperature = crustTemperatureData[index];
        const double meltingSpan = std::max(phase.liquidusTemperatureKelvin - phase.solidusTemperatureKelvin, 1.0);
        const double effectiveSpecificHeat =
            (crustTemperature > phase.solidusTemperatureKelvin && crustTemperature < phase.liquidusTemperatureKelvin)
                ? (phase.specificHeatJoulesPerKilogramKelvin + phase.latentHeatJoulesPerKilogram / meltingSpan)
                : phase.specificHeatJoulesPerKilogramKelvin;
        const double landWeight = math::evaluateSmoothStep(3000.0, 12000.0, felsicThicknessData[index]);
        world::accumulate(accumulator.weightedMantleTemperature, solidAngle * mantleTemperatureData[index]);
        if (surfaceLiquidData[index] != 0.0) {
            world::accumulate(accumulator.weightedLiquidFraction, solidAngle * surfaceLiquidData[index]);
        }
        world::accumulate(accumulator.weightedBasalHeatFlux, solidAngle * basalHeatFluxData[index]);
        world::accumulate(accumulator.weightedEmissivity, solidAngle * emissivity);
        world::accumulate(accumulator.crustHeatCapacity, crustMass * effectiveSpecificHeat);
        if (landWeight != 0.0) {
            world::accumulate(accumulator.continentalSolidAngle, solidAngle * landWeight);
            const double carbon = vegetationCarbonData[index];
            const double area = std::max(cellAreas[index], 0.0);
            if (carbon > 0.0 && area > 0.0) {
                const auto traits = columnBiosphere::evaluateColumnVegetationTraits(carbon / area);
                const double bioticActivity = 0.5 * (traits.rootCohesionFraction + traits.canopyCoverFraction);
                world::accumulate(accumulator.continentalBioticActivitySolidAngle,
                                  solidAngle * landWeight * bioticActivity);
            }
        }
    }
}

[[nodiscard]] double evaluateSnowFreeMeanBareBondAlbedo(const planetColumns::PlanetColumns& columns,
                                                        std::size_t chunkSize, std::size_t chunkCount,
                                                        core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::size_t cellCount = columns.columnCount();
    const bool uniformInsolationControl = columns.parameters.uniformInsolationControl;
    const auto cachedLatitudeFactors =
        uniformInsolationControl ? nullptr : columnThermal::detail::acquireNormalizedLatitudeInsolationFactors(grid);
    const double* latitudeFactorsData = cachedLatitudeFactors ? cachedLatitudeFactors->data() : nullptr;

    planetColumns::DeterministicChunkBuffer<double> chunkInsolation(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkWeightedAlbedo(chunkCount, 0.0);
    double* insolationPointer = chunkInsolation.data();
    double* weightedAlbedoPointer = chunkWeightedAlbedo.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum insolationSum{};
            world::CompensatedSum albedoSum{};
            columnHydrosphere::detail::accumulateSnowFreeBareBondAlbedoRangeHighway(
                columns, latitudeFactorsData, beginIndex, endIndex, insolationSum, albedoSum);
            insolationPointer[chunkIndex] = world::combined(insolationSum);
            weightedAlbedoPointer[chunkIndex] = world::combined(albedoSum);
        });
    const double totalInsolation =
        std::max(planetColumns::sumDeterministicChunkTotals(chunkInsolation.span()), 1.0e-12);
    const double totalWeightedAlbedo = planetColumns::sumDeterministicChunkTotals(chunkWeightedAlbedo.span());
    return std::clamp(totalWeightedAlbedo / totalInsolation, 0.0, 0.9);
}

} // namespace

GlobalColumnSurfaceSummary summarizeGlobalSurfaceColumns(const planetColumns::PlanetColumns& columns,
                                                         core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = columns.columnCount();
    const auto& grid = *columns.grid;
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<detail::SurfaceTotalsSample> chunkTotalsBuffer(chunkCount);
    detail::SurfaceTotalsSample* chunkTotals = chunkTotalsBuffer.data();
    const auto evaporiteAndSoluteView =
        columnStratigraphy::buildColumnStratigraphyEvaporiteAndSoluteTotalsView(columns.stratigraphy, cellCount);
    const double* solidAngles = grid.cellSolidAnglesSteradians.data();
    const double* cellAreas = grid.cellAreasSquareMeters.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            detail::SurfaceTotalsAccumulator chunkAccumulator{};
            accumulateBaseMassTotalsRangeHighway(columns, solidAngles, cellAreas, beginIndex, endIndex,
                                                 chunkAccumulator);
            accumulateSoluteAndTemperatureTotalsRangeHighway(columns, solidAngles, cellAreas, evaporiteAndSoluteView,
                                                             beginIndex, endIndex, chunkAccumulator);
            accumulateThermalAndContinentalTotalsRangeHighway(columns, solidAngles, cellAreas, beginIndex, endIndex,
                                                              chunkAccumulator);
            chunkTotals[chunkIndex] = detail::combineSurfaceTotals(chunkAccumulator);
        });

    detail::SurfaceTotalsAccumulator globalAccumulator{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        detail::accumulateSurfaceTotals(globalAccumulator, chunkTotals[chunkIndex]);
    }
    const detail::SurfaceTotalsSample globalTotals = detail::combineSurfaceTotals(globalAccumulator);

    GlobalColumnSurfaceSummary summary{};
    summary.totalSolidAngle = std::max(globalTotals.solidAngle, 1.0e-12);
    summary.totalSurfaceAreaSquareMeters = std::max(globalTotals.area, 1.0);
    summary.totalMantleMassKilograms = globalTotals.mantleMass;
    summary.totalMantleEnergyJoules = globalTotals.mantleEnergy;
    summary.totalBasaltMassKilograms = globalTotals.basaltMass;
    summary.totalSpatialSurfaceWaterMassKilograms = globalTotals.spatialWaterMass;
    summary.totalCrustalPoreFluidMassKilograms = globalTotals.crustalPoreFluidMass;
    summary.totalSpatialEvaporiteMassKilograms = globalTotals.spatialEvaporiteMass;
    summary.totalCrustalPoreCarbonateSoluteMassKilograms = globalTotals.crustalPoreCarbonateSoluteMass;
    summary.totalCrustalPoreSilicaSoluteMassKilograms = globalTotals.crustalPoreSilicaSoluteMass;
    summary.totalCrustalPoreHaliteSoluteMassKilograms = globalTotals.crustalPoreHaliteSoluteMass;
    summary.totalSpatialSurfaceIceMassKilograms = globalTotals.spatialIceMass;
    summary.totalSpatialVegetationCarbonMassKilograms = globalTotals.spatialVegetationCarbonMass;
    summary.totalCrustEnergyJoules = globalTotals.crustEnergy;
    summary.totalCrustHeatCapacityJoulesPerKelvin = globalTotals.crustHeatCapacity;
    summary.meanSurfaceTemperatureKelvin = globalTotals.weightedSurfaceTemperature / summary.totalSolidAngle;
    summary.meanCrustTemperatureKelvin = globalTotals.weightedCrustTemperature / summary.totalSolidAngle;
    summary.meanMantleTemperatureKelvin = globalTotals.weightedMantleTemperature / summary.totalSolidAngle;
    summary.meanSurfaceLiquidFraction =
        std::clamp(globalTotals.weightedLiquidFraction / summary.totalSolidAngle, 0.0, 1.0);

    const bool atmosphereActive =
        columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0;
    const bool hasCondensedSurfaceWater =
        summary.totalSpatialSurfaceWaterMassKilograms > 0.0 ||
        (atmosphereActive && columns.atmosphere.condensedSurfaceWaterMassKilograms > 0.0);
    const bool surfaceHotAndSnowFree =
        summary.meanSurfaceTemperatureKelvin > 380.0 && globalTotals.minimumSurfaceTemperatureKelvin > 300.0;
    if (atmosphereActive && !columns.parameters.uniformInsolationControl && hasCondensedSurfaceWater &&
        !surfaceHotAndSnowFree) {
        const auto latitudeFactors = columnThermal::detail::acquireNormalizedLatitudeInsolationFactors(grid);
        scratchMemory::ScopedPooledVector<double> terrestrialSnowCoverScratch(cellCount);
        auto& terrestrialSnowCoverFraction = terrestrialSnowCoverScratch.get();
        summary.meanBareBondAlbedo =
            std::clamp(columnClimate::evaluateTerrestrialSnowCoverAndMeanBareAlbedo(
                           columns, *latitudeFactors, true, summary.totalSpatialSurfaceWaterMassKilograms,
                           terrestrialSnowCoverFraction, workQueue, nullptr, summary.meanSurfaceTemperatureKelvin),
                       0.0, 0.9);
    } else {
        summary.meanBareBondAlbedo = evaluateSnowFreeMeanBareBondAlbedo(columns, chunkSize, chunkCount, workQueue);
    }

    summary.meanSurfaceThermalEmissivity =
        std::clamp(globalTotals.weightedEmissivity / summary.totalSolidAngle, 0.1, 1.0);
    summary.meanBasalHeatFluxWattsPerSquareMeter = globalTotals.weightedBasalHeatFlux / summary.totalSolidAngle;
    summary.continentalAreaFraction =
        std::clamp(globalTotals.continentalSolidAngle / summary.totalSolidAngle, 0.0, 1.0);
    const double meanContinentalBioticActivity =
        globalTotals.continentalSolidAngle > 0.0
            ? std::clamp(globalTotals.continentalBioticActivitySolidAngle / globalTotals.continentalSolidAngle, 0.0,
                         1.0)
            : 0.0;
    summary.continentalBioticWeatheringMultiplier = columnBiosphere::evaluateGeocarbBioticWeatheringMultiplier(
        meanContinentalBioticActivity, columns.parameters.enableBiosphere);
    return summary;
}

} // namespace derivean::simulation::columnAtmosphere
