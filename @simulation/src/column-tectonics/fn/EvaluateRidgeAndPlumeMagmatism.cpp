#include "column-tectonics/fn/EvaluateCrustalDifferentiationStages.hpp"

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ColumnDecompressionMelting.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "rheology/fn/MeltMobility.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

MantleReferenceTemperatures computeMantleReferenceTemperatures(const planetColumns::PlanetColumns& columns,
                                                               bool computeAmbientReference,
                                                               CrustalDifferentiationWorkspace& workspace,
                                                               core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localMeanWeightedTemperature{};
            world::CompensatedSum localMeanSolidAngle{};
            world::CompensatedSum localAmbientWeightedTemperature{};
            world::CompensatedSum localAmbientWeight{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
                const double mantleTemperature = columns.mantleTemperatureKelvin[cellIndex];
                world::accumulate(localMeanWeightedTemperature, solidAngle * mantleTemperature);
                world::accumulate(localMeanSolidAngle, solidAngle);
                if (computeAmbientReference) {
                    const double felsicRatio =
                        columns.felsicThicknessMeters[cellIndex] / decompressionAmbientReferenceFelsicScaleMeters;
                    const double smoothWeight = solidAngle / (1.0 + felsicRatio * felsicRatio);
                    world::accumulate(localAmbientWeightedTemperature, smoothWeight * mantleTemperature);
                    world::accumulate(localAmbientWeight, smoothWeight);
                }
            }
            workspace.chunkMeanMantleWeightedTemperature[chunkIndex] = world::combined(localMeanWeightedTemperature);
            workspace.chunkMeanMantleSolidAngle[chunkIndex] = world::combined(localMeanSolidAngle);
            if (computeAmbientReference) {
                workspace.chunkAmbientReferenceWeightedTemperature[chunkIndex] =
                    world::combined(localAmbientWeightedTemperature);
                workspace.chunkAmbientReferenceWeight[chunkIndex] = world::combined(localAmbientWeight);
            }
        });
    const double totalSolidAngle = planetColumns::sumDeterministicChunkTotals(workspace.chunkMeanMantleSolidAngle);
    const double meanMantleTemperatureKelvin =
        totalSolidAngle > 0.0
            ? (planetColumns::sumDeterministicChunkTotals(workspace.chunkMeanMantleWeightedTemperature) /
               totalSolidAngle)
            : 1600.0;
    double ambientReferenceMantleTemperatureKelvin = meanMantleTemperatureKelvin;
    if (computeAmbientReference) {
        const double totalReferenceWeight =
            planetColumns::sumDeterministicChunkTotals(workspace.chunkAmbientReferenceWeight);
        if (totalReferenceWeight > 0.0) {
            ambientReferenceMantleTemperatureKelvin =
                planetColumns::sumDeterministicChunkTotals(workspace.chunkAmbientReferenceWeightedTemperature) /
                totalReferenceWeight;
        }
    }
    return MantleReferenceTemperatures{
        .meanMantleTemperatureKelvin = meanMantleTemperatureKelvin,
        .ambientReferenceMantleTemperatureKelvin = ambientReferenceMantleTemperatureKelvin,
    };
}

void evaluateCellRidgeAndDecompressionMagmatism(const planetColumns::PlanetColumns& columns, std::size_t cellIndex,
                                                const CrustalDifferentiationParameters& parameters,
                                                CrustalDifferentiationWorkspace& workspace,
                                                CellDifferentiationDelta& delta) noexcept {
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    const double basaltThickness = columns.basaltThicknessMeters[cellIndex];
    const double felsicThickness = columns.felsicThicknessMeters[cellIndex];
    const double totalCrustThickness = basaltThickness + felsicThickness;
    const double lithosphereThickness = columns.lithosphereThicknessMeters[cellIndex];
    const double area = std::max(columns.grid->cellAreasSquareMeters[cellIndex], 1.0);
    const double mantleMass = columns.mantleMassKilograms[cellIndex];
    const double mantleSpecificEnergy = columns.mantleInternalEnergyJoules[cellIndex] / std::max(mantleMass, 1.0);

    // 1. Passive mid-ocean ridge decompression replenishment gated strictly on physical adiabatic decompression
    //    melting of upwelling mantle at (T_m, H_ridge, g) (McKenzie & Bickle 1988; White, McKenzie & O'Nions 1992;
    //    Stolper et al. 1981): cold sub-solidus planets produce exact 0 m ridge basalt while 1600 K Earth mantle
    //    generates ~7 km oceanic basalt crust.
    double postRidgeBasaltThickness = basaltThickness;
    if (parameters.ridgeRateFactor > 0.0 && totalCrustThickness < equilibriumRidgeBasaltThicknessMeters &&
        lithosphereThickness > 1000.0) {
        const double physicalRidgeMeltMeters = computeAdiabaticDecompressionMeltMeters(
            columns.mantleTemperatureKelvin[cellIndex], youngRidgeLithosphereThicknessMeters, basaltThickness,
            felsicThickness, parameters.surfaceGravityMetersPerSecondSquared);
        const double ridgeTargetBasaltThicknessMeters =
            std::min(equilibriumRidgeBasaltThicknessMeters, physicalRidgeMeltMeters);
        if (totalCrustThickness < ridgeTargetBasaltThicknessMeters) {
            const double missingThickness = ridgeTargetBasaltThicknessMeters - totalCrustThickness;
            const double emplacedMass =
                std::min(parameters.ridgeRateFactor * missingThickness * basaltDensity * area, 0.10 * mantleMass);
            if (emplacedMass > 0.0) {
                const double transferredEnergy = emplacedMass * mantleSpecificEnergy;
                delta.basaltMassDeltaKilograms += emplacedMass;
                delta.mantleMassDeltaKilograms -= emplacedMass;
                delta.crustEnergyDeltaJoules += transferredEnergy;
                delta.mantleEnergyDeltaJoules -= transferredEnergy;
                delta.activityMask |= CrustalDifferentiationWorkspace::activityRidgeBit;
                delta.ridgeEmplacedMassKilograms = emplacedMass;

                const double updatedCrustMass = columns.basaltMassKilograms[cellIndex] +
                                                columns.felsicMassKilograms[cellIndex] +
                                                columns.surfaceIronMassKilograms[cellIndex] + emplacedMass;
                workspace.cellFreshRidgeFraction[cellIndex] =
                    std::clamp(emplacedMass / std::max(updatedCrustMass, 1.0), 0.0, 1.0);
                postRidgeBasaltThickness += (emplacedMass / area) / basaltDensity;
            }
        }
    }

    const double eclogiteMaturityFraction = computeEclogitizationMaturityFraction(lithosphereThickness);
    const double effectiveThreshold = lowerCrustEclogiteAnatexisBasaltThresholdMeters +
                                      eclogiteMaturityFraction * (subductionRecyclingBasaltThresholdMeters -
                                                                  lowerCrustEclogiteAnatexisBasaltThresholdMeters);
    const auto lithosphereGeometry =
        planetColumns::computeColumnLithosphereGeometry(columns, static_cast<std::uint32_t>(cellIndex));
    const double effectiveThermalLid = lithosphereGeometry.thermalLithosphereThicknessMeters;
    const double decompressionExcessMeters =
        (parameters.decompressionMeltRateFactor > 0.0 && lithosphereThickness > 1000.0)
            ? computeBuoyantDecompressionMeltExcessMeters(columns.mantleTemperatureKelvin[cellIndex],
                                                          parameters.ambientReferenceMantleTemperatureKelvin,
                                                          effectiveThermalLid, basaltThickness, felsicThickness,
                                                          parameters.surfaceGravityMetersPerSecondSquared)
            : 0.0;
    const double baselineRidgeBasaltMeters = std::max(0.0, equilibriumRidgeBasaltThicknessMeters - felsicThickness);
    const double decompressionTargetBasaltMeters =
        decompressionExcessMeters > 0.0 ? (baselineRidgeBasaltMeters + decompressionExcessMeters) : 0.0;
    const double effectiveRecyclingThreshold = std::max(effectiveThreshold, decompressionTargetBasaltMeters);
    const bool needsBasaltSubduction =
        (parameters.subductionRateFactor > 0.0) && (basaltThickness > effectiveRecyclingThreshold);
    const bool needsFelsicDelamination =
        (parameters.subductionRateFactor > 0.0) && (felsicThickness > lowerCrustDelaminationFelsicThresholdMeters);

    const double liquidFraction = columns.surfaceLiquidFraction[cellIndex];
    const double solidFraction = liquidFraction == 0.0 ? parameters.zeroLiquidSolidFraction
                                                       : (1.0 - rheology::smoothMeltMobilityFactor(liquidFraction));

    delta.effectiveRecyclingThresholdMeters = effectiveRecyclingThreshold;
    delta.eclogiteMaturityFraction = eclogiteMaturityFraction;
    delta.solidFraction = solidFraction;
    delta.needsBasaltSubduction = needsBasaltSubduction;
    delta.needsFelsicDelamination = needsFelsicDelamination;

    // 2. Buoyant mantle-upwelling & thinned-rift adiabatic decompression melting (White & McKenzie 1995; McKenzie &
    //    Bickle 1988; Katz et al. 2003): evaluated jointly with ridge replenishment (zero 7 km rift cliff), strictly
    //    zero when sub-solidus, and semigroup-invariant in solidFraction.
    if (!needsBasaltSubduction && !needsFelsicDelamination) {
        const double missingDecompressionBasalt =
            decompressionExcessMeters > 0.0
                ? std::min(decompressionExcessMeters,
                           std::max(0.0, decompressionTargetBasaltMeters - postRidgeBasaltThickness))
                : 0.0;
        if (missingDecompressionBasalt > 0.0 && solidFraction > 0.10) {
            const double remainingMantleMass = std::max(0.0, mantleMass + delta.mantleMassDeltaKilograms);
            const double effectiveDecompressionFraction =
                (solidFraction == 1.0)
                    ? parameters.decompressionMeltRateFactor
                    : (1.0 -
                       std::pow(std::clamp(1.0 - parameters.decompressionMeltRateFactor, 1.0e-12, 1.0), solidFraction));
            const double emplacedMass =
                std::min(effectiveDecompressionFraction * missingDecompressionBasalt * basaltDensity * area,
                         0.05 * remainingMantleMass);
            if (emplacedMass > 0.0) {
                const double transferredEnergy = emplacedMass * mantleSpecificEnergy;
                delta.basaltMassDeltaKilograms += emplacedMass;
                delta.mantleMassDeltaKilograms -= emplacedMass;
                delta.crustEnergyDeltaJoules += transferredEnergy;
                delta.mantleEnergyDeltaJoules -= transferredEnergy;
                workspace.cellDecompressionMeltMass[cellIndex] = emplacedMass;
                delta.activityMask |= CrustalDifferentiationWorkspace::activityDecompressionMeltBit;
                delta.decompressionEmplacedMassKilograms = emplacedMass;
            }
        }
    }
}

void evaluateCellArcheanCratonNucleation(const planetColumns::PlanetColumns& columns, std::size_t cellIndex,
                                         const CrustalDifferentiationParameters& parameters,
                                         CrustalDifferentiationWorkspace& workspace,
                                         CellDifferentiationDelta& delta) noexcept {
    // 3. Hot early-Archean upwelling tonalite-trondhjemite-granodiorite proto-craton nucleation (Bedard 2006; Condie
    //    2005; Moyen & Martin 2012): strictly gated by hot Archean mantle (> 1810 K), buoyant upwelling (> +25 K above
    //    global mean), and sharp fractal fabric peaks (> 0.40). Evaluated independently of needsBasaltSubduction so
    //    relaxing Archean mafic plateaus never starve proto-craton growth.
    if (delta.needsFelsicDelamination || !(parameters.archeanCratonRateFactor > 0.0) ||
        !(columns.lithosphereThicknessMeters[cellIndex] > 8'000.0) || !(delta.solidFraction > 0.25)) {
        return;
    }

    const double mantleTemperature = columns.mantleTemperatureKelvin[cellIndex];
    const double archeanTemperatureGate = math::evaluateSmoothStep01(
        (mantleTemperature - archeanTtgMinimumMantleTemperatureKelvin) / archeanTtgTemperatureRampKelvin);
    const double plumeUpwellingGate = math::evaluateSmoothStep01(
        ((mantleTemperature - parameters.meanMantleTemperatureKelvin) - archeanTtgPlumeExcessThresholdKelvin) /
        archeanTtgPlumeExcessRampKelvin);
    const double fabricValue = columns.lithosphereFabric[cellIndex];
    const double fabricGate =
        math::evaluateSmoothStep01((fabricValue - archeanTtgFabricThreshold) / archeanTtgFabricRamp);
    // Require a physical mafic basalt precursor for Archean partial melting (Bedard 2006; Moyen & Martin 2012):
    // smoothly scales from exact 0.0 at 0 m basalt to 1.0 across a mature mafic plateau.
    const double basaltPrecursorGate = math::evaluateSmoothStep01(columns.basaltThicknessMeters[cellIndex] /
                                                                  archeanTtgBasaltPrecursorSaturationMeters);
    const double combinedGate = archeanTemperatureGate * plumeUpwellingGate * fabricGate * basaltPrecursorGate;
    if (!(combinedGate > 1.0e-4)) {
        return;
    }

    const double fractalExcess = std::clamp(
        (fabricValue - archeanTtgFabricThreshold) / std::max(1.0 - archeanTtgFabricThreshold, 0.1), 0.0, 1.0);
    const double targetCratonThickness = archeanTtgTargetThicknessMeters * fabricGate * (0.45 + 0.55 * fractalExcess);
    const double felsicThickness = columns.felsicThicknessMeters[cellIndex];
    if (!(felsicThickness < targetCratonThickness)) {
        return;
    }

    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    const double area = std::max(columns.grid->cellAreasSquareMeters[cellIndex], 1.0);
    const double mantleMass = columns.mantleMassKilograms[cellIndex];
    const double mantleSpecificEnergy = columns.mantleInternalEnergyJoules[cellIndex] / std::max(mantleMass, 1.0);
    const double remainingMantleMass = std::max(0.0, mantleMass + delta.mantleMassDeltaKilograms);
    const double missingThickness = targetCratonThickness - felsicThickness;
    const double differentiatedMass = std::min(parameters.archeanCratonRateFactor * combinedGate * delta.solidFraction *
                                                   missingThickness * felsicDensity * area,
                                               0.05 * remainingMantleMass);
    if (differentiatedMass > 0.0) {
        const double transferredEnergy = differentiatedMass * mantleSpecificEnergy;
        delta.felsicMassDeltaKilograms += differentiatedMass;
        delta.mantleMassDeltaKilograms -= differentiatedMass;
        delta.crustEnergyDeltaJoules += transferredEnergy;
        delta.mantleEnergyDeltaJoules -= transferredEnergy;
        workspace.cellArcheanTtgMass[cellIndex] = differentiatedMass;
        delta.activityMask |= CrustalDifferentiationWorkspace::activityArcheanTtgBit;
    }
}

} // namespace derivean::simulation::columnTectonics::detail
