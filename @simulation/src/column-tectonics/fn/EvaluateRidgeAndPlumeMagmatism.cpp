// Cohesive passive MORB ridge magmatism, buoyant plume decompression melting, and Archean basalt-melting TTG (429
// lines).
#include "column-tectonics/fn/EvaluateCrustalDifferentiationStages.hpp"

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ColumnDecompressionMelting.hpp"
#include "column-tectonics/fn/ColumnPhaseEnthalpyBridge.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnHydration.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "rheology/fn/MeltMobility.hpp"
#include "thermodynamics/constant/CrustalSilicateEquationsOfState.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

MantleReferenceTemperatures computeMantleReferenceTemperatures(const planetColumns::PlanetColumns& columns,
                                                               bool computeAmbientReference,
                                                               bool computeHydrationFraction,
                                                               CrustalDifferentiationWorkspace& workspace,
                                                               core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    constexpr double varianceShiftReferenceKelvin = 1900.0;
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localMeanWeightedTemperature{};
            world::CompensatedSum localShiftedSquaredTemperature{};
            world::CompensatedSum localMeanSolidAngle{};
            world::CompensatedSum localAmbientWeightedTemperature{};
            world::CompensatedSum localAmbientWeight{};
            world::CompensatedSum localSurfaceWeightedTemperature{};
            world::CompensatedSum localSpatialWaterMass{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
                const double mantleTemperature = columns.mantleTemperatureKelvin[cellIndex];
                const double shiftedTemperature = mantleTemperature - varianceShiftReferenceKelvin;
                world::accumulate(localMeanWeightedTemperature, solidAngle * mantleTemperature);
                world::accumulate(localShiftedSquaredTemperature, solidAngle * shiftedTemperature * shiftedTemperature);
                world::accumulate(localMeanSolidAngle, solidAngle);
                if (computeAmbientReference) {
                    const double felsicRatio =
                        columns.felsicThicknessMeters[cellIndex] / decompressionAmbientReferenceFelsicScaleMeters;
                    const double smoothWeight = solidAngle / (1.0 + felsicRatio * felsicRatio);
                    world::accumulate(localAmbientWeightedTemperature, smoothWeight * mantleTemperature);
                    world::accumulate(localAmbientWeight, smoothWeight);
                }
                if (computeHydrationFraction) {
                    world::accumulate(localSurfaceWeightedTemperature,
                                      solidAngle * columns.surfaceTemperatureKelvin[cellIndex]);
                    world::accumulate(localSpatialWaterMass, std::max(0.0, columns.waterMassKilograms[cellIndex]));
                }
            }
            workspace.chunkMeanMantleWeightedTemperature[chunkIndex] = world::combined(localMeanWeightedTemperature);
            workspace.chunkMeanMantleShiftedSquaredTemperature[chunkIndex] =
                world::combined(localShiftedSquaredTemperature);
            workspace.chunkMeanMantleSolidAngle[chunkIndex] = world::combined(localMeanSolidAngle);
            if (computeAmbientReference) {
                workspace.chunkAmbientReferenceWeightedTemperature[chunkIndex] =
                    world::combined(localAmbientWeightedTemperature);
                workspace.chunkAmbientReferenceWeight[chunkIndex] = world::combined(localAmbientWeight);
            }
            if (computeHydrationFraction) {
                workspace.chunkMeanSurfaceWeightedTemperature[chunkIndex] =
                    world::combined(localSurfaceWeightedTemperature);
                workspace.chunkSpatialWaterMass[chunkIndex] = world::combined(localSpatialWaterMass);
            }
        });
    const double totalSolidAngle = planetColumns::sumDeterministicChunkTotals(workspace.chunkMeanMantleSolidAngle);
    const double meanMantleTemperatureKelvin =
        totalSolidAngle > 0.0
            ? (planetColumns::sumDeterministicChunkTotals(workspace.chunkMeanMantleWeightedTemperature) /
               totalSolidAngle)
            : 1600.0;
    const double meanShiftedTemperature = meanMantleTemperatureKelvin - varianceShiftReferenceKelvin;
    const double meanShiftedSquaredTemperature =
        totalSolidAngle > 0.0
            ? (planetColumns::sumDeterministicChunkTotals(workspace.chunkMeanMantleShiftedSquaredTemperature) /
               totalSolidAngle)
            : 0.0;
    const double mantleTemperatureStandardDeviationKelvin =
        std::sqrt(std::max(0.0, meanShiftedSquaredTemperature - meanShiftedTemperature * meanShiftedTemperature));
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
    double planetaryHydrationFraction = 1.0;
    if (computeHydrationFraction) {
        const double meanSurfaceTemperatureKelvin =
            totalSolidAngle > 0.0
                ? (planetColumns::sumDeterministicChunkTotals(workspace.chunkMeanSurfaceWeightedTemperature) /
                   totalSolidAngle)
                : 288.0;
        const double totalSpatialWaterMass =
            planetColumns::sumDeterministicChunkTotals(workspace.chunkSpatialWaterMass);
        planetaryHydrationFraction = planetColumns::computePlanetarySurfaceHydrationFraction(
            columns, meanSurfaceTemperatureKelvin, totalSpatialWaterMass);
    }
    return MantleReferenceTemperatures{
        .meanMantleTemperatureKelvin = meanMantleTemperatureKelvin,
        .mantleTemperatureStandardDeviationKelvin = mantleTemperatureStandardDeviationKelvin,
        .ambientReferenceMantleTemperatureKelvin = ambientReferenceMantleTemperatureKelvin,
        .planetaryHydrationFraction = planetaryHydrationFraction,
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
    const double mantleTemperature = columns.mantleTemperatureKelvin[cellIndex];
    const double mantleInternalEnergy = columns.mantleInternalEnergyJoules[cellIndex];
    const double mantleSpecificEnergy = mantleInternalEnergy / std::max(mantleMass, 1.0);
    const double gravity = parameters.surfaceGravityMetersPerSecondSquared;

    const double liquidFraction = columns.surfaceLiquidFraction[cellIndex];
    const double solidFraction = liquidFraction == 0.0 ? parameters.zeroLiquidSolidFraction
                                                       : (1.0 - rheology::smoothMeltMobilityFactor(liquidFraction));

    // 1. Passive mid-ocean ridge decompression replenishment gated on extensional divergence and adiabatic melting
    //    (McKenzie & Bickle 1988; White, McKenzie & O'Nions 1992; Herzberg, Condie & Korenaga 2010; Korenaga 2008):
    //    lifting the hard 7 km cap lets hot Archean mantle (~1800 K) form ~15-25 km oceanic crust while modern ~1600 K
    //    mantle forms ~6-7 km MORB, drawing Katz et al. (2003) melting latent heat conservatively from residual mantle.
    const double extensionalDivergenceGate = (cellIndex < parameters.cellExtensionalDivergenceGate.size())
                                                 ? parameters.cellExtensionalDivergenceGate[cellIndex]
                                                 : 1.0;
    const double lateralDivergenceFraction = (cellIndex < parameters.cellLateralDivergenceFraction.size())
                                                 ? parameters.cellLateralDivergenceFraction[cellIndex]
                                                 : 0.0;
    const double passiveRidgeTemperatureKelvin =
        (parameters.decompressionMeltRateFactor > 0.0)
            ? std::min(mantleTemperature,
                       parameters.ambientReferenceMantleTemperatureKelvin + decompressionMeltAmbientScatterBandKelvin)
            : mantleTemperature;
    const double physicalRidgeMeltMeters =
        (lithosphereThickness > 1000.0)
            ? computeAdiabaticDecompressionMeltMeters(passiveRidgeTemperatureKelvin,
                                                      youngRidgeLithosphereThicknessMeters, 0.0, 0.0, gravity)
            : equilibriumRidgeBasaltThicknessMeters;
    const double ridgeTargetBasaltThicknessMeters =
        std::min(maximumRidgeDecompressionBasaltThicknessMeters, physicalRidgeMeltMeters);
    const double ambientRidgeTargetMeters =
        std::max(equilibriumRidgeBasaltThicknessMeters, ridgeTargetBasaltThicknessMeters);
    double postRidgeBasaltThickness = basaltThickness;
    if (parameters.ridgeRateFactor > 0.0 && extensionalDivergenceGate > 0.0 && lithosphereThickness > 1000.0 &&
        solidFraction > 0.10) {
        // Thin pelagic/turbidite veneers and juvenile rifted/plume proto-cratons (< 5 km) on diverging crust do not
        // suppress asthenospheric decompression replenishment, whereas mature continental crust (>= 24 km felsic)
        // suppresses passive ridge basalt emplacement smoothly (White & McKenzie 1989; Huismans & Beaumont 2011).
        const double continentalLidSuppressionWeight = math::evaluateSmoothStep(5'000.0, 24'000.0, felsicThickness);
        const double effectiveRidgeOverburdenMeters =
            basaltThickness + continentalLidSuppressionWeight * felsicThickness;
        const double equilibriumReplenishMeters =
            (effectiveRidgeOverburdenMeters < ridgeTargetBasaltThicknessMeters)
                ? (parameters.ridgeRateFactor * extensionalDivergenceGate *
                   (ridgeTargetBasaltThicknessMeters - effectiveRidgeOverburdenMeters))
                : 0.0;
        // Finite-volume rift-area MORB emplacement: when an oceanic plate actively diverges, upwelling asthenosphere
        // fills the newly opened area fraction with fresh MORB crust of thickness ridgeTargetBasaltThicknessMeters even
        // if older flanking Archean crust is thicker, relaxing thick ancient seafloor smoothly toward modern MORB.
        const double activeRiftOpeningMeters =
            (felsicThickness < 5'000.0 && lateralDivergenceFraction > 0.0 && ridgeTargetBasaltThicknessMeters > 0.0)
                ? (std::min(lateralDivergenceFraction, 0.50) * extensionalDivergenceGate *
                   ridgeTargetBasaltThicknessMeters)
                : 0.0;
        const double emplacedThicknessMeters = std::max(equilibriumReplenishMeters, activeRiftOpeningMeters);
        if (emplacedThicknessMeters > 0.0) {
            const double emplacedMass = std::min(emplacedThicknessMeters * basaltDensity * area, 0.10 * mantleMass);
            if (emplacedMass > 0.0) {
                const double transferredEnergy = computeConservativeMantleToCrustMeltEnergyJoules(
                    mantleTemperature, mantleSpecificEnergy, mantleInternalEnergy, emplacedMass, 0.0);
                delta.basaltMassDeltaKilograms += emplacedMass;
                delta.mantleMassDeltaKilograms -= emplacedMass;
                delta.crustEnergyDeltaJoules += transferredEnergy;
                delta.mantleEnergyDeltaJoules -= transferredEnergy;
                delta.activityMask |= CrustalDifferentiationWorkspace::activityRidgeBit;
                delta.ridgeEmplacedMassKilograms = emplacedMass;

                const double updatedCrustMass = columns.basaltMassKilograms[cellIndex] +
                                                columns.felsicMassKilograms[cellIndex] +
                                                columns.surfaceIronMassKilograms[cellIndex] + emplacedMass;
                workspace.cellRidgeEmplacedMass[cellIndex] = emplacedMass;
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
            ? computeBuoyantDecompressionMeltExcessMeters(
                  mantleTemperature, parameters.ambientReferenceMantleTemperatureKelvin, effectiveThermalLid,
                  basaltThickness, felsicThickness, gravity)
            : 0.0;
    const double ambientSeafloorMeltMeters =
        (lithosphereThickness > 1000.0)
            ? computeAdiabaticDecompressionMeltMeters(parameters.ambientReferenceMantleTemperatureKelvin,
                                                      youngRidgeLithosphereThicknessMeters, 0.0, 0.0, gravity)
            : equilibriumRidgeBasaltThicknessMeters;
    const double ambientSeafloorTargetMeters =
        std::clamp(ambientSeafloorMeltMeters, equilibriumRidgeBasaltThicknessMeters,
                   maximumRidgeDecompressionBasaltThicknessMeters);
    const double baselineRidgeBasaltMeters = std::max(0.0, ambientSeafloorTargetMeters - felsicThickness);
    // Cap total plume-emplaced crust at Stolper et al. (1981) / Ontong Java neutral-buoyancy ceiling (~35 km;
    // maximumDecompressionMeltExcessThicknessMeters) minus existing felsic overburden so hot Archean plumes over
    // 25 km seafloor build realistic ~30-35 km oceanic plateaus without stacking 25 km basalt under 24 km cratons.
    const double maximumPlumeBasaltCeilingMeters =
        std::max(0.0, maximumDecompressionMeltExcessThicknessMeters - felsicThickness);
    const double plumeEmplacementTargetBasaltMeters =
        std::min(maximumPlumeBasaltCeilingMeters, baselineRidgeBasaltMeters + decompressionExcessMeters);
    // Protect equilibrium Archean oceanic crust (up to ambientRidgeTargetMeters) on positively buoyant ridges,
    // transform faults, and sub-eclogitic seafloor from self-recycling on the same substep, while smoothly releasing
    // protection across the Moho garnet-granulite/eclogite pressure ramp [0.90, 1.80] GPa on damaged negatively buoyant
    // trenches (Herzberg, Condie & Korenaga 2010; Korenaga 2008; Hacker, Abers & Peacock 2003; Ito & Kennedy 1971).
    const double silicateMohoPressurePascals =
        computeLithostaticPressurePascals(totalCrustThickness, basaltThickness, felsicThickness, gravity);
    const double stratifiedMohoPressurePascals =
        cellIndex < columns.crustalTotalMassPerAreaKilogramsPerSquareMeter.size()
            ? (std::max(0.0, columns.crustalTotalMassPerAreaKilogramsPerSquareMeter[cellIndex]) * gravity)
            : 0.0;
    const double mohoPressurePascals = std::max(silicateMohoPressurePascals, stratifiedMohoPressurePascals);
    const double damageRatio = std::clamp(columns.brittleDamage[cellIndex] / recyclingBoundaryDamageScale, 0.0, 1.0);
    const double boundaryDamageWeight = damageRatio * damageRatio * (3.0 - 2.0 * damageRatio);
    const double slabLoad = columns.slabPullLoadKilogramsPerSquareMeter[cellIndex];
    const double slabLoadCoupling = slabLoad > 0.0 ? (slabLoad / (slabLoad + 5.0e5)) : 0.0;
    const double mohoEclogiteWeight = math::evaluateSmoothStep(
        mohoEclogiteRecyclingOnsetPressurePascals, eclogiteDelaminationPressureThresholdPascals, mohoPressurePascals);
    const double activeSubductionWeight = slabLoadCoupling * boundaryDamageWeight * mohoEclogiteWeight;
    const double equilibriumOceanProtectionMeters =
        (parameters.ridgeRateFactor > 0.0) ? ((1.0 - activeSubductionWeight) * ambientRidgeTargetMeters) : 0.0;
    const double baseRecyclingThresholdMeters = std::max(effectiveThreshold, equilibriumOceanProtectionMeters);
    const double effectiveRecyclingThreshold =
        std::max(baseRecyclingThresholdMeters,
                 std::min(maximumPlumeBasaltCeilingMeters, baseRecyclingThresholdMeters + decompressionExcessMeters));
    const bool needsBasaltSubduction =
        (parameters.subductionRateFactor > 0.0) && (basaltThickness > effectiveRecyclingThreshold);

    const double subMohoLidMeters = std::max(0.0, lithosphereThickness - totalCrustThickness);
    const bool needsEclogiteDelamination = (parameters.subductionRateFactor > 0.0) &&
                                           (mohoPressurePascals > eclogiteDelaminationPressureThresholdPascals) &&
                                           (subMohoLidMeters > minimumDelaminatedSubMohoLidMeters);

    delta.effectiveRecyclingThresholdMeters = effectiveRecyclingThreshold;
    delta.eclogiteMaturityFraction = eclogiteMaturityFraction;
    delta.solidFraction = solidFraction;
    delta.needsBasaltSubduction = needsBasaltSubduction;
    delta.needsEclogiteDelamination = needsEclogiteDelamination;

    // 2. Buoyant mantle-upwelling & thinned-rift adiabatic decompression melting (White & McKenzie 1995; McKenzie &
    //    Bickle 1988; Katz et al. 2003) plus Bedard (2006, GCA 70:1188-1214) catalytic restite-founder decompression
    //    underplating beneath nucleated hot Archean plume proto-cratons (up to the 35 km Stolper neutral-buoyancy
    //    crustal ceiling), drawing Katz (2003) latent heat conservatively from residual mantle.
    if (!needsBasaltSubduction && !needsEclogiteDelamination) {
        const double buoyantDecompressionGap =
            decompressionExcessMeters > 0.0
                ? std::min(decompressionExcessMeters,
                           std::max(0.0, plumeEmplacementTargetBasaltMeters - postRidgeBasaltThickness))
                : 0.0;
        double catalyticArcheanUnderplateMeters = 0.0;
        constexpr double catalyticProtoCratonFelsicCutoffMeters = 24'000.0;
        if (parameters.archeanCratonRateFactor > 0.0 && parameters.decompressionMeltRateFactor > 0.0 &&
            felsicThickness > 100.0 && felsicThickness < catalyticProtoCratonFelsicCutoffMeters &&
            lithosphereThickness > 1000.0 && mantleTemperature > archeanTtgMinimumMantleTemperatureKelvin) {
            const double archeanTemperatureGate = math::evaluateSmoothStep01(
                (mantleTemperature - archeanTtgMinimumMantleTemperatureKelvin) / archeanTtgTemperatureRampKelvin);
            const double effectivePlumeExcessThresholdKelvin = std::clamp(
                archeanTtgPlumeStandardDeviationMultiplier * parameters.mantleTemperatureStandardDeviationKelvin,
                archeanTtgMinimumPlumeExcessFloorKelvin, archeanTtgPlumeExcessThresholdKelvin);
            const double effectivePlumeExcessRampKelvin =
                std::clamp(0.75 * effectivePlumeExcessThresholdKelvin, 4.0, archeanTtgPlumeExcessRampKelvin);
            const double plumeUpwellingGate = math::evaluateSmoothStep01(
                ((mantleTemperature - parameters.meanMantleTemperatureKelvin) - effectivePlumeExcessThresholdKelvin) /
                effectivePlumeExcessRampKelvin);
            const double catalyticFelsicTaper =
                1.0 - math::evaluateSmoothStep(18'000.0, catalyticProtoCratonFelsicCutoffMeters, felsicThickness);
            const double catalyticGate = archeanTemperatureGate * plumeUpwellingGate * catalyticFelsicTaper;
            if (catalyticGate > 1.0e-4) {
                catalyticArcheanUnderplateMeters =
                    catalyticGate * std::max(0.0, maximumPlumeBasaltCeilingMeters - postRidgeBasaltThickness);
            }
        }
        const double missingDecompressionBasalt = std::max(buoyantDecompressionGap, catalyticArcheanUnderplateMeters);
        if (missingDecompressionBasalt > 0.0 && solidFraction > 0.10) {
            const double remainingMantleMass = std::max(0.0, mantleMass + delta.mantleMassDeltaKilograms);
            const double remainingMantleEnergy = std::max(0.0, mantleInternalEnergy + delta.mantleEnergyDeltaJoules);
            const double effectiveDecompressionFraction =
                (solidFraction == 1.0)
                    ? parameters.decompressionMeltRateFactor
                    : (1.0 -
                       std::pow(std::clamp(1.0 - parameters.decompressionMeltRateFactor, 1.0e-12, 1.0), solidFraction));
            const double emplacedMass =
                std::min(effectiveDecompressionFraction * missingDecompressionBasalt * basaltDensity * area,
                         0.05 * remainingMantleMass);
            if (emplacedMass > 0.0) {
                const double transferredEnergy = computeConservativeMantleToCrustMeltEnergyJoules(
                    mantleTemperature, mantleSpecificEnergy, remainingMantleEnergy, emplacedMass, 0.0);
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
    // 3. Physical Archean TTG proto-craton differentiation by partial melting of thickened hydrated basaltic crust
    //    (Moyen & Martin 2012; Rapp & Watson 1995; Bedard 2006): converts thickened basalt into 30% buoyant TTG felsic
    //    crust + 70% dense garnet-amphibolite/eclogitic restite returning to the mantle (never mantle alchemy or static
    //    lithosphereFabric printing), conserving exact silicate mass and thermal energy.
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    const double area = std::max(columns.grid->cellAreasSquareMeters[cellIndex], 1.0);
    const double basaltThickness = std::max(0.0, columns.basaltThicknessMeters[cellIndex] +
                                                     (delta.basaltMassDeltaKilograms / (area * basaltDensity)));
    const double felsicThickness = columns.felsicThicknessMeters[cellIndex];
    if (delta.needsEclogiteDelamination || !(parameters.archeanCratonRateFactor > 0.0) ||
        !(columns.lithosphereThicknessMeters[cellIndex] > 8'000.0) || !(delta.solidFraction > 0.25) ||
        !(basaltThickness > archeanTtgMinimumBasaltThicknessMeters) ||
        !(felsicThickness < archeanTtgTargetThicknessMeters)) {
        return;
    }

    const double mantleTemperature = columns.mantleTemperatureKelvin[cellIndex];
    const double archeanTemperatureGate = math::evaluateSmoothStep01(
        (mantleTemperature - archeanTtgMinimumMantleTemperatureKelvin) / archeanTtgTemperatureRampKelvin);
    const double basaltThicknessGate = math::evaluateSmoothStep(archeanTtgMinimumBasaltThicknessMeters,
                                                                archeanTtgFullBasaltThicknessMeters, basaltThickness);
    const double mohoPressurePascals =
        computeLithostaticPressurePascals(basaltThickness + felsicThickness, basaltThickness, felsicThickness,
                                          parameters.surfaceGravityMetersPerSecondSquared);
    const double mohoPressureGate = math::evaluateSmoothStep(archeanTtgMinimumMohoPressurePascals,
                                                             archeanTtgFullMohoPressurePascals, mohoPressurePascals);
    // Localize Archean TTG strictly to hot buoyant mantle-plume oceanic plateaus (T_m - T_mean >= max(4.5 K,
    // min(1.75 * sigma_Tm, 32 K)), tracking the top ~2.5% upwelling plume cores across early convective spin-up and
    // mature Archean convection while keeping uniform/Hadean seafloor at exact 0.0) or deep garnet-amphibolite
    // thickened mafic sagduction roots (P_basalt > 0.86..1.02 GPa, ~30.2..35.8 km basalt; Moyen & Martin 2012; Rapp &
    // Watson 1995; Bedard 2006) so ambient 25 km Archean seafloor and drifting continents over thin lower basalt remain
    // strictly untouched.
    const double effectivePlumeExcessThresholdKelvin =
        std::clamp(archeanTtgPlumeStandardDeviationMultiplier * parameters.mantleTemperatureStandardDeviationKelvin,
                   archeanTtgMinimumPlumeExcessFloorKelvin, archeanTtgPlumeExcessThresholdKelvin);
    const double effectivePlumeExcessRampKelvin =
        std::clamp(0.75 * effectivePlumeExcessThresholdKelvin, 4.0, archeanTtgPlumeExcessRampKelvin);
    const double plumeUpwellingGate = math::evaluateSmoothStep01(
        ((mantleTemperature - parameters.meanMantleTemperatureKelvin) - effectivePlumeExcessThresholdKelvin) /
        effectivePlumeExcessRampKelvin);
    const double maficPlateauPressurePascals =
        basaltDensity * parameters.surfaceGravityMetersPerSecondSquared * basaltThickness;
    const double deepSagductionRootGate = math::evaluateSmoothStep(
        archeanTtgDeepRootMinimumPressurePascals, archeanTtgDeepRootFullPressurePascals, maficPlateauPressurePascals);
    const double localizationGate = std::max(plumeUpwellingGate, deepSagductionRootGate);
    const double combinedGate = archeanTemperatureGate * basaltThicknessGate * mohoPressureGate *
                                parameters.planetaryHydrationFraction * localizationGate;
    if (!(combinedGate > 1.0e-4)) {
        return;
    }

    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double felsicMeltFraction = thermodynamics::basaltEquationOfState.partialMeltDifferentiationFraction;
    const double availableExcessBasaltMass =
        std::max(0.0, (basaltThickness - equilibriumRidgeBasaltThicknessMeters) * basaltDensity * area);
    const double currentBasaltMass = columns.basaltMassKilograms[cellIndex] + delta.basaltMassDeltaKilograms;
    const double maximumMeltableBasaltMass =
        std::min(availableExcessBasaltMass, 0.50 * std::max(0.0, currentBasaltMass));
    const double desiredFelsicMass = parameters.archeanCratonRateFactor * combinedGate * delta.solidFraction *
                                     (archeanTtgTargetThicknessMeters - felsicThickness) * felsicDensity * area;
    const double meltedBasaltMass = std::min(desiredFelsicMass / felsicMeltFraction, maximumMeltableBasaltMass);
    if (!(meltedBasaltMass > 0.0)) {
        return;
    }

    const double ttgFelsicMass = meltedBasaltMass * felsicMeltFraction;
    const double denseRestiteMass = meltedBasaltMass - ttgFelsicMass;
    const double totalCrustMass = columns.basaltMassKilograms[cellIndex] + columns.felsicMassKilograms[cellIndex] +
                                  columns.surfaceIronMassKilograms[cellIndex];
    const double crustEnergy = columns.crustInternalEnergyJoules[cellIndex];
    const double crustSpecificEnergy = totalCrustMass > 0.0 ? (crustEnergy / totalCrustMass) : 0.0;
    const double restiteEnergyJoules = computeConservativeCrustToMantleTransferEnergyJoules(
        columns.crustTemperatureKelvin[cellIndex], crustSpecificEnergy, totalCrustMass, crustEnergy, denseRestiteMass);

    delta.basaltMassDeltaKilograms -= meltedBasaltMass;
    delta.felsicMassDeltaKilograms += ttgFelsicMass;
    delta.mantleMassDeltaKilograms += denseRestiteMass;
    delta.crustEnergyDeltaJoules -= restiteEnergyJoules;
    delta.mantleEnergyDeltaJoules += restiteEnergyJoules;
    workspace.cellArcheanTtgMass[cellIndex] = ttgFelsicMass;
    workspace.cellArcheanTtgMeltedBasaltMass[cellIndex] = meltedBasaltMass;
    delta.activityMask |= CrustalDifferentiationWorkspace::activityArcheanTtgBit;
}

} // namespace derivean::simulation::columnTectonics::detail
