#include "column-tectonics/fn/EvaluateCrustalDifferentiationStages.hpp"

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ColumnDecompressionMelting.hpp"
#include "column-tectonics/fn/ColumnPhaseEnthalpyBridge.hpp"
#include "column-tectonics/fn/SubductionAndDelaminationHelpers.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DepositMetallicIronToCore.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

void evaluateCellSubductionAndDelamination(const planetColumns::PlanetColumns& columns, std::size_t cellIndex,
                                           const CrustalDifferentiationParameters& parameters,
                                           CrustalDifferentiationWorkspace& workspace,
                                           CellDifferentiationDelta& delta) noexcept {
    // 4. Convergent subduction recycling, Katz et al. (2003) / Grove et al. (2006) hydrous sub-arc wedge melting,
    //    and gravity-scaled Kay & Kay (1993) / Bird (1979) dense root & eclogitized lower-crust delamination.
    const bool hasEdgeSubduction = delta.edgeSubductedBasaltMassKilograms > 0.0;
    if ((!delta.needsBasaltSubduction && !delta.needsEclogiteDelamination && !hasEdgeSubduction) ||
        !(delta.solidFraction > 0.05)) {
        return;
    }

    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    const double basaltThickness = columns.basaltThicknessMeters[cellIndex];
    const double felsicThickness = columns.felsicThicknessMeters[cellIndex];
    const double totalCrustThickness = basaltThickness + felsicThickness;
    const double area = std::max(columns.grid->cellAreasSquareMeters[cellIndex], 1.0);
    const double preSubductionBasaltMass = columns.basaltMassKilograms[cellIndex];
    const double availableBasaltMass = std::max(0.0, preSubductionBasaltMass + delta.basaltMassDeltaKilograms);
    const double preSubductionFelsicMass = columns.felsicMassKilograms[cellIndex];
    const double preSubductionCrustMass =
        preSubductionBasaltMass + preSubductionFelsicMass + columns.surfaceIronMassKilograms[cellIndex];
    const double currentCrustMassKilograms =
        std::max(0.0, preSubductionCrustMass + delta.basaltMassDeltaKilograms + delta.felsicMassDeltaKilograms);
    const double currentCrustEnergyJoules =
        std::max(0.0, columns.crustInternalEnergyJoules[cellIndex] + delta.crustEnergyDeltaJoules);
    const double crustSpecificEnergy =
        currentCrustMassKilograms > 0.0 ? (currentCrustEnergyJoules / currentCrustMassKilograms) : 0.0;
    const double baseRetention = std::clamp(1.0 - parameters.subductionRateFactor, 1.0e-12, 1.0);
    const double logBaseRetention = std::log(baseRetention);

    double localRecycledBasaltMass = 0.0;
    if (delta.needsBasaltSubduction) {
        const double excessThickness = basaltThickness - delta.effectiveRecyclingThresholdMeters;
        const double startMobility =
            computeCrustRecyclingMobility(columns.brittleDamage[cellIndex], totalCrustThickness);
        const double minimumPossibleTotalCrust = std::max(0.0, totalCrustThickness - excessThickness);
        const double endMobility =
            computeCrustRecyclingMobility(columns.brittleDamage[cellIndex], minimumPossibleTotalCrust);
        double remainingExcessMeters = excessThickness;
        if (std::abs(endMobility - startMobility) <= 1.0e-12) {
            if (startMobility > 0.0) {
                const double exponent = startMobility * delta.solidFraction;
                remainingExcessMeters *= (exponent == 1.0) ? baseRetention : std::exp(logBaseRetention * exponent);
            }
        } else {
            // 4-stage 2nd-order exponential-midpoint sub-integration across the 24-34 km deep-Moho mobility ramp
            // keeps 1x5 Myr vs 4x1.25 Myr substep drift below ~30 m (~3 m isostatic).
            constexpr std::uint32_t stageCount = 4U;
            const double stageExponentScale = delta.solidFraction / static_cast<double>(stageCount);
            const double fixedBaseCrust = totalCrustThickness - excessThickness;
            for (std::uint32_t stage = 0U; stage < stageCount; ++stage) {
                const double stageMobility = computeCrustRecyclingMobility(columns.brittleDamage[cellIndex],
                                                                           fixedBaseCrust + remainingExcessMeters);
                const double halfStageExponent = 0.5 * stageMobility * stageExponentScale;
                const double midpointExcess =
                    (halfStageExponent > 0.0) ? (remainingExcessMeters * std::exp(logBaseRetention * halfStageExponent))
                                              : remainingExcessMeters;
                const double midpointMobility =
                    computeCrustRecyclingMobility(columns.brittleDamage[cellIndex], fixedBaseCrust + midpointExcess);
                const double fullStageExponent = midpointMobility * stageExponentScale;
                if (fullStageExponent > 0.0) {
                    remainingExcessMeters *=
                        (fullStageExponent == 1.0) ? baseRetention : std::exp(logBaseRetention * fullStageExponent);
                }
            }
        }
        const double removedExcessMeters = std::max(0.0, excessThickness - remainingExcessMeters);
        localRecycledBasaltMass = std::min(availableBasaltMass, removedExcessMeters * basaltDensity * area);
    }

    const double slabLoad = columns.slabPullLoadKilogramsPerSquareMeter[cellIndex];
    const double slabLoadCoupling = slabLoad > 0.0 ? (slabLoad / (slabLoad + 5.0e5)) : 0.0;
    const double damageRatio = std::clamp(columns.brittleDamage[cellIndex] / recyclingBoundaryDamageScale, 0.0, 1.0);
    const double boundaryDamageWeight = damageRatio * damageRatio * (3.0 - 2.0 * damageRatio);

    const double hydrousMeltFraction =
        computeSubductionWedgeHydrousMeltFraction(columns, cellIndex, area, parameters.planetaryHydrationFraction);
    const double hydratedSlabBasaltFraction = std::min(
        1.0, equilibriumRidgeBasaltThicknessMeters / std::max(basaltThickness, equilibriumRidgeBasaltThicknessMeters));
    const double localEffectiveArcConversion =
        hydrousMeltFraction * hydratedSlabBasaltFraction * slabLoadCoupling * boundaryDamageWeight;
    const double localArcFelsicMass = localEffectiveArcConversion * localRecycledBasaltMass;
    const double edgeArcFelsicMass =
        hydrousMeltFraction * hydratedSlabBasaltFraction * delta.edgeSubductedBasaltMassKilograms;
    const double totalArcFelsicMass = localArcFelsicMass + edgeArcFelsicMass;
    const double localRecycledToMantleMass = localRecycledBasaltMass - localArcFelsicMass;

    // Oceanic veneer guard (felsic < 2.5 km, smoothstep [1.5, 2.5] km) on ALL felsic subduction recycling prevents
    // buoyant continental crust from being recycled by slabLoadCoupling while preserving pelagic veneer subduction.
    const double oceanicVeneerGuard =
        1.0 - math::evaluateSmoothStep(subductableOceanicVeneerThicknessLimitMeters -
                                           subductableOceanicVeneerTransitionWidthMeters,
                                       subductableOceanicVeneerThicknessLimitMeters, felsicThickness);
    const double subductedBasaltFraction = localRecycledBasaltMass / std::max(preSubductionBasaltMass, 1.0);
    double veneerSubductability = 0.0;
    if (localRecycledBasaltMass > 0.0 && oceanicVeneerGuard > 0.0) {
        const double thinFraction = std::clamp((subductableOceanicVeneerThicknessLimitMeters - felsicThickness) /
                                                   subductableOceanicVeneerThicknessLimitMeters,
                                               0.0, 1.0);
        veneerSubductability =
            thinFraction * thinFraction * delta.eclogiteMaturityFraction * slabLoadCoupling * boundaryDamageWeight;
    }
    const double subductionFelsicRecycleFraction =
        (localRecycledBasaltMass > 0.0 && oceanicVeneerGuard > 0.0)
            ? std::clamp(std::max(subductedBasaltFraction * slabLoadCoupling * oceanicVeneerGuard,
                                  0.15 * parameters.subductionRateFactor * delta.solidFraction * veneerSubductability),
                         0.0, 0.95)
            : 0.0;
    const double recycledFelsicMass = preSubductionFelsicMass * subductionFelsicRecycleFraction;

    const EclogiteDelaminationEvaluation delamination =
        delta.needsEclogiteDelamination
            ? evaluateCellEclogiteRootDelamination(
                  columns, cellIndex, basaltThickness, felsicThickness, totalCrustThickness, area, availableBasaltMass,
                  localRecycledBasaltMass, delta.solidFraction, baseRetention, logBaseRetention, parameters)
            : EclogiteDelaminationEvaluation{};
    const double delaminatedLidMeters = delamination.delaminatedLidMeters;
    const double delaminatedBasaltMass = delamination.delaminatedBasaltMassKilograms;
    const double delaminationDecayFraction = delamination.delaminationDecayFraction;

    // Co-segregate dense metallic iron riding on subducting oceanic slabs or delaminating dense roots directly into
    // PlanetCoreReservoir rather than stranding 7,874 kg/m^3 iron at convergent trenches (Rubie et al. 2003; Golabek
    // et al. 2009).
    const double preSubductionSurfaceIronMass = std::max(0.0, columns.surfaceIronMassKilograms[cellIndex]);
    const double localSubductedIronFraction = (localRecycledBasaltMass > 0.0 && preSubductionSurfaceIronMass > 0.0)
                                                  ? std::clamp(subductedBasaltFraction, 0.0, 1.0)
                                                  : 0.0;
    const double localSubductedIronMass = preSubductionSurfaceIronMass * localSubductedIronFraction;
    const double remainingIronAfterSubduction = std::max(0.0, preSubductionSurfaceIronMass - localSubductedIronMass);
    const double delaminatedSurfaceIronMass = (delaminationDecayFraction > 0.0 && remainingIronAfterSubduction > 0.0)
                                                  ? (remainingIronAfterSubduction * delaminationDecayFraction)
                                                  : 0.0;
    const double totalSegregatedCoreIronMass = localSubductedIronMass + delaminatedSurfaceIronMass;

    const double totalDirectToMantleMass = localRecycledToMantleMass + recycledFelsicMass + delaminatedBasaltMass;
    const double totalRemovedBasaltMass = localRecycledBasaltMass + delaminatedBasaltMass;
    if (totalRemovedBasaltMass > 0.0 || recycledFelsicMass > 0.0 || delaminatedLidMeters > 0.0 ||
        totalArcFelsicMass > 0.0 || totalSegregatedCoreIronMass > 0.0) {
        const double transferredEnergyJoules = computeConservativeCrustToMantleTransferEnergyJoules(
            columns.crustTemperatureKelvin[cellIndex], crustSpecificEnergy, currentCrustMassKilograms,
            currentCrustEnergyJoules, totalDirectToMantleMass);
        double segregatedCoreIronEnergyJoules = 0.0;
        if (totalSegregatedCoreIronMass > 0.0) {
            const double remainingCrustMassAfterSilicate =
                std::max(0.0, currentCrustMassKilograms - totalDirectToMantleMass);
            const double remainingCrustEnergyAfterSilicate =
                std::max(0.0, currentCrustEnergyJoules - transferredEnergyJoules);
            segregatedCoreIronEnergyJoules = planetColumns::computeConservativeCrustMetallicIronTransferEnergyJoules(
                columns.crustTemperatureKelvin[cellIndex], columns.surfaceLiquidFraction[cellIndex],
                std::max(remainingCrustMassAfterSilicate, totalSegregatedCoreIronMass),
                remainingCrustEnergyAfterSilicate, totalSegregatedCoreIronMass);
        }
        delta.basaltMassDeltaKilograms -= totalRemovedBasaltMass;
        delta.felsicMassDeltaKilograms -= recycledFelsicMass;
        delta.mantleMassDeltaKilograms += totalDirectToMantleMass;
        delta.crustEnergyDeltaJoules -= (transferredEnergyJoules + segregatedCoreIronEnergyJoules);
        delta.mantleEnergyDeltaJoules += transferredEnergyJoules;

        if (localRecycledBasaltMass > 0.0 || recycledFelsicMass > 0.0 || totalArcFelsicMass > 0.0 ||
            localSubductedIronFraction > 0.0) {
            const double felsicRecycleFraction =
                preSubductionFelsicMass > 0.0 ? std::clamp(recycledFelsicMass / preSubductionFelsicMass, 0.0, 0.95)
                                              : 0.0;
            workspace.cellSubductionFelsicRecycleFraction[cellIndex] = felsicRecycleFraction;
            workspace.cellLocalRecycledBasaltMass[cellIndex] = localRecycledBasaltMass;
            workspace.cellLocalRecycledFelsicMass[cellIndex] = recycledFelsicMass;
            workspace.cellLocalSubductedIronFraction[cellIndex] = localSubductedIronFraction;
            const double oceanicCrustRecycledFraction =
                std::clamp(((localRecycledBasaltMass + recycledFelsicMass) / std::max(preSubductionCrustMass, 1.0)) *
                               oceanicVeneerGuard,
                           0.0, 1.0);
            workspace.cellSurfaceRecycleFraction[cellIndex] =
                (oceanicVeneerGuard > 0.0 && slabLoadCoupling > 0.0) ? oceanicCrustRecycledFraction : 0.0;
            workspace.cellLocalSubductionVolatileRecycleFraction[cellIndex] = oceanicCrustRecycledFraction;
            workspace.cellArcFelsicMass[cellIndex] = totalArcFelsicMass;
            workspace.cellLocalArcFelsicMass[cellIndex] = localArcFelsicMass;
            workspace.cellCrustSpecificEnergy[cellIndex] = crustSpecificEnergy;
            delta.activityMask |= CrustalDifferentiationWorkspace::activitySubductionBit;
            delta.arcFelsicMassKilograms = totalArcFelsicMass;
            delta.localArcFelsicMassKilograms = localArcFelsicMass;
        }
        if (delaminatedLidMeters > 0.0 || delaminatedBasaltMass > 0.0 || delaminatedSurfaceIronMass > 0.0) {
            workspace.cellDelaminatedBasaltMass[cellIndex] = delaminatedBasaltMass;
            workspace.cellDelaminatedSurfaceIronMass[cellIndex] = delaminatedSurfaceIronMass;
            workspace.cellDelaminatedLithosphereMeters[cellIndex] = delaminatedLidMeters;
            delta.delaminatedLithosphereMeters = delaminatedLidMeters;
            delta.activityMask |= CrustalDifferentiationWorkspace::activityDelaminationBit;
        }
        if (segregatedCoreIronEnergyJoules > 0.0) {
            workspace.cellSegregatedCoreIronEnergy[cellIndex] = segregatedCoreIronEnergyJoules;
        }
        delta.basaltRecycledMassKilograms = localRecycledToMantleMass + delaminatedBasaltMass;
        delta.slabLoadKilogramsPerSquareMeter = slabLoad;
        delta.hasSubductionOrDelamination = true;
    }
}

} // namespace derivean::simulation::columnTectonics::detail
