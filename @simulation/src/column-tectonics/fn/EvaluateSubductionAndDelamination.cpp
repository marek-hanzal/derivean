// Cohesive convergent subduction recycling, Katz et al. (2003) hydrous sub-arc wedge melting, dense metallic-iron
// core co-segregation, and gravity-scaled Kay & Kay (1993) / Bird (1979) / Jull & Kelemen (2001) dense sub-Moho
// eclogite root delamination evaluator (365 lines).
#include "column-tectonics/fn/EvaluateCrustalDifferentiationStages.hpp"

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ColumnDecompressionMelting.hpp"
#include "column-tectonics/fn/ColumnPhaseEnthalpyBridge.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnGeotherm.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DepositMetallicIronToCore.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/HydrousSolidusDepression.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {
namespace {

[[nodiscard]] double computeSubductionWedgeHydrousMeltFraction(const planetColumns::PlanetColumns& columns,
                                                               std::size_t cellIndex, double cellAreaSquareMeters,
                                                               double planetaryHydrationFraction) noexcept {
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    const double localWaterDepthMeters =
        std::max(0.0, columns.waterMassKilograms[cellIndex]) / (cellAreaSquareMeters * waterDensity);
    const double localSeafloorHydration = localWaterDepthMeters / (localWaterDepthMeters + 500.0);
    // Vacuum Earth analytical controls (enableAtmosphere == false) retain hydrated-Earth reference arc efficiency while
    // still responding monotonically if local water mass is explicitly supplied; atmospheric planets scale strictly
    // with planetary surface hydration and local slab seafloor water (Schmidt & Poli 1998; Katz et al. 2003).
    const double slabHydrationFactor = columns.parameters.enableAtmosphere
                                           ? (planetaryHydrationFraction * (0.40 + 0.60 * localSeafloorHydration))
                                           : (0.75 + 0.50 * localSeafloorHydration);
    const double bulkWedgeWaterWeightPercent = referenceSubductionWedgeWaterWeightPercent * slabHydrationFactor;
    const double pressureGigaPascals = subductionWedgeMeltingPressurePascals * 1.0e-9;
    const double solidusDepressionKelvin = thermodynamics::evaluateBulkRockHydrousSolidusDepressionKelvin(
        bulkWedgeWaterWeightPercent, thermodynamics::referenceHydrousPartialMeltFraction, pressureGigaPascals);

    const auto& mantleEquation = thermodynamics::forsteriteEquationOfState;
    const auto& solidus = mantleEquation.solidus;
    const auto& liquidus = *mantleEquation.liquidus;
    const double drySolidusKelvin =
        solidus.referenceTemperatureKelvin *
        std::pow(1.0 + subductionWedgeMeltingPressurePascals / solidus.pressureScalePascals, solidus.exponent);
    const double dryLiquidusKelvin =
        liquidus.referenceTemperatureKelvin *
        std::pow(1.0 + subductionWedgeMeltingPressurePascals / liquidus.pressureScalePascals, liquidus.exponent);
    const double adiabaticExponent =
        (mantleEquation.thermalExpansionCoefficientPerKelvin * subductionWedgeMeltingPressurePascals) /
        (mantleEquation.referenceDensityKilogramsPerCubicMeter *
         mantleEquation.specificHeatCapacityJoulesPerKilogramKelvin);
    const double wedgeTemperatureKelvin = columns.mantleTemperatureKelvin[cellIndex] * std::exp(adiabaticExponent);
    const double hydrousSolidusKelvin = std::max(600.0, drySolidusKelvin - solidusDepressionKelvin);
    if (!(wedgeTemperatureKelvin > hydrousSolidusKelvin)) {
        return 0.0;
    }
    const double meltingEnthalpySpanKelvin = std::max(
        1.0, (dryLiquidusKelvin - drySolidusKelvin) + (silicateMantleMeltingLatentHeatJoulesPerKilogram /
                                                       mantleEquation.specificHeatCapacityJoulesPerKilogramKelvin));
    return std::clamp(primaryArcMeltToFelsicEfficiency *
                          ((wedgeTemperatureKelvin - hydrousSolidusKelvin) / meltingEnthalpySpanKelvin),
                      0.0, maximumSubductionArcFelsicConversionFraction);
}

[[nodiscard]] double computeDelaminationThermalLidUpliftMeters(const planetColumns::PlanetColumns& columns,
                                                               std::uint32_t columnIndex, double totalCrustThickness,
                                                               double delaminatedLidMeters) noexcept {
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double keelBuoyancyFactor =
        planetColumns::cratonicKeelDensityDeficitKilogramsPerCubicMeter / mantleDensity;
    const double coolingContrastKelvin =
        std::max(0.0, columns.mantleTemperatureKelvin[columnIndex] - columns.surfaceTemperatureKelvin[columnIndex]);
    const double thermalSubsidenceSlope =
        0.5 * planetColumns::mantleThermalExpansionCoefficientPerKelvin * coolingContrastKelvin;
    const auto evaluateNetThermalSubsidence = [&](double thermalLidMeters, double effectiveKeelMeters) noexcept {
        const double thermalSubsidence = thermalSubsidenceSlope * thermalLidMeters;
        const double keelUplift = keelBuoyancyFactor * effectiveKeelMeters;
        return (thermalSubsidence > 0.0 && keelUplift > 0.0)
                   ? planetColumns::smoothExcessAboveThreshold(thermalSubsidence, keelUplift, 0.05 * thermalSubsidence)
                   : thermalSubsidence;
    };

    const auto beforeGeometry =
        planetColumns::computeColumnLithosphereGeometryForCrustThickness(columns, columnIndex, totalCrustThickness);
    const double netSubsidenceBefore = evaluateNetThermalSubsidence(beforeGeometry.thermalLithosphereThicknessMeters,
                                                                    beforeGeometry.effectiveSubMohoKeelThicknessMeters);

    const double updatedLithosphereMeters =
        std::max(planetColumns::minimumLithosphereThicknessMeters,
                 columns.lithosphereThicknessMeters[columnIndex] - delaminatedLidMeters);
    const double afterThermalLidMeters = std::max(updatedLithosphereMeters, totalCrustThickness);
    const double afterEffectiveKeelMeters = std::min(beforeGeometry.effectiveSubMohoKeelThicknessMeters,
                                                     std::max(0.0, afterThermalLidMeters - totalCrustThickness));
    const double netSubsidenceAfter = evaluateNetThermalSubsidence(afterThermalLidMeters, afterEffectiveKeelMeters);
    return std::max(0.0, netSubsidenceBefore - netSubsidenceAfter);
}

} // namespace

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
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double basaltBuoyancyFactor = (mantleDensity - basaltDensity) / mantleDensity;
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
                remainingExcessMeters *= (exponent == 1.0) ? baseRetention : std::pow(baseRetention, exponent);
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
                const double midpointExcess =
                    remainingExcessMeters * std::pow(baseRetention, 0.5 * stageMobility * stageExponentScale);
                const double midpointMobility =
                    computeCrustRecyclingMobility(columns.brittleDamage[cellIndex], fixedBaseCrust + midpointExcess);
                remainingExcessMeters *= std::pow(baseRetention, midpointMobility * stageExponentScale);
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
    // Hydrothermal seawater alteration hydrates the upper ~7 km of oceanic crust (Alt 1995; Schmidt & Poli 1998);
    // thicker Archean oceanic plateaus (> 7 km) do not scale slab water flux proportionally with dry lower gabbro.
    const double hydratedSlabBasaltFraction = std::min(
        1.0, equilibriumRidgeBasaltThicknessMeters / std::max(basaltThickness, equilibriumRidgeBasaltThicknessMeters));
    // Hydrous subduction arc magmatism (Katz et al. 2003; Grove et al. 2006; Reymer & Schubert 1984; Stern 2002)
    // requires a genuinely negatively buoyant descending hydrated oceanic slab (slabLoadCoupling > 0 or one-sided edge
    // subduction); buoyant spreading ridges, transform faults, and dry continental roots never fabricate arcs.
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

    // Gravity-scaled Kay & Kay (1993) / Bird (1979) / Houseman & Molnar (1997) / Jull & Kelemen (2001) Rayleigh-Taylor
    // delamination of dense sub-Moho mantle lithosphere + eclogitized mafic lower-crustal root above P_ecl = 1.80 GPa
    // (z_ecl = P_ecl/(rho*g)): removes ZERO buoyant felsic crust and ZERO surface soil/vegetation, guaranteeing net
    // isostatic uplift.
    double delaminatedLidMeters = 0.0;
    double delaminatedBasaltMass = 0.0;
    double delaminationDecayFraction = 0.0;
    if (delta.needsEclogiteDelamination) {
        const double gravity = parameters.surfaceGravityMetersPerSecondSquared;
        const double silicateMohoPressurePascals =
            computeLithostaticPressurePascals(totalCrustThickness, basaltThickness, felsicThickness, gravity);
        const double stratifiedMohoPressurePascals =
            cellIndex < columns.crustalTotalMassPerAreaKilogramsPerSquareMeter.size()
                ? (std::max(0.0, columns.crustalTotalMassPerAreaKilogramsPerSquareMeter[cellIndex]) * gravity)
                : 0.0;
        const double mohoPressurePascals = std::max(silicateMohoPressurePascals, stratifiedMohoPressurePascals);
        const double pressureOverdrive = math::evaluateSmoothStep(eclogiteDelaminationPressureThresholdPascals,
                                                                  eclogiteDelaminationPressureThresholdPascals +
                                                                      eclogiteDelaminationPressureRampPascals,
                                                                  mohoPressurePascals);
        const double subMohoLidMeters =
            std::max(0.0, columns.lithosphereThicknessMeters[cellIndex] - totalCrustThickness);
        const double excessLidMeters = std::max(0.0, subMohoLidMeters - minimumDelaminatedSubMohoLidMeters);
        const auto lithosphereGeometry = planetColumns::computeColumnLithosphereGeometryForCrustThickness(
            columns, static_cast<std::uint32_t>(cellIndex), totalCrustThickness);
        const double crustalThermalResistance =
            cellIndex < columns.crustalThermalResistanceSquareMeterKelvinPerWatt.size()
                ? columns.crustalThermalResistanceSquareMeterKelvinPerWatt[cellIndex]
                : 0.0;
        const double mohoTemperatureKelvin = planetColumns::computeColumnMohoTemperatureKelvin(
            columns.surfaceTemperatureKelvin[cellIndex], columns.mantleTemperatureKelvin[cellIndex], felsicThickness,
            totalCrustThickness, lithosphereGeometry.thermalLithosphereThicknessMeters, parameters.elapsedSeconds,
            crustalThermalResistance, basaltThickness);
        // Jull & Kelemen (2001, JGR 106(B4):6423-6446): Rayleigh-Taylor lower-crustal/sub-Moho convective instability
        // requires both eclogitization pressure (>= 1.80 GPa) and ductile Moho temperatures above the cold cratonic
        // shield floor (> 673-773 K), preserving exact Bernoulli semigroup invariance across substeps.
        const double thermalDelaminationMobility =
            math::evaluateSmoothStep(eclogiteDelaminationMinimumMohoTemperatureKelvin,
                                     eclogiteDelaminationFullMohoTemperatureKelvin, mohoTemperatureKelvin);
        if (pressureOverdrive > 0.0 && thermalDelaminationMobility > 0.0 && excessLidMeters > 0.0) {
            const double normalizedExcess = excessLidMeters / eclogiteDelaminationNonlinearExcessScaleMeters;
            const double rateExponent = delta.solidFraction * pressureOverdrive * thermalDelaminationMobility;
            const double decayFactor = (rateExponent == 1.0) ? baseRetention : std::pow(baseRetention, rateExponent);
            const double decayFactorSquared = decayFactor * decayFactor;
            const double remainingExcessLidMeters =
                (excessLidMeters * decayFactor) /
                std::sqrt(1.0 + 2.0 * normalizedExcess * normalizedExcess * (1.0 - decayFactorSquared));
            delaminatedLidMeters = std::max(0.0, excessLidMeters - remainingExcessLidMeters);
            delaminationDecayFraction = std::clamp(1.0 - decayFactor, 0.0, 1.0);
            const double lidUpliftMeters = computeDelaminationThermalLidUpliftMeters(
                columns, static_cast<std::uint32_t>(cellIndex), totalCrustThickness, delaminatedLidMeters);
            const double eclogitizedBasaltMeters =
                std::clamp((mohoPressurePascals - eclogiteDelaminationPressureThresholdPascals) /
                               std::max(basaltDensity * gravity, 1.0),
                           0.0, basaltThickness);
            const double rawDetachedBasaltMeters = eclogitizedBasaltMeters * (1.0 - decayFactor);
            const double upliftSafeBasaltMeters =
                std::max(0.0, (0.40 * lidUpliftMeters) / std::max(basaltBuoyancyFactor, 1.0e-6));
            const double detachedBasaltMeters = std::min(rawDetachedBasaltMeters, upliftSafeBasaltMeters);
            const double remainingBasaltAfterSubduction = std::max(0.0, availableBasaltMass - localRecycledBasaltMass);
            delaminatedBasaltMass =
                std::min(remainingBasaltAfterSubduction, detachedBasaltMeters * basaltDensity * area);
            const double appliedDetachedBasaltMeters = delaminatedBasaltMass / (basaltDensity * area);
            // Total LAB ascent equals sub-Moho mantle-lid detachment plus co-detached mafic lower-crust thickness so
            // subMohoLidMeters = H_L - H_crust follows the exact semigroup-invariant Bernoulli ODE across substeps.
            delaminatedLidMeters += appliedDetachedBasaltMeters;
        }
    }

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
            // Deep Moho delamination never wipes surface cover/vegetation; oceanic-slab subduction and sagduction
            // recycling carries the actual local carbonate and pore fluid residing in those recycled horizons even when
            // negative slabPullLoad is still developing (eliminating the slabPullLoad == 0 blind spot).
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
