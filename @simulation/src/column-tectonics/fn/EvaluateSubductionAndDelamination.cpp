#include "column-tectonics/fn/EvaluateCrustalDifferentiationStages.hpp"

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ColumnDecompressionMelting.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

void evaluateCellSubductionAndDelamination(const planetColumns::PlanetColumns& columns, std::size_t cellIndex,
                                           const CrustalDifferentiationParameters& parameters,
                                           CrustalDifferentiationWorkspace& workspace,
                                           CellDifferentiationDelta& delta) noexcept {
    // 4. Convergent subduction recycling, deep-Moho eclogite anatexis, and nonlinear Rayleigh-Taylor delamination.
    if ((!delta.needsBasaltSubduction && !delta.needsFelsicDelamination) || !(delta.solidFraction > 0.05)) {
        return;
    }

    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    const double basaltThickness = columns.basaltThicknessMeters[cellIndex];
    const double felsicThickness = columns.felsicThicknessMeters[cellIndex];
    const double totalCrustThickness = basaltThickness + felsicThickness;
    const double area = std::max(columns.grid->cellAreasSquareMeters[cellIndex], 1.0);
    const double preSubductionBasaltMass = columns.basaltMassKilograms[cellIndex];
    const double preSubductionFelsicMass = columns.felsicMassKilograms[cellIndex];
    const double baseRetention = std::clamp(1.0 - parameters.subductionRateFactor, 1.0e-12, 1.0);

    double totalSubductedBasalt = 0.0;
    if (delta.needsBasaltSubduction) {
        const double excessThickness = basaltThickness - delta.effectiveRecyclingThresholdMeters;
        const double startMobility =
            computeCrustRecyclingMobility(columns.brittleDamage[cellIndex], totalCrustThickness);
        const double minimumPossibleTotalCrust = std::max(0.0, totalCrustThickness - excessThickness);
        const double endMobility =
            computeCrustRecyclingMobility(columns.brittleDamage[cellIndex], minimumPossibleTotalCrust);
        double remainingExcessMeters = excessThickness;
        if (std::abs(endMobility - startMobility) <= 1.0e-12) {
            const double exponent = startMobility * delta.solidFraction;
            remainingExcessMeters *= (exponent == 1.0) ? baseRetention : std::pow(baseRetention, exponent);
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
        totalSubductedBasalt = std::min(preSubductionBasaltMass, removedExcessMeters * basaltDensity * area);
    }

    const double slabLoad = columns.slabPullLoadKilogramsPerSquareMeter[cellIndex];
    const double slabLoadCoupling = slabLoad > 0.0 ? (slabLoad / (slabLoad + 5.0e5)) : 0.0;
    const double damageRatio = std::clamp(columns.brittleDamage[cellIndex] / recyclingBoundaryDamageScale, 0.0, 1.0);
    const double boundaryDamageWeight = damageRatio * damageRatio * (3.0 - 2.0 * damageRatio);

    // Gate mafic arc/anatectic felsic differentiation strictly on (a) damaged convergent plate boundaries (subducting
    // slab pull OR thickened > 9.35-12.1 km basalt in active Archean/Proterozoic convergent zones, both multiplied by
    // boundaryDamageWeight) OR (b) deep eclogite Moho pressure (> 24-34 km total crust, ~0.68-0.95 GPa; Rapp & Watson
    // 1995), so intact drifting 10-19 km oceanic plateaus (damage == 0, totalCrust < 24 km) produce exact 0.0 spurious
    // arc felsic and keels.
    const double boundaryBasaltAnatexisScale =
        std::clamp((basaltThickness - 0.85 * lowerCrustEclogiteAnatexisBasaltThresholdMeters) /
                       std::max(0.25 * lowerCrustEclogiteAnatexisBasaltThresholdMeters, 1.0),
                   0.0, 1.0);
    const double boundaryBasaltAnatexisWeight = boundaryDamageWeight * boundaryBasaltAnatexisScale *
                                                boundaryBasaltAnatexisScale * (3.0 - 2.0 * boundaryBasaltAnatexisScale);
    const double deepMohoAnatexisScale = std::clamp((totalCrustThickness - deepMohoEclogiteTotalCrustThresholdMeters) /
                                                        std::max(deepMohoEclogiteTotalCrustRampMeters, 1.0),
                                                    0.0, 1.0);
    const double deepAnatexisWeight =
        deepMohoAnatexisScale * deepMohoAnatexisScale * (3.0 - 2.0 * deepMohoAnatexisScale);
    const double effectiveArcConversion =
        subductionArcFelsicConversionFraction *
        std::max(std::max(slabLoadCoupling * boundaryDamageWeight, boundaryBasaltAnatexisWeight), deepAnatexisWeight);
    const double arcFelsicMass = effectiveArcConversion * totalSubductedBasalt;
    const double recycledToMantleMass = totalSubductedBasalt - arcFelsicMass;
    const double preSubductionCrustMass =
        preSubductionBasaltMass + preSubductionFelsicMass + columns.surfaceIronMassKilograms[cellIndex];
    const double crustSpecificEnergy =
        preSubductionCrustMass > 0.0 ? (columns.crustInternalEnergyJoules[cellIndex] / preSubductionCrustMass) : 0.0;

    const double subductedBasaltFraction = totalSubductedBasalt / std::max(preSubductionBasaltMass, 1.0);
    constexpr double subductableVeneerThicknessLimitMeters = 2'500.0;
    double veneerSubductability = 0.0;
    if (delta.needsBasaltSubduction && felsicThickness < subductableVeneerThicknessLimitMeters) {
        const double thinFraction =
            (subductableVeneerThicknessLimitMeters - felsicThickness) / subductableVeneerThicknessLimitMeters;
        // Pelagic veneer subduction requires active slab negative buoyancy or a damaged convergent boundary so intact
        // Archean upwelling proto-cratons are not recycled into the mantle.
        veneerSubductability = thinFraction * thinFraction * delta.eclogiteMaturityFraction *
                               std::max(slabLoadCoupling, boundaryDamageWeight);
    }
    const double subductionFelsicRecycleFraction =
        delta.needsBasaltSubduction
            ? std::clamp(std::max(subductedBasaltFraction * slabLoadCoupling,
                                  0.15 * parameters.subductionRateFactor * delta.solidFraction * veneerSubductability),
                         0.0, 0.95)
            : 0.0;
    double recycledFelsicMass = preSubductionFelsicMass * subductionFelsicRecycleFraction;

    // Kay & Kay (1993) / Houseman & Molnar (1997) / Krystopowicz & Currie (2013) conservative nonlinear Rayleigh-Taylor
    // lower-crustal eclogite delamination above 48 km felsic crust (~55 km total crust): exact closed-form Bernoulli
    // ODE solution for dx/du = -x * (1 + 2*(x/S)^2) with u = f_solid*dt/tau, strictly semigroup-invariant in substeps.
    if (delta.needsFelsicDelamination) {
        const double excessDelaminationMeters = felsicThickness - lowerCrustDelaminationFelsicThresholdMeters;
        const double normalizedExcess = excessDelaminationMeters / lowerCrustDelaminationNonlinearExcessScaleMeters;
        const double decayFactor =
            (delta.solidFraction == 1.0) ? baseRetention : std::pow(baseRetention, delta.solidFraction);
        const double decayFactorSquared = decayFactor * decayFactor;
        const double remainingExcessMeters =
            (excessDelaminationMeters * decayFactor) /
            std::sqrt(1.0 + 2.0 * normalizedExcess * normalizedExcess * (1.0 - decayFactorSquared));
        const double removedExcessMeters = std::max(0.0, excessDelaminationMeters - remainingExcessMeters);
        const double delaminatedFelsicMass = std::min(std::max(0.0, preSubductionFelsicMass - recycledFelsicMass),
                                                      removedExcessMeters * felsicDensity * area);
        recycledFelsicMass += delaminatedFelsicMass;
    }

    if (totalSubductedBasalt > 0.0 || recycledFelsicMass > 0.0) {
        const double felsicRecycleFraction =
            preSubductionFelsicMass > 0.0 ? std::clamp(recycledFelsicMass / preSubductionFelsicMass, 0.0, 0.95) : 0.0;
        const double recycledEnergy = (recycledToMantleMass + recycledFelsicMass) * crustSpecificEnergy;

        delta.basaltMassDeltaKilograms -= totalSubductedBasalt;
        delta.felsicMassDeltaKilograms -= recycledFelsicMass;
        delta.mantleMassDeltaKilograms += recycledToMantleMass + recycledFelsicMass;
        delta.crustEnergyDeltaJoules -= recycledEnergy;
        delta.mantleEnergyDeltaJoules += recycledEnergy;
        workspace.cellSubductionFelsicRecycleFraction[cellIndex] = felsicRecycleFraction;
        workspace.cellSurfaceRecycleFraction[cellIndex] =
            std::clamp((totalSubductedBasalt + recycledFelsicMass) / std::max(preSubductionCrustMass, 1.0), 0.0, 1.0);
        workspace.cellArcFelsicMass[cellIndex] = arcFelsicMass;
        workspace.cellCrustSpecificEnergy[cellIndex] = crustSpecificEnergy;
        delta.activityMask |= CrustalDifferentiationWorkspace::activitySubductionBit;
        delta.basaltRecycledMassKilograms = recycledToMantleMass;
        delta.arcFelsicMassKilograms = arcFelsicMass;
        delta.slabLoadKilogramsPerSquareMeter = slabLoad;
        delta.hasSubductionOrDelamination = true;
    }
}

} // namespace derivean::simulation::columnTectonics::detail
