// Cohesive P0-2 impact damage decoupling and P0-3 physical crater retirement core tests (~425 lines): verifies optical
// breccia isolation from tectonic plasticDamage, full tectonic degradation to < 5 m retirement, subduction and
// seafloor-spreading erasure, Solomon (1982) thermal/viscous relaxation, and chronological impact overprinting.
#pragma once

#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterProfile.hpp"
#include "crustal-impacts/fn/EvolveCrustalImpacts.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::test {

// Verifies P0-2 (decoupling shallow optical impact breccia from full-lithosphere tectonic plasticDamage) and P0-3
// (complete crater retirement to < 5 m without 0.218 floor, subduction/seafloor-spreading erasure, Solomon 1982
// thermal/viscous relaxation, and chronological impact overprinting).
inline void checkImpactDamageDecouplingAndPhysicalCraterRetirement(int& failures) {
    using namespace derivean::simulation::crustalImpacts;

    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
    if (!hierarchy || hierarchy->gridsByLevel.empty()) {
        requireSimulationCondition(failures, false, "Impact retirement check acquires L=4 Voronoi sphere grid");
        return;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    constexpr double planetRadiusMeters = 6.371e6;
    const double oneMillionYearsSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    const auto bolideSpeciesCatalog = resolveBolideSpeciesCatalog(thermodynamics::defaultComponentLaws());

    const std::vector<float> coldSkinTemperature(cellCount, 300.0F);
    const std::vector<double> solidusTemperature(cellCount, 1370.0);
    const std::vector<double> liquidusTemperature(cellCount, 1650.0);
    const std::vector<double> surfaceGravity(cellCount, earthReferenceSurfaceGravityMetersPerSecondSquared);
    const std::vector<double> rockDensity(cellCount, 2950.0);
    const std::vector<double> specificHeat(cellCount, 1200.0);
    const std::vector<double> latentHeat(cellCount, 4.5e5);
    const std::vector<double> rockCohesion(cellCount, 2.0e7);
    const std::vector<double> zeroFluidMobility(cellCount, 0.0);
    const std::vector<float> zeroVelocity(cellCount, 0.0F);
    const std::vector<float> zeroStrainRate(cellCount, 0.0F);
    const std::vector<float> zeroPlasticDamage(cellCount, 0.0F);
    const std::vector<float> zeroFluidDeposit(cellCount, 0.0F);

    const auto makeBaseInputs = [&](double stepDurationSeconds, std::span<const double> lithosphereMeters) {
        return CrustalImpactEvolutionInputs{
            .planetRadiusMeters = planetRadiusMeters,
            .stepDurationSeconds = stepDurationSeconds,
            .escapeVelocityMetersPerSecond = 11186.0,
            .bolideSpeciesCatalog = bolideSpeciesCatalog,
            .surfaceSkinTemperatureKelvin = coldSkinTemperature,
            .structuralCrustSolidusTemperatureKelvin = solidusTemperature,
            .structuralCrustLiquidusTemperatureKelvin = liquidusTemperature,
            .surfaceGravityMetersPerSecondSquared = surfaceGravity,
            .targetRockDensityKilogramsPerCubicMeter = rockDensity,
            .targetSpecificHeatJoulesPerKilogramKelvin = specificHeat,
            .targetLatentHeatJoulesPerKilogram = latentHeat,
            .targetCohesionPascals = rockCohesion,
            .lithosphereThicknessMeters = lithosphereMeters,
            .surfaceFluidMobilityFactors = zeroFluidMobility,
            .plateVelocityEastMetersPerSecond = zeroVelocity,
            .plateVelocityNorthMetersPerSecond = zeroVelocity,
            .strainRateInvariantPerSecond = zeroStrainRate,
            .plasticDamage = zeroPlasticDamage,
            .stepDepositedSurfaceFluidThicknessMeters = zeroFluidDeposit,
            .enableBackgroundBolideFlux = false,
        };
    };

    const auto makeManualCrater = [&](std::uint32_t cellIndex, double diameterMeters) {
        const auto dimensions =
            computeVolumeConservingCraterDimensions(diameterMeters, earthReferenceSurfaceGravityMetersPerSecondSquared);
        const auto& direction = surfaceGrid.cellDirections[cellIndex];
        return ImpactCraterRecord{
            .centerDirectionX = static_cast<float>(direction.coordinateX),
            .centerDirectionY = static_cast<float>(direction.coordinateY),
            .centerDirectionZ = static_cast<float>(direction.coordinateZ),
            .rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters),
            .excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters),
            .rimHeightMeters = static_cast<float>(dimensions.rimHeightMeters),
            .centralUpliftHeightMeters = static_cast<float>(dimensions.centralUpliftHeightMeters),
            .burialFillMeters = 0.0F,
            .degradationFraction = 0.0F,
            .complexityBlend = static_cast<float>(dimensions.complexityBlend),
            .hostCellIndex = cellIndex,
            .historyEventIdentifier = static_cast<std::uint64_t>(cellIndex + 101U),
        };
    };

    const auto makeVerticalChondriticBolide = [&](double impactTimeSeconds, const core::Vector3Double& direction,
                                                  double diameterMeters, double speedMetersPerSecond) {
        const double radiusMeters = 0.5 * diameterMeters;
        const double density = bolideSpeciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter;
        const double massKilograms =
            (4.0 / 3.0) * 3.14159265358979323846 * radiusMeters * radiusMeters * radiusMeters * density;
        return PhysicalBolideImpactEvent{
            .impactTimeSeconds = impactTimeSeconds,
            .impactDirectionUnit = direction,
            .projectileMassKilograms = massKilograms,
            .projectileDensityKilogramsPerCubicMeter = density,
            .projectileSpeciesKey = bolideSpeciesCatalog.silicateChondriticSpeciesKey,
            .impactSpeedMetersPerSecond = speedMetersPerSecond,
            .impactAngleRadians = 1.5707963267948966,
            .impactAzimuthRadians = 0.0,
            .kineticEnergyJoules = 0.5 * massKilograms * speedMetersPerSecond * speedMetersPerSecond,
        };
    };

    // 1. P0-2: A ~150 km baked crater (< 250 km O'Neill gate) writes exact 0.0 to tectonic plasticDamage, whereas an
    //    O'Neill mega-impact (D >= 250 km && D >= 3.5 * H_lith) writes cavity-centered tectonic plasticDamage.
    //    Use L=6 (~112 km spacing) so a ~150 km crater spans multiple Voronoi cells rather than cancelling inside one
    //    coarse L=4 cell.
    {
        const auto fineHierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(6U);
        requireSimulationCondition(failures, fineHierarchy && !fineHierarchy->gridsByLevel.empty(),
                                   "P0-2 check acquires L=6 Voronoi sphere grid");
        if (!fineHierarchy || fineHierarchy->gridsByLevel.empty()) {
            return;
        }
        const auto& fineGrid = *fineHierarchy->gridsByLevel.back();
        const std::uint32_t fineCellCount = fineGrid.totalCellCount;
        const std::vector<float> fineSkin(fineCellCount, 300.0F);
        const std::vector<double> fineSolidus(fineCellCount, 1370.0);
        const std::vector<double> fineLiquidus(fineCellCount, 1650.0);
        const std::vector<double> fineGravity(fineCellCount, earthReferenceSurfaceGravityMetersPerSecondSquared);
        const std::vector<double> fineDensity(fineCellCount, 2950.0);
        const std::vector<double> fineSpecificHeat(fineCellCount, 1200.0);
        const std::vector<double> fineLatentHeat(fineCellCount, 4.5e5);
        const std::vector<double> fineCohesion(fineCellCount, 2.0e7);
        const std::vector<double> fineLithosphere(fineCellCount, 50000.0);
        const std::vector<double> fineMobility(fineCellCount, 0.0);
        const std::vector<float> fineZeros(fineCellCount, 0.0F);
        const core::Vector3Double targetDirection = fineGrid.cellDirections[0U];
        const LocalImpactTargetProperties targetProperties{
            .surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared,
            .escapeVelocityMetersPerSecond = 11186.0,
            .planetRadiusMeters = planetRadiusMeters,
            .targetDensityKilogramsPerCubicMeter = 2950.0,
            .surfaceSkinTemperatureKelvin = 300.0,
            .structuralSolidusTemperatureKelvin = 1370.0,
            .structuralLiquidusTemperatureKelvin = 1650.0,
            .targetSpecificHeatJoulesPerKilogramKelvin = 1200.0,
            .targetLatentHeatJoulesPerKilogram = 4.5e5,
            .targetCohesionPascals = 2.0e7,
            .localPlasticDamage = 0.0,
            .lithosphereThicknessMeters = 50000.0,
            .surfaceFluidMobilityFactor = 0.0,
        };
        const PhysicalBolideImpactEvent subGateBolide =
            makeVerticalChondriticBolide(1.0, targetDirection, 9000.0, 20000.0);
        const auto subGateResponse = computeBolideImpactResponse(subGateBolide, targetProperties);

        ImpactCraterCatalog subGateCatalog{};
        subGateCatalog.bombardmentSeed = 0x1111222233334444ULL;
        subGateCatalog.referenceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared;
        CrustalImpactEvolutionInputs subGateInputs{
            .planetRadiusMeters = planetRadiusMeters,
            .stepDurationSeconds = oneMillionYearsSeconds,
            .escapeVelocityMetersPerSecond = 11186.0,
            .bolideSpeciesCatalog = bolideSpeciesCatalog,
            .surfaceSkinTemperatureKelvin = fineSkin,
            .structuralCrustSolidusTemperatureKelvin = fineSolidus,
            .structuralCrustLiquidusTemperatureKelvin = fineLiquidus,
            .surfaceGravityMetersPerSecondSquared = fineGravity,
            .targetRockDensityKilogramsPerCubicMeter = fineDensity,
            .targetSpecificHeatJoulesPerKilogramKelvin = fineSpecificHeat,
            .targetLatentHeatJoulesPerKilogram = fineLatentHeat,
            .targetCohesionPascals = fineCohesion,
            .lithosphereThicknessMeters = fineLithosphere,
            .surfaceFluidMobilityFactors = fineMobility,
            .plateVelocityEastMetersPerSecond = fineZeros,
            .plateVelocityNorthMetersPerSecond = fineZeros,
            .strainRateInvariantPerSecond = fineZeros,
            .plasticDamage = fineZeros,
            .stepDepositedSurfaceFluidThicknessMeters = fineZeros,
            .explicitInjectedBolides = std::span<const PhysicalBolideImpactEvent>(&subGateBolide, 1U),
            .enableBackgroundBolideFlux = false,
            .bakedResolutionDiameterFactor = 1.0,
        };
        CrustalImpactSurfaceFeedback subGateFeedback{};
        const auto subGateSummary = evolveCrustalImpacts(fineGrid, subGateInputs, subGateCatalog, &subGateFeedback);
        const double maximumSubGatePlasticDamage =
            subGateFeedback.cellPlasticDamageBoost.empty()
                ? 0.0
                : static_cast<double>(*std::ranges::max_element(subGateFeedback.cellPlasticDamageBoost));
        const double maximumSubGateBakedRelief =
            subGateCatalog.cellBakedImpactReliefMeters.empty()
                ? 0.0
                : std::abs(static_cast<double>(*std::ranges::min_element(subGateCatalog.cellBakedImpactReliefMeters)));

        requireSimulationCondition(
            failures,
            subGateResponse.finalRimDiameterMeters > 110000.0 &&
                subGateResponse.finalRimDiameterMeters < giantImpactPlateCrackingMinimumDiameterMeters &&
                !subGateResponse.triggersLithosphericPlateCracking && subGateSummary.newlyBakedBasinCount == 1U &&
                maximumSubGateBakedRelief > 50.0 && maximumSubGatePlasticDamage == 0.0,
            "P0-2: ~150 km baked crater (< 250 km O'Neill gate) bakes topography while writing exact 0.0 to "
            "lithospheric plasticDamage");

        const PhysicalBolideImpactEvent megaImpactBolide =
            makeVerticalChondriticBolide(1.0, targetDirection, 24000.0, 22000.0);
        const auto megaImpactResponse = computeBolideImpactResponse(megaImpactBolide, targetProperties);

        ImpactCraterCatalog megaCatalog{};
        megaCatalog.bombardmentSeed = 0x2222333344445555ULL;
        megaCatalog.referenceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared;
        CrustalImpactEvolutionInputs megaInputs = subGateInputs;
        megaInputs.explicitInjectedBolides = std::span<const PhysicalBolideImpactEvent>(&megaImpactBolide, 1U);
        CrustalImpactSurfaceFeedback megaFeedback{};
        static_cast<void>(evolveCrustalImpacts(fineGrid, megaInputs, megaCatalog, &megaFeedback));

        const double centerDamage = megaFeedback.cellPlasticDamageBoost.empty()
                                        ? 0.0
                                        : static_cast<double>(megaFeedback.cellPlasticDamageBoost[0U]);
        const double rimTargetDistance = 0.5 * megaImpactResponse.finalRimDiameterMeters;
        double outerDamageSum = 0.0;
        std::uint32_t outerDamageCount = 0U;
        for (std::uint32_t cellIndex = 1U; cellIndex < fineCellCount; ++cellIndex) {
            const double arcMeters =
                planetRadiusMeters *
                std::acos(std::clamp(core::computeDotProduct(fineGrid.cellDirections[cellIndex], targetDirection), -1.0,
                                     1.0));
            if (arcMeters >= 1.5 * rimTargetDistance && arcMeters <= 2.5 * rimTargetDistance) {
                outerDamageSum += static_cast<double>(megaFeedback.cellPlasticDamageBoost[cellIndex]);
                ++outerDamageCount;
            }
        }
        const double meanOuterDamage =
            outerDamageCount > 0U ? (outerDamageSum / static_cast<double>(outerDamageCount)) : 0.0;

        requireSimulationCondition(
            failures,
            megaImpactResponse.triggersLithosphericPlateCracking &&
                megaImpactResponse.lithosphericPenetrationRatio >= 1.0 && centerDamage > 0.6 &&
                centerDamage > meanOuterDamage,
            "P0-2: O'Neill mega-impact (>= 250 km && >= 3.5*H_lith) writes strong cavity-centered plasticDamage");
    }

    // 2. P0-3a: Full tectonic degradation retires craters to < 5.0 m (no permanent 0.218 floor).
    {
        ImpactCraterRecord fullyDegraded = makeManualCrater(0U, 30000.0);
        fullyDegraded.degradationFraction = 1.0F;
        const double fullyDegradedRelief =
            std::abs(evaluateImpactCraterProfile(fullyDegraded, 0.0).elevationDeltaMeters) +
            std::abs(evaluateImpactCraterProfile(fullyDegraded, static_cast<double>(fullyDegraded.rimRadiusMeters))
                         .elevationDeltaMeters);

        ImpactCraterCatalog degradedCatalog{};
        degradedCatalog.bombardmentSeed = 0x3333444455556666ULL;
        degradedCatalog.referenceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared;
        static_cast<void>(degradedCatalog.macroCraters.append(makeManualCrater(0U, 30000.0)));
        const std::vector<float> highStrainRate(cellCount, 2.0e-14F);
        const std::vector<float> highDamage(cellCount, 0.90F);
        CrustalImpactEvolutionInputs tectonicInputs = makeBaseInputs(20.0 * oneMillionYearsSeconds, {});
        tectonicInputs.strainRateInvariantPerSecond = highStrainRate;
        tectonicInputs.plasticDamage = highDamage;
        static_cast<void>(evolveCrustalImpacts(surfaceGrid, tectonicInputs, degradedCatalog));

        requireSimulationCondition(
            failures, fullyDegradedRelief == 0.0 && degradedCatalog.macroCraters.empty(),
            "P0-3: Tectonic degradation removes the 0.218 permanent floor and retires craters below 5 m relief");
    }

    // 3. P0-3b / CEB-27: Cumulative dt-independent subduction & seafloor-spreading resurfacing survival (no hardcoded
    //    0.05 / 0.15 per-step erasure cliffs: partial resurfacing smoothly degrades relief, 1 x 10 Myr matches
    //    10 x 1 Myr identically for constant resurfacing rate, full resurfacing retires, and untouched control
    //    survives).
    {
        ImpactCraterCatalog resurfacedCatalog{};
        resurfacedCatalog.bombardmentSeed = 0x4444555566667777ULL;
        resurfacedCatalog.referenceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared;
        static_cast<void>(resurfacedCatalog.macroCraters.append(makeManualCrater(0U, 25000.0)));
        static_cast<void>(resurfacedCatalog.macroCraters.append(makeManualCrater(10U, 25000.0)));
        static_cast<void>(resurfacedCatalog.macroCraters.append(makeManualCrater(15U, 25000.0)));
        static_cast<void>(resurfacedCatalog.macroCraters.append(makeManualCrater(20U, 25000.0)));

        std::vector<float> subductedFraction(cellCount, 0.0F);
        std::vector<float> seafloorCreationFraction(cellCount, 0.0F);
        subductedFraction[0U] = 0.08F;
        seafloorCreationFraction[10U] = 0.20F;
        subductedFraction[15U] = 1.0F;

        CrustalImpactEvolutionInputs resurfaceInputs = makeBaseInputs(oneMillionYearsSeconds, {});
        resurfaceInputs.stepSubductedCrustFraction = subductedFraction;
        resurfaceInputs.stepSeafloorCreationFraction = seafloorCreationFraction;
        static_cast<void>(evolveCrustalImpacts(surfaceGrid, resurfaceInputs, resurfacedCatalog));

        bool partialSubductionMatched = false;
        bool partialSeafloorMatched = false;
        bool fullSubductionRetired = true;
        bool controlUntouched = false;
        for (std::size_t index = 0U; index < resurfacedCatalog.macroCraters.size(); ++index) {
            const auto& crater = resurfacedCatalog.macroCraters[index];
            if (crater.historyEventIdentifier == 101ULL) {
                partialSubductionMatched = std::abs(static_cast<double>(crater.degradationFraction) - 0.08) < 1.0e-5;
            } else if (crater.historyEventIdentifier == 111ULL) {
                partialSeafloorMatched = std::abs(static_cast<double>(crater.degradationFraction) - 0.20) < 1.0e-5;
            } else if (crater.historyEventIdentifier == 116ULL) {
                fullSubductionRetired = false;
            } else if (crater.historyEventIdentifier == 121ULL) {
                controlUntouched = crater.degradationFraction == 0.0F;
            }
        }

        // Exact dt-invariance for constant resurfacing rate r = 0.15 / Myr over 10 Myr: 1 x 10 Myr == 10 x 1 Myr.
        constexpr double constantRatePerMegayear = 0.15;
        ImpactCraterCatalog singleTenMegayearCatalog{};
        singleTenMegayearCatalog.bombardmentSeed = 0x4444555566667778ULL;
        singleTenMegayearCatalog.referenceGravityMetersPerSecondSquared =
            earthReferenceSurfaceGravityMetersPerSecondSquared;
        static_cast<void>(singleTenMegayearCatalog.macroCraters.append(makeManualCrater(5U, 25000.0)));
        std::vector<float> singleStepResurface(cellCount, 0.0F);
        singleStepResurface[5U] = static_cast<float>(-std::expm1(-constantRatePerMegayear * 10.0));
        CrustalImpactEvolutionInputs singleTenInputs = makeBaseInputs(10.0 * oneMillionYearsSeconds, {});
        singleTenInputs.stepSubductedCrustFraction = singleStepResurface;
        static_cast<void>(evolveCrustalImpacts(surfaceGrid, singleTenInputs, singleTenMegayearCatalog));

        ImpactCraterCatalog tenOneMegayearCatalog{};
        tenOneMegayearCatalog.bombardmentSeed = 0x4444555566667778ULL;
        tenOneMegayearCatalog.referenceGravityMetersPerSecondSquared =
            earthReferenceSurfaceGravityMetersPerSecondSquared;
        static_cast<void>(tenOneMegayearCatalog.macroCraters.append(makeManualCrater(5U, 25000.0)));
        std::vector<float> oneMegayearResurface(cellCount, 0.0F);
        oneMegayearResurface[5U] = static_cast<float>(-std::expm1(-constantRatePerMegayear * 1.0));
        CrustalImpactEvolutionInputs oneStepInputs = makeBaseInputs(oneMillionYearsSeconds, {});
        oneStepInputs.stepSubductedCrustFraction = oneMegayearResurface;
        for (int step = 0; step < 10; ++step) {
            static_cast<void>(evolveCrustalImpacts(surfaceGrid, oneStepInputs, tenOneMegayearCatalog));
        }

        const double expectedTenMegayearDegradation = -std::expm1(-constantRatePerMegayear * 10.0);
        const bool resurfacingDtInvariant =
            singleTenMegayearCatalog.macroCraters.size() == 1U && tenOneMegayearCatalog.macroCraters.size() == 1U &&
            std::abs(static_cast<double>(singleTenMegayearCatalog.macroCraters[0U].degradationFraction) -
                     expectedTenMegayearDegradation) < 1.0e-5 &&
            std::abs(static_cast<double>(singleTenMegayearCatalog.macroCraters[0U].degradationFraction) -
                     static_cast<double>(tenOneMegayearCatalog.macroCraters[0U].degradationFraction)) < 1.0e-5;

        requireSimulationCondition(
            failures,
            partialSubductionMatched && partialSeafloorMatched && fullSubductionRetired && controlUntouched &&
                resurfacingDtInvariant,
            "P0-3 / CEB-27: Cumulative resurfacing smoothly degrades craters without per-step cliffs, matches 1x10Myr "
            "== 10x1Myr, retires at 100% replacement, and preserves untouched control");
    }

    // 4. P0-3c: Solomon et al. (1982) viscous relaxation erases hot-lid craters much faster than cold-lid craton
    //    craters, and relaxes large basins faster than small craters on the same hot lithosphere.
    {
        ImpactCraterCatalog relaxationCatalog{};
        relaxationCatalog.bombardmentSeed = 0x5555666677778888ULL;
        relaxationCatalog.referenceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared;
        static_cast<void>(relaxationCatalog.macroCraters.append(makeManualCrater(0U, 120000.0)));
        static_cast<void>(relaxationCatalog.macroCraters.append(makeManualCrater(10U, 15000.0)));
        static_cast<void>(relaxationCatalog.macroCraters.append(makeManualCrater(20U, 120000.0)));

        std::vector<double> varyingLithosphere(cellCount, 12000.0);
        varyingLithosphere[20U] = 100000.0;

        CrustalImpactEvolutionInputs relaxationInputs =
            makeBaseInputs(5.0 * oneMillionYearsSeconds, varyingLithosphere);
        static_cast<void>(evolveCrustalImpacts(surfaceGrid, relaxationInputs, relaxationCatalog));

        bool largeHotFound = false;
        double largeHotDegradation = 1.0;
        bool smallHotFound = false;
        double smallHotDegradation = 1.0;
        bool largeColdFound = false;
        double largeColdDegradation = 1.0;
        for (std::size_t index = 0U; index < relaxationCatalog.macroCraters.size(); ++index) {
            const auto& crater = relaxationCatalog.macroCraters[index];
            if (crater.historyEventIdentifier == 101ULL) {
                largeHotFound = true;
                largeHotDegradation = static_cast<double>(crater.degradationFraction);
            } else if (crater.historyEventIdentifier == 111ULL) {
                smallHotFound = true;
                smallHotDegradation = static_cast<double>(crater.degradationFraction);
            } else if (crater.historyEventIdentifier == 121ULL) {
                largeColdFound = true;
                largeColdDegradation = static_cast<double>(crater.degradationFraction);
            }
        }
        const bool hotLargeFasterThanHotSmall =
            !largeHotFound || (smallHotFound && largeHotDegradation > smallHotDegradation + 0.10);
        const bool coldCratonPreserved = largeColdFound && largeColdDegradation < 0.05 &&
                                         (!largeHotFound || largeHotDegradation > largeColdDegradation + 0.30);
        requireSimulationCondition(failures, hotLargeFasterThanHotSmall && coldCratonPreserved,
                                   "P0-3: Solomon (1982) viscous relaxation erases hot-lid large basins rapidly while "
                                   "preserving cold cratons");
    }

    // 5. P0-3d: Impact overprinting retires older smaller craters located inside a newer larger crater's rim.
    {
        ImpactCraterCatalog overprintCatalog{};
        overprintCatalog.bombardmentSeed = 0x6666777788889999ULL;
        overprintCatalog.referenceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared;
        static_cast<void>(overprintCatalog.macroCraters.append(makeManualCrater(0U, 20000.0)));

        const PhysicalBolideImpactEvent overprintingBolide =
            makeVerticalChondriticBolide(10.0, surfaceGrid.cellDirections[0U], 6000.0, 20000.0);
        CrustalImpactEvolutionInputs overprintInputs = makeBaseInputs(oneMillionYearsSeconds, {});
        overprintInputs.explicitInjectedBolides = std::span<const PhysicalBolideImpactEvent>(&overprintingBolide, 1U);
        overprintInputs.bakedResolutionDiameterFactor = 10.0; // Keep new ~100 km crater in macroCraters
        static_cast<void>(evolveCrustalImpacts(surfaceGrid, overprintInputs, overprintCatalog));

        const bool smallerCraterOverprinted = overprintCatalog.macroCraters.size() == 1U &&
                                              overprintCatalog.macroCraters[0U].historyEventIdentifier != 101ULL &&
                                              overprintCatalog.macroCraters[0U].rimRadiusMeters > 20000.0F;
        requireSimulationCondition(
            failures, smallerCraterOverprinted,
            "P0-3: Chronological impact overprinting retires older smaller craters inside a newer larger crater rim");
    }
}

} // namespace derivean::simulation::test
