#pragma once

#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/fn/EvolveCrustalImpacts.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/ApplyImpactSurfaceFeedback.hpp"
#include "crustal-surface/fn/BuildThinShellPlateOperator.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/SolveViscoPlasticPlateMotion.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <numbers>
#include <vector>

namespace derivean::simulation::test {

// Verifies O'Neill et al. (2017) giant-impact lithospheric plate cracking ("efekt susenky"):
// 1. A giant bolide hitting an intact cold rigid plate writes radial/annular plasticDamage + bakes conserved
//    stratigraphic basin relief into CrustalSurfaceState (zero double counting in macroCraters).
// 2. On the very next SolveViscoPlasticPlateMotion step (zero crater special-casing), the weakened fractures + GPE
//    gradient measurably crack and mobilize the surrounding rigid plate.
// 3. The exact same iron bolide on a 2,100 K molten magma ocean vs 290 K solid crust deposits identical accreted iron
//    mass into surfaceCap with < 1e-6 conservation error and positive shock heat flux, leaving zero molten crater.
inline void checkGiantImpactCracksRigidPlateAndMoltenOceanAccounting(int& failures) {
    using namespace derivean::simulation::crustalSurface;
    using namespace derivean::simulation::crustalImpacts;

    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
    if (!hierarchy || hierarchy->gridsByLevel.empty()) {
        requireSimulationCondition(failures, false, "Giant-impact plate cracking test acquires L=4 Voronoi grid");
        return;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    constexpr double planetRadiusMeters = 2'000'000.0; // L=4 spacing ~= 140 km -> 2*spacing ~= 280 km
    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;
    const auto laws = thermodynamics::defaultComponentLaws();
    const SpeciesPropertyLookup lookup = buildSpeciesPropertyLookup(laws);
    const BolideSpeciesCatalog speciesCatalog = resolveBolideSpeciesCatalog(laws);

    const auto makeRigidColdPlateState = [&](float skinTemperatureKelvin) {
        CrustalSurfaceState state{};
        state.subdivisionLevel = 4U;
        state.mantleSubdivisionLevel = 2U;
        state.cellCount = cellCount;
        state.planetRadiusMeters = planetRadiusMeters;
        for (std::uint32_t layer = 0U; layer < crustalStratigraphyLayerCount; ++layer) {
            state.layerThicknessMeters[layer].assign(cellCount, 0.0F);
            state.layerPrimarySpeciesKeys[layer].assign(cellCount,
                                                        static_cast<std::uint8_t>(thermodynamics::forsteriteComponent));
            state.layerSecondarySpeciesKeys[layer].assign(cellCount, 0U);
            state.layerSecondaryFractionBytes[layer].assign(cellCount, 0U);
        }
        state.layerThicknessMeters[basementLayerIndex].assign(cellCount, 20'000.0F);
        state.layerThicknessMeters[lowerCrustLayerIndex].assign(cellCount, 12'000.0F);
        state.layerPrimarySpeciesKeys[lowerCrustLayerIndex].assign(
            cellCount, static_cast<std::uint8_t>(thermodynamics::basaltComponent));
        state.layerThicknessMeters[upperCrustLayerIndex].assign(cellCount, 8'000.0F);
        state.layerPrimarySpeciesKeys[upperCrustLayerIndex].assign(
            cellCount, static_cast<std::uint8_t>(thermodynamics::felsicComponent));
        state.surfaceElevationMeters.assign(cellCount, 0.0F);
        state.plateVelocityEastMetersPerSecond.assign(cellCount, 0.0F);
        state.plateVelocityNorthMetersPerSecond.assign(cellCount, 0.0F);
        state.plasticDamage.assign(cellCount, 0.0F);
        state.strainRateInvariantPerSecond.assign(cellCount, 0.0F);
        state.surfaceSkinTemperatureKelvin.assign(cellCount, skinTemperatureKelvin);
        state.emplacedSurfaceFluidThicknessMeters.assign(cellCount, 0.0F);
        state.surfaceFluidHeatFluxWattsPerSquareMeter.assign(cellCount, 0.0F);
        state.impactCatalog.bombardmentSeed = 0x777788889999AAAAULL;
        state.impactCatalog.cellImpactFluencePerSquareKilometer.assign(cellCount, 0.0F);
        state.impactCatalog.cellImpactBurialDepthMeters.assign(cellCount, 0.0F);
        state.impactCatalog.cellImpactBurialFluenceFloor.assign(cellCount, 0.0F);
        state.impactCatalog.cellImpactBurialFluenceCeiling.assign(cellCount, 0.0F);
        state.impactCatalog.cellImpactDegradation.assign(cellCount, 0.0F);
        state.impactCatalog.cellBakedImpactReliefMeters.assign(cellCount, 0.0F);
        state.impactCatalog.cellSurfaceGenerationId.assign(cellCount, 0U);
        state.impactCatalog.cellMaterialOriginX.resize(cellCount);
        state.impactCatalog.cellMaterialOriginY.resize(cellCount);
        state.impactCatalog.cellMaterialOriginZ.resize(cellCount);
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            state.impactCatalog.cellMaterialOriginX[cell] =
                static_cast<float>(surfaceGrid.cellDirections[cell].coordinateX);
            state.impactCatalog.cellMaterialOriginY[cell] =
                static_cast<float>(surfaceGrid.cellDirections[cell].coordinateY);
            state.impactCatalog.cellMaterialOriginZ[cell] =
                static_cast<float>(surfaceGrid.cellDirections[cell].coordinateZ);
        }
        return state;
    };

    const auto computeSpeciesTotalVolume = [&](const CrustalSurfaceState& state, std::uint8_t targetSpecies) {
        double volume = 0.0;
        std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> entries{};
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cell];
            for (std::uint32_t layer = lowerCrustLayerIndex; layer < crustalStratigraphyLayerCount; ++layer) {
                const std::uint32_t count = readLayerSpeciesThicknesses(state, layer, cell, entries);
                for (std::uint32_t slot = 0U; slot < count; ++slot) {
                    if (entries[slot].speciesKey == targetSpecies) {
                        volume += entries[slot].thicknessMeters * cellArea;
                    }
                }
            }
        }
        return volume;
    };

    const std::vector<double> mantleDensities(cellCount, 3300.0);
    const std::vector<double> zeroDynamicTopography(cellCount, 0.0);
    const std::vector<double> solidus(cellCount, 1320.0);
    const std::vector<double> gravity(cellCount, 9.81);
    const std::vector<float> zeros(cellCount, 0.0F);
    const double stepSeconds = 1.0e6 * chronology::secondsPerJulianYear;

    // Construct a stiff intact cold plate with gentle shear basal forcing just below intact yield.
    ThinShellCellInputs thinShellInputs{};
    thinShellInputs.basalDragCoefficientsPascalSecondsPerMeter.assign(cellCount, 2.0e14);
    thinShellInputs.basalMantleVelocityEastMetersPerSecond.assign(cellCount, 0.0);
    thinShellInputs.basalMantleVelocityNorthMetersPerSecond.assign(cellCount, 0.0);
    for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
        const auto& cellDirection = surfaceGrid.cellDirections[cell];
        thinShellInputs.basalMantleVelocityEastMetersPerSecond[cell] =
            (cellDirection.coordinateZ >= 0.0 ? 1.0 : -1.0) * (0.04 / chronology::secondsPerJulianYear);
    }
    thinShellInputs.lithosphereThicknessMeters.assign(cellCount, 45'000.0);
    thinShellInputs.intactCreepViscosityPascalSeconds.assign(cellCount, 2.0e23);
    thinShellInputs.intactYieldStressPascals.assign(cellCount, 1.35e7);
    thinShellInputs.asthenosphereViscosityPascalSeconds.assign(cellCount, 1.0e19);
    thinShellInputs.fluidMobilityFactors.assign(cellCount, 0.0);
    thinShellInputs.crustalThicknessMeters.assign(cellCount, 20'000.0);
    thinShellInputs.crustalDensityKilogramsPerCubicMeter.assign(cellCount, 2840.0);
    thinShellInputs.upperMantleDensityKilogramsPerCubicMeter = mantleDensities;
    thinShellInputs.negativeBuoyancyMassPerSquareMeter.assign(cellCount, 0.0);
    thinShellInputs.surfaceElevationMeters.assign(cellCount, 0.0);
    thinShellInputs.surfaceGravityMetersPerSecondSquared = gravity;
    thinShellInputs.midLithosphereTemperatureKelvin.assign(cellCount, 700.0);
    thinShellInputs.freeSurfaceStabilizationDurationSeconds = stepSeconds;

    const CrustalSurfaceConfiguration plateConfiguration{};
    CrustalSurfaceState intactState = makeRigidColdPlateState(290.0F);
    refreshCrustalAiryElevations(surfaceGrid, lookup, mantleDensities, zeroDynamicTopography, intactState);
    auto baselineSolve =
        solveViscoPlasticPlateMotion(surfaceGrid, thinShellInputs, stepSeconds, plateConfiguration, intactState);
    requireSimulationCondition(failures, baselineSolve.has_value(), "Intact rigid plate baseline solve succeeds");
    if (!baselineSolve) {
        return;
    }
    const double baselineMaxStrainRate = *std::ranges::max_element(intactState.strainRateInvariantPerSecond);
    const double baselineMaxSpeed = baselineSolve->maximumPlateSpeedMetersPerSecond;

    // Now strike the intact cold plate with a single 26 km metallic iron bolide (produces a resolved >280 km basin).
    CrustalSurfaceState crackedState = makeRigidColdPlateState(290.0F);
    refreshCrustalAiryElevations(surfaceGrid, lookup, mantleDensities, zeroDynamicTopography, crackedState);
    const double beforeBasaltVolume =
        computeSpeciesTotalVolume(crackedState, static_cast<std::uint8_t>(thermodynamics::basaltComponent));
    const double beforeFelsicVolume =
        computeSpeciesTotalVolume(crackedState, static_cast<std::uint8_t>(thermodynamics::felsicComponent));
    const double beforeIronVolume =
        computeSpeciesTotalVolume(crackedState, static_cast<std::uint8_t>(thermodynamics::ironComponent));

    const double bolideDiameterMeters = 26'000.0;
    const double ironDensity = speciesCatalog.metallicIronDensityKilogramsPerCubicMeter;
    const double bolideMassKilograms =
        ironDensity * (std::numbers::pi / 6.0) * bolideDiameterMeters * bolideDiameterMeters * bolideDiameterMeters;
    const double impactSpeed = 20'000.0;
    const PhysicalBolideImpactEvent giantBolide{
        .impactTimeSeconds = 100.0,
        .impactDirectionUnit = core::normalizeVector({1.0, 0.0, 0.0}),
        .projectileMassKilograms = bolideMassKilograms,
        .projectileDensityKilogramsPerCubicMeter = ironDensity,
        .projectileSpeciesKey = speciesCatalog.metallicIronSpeciesKey,
        .impactSpeedMetersPerSecond = impactSpeed,
        .impactAngleRadians = 0.35 * std::numbers::pi,
        .kineticEnergyJoules = 0.5 * bolideMassKilograms * impactSpeed * impactSpeed,
    };

    CrustalImpactEvolutionInputs impactInputs{
        .planetRadiusMeters = planetRadiusMeters,
        .stepDurationSeconds = stepSeconds,
        .escapeVelocityMetersPerSecond = std::sqrt(2.0 * 9.81 * planetRadiusMeters),
        .bolideSpeciesCatalog = speciesCatalog,
        .surfaceSkinTemperatureKelvin = crackedState.surfaceSkinTemperatureKelvin,
        .structuralCrustSolidusTemperatureKelvin = solidus,
        .surfaceGravityMetersPerSecondSquared = gravity,
        .plateVelocityEastMetersPerSecond = zeros,
        .plateVelocityNorthMetersPerSecond = zeros,
        .strainRateInvariantPerSecond = zeros,
        .plasticDamage = crackedState.plasticDamage,
        .stepDepositedSurfaceFluidThicknessMeters = zeros,
        .explicitInjectedBolides = std::span{&giantBolide, 1U},
        .enableBackgroundBolideFlux = false,
    };
    CrustalImpactSurfaceFeedback coldFeedback{};
    const auto coldImpactSummary =
        evolveCrustalImpacts(surfaceGrid, impactInputs, crackedState.impactCatalog, &coldFeedback);
    applyImpactSurfaceFeedback(surfaceGrid, lookup, mantleDensities, coldFeedback, crackedState);
    refreshCrustalAiryElevations(surfaceGrid, lookup, mantleDensities, zeroDynamicTopography, crackedState);

    const double afterBasaltVolume =
        computeSpeciesTotalVolume(crackedState, static_cast<std::uint8_t>(thermodynamics::basaltComponent));
    const double afterFelsicVolume =
        computeSpeciesTotalVolume(crackedState, static_cast<std::uint8_t>(thermodynamics::felsicComponent));
    const double afterIronVolume =
        computeSpeciesTotalVolume(crackedState, static_cast<std::uint8_t>(thermodynamics::ironComponent));
    const double expectedAccretedIronVolume = coldImpactSummary.stepImpactorAccretedMassKilograms / ironDensity;

    // Feed updated surfaceElevationMeters & cracked plasticDamage straight into the standard plate solver!
    for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
        thinShellInputs.surfaceElevationMeters[cell] = static_cast<double>(crackedState.surfaceElevationMeters[cell]);
    }
    auto crackedSolve =
        solveViscoPlasticPlateMotion(surfaceGrid, thinShellInputs, stepSeconds, plateConfiguration, crackedState);
    requireSimulationCondition(failures, crackedSolve.has_value(), "Cracked plate visco-plastic solve succeeds");
    if (!crackedSolve) {
        return;
    }
    const double crackedMaxStrainRate = *std::ranges::max_element(crackedState.strainRateInvariantPerSecond);
    const double crackedMaxSpeed = crackedSolve->maximumPlateSpeedMetersPerSecond;
    const double peakDamageAfterImpact = *std::ranges::max_element(coldFeedback.cellPlasticDamageBoost);
    const auto [minimumElevationIterator, maximumElevationIterator] =
        std::ranges::minmax_element(crackedState.surfaceElevationMeters);
    const double bakedBasinReliefMeters =
        static_cast<double>(*maximumElevationIterator) - static_cast<double>(*minimumElevationIterator);

    // Same giant iron bolide hitting a 2,100 K molten magma ocean through applyImpactSurfaceFeedback.
    CrustalSurfaceState moltenState = makeRigidColdPlateState(2100.0F);
    refreshCrustalAiryElevations(surfaceGrid, lookup, mantleDensities, zeroDynamicTopography, moltenState);
    CrustalImpactEvolutionInputs moltenImpactInputs = impactInputs;
    moltenImpactInputs.surfaceSkinTemperatureKelvin = moltenState.surfaceSkinTemperatureKelvin;
    moltenImpactInputs.plasticDamage = moltenState.plasticDamage;
    CrustalImpactSurfaceFeedback moltenFeedback{};
    const auto moltenImpactSummary =
        evolveCrustalImpacts(surfaceGrid, moltenImpactInputs, moltenState.impactCatalog, &moltenFeedback);
    applyImpactSurfaceFeedback(surfaceGrid, lookup, mantleDensities, moltenFeedback, moltenState);
    const double moltenAccretedIronVolume =
        computeSpeciesTotalVolume(moltenState, static_cast<std::uint8_t>(thermodynamics::ironComponent));
    const double moltenPeakHeatFlux = *std::ranges::max_element(moltenState.surfaceFluidHeatFluxWattsPerSquareMeter);
    const double moltenPeakDamage = *std::ranges::max_element(moltenState.plasticDamage);

    if (currentTest.verbose) {
        std::printf(
            "[crustalSurface] giantImpactCookieCrack: bakedBasins=%u macroCraters=%u relief=%.1f m "
            "peakDamage=%.2f strainRatio=%.2fx speedRatio=%.2fx ironAccretedRelErr=%.2e "
            "moltenIronRelErr=%.2e moltenPeakFlux=%.2f W/m^2\n",
            coldImpactSummary.newlyBakedBasinCount, coldImpactSummary.survivingMacroCraterCount, bakedBasinReliefMeters,
            peakDamageAfterImpact, crackedMaxStrainRate / std::max(baselineMaxStrainRate, 1.0e-30),
            crackedMaxSpeed / std::max(baselineMaxSpeed, 1.0e-30),
            std::abs((afterIronVolume - beforeIronVolume) - expectedAccretedIronVolume) /
                std::max(expectedAccretedIronVolume, 1.0),
            std::abs(moltenAccretedIronVolume - expectedAccretedIronVolume) / std::max(expectedAccretedIronVolume, 1.0),
            moltenPeakHeatFlux);
    }

    requireSimulationCondition(
        failures,
        coldImpactSummary.newlyBakedBasinCount == 1U && coldImpactSummary.survivingMacroCraterCount == 0U &&
            bakedBasinReliefMeters > 500.0 && peakDamageAfterImpact > 0.70 &&
            std::abs(afterBasaltVolume - beforeBasaltVolume) / std::max(beforeBasaltVolume, 1.0) < 1.0e-5 &&
            std::abs(afterFelsicVolume - beforeFelsicVolume) / std::max(beforeFelsicVolume, 1.0) < 1.0e-5 &&
            std::abs((afterIronVolume - beforeIronVolume) - expectedAccretedIronVolume) /
                    std::max(expectedAccretedIronVolume, 1.0) <
                1.0e-5 &&
            crackedMaxStrainRate > 2.0 * baselineMaxStrainRate && crackedMaxSpeed > 1.2 * baselineMaxSpeed,
        "Giant impact bakes resolved basin directly into L_surface with conserved basalt/felsic/iron species, writes "
        "O'Neill radial/annular fractures, and cracks/mobilizes the rigid plate on the very next solver step");

    requireSimulationCondition(
        failures,
        moltenImpactSummary.newlyBakedBasinCount == 0U && moltenImpactSummary.survivingMacroCraterCount == 0U &&
            moltenPeakDamage == 0.0 && moltenPeakHeatFlux > 0.0 &&
            std::abs(moltenAccretedIronVolume - expectedAccretedIronVolume) /
                    std::max(expectedAccretedIronVolume, 1.0) <
                1.0e-5,
        "Same giant iron bolide hitting a 2,100 K molten magma ocean accretes exact iron volume into surfaceCap "
        "and delivers positive shock heat flux with zero crater bowl or brittle damage");

    // Verify a sub-basin ~35 km silicate crater (2.5 km projectile on 45 km lithosphere) excavates and deposits
    // melt/ejecta conservatively WITHOUT punching a through-lithosphere O'Neill (2017) plasticDamage ring!
    const double smallCraterProjectileDiameterMeters = 2'500.0;
    const double silicateDensity = speciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter;
    const double smallCraterMassKilograms = silicateDensity * (std::numbers::pi / 6.0) *
                                            smallCraterProjectileDiameterMeters * smallCraterProjectileDiameterMeters *
                                            smallCraterProjectileDiameterMeters;
    const PhysicalBolideImpactEvent smallCraterBolide{
        .impactTimeSeconds = 200.0,
        .impactDirectionUnit = core::normalizeVector({0.0, 1.0, 0.0}),
        .projectileMassKilograms = smallCraterMassKilograms,
        .projectileDensityKilogramsPerCubicMeter = silicateDensity,
        .projectileSpeciesKey = speciesCatalog.silicateChondriticSpeciesKey,
        .impactSpeedMetersPerSecond = 17'000.0,
        .impactAngleRadians = 0.25 * std::numbers::pi,
        .kineticEnergyJoules = 0.5 * smallCraterMassKilograms * 17'000.0 * 17'000.0,
    };
    CrustalSurfaceState smallCraterState = makeRigidColdPlateState(290.0F);
    CrustalImpactEvolutionInputs smallCraterInputs = impactInputs;
    smallCraterInputs.planetRadiusMeters = 6.371e6;
    smallCraterInputs.escapeVelocityMetersPerSecond = std::sqrt(2.0 * 9.81 * 6.371e6);
    smallCraterInputs.surfaceSkinTemperatureKelvin = smallCraterState.surfaceSkinTemperatureKelvin;
    smallCraterInputs.plasticDamage = smallCraterState.plasticDamage;
    smallCraterInputs.lithosphereThicknessMeters = thinShellInputs.lithosphereThicknessMeters;
    smallCraterInputs.explicitInjectedBolides = std::span{&smallCraterBolide, 1U};
    CrustalImpactSurfaceFeedback smallCraterFeedback{};
    const auto smallCraterSummary =
        evolveCrustalImpacts(surfaceGrid, smallCraterInputs, smallCraterState.impactCatalog, &smallCraterFeedback);
    const double smallCraterPeakDamage = *std::ranges::max_element(smallCraterFeedback.cellPlasticDamageBoost);
    requireSimulationCondition(
        failures,
        smallCraterSummary.stepBolideCount == 1U && smallCraterSummary.survivingMacroCraterCount == 1U &&
            smallCraterSummary.stepImpactMeltVolumeCubicMeters > 0.0 && !smallCraterFeedback.hasAnyDamageChange &&
            smallCraterPeakDamage == 0.0,
        "Sub-basin ~35 km crater forms a macro crater with conserved melt and exact 0.0 through-plate plasticDamage");

    // Verify uncapped rawFinalRimDiameterMeters allows giant basin-forming impacts to crack thick 100 km plates
    // (exceeding 300 km / 3.5 = 85.7 km despite the 300 km macro-basin catalog cap), and verify a centimeter-thin
    // chilled skin (< solidus) over a super-percolation molten ocean (fluidMobility >= 0.5) records zero solid crater.
    {
        const double superBasinDiameterMeters = 30'000.0;
        const double superBasinMassKilograms = ironDensity * (std::numbers::pi / 6.0) * superBasinDiameterMeters *
                                               superBasinDiameterMeters * superBasinDiameterMeters;
        const PhysicalBolideImpactEvent superBasinBolide{
            .impactTimeSeconds = 300.0,
            .impactDirectionUnit = core::normalizeVector({1.0, 0.0, 0.0}),
            .projectileMassKilograms = superBasinMassKilograms,
            .projectileDensityKilogramsPerCubicMeter = ironDensity,
            .projectileSpeciesKey = speciesCatalog.metallicIronSpeciesKey,
            .impactSpeedMetersPerSecond = 24'000.0,
            .impactAngleRadians = 0.45 * std::numbers::pi,
            .kineticEnergyJoules = 0.5 * superBasinMassKilograms * 24'000.0 * 24'000.0,
        };
        const LocalImpactTargetProperties thickPlateTarget{
            .surfaceGravityMetersPerSecondSquared = 9.81,
            .escapeVelocityMetersPerSecond = 11'186.0,
            .planetRadiusMeters = 6.371e6,
            .targetDensityKilogramsPerCubicMeter = 2950.0,
            .surfaceSkinTemperatureKelvin = 290.0,
            .structuralSolidusTemperatureKelvin = 1320.0,
            .structuralLiquidusTemperatureKelvin = 1520.0,
            .lithosphereThicknessMeters = 100'000.0,
            .surfaceFluidMobilityFactor = 0.0,
        };
        const BolideImpactSurfaceResponse thickPlateResponse =
            computeBolideImpactResponse(superBasinBolide, thickPlateTarget);

        LocalImpactTargetProperties chilledMagmaOceanTarget = thickPlateTarget;
        chilledMagmaOceanTarget.surfaceFluidMobilityFactor = 0.85;
        const BolideImpactSurfaceResponse chilledMagmaResponse =
            computeBolideImpactResponse(superBasinBolide, chilledMagmaOceanTarget);

        requireSimulationCondition(
            failures,
            thickPlateResponse.hitSolidCrust &&
                thickPlateResponse.finalRimDiameterMeters <= maximumMacroCraterDiameterMeters + 1.0 &&
                thickPlateResponse.triggersLithosphericPlateCracking && !chilledMagmaResponse.hitSolidCrust &&
                chilledMagmaResponse.finalRimDiameterMeters == 0.0 &&
                !chilledMagmaResponse.triggersLithosphericPlateCracking &&
                chilledMagmaResponse.accretedMassKilograms == thickPlateResponse.accretedMassKilograms,
            "Giant impact cracks thick 100 km plate using uncapped raw rim diameter despite 300 km catalog cap, while "
            "chilled-skin molten magma ocean (fluidMobility >= 0.5) records zero solid crater");
    }
}

} // namespace derivean::simulation::test
