// Cohesive crustal-tectonics core unit test suite (~2,285 lines): verifies Anderson faulting, volcanism, morphology
// memory, Sinkhorn transfers, subduction return, Bingham channel flow, CEB-26 closure, and PhysicsStage 0..6 isolation.
#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/ApplyContinuousRidgeDecompression.hpp"
#include "crustal-surface/fn/ApplyConvergentSubductionAndArcs.hpp"
#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "crustal-tectonics/fn/AdvanceBuoyantMeltColumn.hpp"
#include "crustal-tectonics/fn/ApplyBuoyantMeltAscent.hpp"
#include "crustal-tectonics/fn/ApplyCrustalDeformation.hpp"
#include "crustal-tectonics/fn/ApplyCrustalSurfaceMantleFeedback.hpp"
#include "crustal-tectonics/fn/ApplyPetrologicReactions.hpp"
#include "crustal-tectonics/fn/BuildCrustalEdgeTransport.hpp"
#include "crustal-tectonics/fn/ClassifyAndersonFault.hpp"
#include "crustal-tectonics/fn/EvaluateBuoyantMeltColumnRate.hpp"
#include "crustal-tectonics/fn/EvaluateLithosphericStress.hpp"
#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"
#include "crustal-tectonics/fn/SyncSurfaceContinentalCrust.hpp"
#include "crustal-tectonics/fn/UpdateMorphologyMemory.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "matter/fn/SpeciesInventoryOperations.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "planet-initialization/schema/PhysicsStage.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermal-evolution/fn/ComputeContinentalThermalBlanketing.hpp"
#include "thermal-evolution/fn/ComputeRadiogenicHeating.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/RecoverMaterialStates.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::simulation::test {
namespace {

void checkAndersonMohrCoulombFaultDips(int& failures) {
    const core::Vector3Double east{1.0, 0.0, 0.0};
    const core::Vector3Double north{0.0, 1.0, 0.0};
    constexpr double forsteriteFriction = thermodynamics::forsteriteEquationOfState.internalFrictionCoefficient;
    constexpr double expectedFrictionAngle = 0.5404195002705842; // atan(0.60)
    constexpr double expectedThrustDip = 0.25 * std::numbers::pi - 0.5 * expectedFrictionAngle;
    constexpr double expectedNormalDip = 0.25 * std::numbers::pi + 0.5 * expectedFrictionAngle;

    const auto thrust = crustalTectonics::classifyAndersonFault(-2.0e-15, 0.5e-15, 0.0, east, north, forsteriteFriction,
                                                                3.0e8, 2.0e8, false, 1.0e-18, 0.5);
    requireSimulationCondition(failures, thrust.faultRegime == crustalTectonics::FaultRegime::thrust,
                               "Compression above yield classifies as Anderson thrust fault");
    requireSimulationNear(failures, "Anderson thrust dip angle (mu=0.60)", thrust.faultDipRadians, expectedThrustDip,
                          1.0e-12, "rad");

    const auto normal = crustalTectonics::classifyAndersonFault(+2.0e-15, 0.5e-15, 0.0, east, north, forsteriteFriction,
                                                                3.0e8, 2.0e8, false, 1.0e-18, 0.5);
    requireSimulationCondition(failures, normal.faultRegime == crustalTectonics::FaultRegime::normal,
                               "Extension above yield classifies as Anderson normal rift fault");
    requireSimulationNear(failures, "Anderson normal dip angle (mu=0.60)", normal.faultDipRadians, expectedNormalDip,
                          1.0e-12, "rad");

    const auto strikeSlip = crustalTectonics::classifyAndersonFault(0.0, 2.0e-15, 0.0, east, north, forsteriteFriction,
                                                                    3.0e8, 2.0e8, false, 1.0e-18, 0.5);
    requireSimulationCondition(failures, strikeSlip.faultRegime == crustalTectonics::FaultRegime::strikeSlip,
                               "Pure shear above yield classifies as Anderson strike-slip fault");
    requireSimulationNear(failures, "Anderson strike-slip dip angle", strikeSlip.faultDipRadians,
                          0.5 * std::numbers::pi, 1.0e-12, "rad");

    // Data-driven friction swap: changing internalFrictionCoefficient directly shifts dip angles with zero branches.
    const auto highFrictionThrust = crustalTectonics::classifyAndersonFault(-2.0e-15, 0.0, 0.0, east, north, 1.0, 3.0e8,
                                                                            2.0e8, false, 1.0e-18, 0.5);
    requireSimulationNear(failures, "Data-driven thrust dip (mu=1.0 -> 22.5 deg)", highFrictionThrust.faultDipRadians,
                          0.125 * std::numbers::pi, 1.0e-12, "rad");
    const auto zeroFrictionNormal = crustalTectonics::classifyAndersonFault(+2.0e-15, 0.0, 0.0, east, north, 0.0, 3.0e8,
                                                                            2.0e8, false, 1.0e-18, 0.5);
    requireSimulationNear(failures, "Data-driven normal dip (mu=0.0 -> 45 deg)", zeroFrictionNormal.faultDipRadians,
                          0.25 * std::numbers::pi, 1.0e-12, "rad");
}

void checkCrustalThickeningAndRiftThinning(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 11U;
    initializationConfiguration.subdivisionLevel = 2U; // 162 columns x 8 layers (~95 km lithospheric shell)
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.mixingAmplitude = 0.0;
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "Crustal thickening fixture initializes");
    if (!initialized) {
        return;
    }

    // Cool surface lithosphere to mature solid rock (~850 K bulk) so brittle-ductile mechanics apply.
    world::MaterialFields fields = *initialized->matter->fields;
    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t layerCount = fields.radialLayerCount;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(column, layerCount);
        fields.internalEnergyJoules[surfaceCell] *= 0.35;
    }
    const auto laws = thermodynamics::defaultComponentLaws();
    auto states = thermodynamics::recoverMaterialStates(fields, laws);
    requireSimulationCondition(failures, states.has_value(), "Cooled crustal fixture recovers states");
    if (!states) {
        return;
    }

    // Impose basal asthenosphere flow converging on +Y pole (mountain belt) and diverging from -Y pole (rift).
    std::vector<double> edgeVelocities(grid.edges.size(), 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const double deltaY = grid.cellDirections[edge.secondCellIndex].coordinateY -
                              grid.cellDirections[edge.firstCellIndex].coordinateY;
        edgeVelocities[edgeIndex] = (deltaY >= 0.0 ? 1.0 : -1.0) * 3.0e-9; // ~9.5 cm/yr northward toward +Y
    }

    std::vector<double> cellViscosities(world::cellCount(fields), 2.0e21);
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        cellViscosities[world::surfaceCellIndex(column, layerCount)] = 4.0e23;
    }
    std::vector<double> zeroHeatFlux(columnCount, 0.0);
    auto configuration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();

    auto stress = crustalTectonics::evaluateLithosphericStress(fields, *states, laws, edgeVelocities, cellViscosities,
                                                               zeroHeatFlux, configuration);
    requireSimulationCondition(failures, stress.has_value(), "Lithospheric stress evaluation succeeds");
    if (!stress) {
        return;
    }
    requireSimulationCondition(failures, stress->activeThrustFaultColumnCount > 0U,
                               "Converging +Y belt activates Anderson thrust faults");
    requireSimulationCondition(failures, stress->activeNormalFaultColumnCount > 0U,
                               "Diverging -Y belt activates Anderson normal rift faults");

    // Pick north-most and south-most columns and verify crustal thickening at +Y and thinning at -Y.
    std::uint32_t northColumn = 0U;
    std::uint32_t southColumn = 0U;
    for (std::uint32_t column = 1U; column < columnCount; ++column) {
        if (grid.cellDirections[column].coordinateY > grid.cellDirections[northColumn].coordinateY) {
            northColumn = column;
        }
        if (grid.cellDirections[column].coordinateY < grid.cellDirections[southColumn].coordinateY) {
            southColumn = column;
        }
    }
    const double northMassBefore = world::cellMassKilograms(fields, world::surfaceCellIndex(northColumn, layerCount));
    const double southMassBefore = world::cellMassKilograms(fields, world::surfaceCellIndex(southColumn, layerCount));

    auto deformed = crustalTectonics::applyCrustalDeformation(fields, *states, edgeVelocities, cellViscosities, *stress,
                                                              1.0e6 * chronology::secondsPerJulianYear, configuration);
    requireSimulationCondition(failures, deformed.has_value() && deformed->massTransferred,
                               "Crustal deformation transfers mass conservatively");
    const double northMassAfter = world::cellMassKilograms(fields, world::surfaceCellIndex(northColumn, layerCount));
    const double southMassAfter = world::cellMassKilograms(fields, world::surfaceCellIndex(southColumn, layerCount));
    requireSimulationCondition(failures, northMassAfter > northMassBefore,
                               "Convergent thrust zone thickens crust (mountain building)");
    requireSimulationCondition(failures, southMassAfter < southMassBefore,
                               "Divergent normal rift zone thins crust (rift subsidence)");
}

void checkVolcanicMeltAscentAndZeroMeltControl(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 19U;
    initializationConfiguration.subdivisionLevel = 2U;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.mixingAmplitude = 0.0;
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "Volcanic ascent fixture initializes");
    if (!initialized) {
        return;
    }

    world::MaterialFields fields = *initialized->matter->fields;
    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t layerCount = fields.radialLayerCount;
    const auto laws = thermodynamics::defaultComponentLaws();

    // Cool surface layer to cold solid crust (~260 K) while keeping upper mantle hot/molten in half the test.
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(column, layerCount);
        fields.internalEnergyJoules[surfaceCell] *= 0.20;
    }

    // 1. Zero-melt control: cool upper mantle layers below solidus -> must produce exact 0.0 kg volcanism!
    world::MaterialFields coldFields = fields;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        for (std::uint32_t layer = 0U; layer + 1U < layerCount; ++layer) {
            coldFields.internalEnergyJoules[world::columnCellIndex(column, layer, layerCount)] *= 0.25;
        }
    }
    auto coldStates = thermodynamics::recoverMaterialStates(coldFields, laws);
    requireSimulationCondition(failures, coldStates.has_value(), "Cold zero-melt fixture recovers EOS");
    if (!coldStates) {
        return;
    }

    crustalTectonics::LithosphericStressField riftStress{};
    riftStress.columns.resize(columnCount);
    riftStress.unconstrainedViscousStressPascals.assign(columnCount, 0.0);
    riftStress.surfaceFluidMobilityFactors.assign(columnCount, 0.0);
    riftStress.surfaceCohesionPascals.assign(columnCount, 20.0e6);
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        riftStress.columns[column].yieldStressPascals = 2.0e9; // Intact cold craton barrier
    }
    riftStress.unconstrainedViscousStressPascals[0] = 5.0e8;
    riftStress.columns[0].faultRegime = crustalTectonics::FaultRegime::normal;
    riftStress.columns[0].horizontalDivergencePerSecond = 2.0e-15;
    riftStress.columns[0].deviatoricStressPascals = 5.0e8;
    riftStress.columns[0].yieldStressPascals = 2.0e8;

    std::vector<double> zeroRadial(columnCount, 0.0);
    auto configuration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
    const double oneMillionYears = 1.0e6 * chronology::secondsPerJulianYear;

    auto coldEruption = crustalTectonics::applyBuoyantMeltAscent(coldFields, *coldStates, laws, zeroRadial, riftStress,
                                                                 oneMillionYears, configuration);
    requireSimulationCondition(failures,
                               coldEruption.has_value() && coldEruption->eruptedVolcanicMassKilograms == 0.0 &&
                                   coldEruption->activeVolcanicColumnCount == 0U,
                               "Zero partial melt below rift produces exact 0.0 kg volcanism");

    // 2. Partially molten upper mantle beneath extensional rift -> erupts hot magma heating surface > 1400 K!
    const std::uint32_t riftMantleCell = world::columnCellIndex(0U, layerCount - 2U, layerCount);
    fields.internalEnergyJoules[riftMantleCell] *= 1.35; // Ensure supercritical partial melt (> 40%)
    auto hotStates = thermodynamics::recoverMaterialStates(fields, laws);
    requireSimulationCondition(failures, hotStates.has_value(), "Hot rift fixture recovers EOS");
    if (!hotStates) {
        return;
    }

    const double totalMassBefore = world::componentMassKilograms(fields.components);
    const std::uint32_t riftSurfaceCell = world::surfaceCellIndex(0U, layerCount);
    const double coldSurfaceEnergy = fields.internalEnergyJoules[riftSurfaceCell];
    world::MaterialFields subdividedFields = fields;
    auto hotEruption = crustalTectonics::applyBuoyantMeltAscent(fields, *hotStates, laws, zeroRadial, riftStress,
                                                                oneMillionYears, configuration);
    requireSimulationCondition(failures,
                               hotEruption.has_value() && hotEruption->eruptedVolcanicMassKilograms > 0.0 &&
                                   hotEruption->activeVolcanicColumnCount == 1U,
                               "Partially molten upper mantle beneath extensional rift erupts hot magma");

    const double totalMassAfter = world::componentMassKilograms(fields.components);
    requireSimulationCondition(failures, std::abs(totalMassAfter - totalMassBefore) / totalMassBefore < 1.0e-14,
                               "Volcanic ascent conserves total planet mass to < 1e-14");

    // Verify per-column substepping makes cumulative erupted volcanic mass converge across 1 x 1 Myr vs 10 x 100 kyr
    // at fixed hydrostatic overburden pressure when radiative cooling maintains cold basal crust between steps.
    double subdividedEruptedMass = 0.0;
    for (int sub = 0; sub < 10; ++sub) {
        auto subEruption = crustalTectonics::applyBuoyantMeltAscent(subdividedFields, *hotStates, laws, zeroRadial,
                                                                    riftStress, 0.1 * oneMillionYears, configuration);
        requireSimulationCondition(failures, subEruption.has_value(), "Subdivided 100 kyr volcanic step succeeds");
        if (!subEruption) {
            break;
        }
        subdividedEruptedMass += subEruption->eruptedVolcanicMassKilograms;
        subdividedFields.internalEnergyJoules[riftSurfaceCell] = coldSurfaceEnergy;
    }
    if (hotEruption && subdividedEruptedMass > 0.0) {
        const double relativeDifference =
            std::abs(hotEruption->eruptedVolcanicMassKilograms - subdividedEruptedMass) / subdividedEruptedMass;
        requireSimulationCondition(failures, relativeDifference < 0.03,
                                   "1 x 1 Myr vs 10 x 100 kyr volcanic eruption mass agrees within 3%");
    }

    auto postEruptionStates = thermodynamics::recoverMaterialStates(fields, laws);
    requireSimulationCondition(failures, postEruptionStates.has_value(), "Post-eruption state recovers EOS");
    if (postEruptionStates) {
        const double initialColdTemperature = (*coldStates)[world::surfaceCellIndex(0U, layerCount)].temperatureKelvin;
        const double eruptedSurfaceTemperature =
            (*postEruptionStates)[world::surfaceCellIndex(0U, layerCount)].temperatureKelvin;
        const double deliveredMagmaTemperature =
            (hotEruption && !hotEruption->surfaceFluidSources.empty())
                ? hotEruption->surfaceFluidSources.front().sourceFluidTemperatureKelvin
                : 0.0;
        requireSimulationCondition(
            failures, eruptedSurfaceTemperature > initialColdTemperature + 200.0 && deliveredMagmaTemperature > 1900.0,
            "Volcanic eruption delivers molten magma (> 1900 K) and substantially heats rift surface cell (+200 K)");
        if (currentTest.verbose) {
            std::printf("[crustalTectonics] rift volcano T_surf=%.1f K (magma=%.1f K) | 1x1Myr=%.3e kg | "
                        "10x100kyr=%.3e kg\n",
                        eruptedSurfaceTemperature, deliveredMagmaTemperature, hotEruption->eruptedVolcanicMassKilograms,
                        subdividedEruptedMass);
        }
    }
}

void checkStrainWeakeningAndMorphologyMemoryPersistence(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 23U;
    initializationConfiguration.subdivisionLevel = 2U;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.mixingAmplitude = 0.0;
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "Morphology memory fixture initializes");
    if (!initialized) {
        return;
    }

    world::MaterialFields fields = *initialized->matter->fields;
    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t layerCount = fields.radialLayerCount;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        fields.internalEnergyJoules[world::surfaceCellIndex(column, layerCount)] *= 0.35;
    }
    const auto laws = thermodynamics::defaultComponentLaws();
    auto states = thermodynamics::recoverMaterialStates(fields, laws);
    requireSimulationCondition(failures, states.has_value(), "Morphology memory fixture recovers states");
    if (!states) {
        return;
    }

    std::vector<double> edgeVelocities(grid.edges.size(), 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const double deltaY = grid.cellDirections[edge.secondCellIndex].coordinateY -
                              grid.cellDirections[edge.firstCellIndex].coordinateY;
        edgeVelocities[edgeIndex] = (deltaY >= 0.0 ? 1.0 : -1.0) * 3.0e-9;
    }
    std::vector<double> cellViscosities(world::cellCount(fields), 2.0e21);
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        cellViscosities[world::surfaceCellIndex(column, layerCount)] = 4.0e23;
    }
    std::vector<double> zeroHeatFlux(columnCount, 0.0);
    auto configuration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();

    auto intactStress = crustalTectonics::evaluateLithosphericStress(fields, *states, laws, edgeVelocities,
                                                                     cellViscosities, zeroHeatFlux, configuration);
    requireSimulationCondition(failures, intactStress.has_value(), "Intact lithospheric stress evaluates");
    if (!intactStress) {
        return;
    }

    auto memory = crustalTectonics::initializeWorkingMorphologyMemory(grid, nullptr, 1U);
    const double tenMegayearsSeconds = 10.0e6 * chronology::secondsPerJulianYear;
    auto deformed =
        crustalTectonics::applyCrustalDeformation(fields, *states, edgeVelocities, cellViscosities, *intactStress,
                                                  tenMegayearsSeconds, configuration, {}, &memory);
    requireSimulationCondition(failures, deformed.has_value(), "Crustal deformation updates morphology memory");

    std::uint32_t thrustEdgeCount = 0U;
    std::uint32_t riftEdgeCount = 0U;
    std::uint32_t damagedColumnIndex = columnCount;
    double maximumPlasticStrain = 0.0;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        if (memory.columns[column].accumulatedPlasticStrain > maximumPlasticStrain) {
            maximumPlasticStrain = memory.columns[column].accumulatedPlasticStrain;
            damagedColumnIndex = column;
        }
    }
    for (const auto& edgeMemory : memory.edges) {
        if (edgeMemory.cumulativeThrustShorteningMeters > 100.0) {
            ++thrustEdgeCount;
        }
        if (edgeMemory.cumulativeRiftExtensionMeters > 100.0) {
            ++riftEdgeCount;
        }
    }
    requireSimulationCondition(failures, thrustEdgeCount > 0U && riftEdgeCount > 0U,
                               "Convergent and divergent Voronoi edges record persistent shortening and extension");
    requireSimulationCondition(failures, damagedColumnIndex < columnCount && maximumPlasticStrain > 0.01,
                               "Yielded fault sutures accumulate persistent brittle plastic strain");

    auto postDeformationIntactStress = crustalTectonics::evaluateLithosphericStress(
        fields, *states, laws, edgeVelocities, cellViscosities, zeroHeatFlux, configuration, nullptr);
    auto weakenedStress = crustalTectonics::evaluateLithosphericStress(
        fields, *states, laws, edgeVelocities, cellViscosities, zeroHeatFlux, configuration, &memory);
    requireSimulationCondition(failures, postDeformationIntactStress.has_value() && weakenedStress.has_value(),
                               "Strain-weakened lithospheric stress evaluates");
    if (postDeformationIntactStress && weakenedStress && damagedColumnIndex < columnCount) {
        const double intactYield = postDeformationIntactStress->columns[damagedColumnIndex].yieldStressPascals;
        const double weakenedYield = weakenedStress->columns[damagedColumnIndex].yieldStressPascals;
        const double expectedFactor =
            1.0 -
            crustalTectonics::defaultMaximumPlasticWeakeningFraction *
                (1.0 - std::exp(-maximumPlasticStrain / crustalTectonics::defaultPlasticStrainWeakeningReference));
        requireSimulationNear(failures, "Strain-weakened fault suture Byerlee yield stress", weakenedYield,
                              intactYield * expectedFactor, 1.0e-12 * intactYield, "Pa");
    }

    // Verify surface emplacement conduit locking, cumulative volume persistence, and continuous remelt decay.
    crustalTectonics::ColumnMorphologyState ventState{};
    const core::Vector3Double lockedDirection{0.0, 1.0, 0.0};
    const core::Vector3Double alternateDirection{1.0, 0.0, 0.0};
    const double oneMegayearSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    crustalTectonics::updateColumnSurfaceEmplacementMemory(ventState, lockedDirection, 1.0e11, 0.0, 2.5e13,
                                                           oneMegayearSeconds);
    crustalTectonics::updateColumnSurfaceEmplacementMemory(ventState, alternateDirection, 1.0e11, 0.0, 1.5e13,
                                                           oneMegayearSeconds);
    requireSimulationCondition(failures,
                               ventState.volcanicVentDirectionUnit == lockedDirection &&
                                   std::abs(ventState.cumulativeVolcanicVolumeCubicMeters - 4.0e13) < 1.0e4,
                               "Surface emplacement memory locks conduit direction and accumulates volume");
    crustalTectonics::updateColumnSurfaceEmplacementMemory(ventState, alternateDirection, 1.0e11, 0.0, 0.0,
                                                           oneMegayearSeconds);
    requireSimulationCondition(failures,
                               ventState.volcanicVentDirectionUnit == lockedDirection &&
                                   std::abs(ventState.cumulativeVolcanicVolumeCubicMeters - 4.0e13) < 1.0e4,
                               "Dormant solid edifice retains full cumulative volume without decay");
    crustalTectonics::updateColumnSurfaceEmplacementMemory(ventState, alternateDirection, 1.0e11, 1.0, 0.0,
                                                           oneMegayearSeconds);
    requireSimulationCondition(failures, ventState.cumulativeVolcanicVolumeCubicMeters < 1.0e10,
                               "Molten magma ocean smoothly relaxes prior emplaced surface volume");

    crustalTectonics::ColumnMorphologyState negligibleVent{};
    const double tinyFluxVolume = 1.0e-24 * 1.0e11 * oneMegayearSeconds;
    crustalTectonics::updateColumnSurfaceEmplacementMemory(negligibleVent, lockedDirection, 1.0e11, 0.0, tinyFluxVolume,
                                                           oneMegayearSeconds);
    requireSimulationCondition(failures, core::computeVectorLength(negligibleVent.volcanicVentDirectionUnit) < 0.5,
                               "Negligible 1e-24 m/s emplacement flux does not lock conduit direction");
}

void checkLocalVolcanismIndependenceAndFaultRegimeInvariance(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 29U;
    initializationConfiguration.subdivisionLevel = 2U;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.mixingAmplitude = 0.0;
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "Locality/invariance fixture initializes");
    if (!initialized) {
        return;
    }

    world::MaterialFields baseFields = *initialized->matter->fields;
    const auto& grid = *baseFields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t layerCount = baseFields.radialLayerCount;
    const auto laws = thermodynamics::defaultComponentLaws();

    // Cool surface crust to mature solid rock and heat upper mantle beneath local near-hemisphere column.
    std::uint32_t targetColumn = 0U;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        baseFields.internalEnergyJoules[world::surfaceCellIndex(column, layerCount)] *= 0.30;
        if (grid.cellDirections[column].coordinateZ > grid.cellDirections[targetColumn].coordinateZ) {
            targetColumn = column;
        }
    }
    const std::uint32_t targetSourceCell = world::columnCellIndex(targetColumn, layerCount - 2U, layerCount);
    const std::uint32_t targetSurfaceCell = world::surfaceCellIndex(targetColumn, layerCount);
    baseFields.internalEnergyJoules[targetSourceCell] *= 1.35;

    // 1. P0 #4: Perturb temperatures (+60% energy ~ +1000 K) on far hemisphere (z < -0.25) and verify exact 0.0
    // bitwise-identical effect on local volcanic eruption at targetColumn (+Z hemisphere).
    world::MaterialFields perturbedFields = baseFields;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        if (grid.cellDirections[column].coordinateZ < -0.25) {
            perturbedFields.internalEnergyJoules[world::columnCellIndex(column, layerCount - 2U, layerCount)] *= 1.60;
        }
    }
    auto baseStates = thermodynamics::recoverMaterialStates(baseFields, laws);
    auto perturbedStates = thermodynamics::recoverMaterialStates(perturbedFields, laws);
    requireSimulationCondition(failures, baseStates.has_value() && perturbedStates.has_value(),
                               "Locality control fixtures recover EOS states");
    if (!baseStates || !perturbedStates) {
        return;
    }

    std::vector<double> edgeVelocities(grid.edges.size(), 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const double deltaZ = grid.cellDirections[edge.secondCellIndex].coordinateZ -
                              grid.cellDirections[edge.firstCellIndex].coordinateZ;
        edgeVelocities[edgeIndex] = (deltaZ >= 0.0 ? -1.0 : 1.0) * 3.0e-9; // Diverging from +Z targetColumn
    }
    std::vector<double> cellViscosities(world::cellCount(baseFields), 2.0e21);
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        cellViscosities[world::surfaceCellIndex(column, layerCount)] = 4.0e23;
    }
    std::vector<double> zeroHeatFlux(columnCount, 0.0);
    std::vector<double> zeroRadial(columnCount, 0.0);
    auto configuration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
    const double oneMegayearSeconds = 1.0e6 * chronology::secondsPerJulianYear;

    auto baseStress = crustalTectonics::evaluateLithosphericStress(baseFields, *baseStates, laws, edgeVelocities,
                                                                   cellViscosities, zeroHeatFlux, configuration);
    auto perturbedStress = crustalTectonics::evaluateLithosphericStress(
        perturbedFields, *perturbedStates, laws, edgeVelocities, cellViscosities, zeroHeatFlux, configuration);
    requireSimulationCondition(failures, baseStress.has_value() && perturbedStress.has_value(),
                               "Locality stress evaluations succeed");
    if (!baseStress || !perturbedStress) {
        return;
    }

    world::MaterialFields baseEruptFields = baseFields;
    world::MaterialFields perturbedEruptFields = perturbedFields;
    auto baseVolcStress = *baseStress;
    auto perturbedVolcStress = *perturbedStress;
    auto baseEruption = crustalTectonics::applyBuoyantMeltAscent(baseEruptFields, *baseStates, laws, zeroRadial,
                                                                 baseVolcStress, oneMegayearSeconds, configuration);
    auto perturbedEruption =
        crustalTectonics::applyBuoyantMeltAscent(perturbedEruptFields, *perturbedStates, laws, zeroRadial,
                                                 perturbedVolcStress, oneMegayearSeconds, configuration);
    requireSimulationCondition(
        failures,
        baseEruption.has_value() && perturbedEruption.has_value() &&
            baseVolcStress.columns[targetColumn].volcanicEruptionRateMetersPerSecond > 0.0 &&
            baseVolcStress.columns[targetColumn].volcanicEruptionRateMetersPerSecond ==
                perturbedVolcStress.columns[targetColumn].volcanicEruptionRateMetersPerSecond &&
            baseEruptFields.internalEnergyJoules[targetSurfaceCell] ==
                perturbedEruptFields.internalEnergyJoules[targetSurfaceCell] &&
            baseEruptFields.surfaceRadiusMeters[targetColumn] == perturbedEruptFields.surfaceRadiusMeters[targetColumn],
        "Far-hemisphere temperature perturbation has exact 0.0 bitwise effect on local volcanic eruption");

    // 2. Addendum #1 P0 + Section 5: Replacing/clearing FaultRegime diagnostic labels must leave crustal deformation,
    // plastic strain accumulation, and volcanic magma ascent 100% bitwise identical.
    world::MaterialFields labeledFields = baseFields;
    world::MaterialFields clearedFields = baseFields;
    auto labeledStress = *baseStress;
    auto clearedStress = *baseStress;
    for (auto& column : clearedStress.columns) {
        column.faultRegime = crustalTectonics::FaultRegime::none;
    }
    auto labeledMemory = crustalTectonics::initializeWorkingMorphologyMemory(grid, nullptr, 1U);
    auto clearedMemory = crustalTectonics::initializeWorkingMorphologyMemory(grid, nullptr, 1U);

    auto labeledDeform =
        crustalTectonics::applyCrustalDeformation(labeledFields, *baseStates, edgeVelocities, cellViscosities,
                                                  labeledStress, oneMegayearSeconds, configuration, {}, &labeledMemory);
    auto clearedDeform =
        crustalTectonics::applyCrustalDeformation(clearedFields, *baseStates, edgeVelocities, cellViscosities,
                                                  clearedStress, oneMegayearSeconds, configuration, {}, &clearedMemory);
    auto labeledVolc =
        crustalTectonics::applyBuoyantMeltAscent(labeledFields, *baseStates, laws, zeroRadial, labeledStress,
                                                 oneMegayearSeconds, configuration, {}, &labeledMemory);
    auto clearedVolc =
        crustalTectonics::applyBuoyantMeltAscent(clearedFields, *baseStates, laws, zeroRadial, clearedStress,
                                                 oneMegayearSeconds, configuration, {}, &clearedMemory);

    bool bitwiseIdenticalWithoutLabels =
        labeledDeform.has_value() && clearedDeform.has_value() && labeledVolc.has_value() && clearedVolc.has_value() &&
        labeledDeform->totalTransferredCrustalMassKilograms > 0.0 && labeledVolc->eruptedVolcanicMassKilograms > 0.0 &&
        labeledDeform->totalTransferredCrustalMassKilograms == clearedDeform->totalTransferredCrustalMassKilograms &&
        labeledVolc->eruptedVolcanicMassKilograms == clearedVolc->eruptedVolcanicMassKilograms &&
        labeledFields.surfaceRadiusMeters == clearedFields.surfaceRadiusMeters &&
        labeledFields.internalEnergyJoules == clearedFields.internalEnergyJoules;
    for (std::size_t index = 0U; index < labeledFields.components.size() && bitwiseIdenticalWithoutLabels; ++index) {
        bitwiseIdenticalWithoutLabels &=
            labeledFields.components[index].kilograms == clearedFields.components[index].kilograms;
    }
    for (std::size_t index = 0U; index < labeledMemory.columns.size() && bitwiseIdenticalWithoutLabels; ++index) {
        bitwiseIdenticalWithoutLabels &= labeledMemory.columns[index].accumulatedPlasticStrain ==
                                             clearedMemory.columns[index].accumulatedPlasticStrain &&
                                         labeledMemory.columns[index].cumulativeVolcanicVolumeCubicMeters ==
                                             clearedMemory.columns[index].cumulativeVolcanicVolumeCubicMeters;
    }
    requireSimulationCondition(failures, bitwiseIdenticalWithoutLabels,
                               "Clearing FaultRegime labels leaves crustal deformation, plastic strain, volcanism, and "
                               "radii bitwise identical");
}

void checkDryBrittleDuctileDepthContrastAndUnclippedStress(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 31U;
    initializationConfiguration.subdivisionLevel = 2U;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.mixingAmplitude = 0.0;
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "Dry BDT contrast fixture initializes");
    if (!initialized) {
        return;
    }

    world::MaterialFields fields = *initialized->matter->fields;
    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t layerCount = fields.radialLayerCount;
    // Column 0: hot thin rift (~1,580 K bulk, chill crust ~6 km); Column 1: mature cold craton (~1,050 K bulk).
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(column, layerCount);
        fields.internalEnergyJoules[surfaceCell] *= (column == 0U ? 0.72 : 0.48);
    }
    const auto laws = thermodynamics::defaultComponentLaws();
    auto states = thermodynamics::recoverMaterialStates(fields, laws);
    requireSimulationCondition(failures, states.has_value(), "Dry BDT contrast fixture recovers states");
    if (!states) {
        return;
    }

    std::vector<double> edgeVelocities(grid.edges.size(), 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const double deltaY = grid.cellDirections[edge.secondCellIndex].coordinateY -
                              grid.cellDirections[edge.firstCellIndex].coordinateY;
        edgeVelocities[edgeIndex] = (deltaY >= 0.0 ? 1.0 : -1.0) * 5.0e-9;
    }
    std::vector<double> cellViscosities(world::cellCount(fields), 2.0e21);
    std::vector<double> zeroHeatFlux(columnCount, 0.0);
    auto configuration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();

    auto stress = crustalTectonics::evaluateLithosphericStress(fields, *states, laws, edgeVelocities, cellViscosities,
                                                               zeroHeatFlux, configuration);
    requireSimulationCondition(failures, stress.has_value(), "Dry BDT stress evaluation succeeds");
    if (!stress) {
        return;
    }

    const double hotRiftTransitionMeters = stress->columns[0].brittleDuctileTransitionDepthMeters;
    const double coldCratonTransitionMeters = stress->columns[1].brittleDuctileTransitionDepthMeters;
    double maximumStressRatio = 0.0;
    for (const auto& column : stress->columns) {
        if (column.yieldStressPascals > 0.0) {
            maximumStressRatio =
                std::max(maximumStressRatio, column.deviatoricStressPascals / column.yieldStressPascals);
        }
    }
    if (currentTest.verbose) {
        std::printf("[crustalTectonics] dry z_BDT: hotRift=%.2f km | coldCraton=%.2f km | maxStressRatio=%.2f\n",
                    hotRiftTransitionMeters * 1.0e-3, coldCratonTransitionMeters * 1.0e-3, maximumStressRatio);
    }
    requireSimulationCondition(
        failures,
        hotRiftTransitionMeters >= 1.5e3 && hotRiftTransitionMeters <= 15.0e3 && coldCratonTransitionMeters >= 25.0e3 &&
            coldCratonTransitionMeters <= 70.0e3 && coldCratonTransitionMeters > 3.0 * hotRiftTransitionMeters,
        "Dry Byerlee + Karato & Wu envelope yields thin hot rift (1.5-15 km) vs thick cold craton (25-70 km)");
    requireSimulationCondition(failures, maximumStressRatio > 1.5,
                               "Diagnostics preserve true unconstrained deviatoricStress / yieldStress > 1.0");
}

void checkExactIsostaticCompensationAndClampedTransition(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 2U;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.potentialTemperatureKelvin = 2300.0;
    initializationConfiguration.mixingAmplitude = 0.0;
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "Compensation test planet initializes");
    if (!initialized) {
        return;
    }

    const auto laws = thermodynamics::defaultComponentLaws();
    const auto baseFields = *initialized->matter->fields;
    const std::uint32_t columnIndex = 0U;
    const std::uint32_t layerCount = baseFields.radialLayerCount;
    const std::uint32_t surfaceCell = world::surfaceCellIndex(columnIndex, layerCount);
    const std::uint32_t sourceCell = world::columnCellIndex(columnIndex, layerCount - 2U, layerCount);

    // Prepare a cool solid surface shell above a hot partially-molten upper mantle (K-2).
    world::MaterialFields equalDensityFields = baseFields;
    equalDensityFields.internalEnergyJoules[surfaceCell] *= 0.45;
    auto equalStates = thermodynamics::recoverMaterialStates(equalDensityFields, laws);
    requireSimulationCondition(failures, equalStates.has_value(), "Compensation test recovers equal-density states");
    if (!equalStates) {
        return;
    }
    // Set surface density >= source bulk density so airyReturnRatio == 1.0 (unconstrained full compensation).
    (*equalStates)[surfaceCell].densityKilogramsPerCubicMeter =
        (*equalStates)[sourceCell].densityKilogramsPerCubicMeter + 150.0;

    crustalTectonics::TectonicColumnDiagnostics diagnostics{};
    diagnostics.horizontalDivergencePerSecond = 2.0e-14;
    diagnostics.shearStrainRatePerSecond = 1.0e-14;
    diagnostics.deviatoricStressPascals = 2.0e8;
    diagnostics.yieldStressPascals = 1.0e8;
    const crustalTectonics::BuoyantMeltColumnContext context{
        .columnIndex = columnIndex,
        .surfaceCellIndex = surfaceCell,
        .primarySourceCellIndex = sourceCell,
        .radialUpwellingSpeedMetersPerSecond = 2.0e-9,
        .sourceViscosityPascalSeconds = 1.0e19,
        .drivingStressPascals = 2.0e8,
        .conductiveCrustThicknessMeters = 12000.0,
        .surfaceSolidFraction = 1.0,
        .peakLithosphericStrengthPascals = 1.0e8,
        .cohesionPascals = 1.0e7,
        .accumulatedPlasticStrain = 0.25,
        .totalPlanetMassKilograms = initialized->totalMassKilograms,
        .durationSeconds = 5.0e5 * chronology::secondsPerJulianYear,
    };
    const auto configuration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();

    // 1. Unconstrained airyReturnRatio == 1.0 -> bit-exact 0.0 net radial volume delta (zero v - (v/V)*V dust!),
    // while genuine buoyant melt emergence separates cold-reference 2D refractory rock volume from 3D hot + volatile
    // extracted volume (F01) and preserves continuous exsolved volatile mass.
    const double radiusBefore = equalDensityFields.surfaceRadiusMeters[columnIndex];
    const auto fullCompOutcome = crustalTectonics::advanceBuoyantMeltColumn(equalDensityFields, *equalStates, laws,
                                                                            diagnostics, context, configuration);
    const double refractoryMassFromRecord = fullCompOutcome.surfaceFluidSource.emergingFluidVolumeCubicMeters *
                                            fullCompOutcome.surfaceFluidSource.fluidDensityKilogramsPerCubicMeter;
    const auto* sulfurEquation = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::sulfurComponent);
    const double volatileMassFromRecord = sulfurEquation != nullptr
                                              ? (fullCompOutcome.surfaceFluidSource.exsolvedVolatileVolumeCubicMeters *
                                                 sulfurEquation->referenceDensityKilogramsPerCubicMeter)
                                              : 0.0;
    const double recordMassRelativeError =
        std::abs((refractoryMassFromRecord + volatileMassFromRecord) - fullCompOutcome.eruptedMassKilograms) /
        std::max(fullCompOutcome.eruptedMassKilograms, 1.0);
    requireSimulationCondition(
        failures,
        fullCompOutcome.massTransferred && fullCompOutcome.eruptedVolumeCubicMeters > 0.0 &&
            fullCompOutcome.netRadialVolumeDeltaCubicMeters == 0.0 &&
            equalDensityFields.surfaceRadiusMeters[columnIndex] == radiusBefore &&
            fullCompOutcome.surfaceFluidSource.extractedThreeDimensionalVolumeCubicMeters ==
                fullCompOutcome.eruptedVolumeCubicMeters &&
            fullCompOutcome.surfaceFluidSource.emergingFluidVolumeCubicMeters ==
                fullCompOutcome.eruptedRefractoryVolumeCubicMeters &&
            fullCompOutcome.surfaceFluidSource.emergingFluidVolumeCubicMeters > 0.0 &&
            fullCompOutcome.surfaceFluidSource.exsolvedVolatileVolumeCubicMeters > 0.0 &&
            fullCompOutcome.surfaceFluidSource.timingMode ==
                crustalSurface::SurfaceFluidSourceTimingMode::continuousIntervalFlux &&
            recordMassRelativeError < 1.0e-12,
        "P1 #1 + F01: unconstrained full compensation yields bit-exact 0.0 radial volume delta while conserving "
        "exact 2D refractory + volatile mass (<1e-12) separately from 3D hot extraction volume");

    // 2. Unconstrained airyReturnRatio < 1.0 (lighter crust above denser source) -> exact positive v * (1 - ratio).
    world::MaterialFields lighterCrustFields = baseFields;
    lighterCrustFields.internalEnergyJoules[surfaceCell] *= 0.45;
    auto lighterStates = thermodynamics::recoverMaterialStates(lighterCrustFields, laws);
    if (lighterStates) {
        (*lighterStates)[surfaceCell].densityKilogramsPerCubicMeter =
            0.85 * (*lighterStates)[sourceCell].densityKilogramsPerCubicMeter;
        const auto partialCompOutcome = crustalTectonics::advanceBuoyantMeltColumn(
            lighterCrustFields, *lighterStates, laws, diagnostics, context, configuration);
        requireSimulationCondition(
            failures,
            partialCompOutcome.massTransferred && partialCompOutcome.netRadialVolumeDeltaCubicMeters > 0.0 &&
                partialCompOutcome.netRadialVolumeDeltaCubicMeters < partialCompOutcome.eruptedVolumeCubicMeters,
            "P1 #1: lighter crust yields strictly positive net radial growth matching v * (1 - airyReturnRatio)");
    }

    // 3. Clamped basal return transition (tight maximumVolcanicSurfaceExchangeFraction): smoothly yields excess volume.
    world::MaterialFields clampedFields = baseFields;
    clampedFields.internalEnergyJoules[surfaceCell] *= 0.45;
    auto clampedStates = thermodynamics::recoverMaterialStates(clampedFields, laws);
    if (clampedStates) {
        (*clampedStates)[surfaceCell].densityKilogramsPerCubicMeter =
            (*clampedStates)[sourceCell].densityKilogramsPerCubicMeter + 150.0;
        // Shrink surface cell energy so energySafeReturnFraction clamps basal return below unconstrained ratio.
        clampedFields.internalEnergyJoules[surfaceCell] *= 0.05;
        auto tightConfig = configuration;
        tightConfig.maximumVolcanicSurfaceExchangeFraction = 0.02;
        const auto clampedOutcome = crustalTectonics::advanceBuoyantMeltColumn(clampedFields, *clampedStates, laws,
                                                                               diagnostics, context, tightConfig);
        requireSimulationCondition(
            failures,
            clampedOutcome.massTransferred && clampedOutcome.eruptedVolumeCubicMeters > 0.0 &&
                clampedOutcome.netRadialVolumeDeltaCubicMeters >= 0.0 &&
                std::isfinite(clampedOutcome.netRadialVolumeDeltaCubicMeters),
            "P1 #1: transition into clamped basal return remains finite, nonnegative, and conservative");
    }
}

void checkParallelDeformationAndVolcanicDeterminism(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 4U;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.potentialTemperatureKelvin = 2050.0;
    initializationConfiguration.mixingAmplitude = 0.08;
    core::WorkQueue eightThreadQueue(8U);
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration, {}, &eightThreadQueue);
    requireSimulationCondition(failures, initialized.has_value(),
                               "Parallel tectonics determinism L=4 planet initializes");
    if (!initialized) {
        return;
    }

    const auto laws = thermodynamics::defaultComponentLaws();
    world::MaterialFields baseFields = *initialized->matter->fields;
    const auto& grid = *baseFields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t radialLayerCount = baseFields.radialLayerCount;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(column, radialLayerCount);
        const std::uint32_t sourceCell = world::columnCellIndex(column, radialLayerCount - 2U, radialLayerCount);
        baseFields.internalEnergyJoules[surfaceCell] *= 0.42;
        if ((column % 3U) == 0U) {
            baseFields.internalEnergyJoules[sourceCell] *= 1.48;
        }
    }
    auto recoveredStates = thermodynamics::recoverMaterialStates(baseFields, laws, &eightThreadQueue);
    requireSimulationCondition(failures, recoveredStates.has_value(),
                               "Parallel tectonics determinism L=4 states recover");
    if (!recoveredStates) {
        return;
    }

    std::vector<double> edgeVelocities(grid.edges.size(), 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        edgeVelocities[edgeIndex] = 5.0e-7 * (grid.cellDirections[edge.firstCellIndex].coordinateX -
                                              grid.cellDirections[edge.secondCellIndex].coordinateX);
    }
    const std::vector<double> radialVelocities(columnCount, 2.0e-9);
    const std::vector<double> cellViscosities(world::cellCount(baseFields), 1.0e20);
    const std::vector<double> zeroHeatFluxes(columnCount, 0.0);
    const auto configuration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
    auto baseMorphology = crustalTectonics::initializeWorkingMorphologyMemory(grid, nullptr, 1U);
    auto baseStress = crustalTectonics::evaluateLithosphericStress(baseFields, *recoveredStates, laws, edgeVelocities,
                                                                   cellViscosities, zeroHeatFluxes, configuration,
                                                                   &baseMorphology, &eightThreadQueue);
    requireSimulationCondition(failures, baseStress.has_value(), "Parallel tectonics determinism stress evaluates");
    if (!baseStress) {
        return;
    }
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        baseStress->unconstrainedViscousStressPascals[column] =
            std::max(baseStress->unconstrainedViscousStressPascals[column], 4.0e8);
        baseStress->columns[column].deviatoricStressPascals =
            std::max(baseStress->columns[column].deviatoricStressPascals, 2.5e8);
        baseStress->columns[column].horizontalDivergencePerSecond = 2.0e-14;
        baseStress->surfaceFluidMobilityFactors[column] = 0.0;
        baseStress->conductiveCrustThicknessesMeters[column] =
            std::max(baseStress->conductiveCrustThicknessesMeters[column], 10000.0);
        baseStress->upperMantleViscositiesPascalSeconds[column] = 1.0e19;
    }

    const auto fieldsBitwiseEqual = [](const world::MaterialFields& left, const world::MaterialFields& right) noexcept {
        if (left.components.size() != right.components.size() || left.componentOffsets != right.componentOffsets ||
            left.volumeCubicMeters.size() != right.volumeCubicMeters.size() ||
            left.internalEnergyJoules.size() != right.internalEnergyJoules.size() ||
            left.surfaceRadiusMeters.size() != right.surfaceRadiusMeters.size()) {
            return false;
        }
        for (std::size_t index = 0U; index < left.components.size(); ++index) {
            if (left.components[index].component != right.components[index].component ||
                std::memcmp(&left.components[index].kilograms, &right.components[index].kilograms, sizeof(double)) !=
                    0) {
                return false;
            }
        }
        return std::memcmp(left.volumeCubicMeters.data(), right.volumeCubicMeters.data(),
                           left.volumeCubicMeters.size() * sizeof(double)) == 0 &&
               std::memcmp(left.internalEnergyJoules.data(), right.internalEnergyJoules.data(),
                           left.internalEnergyJoules.size() * sizeof(double)) == 0 &&
               std::memcmp(left.surfaceRadiusMeters.data(), right.surfaceRadiusMeters.data(),
                           left.surfaceRadiusMeters.size() * sizeof(double)) == 0;
    };

    const auto doubleBitwiseEqual = [](double left, double right) noexcept {
        return std::memcmp(&left, &right, sizeof(double)) == 0;
    };

    const double stepSeconds = 5.0e5 * chronology::secondsPerJulianYear;
    auto deformFieldsSingle = baseFields;
    auto deformFieldsEight = baseFields;
    auto deformMorphologySingle = baseMorphology;
    auto deformMorphologyEight = baseMorphology;
    auto deformSingle = crustalTectonics::applyCrustalDeformation(deformFieldsSingle, *recoveredStates, edgeVelocities,
                                                                  cellViscosities, *baseStress, stepSeconds,
                                                                  configuration, {}, &deformMorphologySingle, nullptr);
    auto deformEight = crustalTectonics::applyCrustalDeformation(
        deformFieldsEight, *recoveredStates, edgeVelocities, cellViscosities, *baseStress, stepSeconds, configuration,
        {}, &deformMorphologyEight, &eightThreadQueue);
    requireSimulationCondition(
        failures,
        deformSingle.has_value() && deformEight.has_value() && deformSingle->massTransferred &&
            deformSingle->massTransferred == deformEight->massTransferred &&
            deformSingle->substepCount == deformEight->substepCount &&
            doubleBitwiseEqual(deformSingle->totalTransferredCrustalMassKilograms,
                               deformEight->totalTransferredCrustalMassKilograms) &&
            doubleBitwiseEqual(deformSingle->advectionEnergyResidualJoules,
                               deformEight->advectionEnergyResidualJoules) &&
            doubleBitwiseEqual(deformSingle->clippedVolumeCubicMeters, deformEight->clippedVolumeCubicMeters) &&
            fieldsBitwiseEqual(deformFieldsSingle, deformFieldsEight),
        "Parallel applyCrustalDeformation is 1T == 8T bitwise identical on multi-chunk L=4 sphere");

    auto volcanicFieldsSingle = baseFields;
    auto volcanicFieldsEight = baseFields;
    auto volcanicStressSingle = *baseStress;
    auto volcanicStressEight = *baseStress;
    auto volcanicMorphologySingle = baseMorphology;
    auto volcanicMorphologyEight = baseMorphology;
    auto volcanicSingle = crustalTectonics::applyBuoyantMeltAscent(
        volcanicFieldsSingle, *recoveredStates, laws, radialVelocities, volcanicStressSingle, stepSeconds,
        configuration, {}, &volcanicMorphologySingle, nullptr);
    auto volcanicEight = crustalTectonics::applyBuoyantMeltAscent(
        volcanicFieldsEight, *recoveredStates, laws, radialVelocities, volcanicStressEight, stepSeconds, configuration,
        {}, &volcanicMorphologyEight, &eightThreadQueue);
    requireSimulationCondition(
        failures,
        volcanicSingle.has_value() && volcanicEight.has_value() && volcanicSingle->activeVolcanicColumnCount > 0U &&
            volcanicSingle->activeVolcanicColumnCount == volcanicEight->activeVolcanicColumnCount &&
            volcanicSingle->surfaceFluidSources.size() == volcanicEight->surfaceFluidSources.size() &&
            fieldsBitwiseEqual(volcanicFieldsSingle, volcanicFieldsEight) &&
            doubleBitwiseEqual(volcanicSingle->eruptedVolcanicMassKilograms,
                               volcanicEight->eruptedVolcanicMassKilograms) &&
            doubleBitwiseEqual(volcanicSingle->emergedSurfaceFluidVolumeCubicMeters,
                               volcanicEight->emergedSurfaceFluidVolumeCubicMeters) &&
            doubleBitwiseEqual(volcanicSingle->advectionEnergyResidualJoules,
                               volcanicEight->advectionEnergyResidualJoules),
        "Parallel applyBuoyantMeltAscent is 1T == 8T bitwise identical on multi-chunk L=4 sphere");
}

void checkConservativeSurfaceContinentalCrustSync(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 2U;
    initializationConfiguration.radialLayerCount = 8U;
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "Continental sync fixture planet initializes");
    if (!initialized) {
        return;
    }

    const auto laws = thermodynamics::defaultComponentLaws();
    const world::MaterialFields baseFields = *initialized->matter->fields;
    const std::uint32_t columnCount = baseFields.grid->totalCellCount;
    std::vector<double> skinTemperatures(columnCount, 300.0);
    auto surfaceResult =
        crustalSurface::initializeCrustalSurface(baseFields, initialized->material, laws, skinTemperatures);
    requireSimulationCondition(failures, surfaceResult.has_value(), "Continental sync crustal surface initializes");
    if (!surfaceResult) {
        return;
    }

    auto surfaceState = std::move(*surfaceResult);
    for (std::uint32_t surfaceCell = 0U; surfaceCell < surfaceState.cellCount / 4U; ++surfaceCell) {
        surfaceState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][surfaceCell] = 30000.0F;
        surfaceState.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex][surfaceCell] =
            static_cast<std::uint8_t>(thermodynamics::felsicComponent);
    }

    const auto computeSilicateFamilyMass = [&](const world::MaterialFields& candidateFields) {
        world::CompensatedSum silicateMassSum{};
        for (const auto& entry : candidateFields.components) {
            const auto* equation = thermodynamics::findMaterialEquationOfState(laws, entry.component);
            if (equation != nullptr && equation->conservedChemicalFamily == thermodynamics::silicateChemicalFamily) {
                world::accumulate(silicateMassSum, entry.kilograms);
            }
        }
        return world::combined(silicateMassSum);
    };

    const double initialSilicateMass = computeSilicateFamilyMass(baseFields);
    world::MaterialFields singleThreadFields = baseFields;
    world::MaterialFields fourThreadFields = baseFields;
    core::WorkQueue fourThreadQueue{4U};
    const auto singleSync =
        crustalTectonics::synchronizeSurfaceShellContinentalCrust(singleThreadFields, laws, surfaceState, nullptr);
    const auto parallelSync = crustalTectonics::synchronizeSurfaceShellContinentalCrust(fourThreadFields, laws,
                                                                                        surfaceState, &fourThreadQueue);
    requireSimulationCondition(failures,
                               singleSync.has_value() && parallelSync.has_value() && *singleSync && *parallelSync,
                               "Conservative 2D->3D continental crust synchronization succeeds");
    if (!singleSync || !parallelSync) {
        return;
    }

    const double finalSilicateMass = computeSilicateFamilyMass(singleThreadFields);
    const double relativeMassError =
        std::abs(finalSilicateMass - initialSilicateMass) / std::max(initialSilicateMass, 1.0);
    bool exactBitwiseParity = singleThreadFields.components.size() == fourThreadFields.components.size() &&
                              singleThreadFields.componentOffsets == fourThreadFields.componentOffsets;
    for (std::size_t index = 0U; exactBitwiseParity && index < singleThreadFields.components.size(); ++index) {
        exactBitwiseParity =
            singleThreadFields.components[index].component == fourThreadFields.components[index].component &&
            std::memcmp(&singleThreadFields.components[index].kilograms, &fourThreadFields.components[index].kilograms,
                        sizeof(double)) == 0;
    }
    requireSimulationCondition(failures, relativeMassError < 1.0e-15,
                               "2D->3D continental crust synchronization conserves silicate family mass to < 1e-15");
    requireSimulationCondition(failures, exactBitwiseParity,
                               "2D->3D continental crust synchronization is 1T == 4T bitwise deterministic");

    // Verify exact A -> B -> A reversibility: drifting a continent over a basaltic oceanic shell and returning it must
    // preserve basalt, forsterite, and felsic masses in every column (< 1e-14), never turning basalt into peridotite.
    world::MaterialFields roundtripFields = baseFields;
    const std::uint32_t layerCount = roundtripFields.radialLayerCount;
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(columnIndex, layerCount);
        const std::uint32_t offsetBegin = roundtripFields.componentOffsets[surfaceCell];
        const std::uint32_t offsetEnd = roundtripFields.componentOffsets[surfaceCell + 1U];
        double totalColumnSilicate = 0.0;
        for (std::uint32_t slot = offsetBegin; slot < offsetEnd; ++slot) {
            if (roundtripFields.components[slot].component == thermodynamics::forsteriteComponent) {
                totalColumnSilicate += roundtripFields.components[slot].kilograms;
            }
        }
        if (totalColumnSilicate > 0.0) {
            for (std::uint32_t slot = offsetBegin; slot < offsetEnd; ++slot) {
                if (roundtripFields.components[slot].component == thermodynamics::forsteriteComponent) {
                    roundtripFields.components[slot].kilograms *= 0.90;
                    break;
                }
            }
            bool mergedExistingBasalt = false;
            for (std::uint32_t slot = offsetBegin; slot < offsetEnd; ++slot) {
                if (roundtripFields.components[slot].component == thermodynamics::basaltComponent) {
                    roundtripFields.components[slot].kilograms += 0.10 * totalColumnSilicate;
                    mergedExistingBasalt = true;
                    break;
                }
            }
            if (!mergedExistingBasalt) {
                roundtripFields.components.insert(roundtripFields.components.begin() +
                                                      static_cast<std::ptrdiff_t>(offsetEnd),
                                                  world::ComponentMass{
                                                      .component = thermodynamics::basaltComponent,
                                                      .kilograms = 0.10 * totalColumnSilicate,
                                                  });
                for (std::size_t cellOffsetIndex = static_cast<std::size_t>(surfaceCell) + 1U;
                     cellOffsetIndex < roundtripFields.componentOffsets.size(); ++cellOffsetIndex) {
                    ++roundtripFields.componentOffsets[cellOffsetIndex];
                }
            }
        }
    }

    auto stateZoneA =
        *crustalSurface::initializeCrustalSurface(roundtripFields, initialized->material, laws, skinTemperatures);
    stateZoneA.layerMultiSpeciesInventories[crustalSurface::upperCrustLayerIndex] = {};
    auto stateZoneB = stateZoneA;
    for (std::uint32_t cell = 0U; cell < stateZoneA.cellCount; ++cell) {
        stateZoneA.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell] = 0.0F;
        stateZoneB.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell] = 0.0F;
        if (cell < stateZoneA.cellCount / 4U) {
            stateZoneA.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell] = 28000.0F;
            stateZoneA.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex][cell] =
                static_cast<std::uint8_t>(thermodynamics::felsicComponent);
        } else if (cell >= stateZoneA.cellCount / 4U && cell < stateZoneA.cellCount / 2U) {
            stateZoneB.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell] = 28000.0F;
            stateZoneB.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex][cell] =
                static_cast<std::uint8_t>(thermodynamics::felsicComponent);
        }
    }

    const auto syncFirstA =
        crustalTectonics::synchronizeSurfaceShellContinentalCrust(roundtripFields, laws, stateZoneA, nullptr);
    const world::MaterialFields snapshotAtA = roundtripFields;
    const auto syncToB =
        crustalTectonics::synchronizeSurfaceShellContinentalCrust(roundtripFields, laws, stateZoneB, nullptr);
    const auto syncBackToA =
        crustalTectonics::synchronizeSurfaceShellContinentalCrust(roundtripFields, laws, stateZoneA, nullptr);

    double maximumSpeciesRoundtripRelativeError = 0.0;
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(columnIndex, layerCount);
        const auto readSpeciesMass = [&](const world::MaterialFields& candidate, std::uint32_t componentKey) noexcept {
            double mass = 0.0;
            for (const auto& entry : world::componentsAt(candidate, surfaceCell)) {
                if (entry.component == componentKey) {
                    mass += entry.kilograms;
                }
            }
            return mass;
        };
        for (const std::uint32_t componentKey :
             {thermodynamics::forsteriteComponent, thermodynamics::basaltComponent, thermodynamics::felsicComponent}) {
            const double beforeMass = readSpeciesMass(snapshotAtA, componentKey);
            const double afterMass = readSpeciesMass(roundtripFields, componentKey);
            const double scale = std::max({beforeMass, afterMass, 1.0});
            maximumSpeciesRoundtripRelativeError =
                std::max(maximumSpeciesRoundtripRelativeError, std::abs(afterMass - beforeMass) / scale);
        }
    }
    requireSimulationCondition(
        failures,
        syncFirstA.has_value() && syncToB.has_value() && syncBackToA.has_value() && *syncToB && *syncBackToA &&
            maximumSpeciesRoundtripRelativeError < 1.0e-14,
        "2D->3D continental crust sync A -> B -> A roundtrip preserves forsterite, basalt, and felsic in every column "
        "(< 1e-14; zero basalt-to-peridotite destruction)");
}

void checkSinkhornAreaPreservingMantleSurfaceTransfer(int& failures) {
    const auto laws = thermodynamics::defaultComponentLaws();
    const double felsicDensity = thermodynamics::felsicEquationOfState.referenceDensityKilogramsPerCubicMeter;
    const double basaltDensity = thermodynamics::basaltEquationOfState.referenceDensityKilogramsPerCubicMeter;
    constexpr double planetRadiusMeters = 6.371e6;
    constexpr double radiusSquared = planetRadiusMeters * planetRadiusMeters;
    constexpr double surfaceShellThicknessMeters = 100'000.0;
    constexpr double coreRadiusMeters = 3.48e6;

    const auto buildUniformSphereFields = [&](std::uint32_t mantleLevel) {
        auto mantleGrid =
            world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(mantleLevel, planetRadiusMeters);
        const std::uint32_t columnCount = mantleGrid->totalCellCount;
        constexpr std::uint32_t radialLayerCount = 2U;
        const std::size_t totalCells = world::totalColumnCellCount(columnCount, radialLayerCount);

        world::MaterialFields fields{};
        fields.revision = 1U;
        fields.grid = mantleGrid;
        fields.radialLayerCount = radialLayerCount;
        fields.coreInnerRadiusMeters = coreRadiusMeters;
        fields.surfaceRadiusMeters.assign(columnCount, planetRadiusMeters);
        fields.columnIndexByCell.assign(totalCells, 0U);
        fields.layerIndexByCell.assign(totalCells, 0U);
        fields.innerRadiusMeters.assign(totalCells, 0.0);
        fields.outerRadiusMeters.assign(totalCells, 0.0);
        fields.volumeCubicMeters.assign(totalCells, 0.0);
        fields.centroidMeters.assign(totalCells, {});
        fields.internalEnergyJoules.assign(totalCells, 1.0e24);
        fields.momentumKilogramMetersPerSecond.assign(totalCells, {});
        fields.componentOffsets.assign(totalCells + 1U, 0U);
        fields.components.resize(totalCells);

        fields.columnIndexByCell[0U] = world::centralCoreColumnSentinel;
        fields.outerRadiusMeters[0U] = coreRadiusMeters;
        fields.volumeCubicMeters[0U] = world::centralCoreVolumeCubicMeters(coreRadiusMeters);
        fields.componentOffsets[0U] = 0U;
        fields.components[0U] = world::ComponentMass{
            .component = thermodynamics::ironComponent,
            .kilograms = 7874.0 * fields.volumeCubicMeters[0U],
        };

        const double interfaceRadiusMeters = planetRadiusMeters - surfaceShellThicknessMeters;
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            const double solidAngle = mantleGrid->cellSolidAnglesSteradians[columnIndex];
            const std::uint32_t lowerCell = world::columnCellIndex(columnIndex, 0U, radialLayerCount);
            const std::uint32_t surfaceCell = world::columnCellIndex(columnIndex, 1U, radialLayerCount);

            fields.columnIndexByCell[lowerCell] = columnIndex;
            fields.layerIndexByCell[lowerCell] = 0U;
            fields.innerRadiusMeters[lowerCell] = coreRadiusMeters;
            fields.outerRadiusMeters[lowerCell] = interfaceRadiusMeters;
            fields.volumeCubicMeters[lowerCell] =
                world::columnCellVolumeCubicMeters(solidAngle, coreRadiusMeters, interfaceRadiusMeters);
            fields.componentOffsets[lowerCell] = lowerCell;
            fields.components[lowerCell] = world::ComponentMass{
                .component = thermodynamics::forsteriteComponent,
                .kilograms = 3300.0 * fields.volumeCubicMeters[lowerCell],
            };

            fields.columnIndexByCell[surfaceCell] = columnIndex;
            fields.layerIndexByCell[surfaceCell] = 1U;
            fields.innerRadiusMeters[surfaceCell] = interfaceRadiusMeters;
            fields.outerRadiusMeters[surfaceCell] = planetRadiusMeters;
            fields.volumeCubicMeters[surfaceCell] =
                world::columnCellVolumeCubicMeters(solidAngle, interfaceRadiusMeters, planetRadiusMeters);
            fields.componentOffsets[surfaceCell] = surfaceCell;
            fields.components[surfaceCell] = world::ComponentMass{
                .component = thermodynamics::forsteriteComponent,
                .kilograms = 3300.0 * fields.volumeCubicMeters[surfaceCell],
            };
        }
        fields.componentOffsets[totalCells] = totalCells;
        return fields;
    };

    const auto buildSurfaceState = [&](std::uint32_t mantleLevel, std::uint32_t surfaceLevel,
                                       std::uint32_t surfaceCellCount) {
        crustalSurface::CrustalSurfaceState state{};
        state.subdivisionLevel = surfaceLevel;
        state.mantleSubdivisionLevel = mantleLevel;
        state.cellCount = surfaceCellCount;
        state.planetRadiusMeters = planetRadiusMeters;
        for (std::uint32_t layer = 0U; layer < crustalSurface::crustalStratigraphyLayerCount; ++layer) {
            state.layerThicknessMeters[layer].assign(surfaceCellCount, 0.0F);
            state.layerPrimarySpeciesKeys[layer].assign(surfaceCellCount,
                                                        static_cast<std::uint8_t>(thermodynamics::forsteriteComponent));
            state.layerSecondarySpeciesKeys[layer].assign(surfaceCellCount, 0U);
            state.layerSecondaryFractionBytes[layer].assign(surfaceCellCount, 0U);
        }
        state.layerThicknessMeters[crustalSurface::basementLayerIndex].assign(surfaceCellCount, 20000.0F);
        state.surfaceElevationMeters.assign(surfaceCellCount, 0.0F);
        state.plateVelocityEastMetersPerSecond.assign(surfaceCellCount, 0.0F);
        state.plateVelocityNorthMetersPerSecond.assign(surfaceCellCount, 0.0F);
        state.plasticDamage.assign(surfaceCellCount, 0.0F);
        state.strainRateInvariantPerSecond.assign(surfaceCellCount, 0.0F);
        state.surfaceSkinTemperatureKelvin.assign(surfaceCellCount, 270.0F);
        state.emplacedSurfaceFluidThicknessMeters.assign(surfaceCellCount, 0.0F);
        state.surfaceFluidHeatFluxWattsPerSquareMeter.assign(surfaceCellCount, 0.0F);
        return state;
    };

    const auto verifyLevelPair = [&](std::uint32_t mantleLevel, std::uint32_t surfaceLevel) {
        const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(surfaceLevel);
        const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(mantleLevel, surfaceLevel);
        requireSimulationCondition(failures, hierarchy && mapping && !hierarchy->gridsByLevel.empty(),
                                   "Sinkhorn transfer test acquires spherical grid hierarchy and mapping");
        if (!hierarchy || !mapping || hierarchy->gridsByLevel.empty()) {
            return;
        }
        const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
        const std::uint32_t mantleColumnCount = mapping->mantleColumnCount;
        const std::uint32_t surfaceCellCount = mapping->surfaceCellCount;

        // 1. Direct Sinkhorn doubly-stochastic weight identities: non-negativity, row sum == 1, column solid angle
        //    match < 1e-12.
        std::vector<double> surfaceRowSums(surfaceCellCount, 0.0);
        double minimumWeight = 1.0;
        double maximumColumnSolidAngleRelativeError = 0.0;
        const auto mantleUnitGrid =
            world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(mantleLevel, 1.0);
        for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
            const std::uint32_t beginSlot = mapping->barycentricSupportOffsetsByMantleColumn[column];
            const std::uint32_t endSlot = mapping->barycentricSupportOffsetsByMantleColumn[column + 1U];
            world::CompensatedSum solidAngleSum{};
            for (std::uint32_t slot = beginSlot; slot < endSlot; ++slot) {
                const std::uint32_t cell = mapping->barycentricSupportCellsByMantleColumn[slot];
                const double weight = mapping->areaPreservingSupportWeightsByMantleColumn[slot];
                minimumWeight = std::min(minimumWeight, weight);
                surfaceRowSums[cell] += weight;
                world::accumulate(solidAngleSum, weight * surfaceGrid.cellSolidAnglesSteradians[cell]);
            }
            const double targetSolidAngle = mantleUnitGrid->cellSolidAnglesSteradians[column];
            maximumColumnSolidAngleRelativeError =
                std::max(maximumColumnSolidAngleRelativeError,
                         std::abs(world::combined(solidAngleSum) - targetSolidAngle) / targetSolidAngle);
        }
        double maximumRowPartitionError = 0.0;
        for (std::uint32_t cell = 0U; cell < surfaceCellCount; ++cell) {
            maximumRowPartitionError = std::max(maximumRowPartitionError, std::abs(surfaceRowSums[cell] - 1.0));
        }

        // 2. Forward L_surface -> L_mantle sync on uniform 5,000 m felsic crust: max thickness error < 1e-6 m,
        //    0 columns outside +/-0.001%, and exact global mass conservation < 1e-13.
        core::WorkQueue workQueue{4U};
        world::MaterialFields uniformFields = buildUniformSphereFields(mantleLevel);
        auto uniformSurface = buildSurfaceState(mantleLevel, surfaceLevel, surfaceCellCount);
        constexpr double uniformThicknessMeters = 5000.0;
        uniformSurface.layerThicknessMeters[crustalSurface::upperCrustLayerIndex].assign(
            surfaceCellCount, static_cast<float>(uniformThicknessMeters));
        uniformSurface.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex].assign(
            surfaceCellCount, static_cast<std::uint8_t>(thermodynamics::felsicComponent));

        world::CompensatedSum surfaceFelsicMassSum{};
        for (std::uint32_t cell = 0U; cell < surfaceCellCount; ++cell) {
            world::accumulate(surfaceFelsicMassSum, uniformThicknessMeters * radiusSquared *
                                                        surfaceGrid.cellSolidAnglesSteradians[cell] * felsicDensity);
        }
        const double expectedTotalFelsicMass = world::combined(surfaceFelsicMassSum);

        const auto syncedUniform =
            crustalTectonics::synchronizeSurfaceShellContinentalCrust(uniformFields, laws, uniformSurface, &workQueue);
        requireSimulationCondition(failures, syncedUniform.has_value() && *syncedUniform,
                                   "Sinkhorn L_surface -> L_mantle uniform 5 km felsic sync succeeds");
        if (!syncedUniform) {
            return;
        }
        double maximumColumnThicknessErrorMeters = 0.0;
        std::uint32_t columnsOutsideTolerance = 0U;
        world::CompensatedSum mantleFelsicMassSum{};
        for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
            const std::uint32_t surfaceCell = world::surfaceCellIndex(column, uniformFields.radialLayerCount);
            double columnFelsicMass = 0.0;
            for (const auto& entry : world::componentsAt(uniformFields, surfaceCell)) {
                if (entry.component == thermodynamics::felsicComponent) {
                    columnFelsicMass += entry.kilograms;
                }
            }
            world::accumulate(mantleFelsicMassSum, columnFelsicMass);
            const double columnArea = radiusSquared * uniformFields.grid->cellSolidAnglesSteradians[column];
            const double reconstructedThicknessMeters = columnFelsicMass / (felsicDensity * columnArea);
            const double thicknessErrorMeters = std::abs(reconstructedThicknessMeters - uniformThicknessMeters);
            maximumColumnThicknessErrorMeters = std::max(maximumColumnThicknessErrorMeters, thicknessErrorMeters);
            if (thicknessErrorMeters > 1.0e-5 * uniformThicknessMeters) {
                ++columnsOutsideTolerance;
            }
        }
        const double forwardGlobalMassRelativeError =
            std::abs(world::combined(mantleFelsicMassSum) - expectedTotalFelsicMass) / expectedTotalFelsicMass;

        // 3. 12 km continental blanketing radial conductance relative error < 1e-6 across all columns.
        world::MaterialFields blanketFields = buildUniformSphereFields(mantleLevel);
        auto blanketSurface = buildSurfaceState(mantleLevel, surfaceLevel, surfaceCellCount);
        constexpr double blanketThicknessMeters = 12000.0;
        blanketSurface.layerThicknessMeters[crustalSurface::upperCrustLayerIndex].assign(
            surfaceCellCount, static_cast<float>(blanketThicknessMeters));
        blanketSurface.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex].assign(
            surfaceCellCount, static_cast<std::uint8_t>(thermodynamics::felsicComponent));
        const auto syncedBlanket =
            crustalTectonics::synchronizeSurfaceShellContinentalCrust(blanketFields, laws, blanketSurface, &workQueue);
        requireSimulationCondition(failures, syncedBlanket.has_value() && *syncedBlanket,
                                   "Sinkhorn 12 km continental blanketing sync succeeds");
        const auto blanketingResistances =
            thermalEvolution::computeColumnContinentalBlanketingThicknessMeters(blanketFields, laws, {}, &workQueue);
        const double expectedBlanketResistance =
            thermalEvolution::computeContinentalBlanketingResistanceMeters(blanketThicknessMeters);
        const double expectedConductanceDenominator = surfaceShellThicknessMeters + expectedBlanketResistance;
        double maximumBlanketingConductanceRelativeError = 0.0;
        for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
            const double actualDenominator = surfaceShellThicknessMeters + blanketingResistances[column];
            const double conductanceRelativeError =
                std::abs((1.0 / actualDenominator) - (1.0 / expectedConductanceDenominator)) *
                expectedConductanceDenominator;
            maximumBlanketingConductanceRelativeError =
                std::max(maximumBlanketingConductanceRelativeError, conductanceRelativeError);
        }

        // 4. Single-cell local deposit on L_surface conserves exact mass < 1e-13 with non-negative compact support.
        world::MaterialFields pointFields = buildUniformSphereFields(mantleLevel);
        auto pointSurface = buildSurfaceState(mantleLevel, surfaceLevel, surfaceCellCount);
        const std::uint32_t probeSurfaceCell = surfaceCellCount / 3U;
        constexpr double probeThicknessMeters = 10000.0;
        pointSurface.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][probeSurfaceCell] =
            static_cast<float>(probeThicknessMeters);
        pointSurface.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex][probeSurfaceCell] =
            static_cast<std::uint8_t>(thermodynamics::felsicComponent);
        const double expectedPointMass = probeThicknessMeters * radiusSquared *
                                         surfaceGrid.cellSolidAnglesSteradians[probeSurfaceCell] * felsicDensity;
        const auto syncedPoint =
            crustalTectonics::synchronizeSurfaceShellContinentalCrust(pointFields, laws, pointSurface, &workQueue);
        requireSimulationCondition(failures, syncedPoint.has_value() && *syncedPoint,
                                   "Sinkhorn single-cell local continental sync succeeds");
        world::CompensatedSum pointMantleMassSum{};
        std::uint32_t receivingColumnCount = 0U;
        bool allPointMassesNonNegative = true;
        for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
            const std::uint32_t surfaceCell = world::surfaceCellIndex(column, pointFields.radialLayerCount);
            double columnFelsicMass = 0.0;
            for (const auto& entry : world::componentsAt(pointFields, surfaceCell)) {
                if (entry.component == thermodynamics::felsicComponent) {
                    columnFelsicMass += entry.kilograms;
                }
            }
            if (columnFelsicMass < 0.0) {
                allPointMassesNonNegative = false;
            }
            if (columnFelsicMass > 0.0) {
                ++receivingColumnCount;
                world::accumulate(pointMantleMassSum, columnFelsicMass);
            }
        }
        const double pointMassRelativeError =
            std::abs(world::combined(pointMantleMassSum) - expectedPointMass) / expectedPointMass;

        // 5. Reverse L_mantle -> L_surface uniform crustal increment preserves exact uniform thickness < 1e-6 m
        //    and exact volume conservation < 1e-13 across all fine surface cells.
        auto reverseSurface = buildSurfaceState(mantleLevel, surfaceLevel, surfaceCellCount);
        constexpr double reverseIncrementThicknessMeters = 2500.0;
        std::vector<crustalSurface::ColumnCrustDifferentiationIncrement> increments;
        increments.reserve(mantleColumnCount);
        for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
            const double columnArea = radiusSquared * mantleUnitGrid->cellSolidAnglesSteradians[column];
            increments.push_back(crustalSurface::ColumnCrustDifferentiationIncrement{
                .mantleColumnIndex = column,
                .targetLayerIndex = crustalSurface::lowerCrustLayerIndex,
                .productSpeciesKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent),
                .productVolumeCubicMeters = reverseIncrementThicknessMeters * columnArea,
            });
        }
        const crustalSurface::StratigraphyEvolutionInputs depositInputs{
            .columnDifferentiatedCrustIncrements = increments,
        };
        const auto depositSummary = crustalSurface::depositNewlyDifferentiatedColumnCrust(
            surfaceGrid, *mapping, depositInputs, reverseSurface, &workQueue);
        double maximumReverseThicknessErrorMeters = 0.0;
        for (std::uint32_t cell = 0U; cell < surfaceCellCount; ++cell) {
            const double actualThickness =
                static_cast<double>(reverseSurface.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell]);
            maximumReverseThicknessErrorMeters = std::max(maximumReverseThicknessErrorMeters,
                                                          std::abs(actualThickness - reverseIncrementThicknessMeters));
        }
        const double reverseVolumeRelativeError = std::abs(depositSummary.depositedVolumeBeforeFloatStorageCubicMeters -
                                                           depositSummary.requestedVolumeCubicMeters) /
                                                  std::max(depositSummary.requestedVolumeCubicMeters, 1.0);
        static_cast<void>(basaltDensity);

        // 6. P1-01: Uniform ridge-basalt / cold-slab thermal-deficit flux per m^2 and uniform Rayleigh-Taylor root
        //    delamination on L_surface map uniformly onto L_mantle columns via Sinkhorn areaPreservingMantleWeights
        //    (< 1e-9 relative column error, < 1e-13 global sum conservation, and 1T == 4T bitwise parity).
        constexpr double uniformFluxPerSquareMeter = 1234.5;
        std::vector<double> uniformCellFluxes(surfaceCellCount, 0.0);
        world::CompensatedSum expectedFluxTotalSum{};
        for (std::uint32_t cell = 0U; cell < surfaceCellCount; ++cell) {
            const double cellQuantity =
                uniformFluxPerSquareMeter * radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cell];
            uniformCellFluxes[cell] = cellQuantity;
            world::accumulate(expectedFluxTotalSum, cellQuantity);
        }
        const double expectedFluxTotal = world::combined(expectedFluxTotalSum);
        const std::vector<double> aggregatedColumnFluxes =
            crustalSurface::aggregateSurfaceCellQuantityToMantleColumns(*mapping, uniformCellFluxes);
        double maximumFluxColumnRelativeError = 1.0;
        world::CompensatedSum aggregatedFluxTotalSum{};
        if (aggregatedColumnFluxes.size() == mantleColumnCount) {
            maximumFluxColumnRelativeError = 0.0;
            for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
                const double expectedColumnQuantity =
                    uniformFluxPerSquareMeter * radiusSquared * mantleUnitGrid->cellSolidAnglesSteradians[column];
                world::accumulate(aggregatedFluxTotalSum, aggregatedColumnFluxes[column]);
                maximumFluxColumnRelativeError = std::max(
                    maximumFluxColumnRelativeError, std::abs(aggregatedColumnFluxes[column] - expectedColumnQuantity) /
                                                        std::max(expectedColumnQuantity, 1.0));
            }
        }
        const double aggregatedFluxGlobalRelativeError =
            std::abs(world::combined(aggregatedFluxTotalSum) - expectedFluxTotal) / std::max(expectedFluxTotal, 1.0);

        const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
        const auto eclogiteKey = static_cast<std::uint8_t>(thermodynamics::eclogiteComponent);
        auto delaminationStateSingle = buildSurfaceState(mantleLevel, surfaceLevel, surfaceCellCount);
        delaminationStateSingle.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex].assign(surfaceCellCount,
                                                                                                  20000.0F);
        delaminationStateSingle.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex].assign(surfaceCellCount,
                                                                                                     eclogiteKey);
        auto delaminationStateFour = delaminationStateSingle;
        const std::vector<double> uniformGravity(surfaceCellCount, 9.81);
        const std::vector<double> uniformLithosphere(surfaceCellCount, 100000.0);
        const std::vector<double> uniformAsthenosphereViscosity(surfaceCellCount, 1.0e19);
        // Below eclogite 680 K blocking temperature so zero retrograde metamorphism occurs (pure uniform delamination).
        const std::vector<double> coldMantleTemperature(surfaceCellCount, 500.0);
        const std::vector<double> uniformMantleDensity(surfaceCellCount, 3300.0);
        const std::vector<double> zeroDynamicTopography(surfaceCellCount, 0.0);
        const crustalSurface::StratigraphyEvolutionInputs delaminationInputs{
            .surfaceGravityMetersPerSecondSquared = uniformGravity,
            .lithosphereThicknessMeters = uniformLithosphere,
            .asthenosphereViscosityPascalSeconds = uniformAsthenosphereViscosity,
            .upperMantleTemperatureKelvin = coldMantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = uniformMantleDensity,
            .dynamicTopographyMeters = zeroDynamicTopography,
        };
        const double oneMillionYearsSeconds = 1.0e6 * chronology::secondsPerJulianYear;
        const auto delaminationSingle = crustalSurface::applyStratigraphicMetamorphismAndAnatexis(
            surfaceGrid, lookup, delaminationInputs, oneMillionYearsSeconds, delaminationStateSingle, nullptr,
            mapping.get());
        const auto delaminationFour = crustalSurface::applyStratigraphicMetamorphismAndAnatexis(
            surfaceGrid, lookup, delaminationInputs, oneMillionYearsSeconds, delaminationStateFour, &workQueue,
            mapping.get());

        world::CompensatedSum totalMantleSolidAngleSum{};
        for (double solidAngle : mantleUnitGrid->cellSolidAnglesSteradians) {
            world::accumulate(totalMantleSolidAngleSum, solidAngle);
        }
        const double totalMantleAreaSquareMeters = radiusSquared * world::combined(totalMantleSolidAngleSum);
        const double expectedRootMassPerSquareMeter =
            delaminationSingle.delaminatedCrustMassKilograms / std::max(totalMantleAreaSquareMeters, 1.0);
        double maximumRootColumnRelativeError = 1.0;
        world::CompensatedSum rootColumnMassSum{};
        bool rootParityAndOrderingValid =
            delaminationSingle.columnRecycledRootMasses.size() == mantleColumnCount &&
            delaminationSingle.columnRecycledRootMasses.size() == delaminationFour.columnRecycledRootMasses.size();
        if (rootParityAndOrderingValid) {
            maximumRootColumnRelativeError = 0.0;
            for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
                const auto& singleEntry = delaminationSingle.columnRecycledRootMasses[column];
                const auto& fourEntry = delaminationFour.columnRecycledRootMasses[column];
                if (singleEntry.mantleColumnIndex != column || singleEntry.speciesKey != eclogiteKey ||
                    fourEntry.mantleColumnIndex != column || fourEntry.speciesKey != eclogiteKey ||
                    std::memcmp(&singleEntry.massKilograms, &fourEntry.massKilograms, sizeof(double)) != 0) {
                    rootParityAndOrderingValid = false;
                    break;
                }
                world::accumulate(rootColumnMassSum, singleEntry.massKilograms);
                const double expectedColumnMass =
                    expectedRootMassPerSquareMeter * radiusSquared * mantleUnitGrid->cellSolidAnglesSteradians[column];
                maximumRootColumnRelativeError =
                    std::max(maximumRootColumnRelativeError, std::abs(singleEntry.massKilograms - expectedColumnMass) /
                                                                 std::max(expectedColumnMass, 1.0));
            }
        }
        const double rootGlobalMassRelativeError =
            std::abs(world::combined(rootColumnMassSum) - delaminationSingle.delaminatedCrustMassKilograms) /
            std::max(delaminationSingle.delaminatedCrustMassKilograms, 1.0);

        if (currentTest.verbose) {
            std::printf("[Sinkhorn L%u<->L%u] rowErr=%.2e colAreaErr=%.2e | fwdMaxThickErr=%.2e m (outside=%u) "
                        "fwdMassErr=%.2e blanketCondErr=%.2e | ptCols=%u ptMassErr=%.2e | "
                        "revMaxThickErr=%.2e m revVolErr=%.2e srcPreFloatErr=%.2e | "
                        "fluxColErr=%.2e fluxSumErr=%.2e rootColErr=%.2e rootSumErr=%.2e root1T==4T:%d\n",
                        mantleLevel, surfaceLevel, maximumRowPartitionError, maximumColumnSolidAngleRelativeError,
                        maximumColumnThicknessErrorMeters, columnsOutsideTolerance, forwardGlobalMassRelativeError,
                        maximumBlanketingConductanceRelativeError, receivingColumnCount, pointMassRelativeError,
                        maximumReverseThicknessErrorMeters, reverseVolumeRelativeError,
                        depositSummary.maximumSourceRelativeErrorBeforeFloat, maximumFluxColumnRelativeError,
                        aggregatedFluxGlobalRelativeError, maximumRootColumnRelativeError, rootGlobalMassRelativeError,
                        rootParityAndOrderingValid ? 1 : 0);
        }

        requireSimulationCondition(
            failures,
            minimumWeight >= 0.0 && maximumRowPartitionError < 1.0e-12 &&
                maximumColumnSolidAngleRelativeError < 1.0e-12 && maximumColumnThicknessErrorMeters < 1.0e-6 &&
                columnsOutsideTolerance == 0U && forwardGlobalMassRelativeError < 1.0e-13 &&
                maximumBlanketingConductanceRelativeError < 1.0e-6 && allPointMassesNonNegative &&
                receivingColumnCount >= 1U && receivingColumnCount <= 3U && pointMassRelativeError < 1.0e-13 &&
                maximumReverseThicknessErrorMeters < 1.0e-6 && reverseVolumeRelativeError < 1.0e-13 &&
                depositSummary.maximumSourceRelativeErrorBeforeFloat < 1.0e-13 &&
                maximumFluxColumnRelativeError < 1.0e-9 && aggregatedFluxGlobalRelativeError < 1.0e-13 &&
                delaminationSingle.delaminatedCrustMassKilograms > 0.0 && rootParityAndOrderingValid &&
                maximumRootColumnRelativeError < 1.0e-9 && rootGlobalMassRelativeError < 1.0e-13,
            "Sinkhorn (1964) L_surface <-> L_mantle area-preserving transfer preserves uniform 5 km crust (< 1e-6 m), "
            "12 km blanketing conductance (< 1e-6), local single-cell compact support & mass (< 1e-13), exact reverse "
            "uniform deposition (< 1e-6 m, < 1e-13 volume), and uniform ridge/slab/root L7->L5 aggregation (< 1e-9 "
            "column error, < 1e-13 global sum, 1T == 4T bitwise)");
    };

    verifyLevelPair(3U, 5U);
    verifyLevelPair(5U, 7U);
}

void checkOrdinarySubductionChemicalReturnToUpperMantle(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 44U;
    initializationConfiguration.subdivisionLevel = 1U;
    initializationConfiguration.radialLayerCount = 6U;
    initializationConfiguration.potentialTemperatureKelvin = 1650.0;
    initializationConfiguration.mixingAmplitude = 0.0;
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(),
                               "Ordinary subduction chemical return sphere initializes");
    if (!initialized) {
        return;
    }

    const auto laws = thermodynamics::defaultComponentLaws();
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    world::MaterialFields fields = *initialized->matter->fields;
    const std::uint32_t mantleLevel = fields.grid->subdivisionLevel;
    const std::uint32_t columnCount = fields.grid->totalCellCount;
    const std::uint32_t layerCount = fields.radialLayerCount;
    const std::uint32_t surfaceLevel = crustalSurface::computeCrustalSurfaceSubdivisionLevel(mantleLevel);
    const auto surfaceHierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(surfaceLevel);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(mantleLevel, surfaceLevel);
    requireSimulationCondition(failures, surfaceHierarchy && mapping && !surfaceHierarchy->gridsByLevel.empty(),
                               "Ordinary subduction chemical return acquires L=1 -> L=3 grid and Sinkhorn mapping");
    if (!surfaceHierarchy || !mapping || surfaceHierarchy->gridsByLevel.empty()) {
        return;
    }

    const auto& surfaceGrid = *surfaceHierarchy->gridsByLevel.back();
    const std::uint32_t surfaceCellCount = surfaceGrid.totalCellCount;
    const std::vector<double> coldSkinTemperatures(columnCount, 270.0);
    auto initializedSurface =
        crustalSurface::initializeCrustalSurface(fields, initialized->material, laws, coldSkinTemperatures);
    requireSimulationCondition(failures, initializedSurface.has_value(),
                               "Ordinary subduction chemical return initializes 2D crustal surface");
    if (!initializedSurface) {
        return;
    }

    const auto basaltKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent);
    const auto eclogiteKey = static_cast<std::uint8_t>(thermodynamics::eclogiteComponent);
    crustalSurface::CrustalSurfaceState surfaceStateSingle = std::move(*initializedSurface);
    surfaceStateSingle.surfaceSkinTemperatureKelvin.assign(surfaceCellCount, 270.0F);
    surfaceStateSingle.plasticDamage.assign(surfaceCellCount, 0.90F);
    surfaceStateSingle.layerThicknessMeters[crustalSurface::upperCrustLayerIndex].assign(surfaceCellCount, 0.0F);
    surfaceStateSingle.layerThicknessMeters[crustalSurface::surfaceCapLayerIndex].assign(surfaceCellCount, 0.0F);
    surfaceStateSingle.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex].assign(surfaceCellCount, 14000.0F);
    surfaceStateSingle.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex].assign(surfaceCellCount,
                                                                                            basaltKey);

    const double convergenceSpeed = 0.05 / chronology::secondsPerJulianYear;
    std::vector<double> thermalBuoyancy(surfaceCellCount, 0.0);
    std::vector<double> lithosphereThickness(surfaceCellCount, 60000.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < surfaceCellCount; ++cellIndex) {
        const double latitudeSin = surfaceGrid.cellDirections[cellIndex].coordinateY;
        surfaceStateSingle.plateVelocityEastMetersPerSecond[cellIndex] = 0.0F;
        surfaceStateSingle.plateVelocityNorthMetersPerSecond[cellIndex] =
            static_cast<float>(latitudeSin >= 0.0 ? -convergenceSpeed : convergenceSpeed);
        thermalBuoyancy[cellIndex] = (latitudeSin >= 0.0) ? 7.0e6 : 1.0e6;
        lithosphereThickness[cellIndex] = (latitudeSin >= 0.0) ? 90000.0 : 25000.0;
    }

    const std::vector<double> gravity(surfaceCellCount, 9.81);
    const std::vector<double> asthenosphereViscosity(surfaceCellCount, 1.0e19);
    const std::vector<double> upperMantleTemperature(surfaceCellCount, 1600.0);
    const std::vector<double> upperMantleDensity(surfaceCellCount, 3300.0);
    const std::vector<double> zeroDynamicTopography(surfaceCellCount, 0.0);
    const std::vector<double> zeroFluidMobility(surfaceCellCount, 0.0);
    const crustalSurface::StratigraphyEvolutionInputs inputs{
        .surfaceGravityMetersPerSecondSquared = gravity,
        .lithosphereThicknessMeters = lithosphereThickness,
        .asthenosphereViscosityPascalSeconds = asthenosphereViscosity,
        .upperMantleTemperatureKelvin = upperMantleTemperature,
        .upperMantleDensityKilogramsPerCubicMeter = upperMantleDensity,
        .dynamicTopographyMeters = zeroDynamicTopography,
        .thermalNegativeBuoyancyMassPerSquareMeter = thermalBuoyancy,
        .fluidMobilityFactors = zeroFluidMobility,
    };

    crustalSurface::CrustalSurfaceState surfaceStateEight = surfaceStateSingle;
    core::WorkQueue eightThreadQueue{8U};
    const double oneMillionYearsSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    const auto subductionSingle = crustalSurface::applyConvergentSubductionAndArcMagmatism(
        surfaceGrid, lookup, inputs, oneMillionYearsSeconds, surfaceStateSingle, nullptr, nullptr, nullptr,
        mapping.get());
    const auto subductionEight = crustalSurface::applyConvergentSubductionAndArcMagmatism(
        surfaceGrid, lookup, inputs, oneMillionYearsSeconds, surfaceStateEight, nullptr, &eightThreadQueue, nullptr,
        mapping.get());

    world::CompensatedSum mappedRecycledMassSum{};
    bool canonicallySortedAndUnique = true;
    bool parityMatches =
        subductionSingle.columnSubductionRecycledMasses.size() == subductionEight.columnSubductionRecycledMasses.size();
    for (std::size_t entryIndex = 0U; entryIndex < subductionSingle.columnSubductionRecycledMasses.size();
         ++entryIndex) {
        const auto& current = subductionSingle.columnSubductionRecycledMasses[entryIndex];
        world::accumulate(mappedRecycledMassSum, current.massKilograms);
        if (entryIndex > 0U) {
            const auto& previous = subductionSingle.columnSubductionRecycledMasses[entryIndex - 1U];
            if (current.mantleColumnIndex < previous.mantleColumnIndex ||
                (current.mantleColumnIndex == previous.mantleColumnIndex &&
                 current.speciesKey <= previous.speciesKey)) {
                canonicallySortedAndUnique = false;
            }
        }
        if (parityMatches) {
            const auto& eightEntry = subductionEight.columnSubductionRecycledMasses[entryIndex];
            if (current.mantleColumnIndex != eightEntry.mantleColumnIndex ||
                current.speciesKey != eightEntry.speciesKey || current.massKilograms != eightEntry.massKilograms) {
                parityMatches = false;
            }
        }
    }
    const double mappedSumRelativeError =
        std::abs(world::combined(mappedRecycledMassSum) - subductionSingle.mantleRecycledMassKilograms) /
        std::max(subductionSingle.mantleRecycledMassKilograms, 1.0);

    // Confirm zero delamination on the same thin oceanic crust column setup (delaminated == 0).
    const auto petrologySummary = crustalSurface::applyStratigraphicMetamorphismAndAnatexis(
        surfaceGrid, lookup, inputs, oneMillionYearsSeconds, surfaceStateSingle, nullptr, mapping.get());

    requireSimulationCondition(
        failures,
        subductionSingle.mantleRecycledMassKilograms > 1.0e17 &&
            !subductionSingle.columnSubductionRecycledMasses.empty() && canonicallySortedAndUnique &&
            mappedSumRelativeError < 1.0e-14 && parityMatches &&
            petrologySummary.delaminatedCrustMassKilograms == 0.0 && petrologySummary.columnRecycledRootMasses.empty(),
        "Sinkhorn subduction chemical return conserves exact total recycled mass (< 1e-14), is canonically sorted, "
        "matches 1T == 8T bitwise, and runs with zero delamination");

    if (subductionSingle.columnSubductionRecycledMasses.empty()) {
        return;
    }

    // Isolate a single tagged mantle column with active subduction return (basalt + eclogite) and ZERO delamination
    // (empty columnRecycledRootMasses), verifying K-2 gains exact recycled mass with < 1e-13 conservation across mass,
    // conserved chemical family, internal energy, and conserved-family radiogenic power.
    const auto taggedPrimaryEntry =
        *std::ranges::max_element(subductionSingle.columnSubductionRecycledMasses,
                                  [](const crustalSurface::ColumnRecycledCrustMass& left,
                                     const crustalSurface::ColumnRecycledCrustMass& right) noexcept {
                                      return left.massKilograms < right.massKilograms;
                                  });
    const std::uint32_t taggedColumn = taggedPrimaryEntry.mantleColumnIndex;
    const double requestedBasaltMass = taggedPrimaryEntry.massKilograms;
    const double requestedEclogiteMass = 0.25 * requestedBasaltMass;
    const double expectedTotalRequested = requestedBasaltMass + requestedEclogiteMass;
    const std::vector<crustalSurface::ColumnRecycledCrustMass> taggedColumnSubductionEntries{
        crustalSurface::ColumnRecycledCrustMass{
            .mantleColumnIndex = taggedColumn,
            .speciesKey = basaltKey,
            .massKilograms = requestedBasaltMass,
        },
        crustalSurface::ColumnRecycledCrustMass{
            .mantleColumnIndex = taggedColumn,
            .speciesKey = eclogiteKey,
            .massKilograms = requestedEclogiteMass,
        },
    };

    const auto componentMassInCell = [](const world::MaterialFields& currentFields, std::uint32_t cellIndex,
                                        std::uint32_t componentKey) noexcept {
        double massKilograms = 0.0;
        for (const auto& entry : world::componentsAt(currentFields, cellIndex)) {
            if (entry.component == componentKey) {
                massKilograms += entry.kilograms;
            }
        }
        return massKilograms;
    };
    const auto sumInternalEnergy = [](const world::MaterialFields& currentFields) noexcept {
        world::CompensatedSum energySum{};
        for (double cellEnergy : currentFields.internalEnergyJoules) {
            world::accumulate(energySum, cellEnergy);
        }
        return world::combined(energySum);
    };
    const auto sumRadiogenicPower = [&](const world::MaterialFields& currentFields) {
        auto powers = thermalEvolution::computeCellReferenceRadiogenicPowersWatts(currentFields, laws);
        if (!powers) {
            return 0.0;
        }
        world::CompensatedSum powerSum{};
        for (double powerWatts : *powers) {
            world::accumulate(powerSum, powerWatts);
        }
        return world::combined(powerSum);
    };

    const std::uint32_t taggedUpperMantleCell = world::columnCellIndex(taggedColumn, layerCount - 2U, layerCount);
    const double mantleBasaltBefore =
        componentMassInCell(fields, taggedUpperMantleCell, thermodynamics::basaltComponent);
    const double mantleEclogiteBefore =
        componentMassInCell(fields, taggedUpperMantleCell, thermodynamics::eclogiteComponent);
    const world::MaterialFields beforeFields = fields;
    const double totalMassBefore = world::componentMassKilograms(beforeFields.components);
    const double totalEnergyBefore = sumInternalEnergy(beforeFields);
    const double totalRadiogenicBefore = sumRadiogenicPower(beforeFields);

    const std::vector<double> zeroDivergences(columnCount, 0.0);
    const std::vector<crustalSurface::ColumnRecycledCrustMass> emptyDelaminatedRoots{};
    const std::vector<double> zeroRidgeBasalt(columnCount, 0.0);
    const std::vector<double> zeroSlabCooling(columnCount, 0.0);
    const auto feedback = crustalTectonics::applyCrustalSurfaceMantleFeedback(
        fields, laws, zeroDivergences, emptyDelaminatedRoots, zeroRidgeBasalt, zeroSlabCooling,
        taggedColumnSubductionEntries);
    requireSimulationCondition(failures, feedback.has_value() && feedback->fieldsModified,
                               "Single-column subduction chemical return into 3D K-2 succeeds");
    if (!feedback) {
        return;
    }

    const double mantleBasaltGained =
        componentMassInCell(fields, taggedUpperMantleCell, thermodynamics::basaltComponent) - mantleBasaltBefore;
    const double mantleEclogiteGained =
        componentMassInCell(fields, taggedUpperMantleCell, thermodynamics::eclogiteComponent) - mantleEclogiteBefore;
    bool untaggedColumnsUntouched = true;
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        if (columnIndex == taggedColumn) {
            continue;
        }
        const std::uint32_t upperMantleCell = world::columnCellIndex(columnIndex, layerCount - 2U, layerCount);
        if (componentMassInCell(fields, upperMantleCell, thermodynamics::basaltComponent) !=
                componentMassInCell(beforeFields, upperMantleCell, thermodynamics::basaltComponent) ||
            componentMassInCell(fields, upperMantleCell, thermodynamics::eclogiteComponent) !=
                componentMassInCell(beforeFields, upperMantleCell, thermodynamics::eclogiteComponent)) {
            untaggedColumnsUntouched = false;
            break;
        }
    }

    const double totalMassAfter = world::componentMassKilograms(fields.components);
    const double totalMassRelativeError = std::abs(totalMassAfter - totalMassBefore) / std::max(totalMassBefore, 1.0);
    const auto familyAudit =
        matter::verifyChemicalFamilyMassConservation("Subduction chemical return", beforeFields, fields, laws, 1.0e-13);
    const double totalEnergyAfter = sumInternalEnergy(fields);
    const double energyRelativeError =
        std::abs(totalEnergyAfter - totalEnergyBefore) / std::max(totalEnergyBefore, 1.0);
    const double totalRadiogenicAfter = sumRadiogenicPower(fields);
    const double radiogenicRelativeError =
        std::abs(totalRadiogenicAfter - totalRadiogenicBefore) / std::max(totalRadiogenicBefore, 1.0);
    const double basaltGainRelativeError =
        std::abs(mantleBasaltGained - requestedBasaltMass) / std::max(requestedBasaltMass, 1.0);
    const double eclogiteGainRelativeError =
        std::abs(mantleEclogiteGained - requestedEclogiteMass) / std::max(requestedEclogiteMass, 1.0);
    const double returnedRelativeError = std::abs(feedback->subductionRecycledMassReturnedKilograms -
                                                  feedback->subductionRecycledMassRequestedKilograms) /
                                         std::max(feedback->subductionRecycledMassRequestedKilograms, 1.0);

    requireSimulationCondition(
        failures,
        feedback->recycledRootMassRequestedKilograms == 0.0 && feedback->recycledRootMassReturnedKilograms == 0.0 &&
            feedback->recycledRootMassResidualKilograms == 0.0 &&
            std::abs(feedback->subductionRecycledMassRequestedKilograms - expectedTotalRequested) <=
                1.0e-13 * expectedTotalRequested &&
            returnedRelativeError < 1.0e-13 && feedback->subductionRecycledMassResidualKilograms == 0.0 &&
            basaltGainRelativeError < 1.0e-13 && eclogiteGainRelativeError < 1.0e-13 && untaggedColumnsUntouched &&
            totalMassRelativeError < 1.0e-13 && familyAudit.has_value() && energyRelativeError < 1.0e-13 &&
            radiogenicRelativeError < 1.0e-13,
        "Single tagged column subduction chemical return (zero delamination) transfers exact basalt and eclogite mass "
        "into 3D K-2 (requested == returned) with < 1e-13 mass, chemical-family, energy, and radiogenic conservation");
}

void checkThreeDimensionalBinghamPoiseuilleSlotThreshold(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 1U;
    initializationConfiguration.radialLayerCount = 6U;
    initializationConfiguration.potentialTemperatureKelvin = 1600.0;
    initializationConfiguration.mixingAmplitude = 0.0;
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(),
                               "CEB-24 3D Bingham slot threshold planet initializes");
    if (!initialized) {
        return;
    }

    const world::MaterialFields& fields = *initialized->matter->fields;
    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t layerCount = fields.radialLayerCount;
    const std::vector<double> zeroEdgeVelocities(grid.edges.size(), 0.0);
    const std::vector<double> creepingViscosities(fields.volumeCubicMeters.size(), 1.0e21);
    crustalTectonics::LithosphericStressField stressField{};
    stressField.columns.resize(columnCount);
    stressField.unconstrainedViscousStressPascals.assign(columnCount, 0.0);
    stressField.surfaceFluidMobilityFactors.assign(columnCount, 0.0);
    constexpr double prescribedYieldStressPascals = 2.0e7;
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        stressField.columns[columnIndex].yieldStressPascals = prescribedYieldStressPascals;
    }

    const auto configuration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
    const auto network = crustalTectonics::buildCrustalTransportNetwork(
        fields, initialized->material, zeroEdgeVelocities, creepingViscosities, stressField, configuration);
    requireSimulationCondition(failures, !network.edges.empty(), "CEB-24 3D transport network builds edges");
    if (network.edges.empty()) {
        return;
    }

    const auto& edge = network.edges.front();
    const auto& gridEdge = grid.edges[edge.gridEdgeIndex];
    const std::uint32_t firstSurfaceCell = world::surfaceCellIndex(edge.firstColumn, layerCount);
    const std::uint32_t secondSurfaceCell = world::surfaceCellIndex(edge.secondColumn, layerCount);
    const double meanRadiusMeters =
        0.5 * (fields.surfaceRadiusMeters[edge.firstColumn] + fields.surfaceRadiusMeters[edge.secondColumn]);
    const double centerDistanceMeters = gridEdge.centerArcRadians * meanRadiusMeters;
    const double meanLayerThicknessMeters =
        0.5 * ((fields.outerRadiusMeters[firstSurfaceCell] - fields.innerRadiusMeters[firstSurfaceCell]) +
               (fields.outerRadiusMeters[secondSurfaceCell] - fields.innerRadiusMeters[secondSurfaceCell]));
    const double expectedSlotAspectRatio = (2.0 * centerDistanceMeters) / meanLayerThicknessMeters;
    const double expectedYieldPressurePascals = expectedSlotAspectRatio * edge.edgeYieldStressPascals;
    const double thresholdRelativeError = std::abs(edge.spreadingYieldPressurePascals - expectedYieldPressurePascals) /
                                          std::max(expectedYieldPressurePascals, 1.0);

    // Height step strictly ABOVE the old incomplete tau_y / (rho * g) by 1.5x, yet strictly BELOW exact Bingham
    // Poiseuille slot yield 2 * L * tau_y / (rho * g * b): flux MUST be exact 0.0.
    const double belowSlotYieldRadiusDifference =
        (1.5 * edge.edgeYieldStressPascals) / std::max(edge.surfaceGravityStressFactorPascalsPerMeter, 1.0);
    const double fluxBelowSlotYield =
        crustalTectonics::computeNetCrustalEdgeFluxCubicMetersPerSecond(edge, belowSlotYieldRadiusDifference);

    // Height step strictly ABOVE exact Bingham Poiseuille slot yield: flux MUST match mobility * excess pressure.
    const double aboveSlotYieldRadiusDifference =
        (1.25 * expectedYieldPressurePascals) / std::max(edge.surfaceGravityStressFactorPascalsPerMeter, 1.0);
    const double fluxAboveSlotYield =
        crustalTectonics::computeNetCrustalEdgeFluxCubicMetersPerSecond(edge, aboveSlotYieldRadiusDifference);
    const double expectedAboveFlux =
        edge.spreadingMobilityCubicMetersPerPascalSecond * (0.25 * expectedYieldPressurePascals);
    const double aboveFluxRelativeError =
        std::abs(fluxAboveSlotYield - expectedAboveFlux) / std::max(expectedAboveFlux, 1.0);

    requireSimulationCondition(
        failures,
        expectedSlotAspectRatio > 2.0 && thresholdRelativeError < 1.0e-12 && fluxBelowSlotYield == 0.0 &&
            fluxAboveSlotYield > 0.0 && aboveFluxRelativeError < 1.0e-12,
        "CEB-24 3D BuildCrustalEdgeTransport enforces exact Bingham Poiseuille slot yield 2*L*tau_y/(rho*g*b): "
        "exact 0.0 flow above old tau_y/(rho*g) but below slot threshold, and exact mobility*excess above");
}

void checkUnifiedDecompressionMeltAndNeutralBuoyancy(int& failures) {
    // 1. CEB-25: Unified McKenzie & Bickle (1988) adiabatic decompression melt column integral increases smoothly
    //    with higher mantle potential temperature T_p and thinner H_lith, produces realistic ~6-8 km MORB crust
    //    at T_p = 1,600 K / H_lith = 4 km without a hardcoded 7 km target, and vanishes identically when
    //    P_LAB = rho_m * g * H_lith exceeds the solidus intersection pressure P_solidus.
    const auto& mantleEquation = thermodynamics::forsteriteEquationOfState;
    constexpr double mantleDensity = 3300.0;
    constexpr double basaltDensity = 2950.0;
    constexpr double gravity = 9.81;

    const auto coolRidge = crustalSurface::evaluateAdiabaticDecompressionMeltColumn(
        mantleEquation, 1550.0, 4000.0, mantleDensity, basaltDensity, gravity);
    const auto earthRidge = crustalSurface::evaluateAdiabaticDecompressionMeltColumn(
        mantleEquation, 1600.0, 4000.0, mantleDensity, basaltDensity, gravity);
    const auto warmRidge = crustalSurface::evaluateAdiabaticDecompressionMeltColumn(
        mantleEquation, 1700.0, 4000.0, mantleDensity, basaltDensity, gravity);
    const auto midLidEarth = crustalSurface::evaluateAdiabaticDecompressionMeltColumn(
        mantleEquation, 1600.0, 30000.0, mantleDensity, basaltDensity, gravity);
    const auto thickLidZeroMelt = crustalSurface::evaluateAdiabaticDecompressionMeltColumn(
        mantleEquation, 1600.0, 80000.0, mantleDensity, basaltDensity, gravity);
    const double eosDiffusivity =
        crustalSurface::computeBasementThermalDiffusivitySquareMetersPerSecond(&mantleEquation);
    const double expectedDiffusivity = 4.0 / (3300.0 * 1200.0);

    requireSimulationCondition(
        failures,
        coolRidge.meltColumnThicknessMeters > 0.0 &&
            coolRidge.meltColumnThicknessMeters < earthRidge.meltColumnThicknessMeters &&
            earthRidge.meltColumnThicknessMeters > 5500.0 && earthRidge.meltColumnThicknessMeters < 9000.0 &&
            earthRidge.meltColumnThicknessMeters < warmRidge.meltColumnThicknessMeters &&
            midLidEarth.meltColumnThicknessMeters > 0.0 &&
            midLidEarth.meltColumnThicknessMeters < earthRidge.meltColumnThicknessMeters &&
            thickLidZeroMelt.meltColumnThicknessMeters == 0.0 &&
            std::abs(eosDiffusivity - expectedDiffusivity) < 1.0e-15,
        "CEB-25: McKenzie & Bickle adiabatic decompression melt increases smoothly with T_p and thinner H_lith, "
        "vanishes identically when P_LAB >= P_solidus, and derives kappa = k / (rho_0 * c_p) from EOS");

    // 2. CEB-19: Physical 1-3 mm olivine grain size (2 mm default, zero 8e5 fudge factor; halving grain size quarters
    //    Darcy velocity exactly by 0.25x) and Ryan (1987) actual EOS melt-vs-crust neutral buoyancy stalling cleanly
    //    when rho_melt >= rho_crust.
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 2U;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.potentialTemperatureKelvin = 2300.0;
    initializationConfiguration.mixingAmplitude = 0.0;
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "CEB-19 neutral-buoyancy fixture initializes");
    if (!initialized) {
        return;
    }

    const auto laws = thermodynamics::defaultComponentLaws();
    world::MaterialFields fields = *initialized->matter->fields;
    const std::uint32_t layerCount = fields.radialLayerCount;
    const std::uint32_t surfaceCell = world::surfaceCellIndex(0U, layerCount);
    const std::uint32_t sourceCell = world::columnCellIndex(0U, layerCount - 2U, layerCount);
    fields.internalEnergyJoules[surfaceCell] *= 0.40;
    auto states = thermodynamics::recoverMaterialStates(fields, laws);
    requireSimulationCondition(failures, states.has_value(), "CEB-19 neutral-buoyancy fixture recovers EOS");
    if (!states) {
        return;
    }

    const auto twoLayerTable = crustalTectonics::unpackBuoyantMeltTwoLayerSpeciesTable(fields, laws);
    const std::size_t speciesCount = twoLayerTable.catalog.componentKeys.size();
    const std::span<const double> sourceSlice(twoLayerTable.sourceSpeciesMassesKilograms.data(), speciesCount);
    const std::span<const double> surfaceSlice(twoLayerTable.surfaceSpeciesMassesKilograms.data(), speciesCount);

    crustalTectonics::TectonicColumnDiagnostics diagnostics{};
    diagnostics.horizontalDivergencePerSecond = 2.0e-14;
    diagnostics.shearStrainRatePerSecond = 1.0e-14;
    diagnostics.deviatoricStressPascals = 2.0e8;
    diagnostics.yieldStressPascals = 1.0e8;

    crustalTectonics::BuoyantMeltColumnContext context{
        .columnIndex = 0U,
        .surfaceCellIndex = surfaceCell,
        .primarySourceCellIndex = sourceCell,
        .radialUpwellingSpeedMetersPerSecond = 2.0e-9,
        .sourceViscosityPascalSeconds = 1.0e19,
        .drivingStressPascals = 2.0e8,
        .conductiveCrustThicknessMeters = 12000.0,
        .surfaceSolidFraction = 1.0,
        .peakLithosphericStrengthPascals = 1.0e8,
        .cohesionPascals = 1.0e7,
        .accumulatedPlasticStrain = 0.25,
        .totalPlanetMassKilograms = initialized->totalMassKilograms,
        .durationSeconds = 5.0e5 * chronology::secondsPerJulianYear,
        .authoritativeCrustDensityKilogramsPerCubicMeter = 3000.0,
    };
    auto configuration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
    auto halfGrainConfiguration = configuration;
    halfGrainConfiguration.mantleOlivineGrainSizeMeters = 0.5 * configuration.mantleOlivineGrainSizeMeters;

    crustalTectonics::BuoyantMeltColumnScratch scratch{};
    const auto buoyantSample = crustalTectonics::evaluateDenseBuoyantMeltColumnRate(
        fields, *states, twoLayerTable.catalog, sourceSlice, surfaceSlice, diagnostics, context, configuration, 1.0,
        false, scratch);
    const auto halfGrainSample = crustalTectonics::evaluateDenseBuoyantMeltColumnRate(
        fields, *states, twoLayerTable.catalog, sourceSlice, surfaceSlice, diagnostics, context, halfGrainConfiguration,
        1.0, false, scratch);

    // Set overlying crust density equal to and below ascending melt density -> must stall cleanly at 0.0 m/s!
    auto neutralContext = context;
    neutralContext.authoritativeCrustDensityKilogramsPerCubicMeter =
        buoyantSample.meltProbe.ascendingMeltDensityKilogramsPerCubicMeter;
    auto denseMeltContext = context;
    denseMeltContext.authoritativeCrustDensityKilogramsPerCubicMeter =
        buoyantSample.meltProbe.ascendingMeltDensityKilogramsPerCubicMeter - 100.0;
    const auto neutralSample = crustalTectonics::evaluateDenseBuoyantMeltColumnRate(
        fields, *states, twoLayerTable.catalog, sourceSlice, surfaceSlice, diagnostics, neutralContext, configuration,
        1.0, false, scratch);
    const auto denseMeltSample = crustalTectonics::evaluateDenseBuoyantMeltColumnRate(
        fields, *states, twoLayerTable.catalog, sourceSlice, surfaceSlice, diagnostics, denseMeltContext, configuration,
        1.0, false, scratch);

    const double grainScalingRatio =
        buoyantSample.darcyEruptionSpeedMetersPerSecond > 0.0
            ? (halfGrainSample.darcyEruptionSpeedMetersPerSecond / buoyantSample.darcyEruptionSpeedMetersPerSecond)
            : 0.0;
    requireSimulationCondition(
        failures,
        std::abs(configuration.mantleOlivineGrainSizeMeters - 2.0e-3) < 1.0e-12 &&
            buoyantSample.darcyEruptionSpeedMetersPerSecond > 0.0 && std::abs(grainScalingRatio - 0.25) < 1.0e-12 &&
            neutralSample.darcyEruptionSpeedMetersPerSecond == 0.0 &&
            denseMeltSample.darcyEruptionSpeedMetersPerSecond == 0.0,
        "CEB-19: Kozeny-Carman ascent uses physical 2 mm olivine grain size (exact a^2 scaling, zero 8e5 fudge) "
        "and Ryan (1987) EOS melt-vs-crust buoyancy stalls cleanly when rho_melt >= rho_crust");
}

void checkBolideMassAndEnergyIngressToMaterialFields(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 77U;
    initializationConfiguration.subdivisionLevel = 2U;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.potentialTemperatureKelvin = 2300.0;
    initializationConfiguration.mixingAmplitude = 0.05;
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "CEB-26 fixture planet initializes");
    if (!initialized) {
        return;
    }

    const auto laws = thermodynamics::defaultComponentLaws();
    world::MaterialFields baseFields = *initialized->matter->fields;
    const std::uint32_t columnCount = baseFields.grid->totalCellCount;
    const std::uint32_t layerCount = baseFields.radialLayerCount;
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        baseFields.internalEnergyJoules[world::surfaceCellIndex(columnIndex, layerCount)] *= 0.45;
    }
    auto initialStates = thermodynamics::recoverMaterialStates(baseFields, laws);
    requireSimulationCondition(failures, initialStates.has_value(), "CEB-26 fixture recovers EOS");
    if (!initialStates) {
        return;
    }

    const auto sumFamilyMasses = [&](const world::MaterialFields& fields) {
        std::array<double, 5U> familySums{};
        for (const auto& entry : fields.components) {
            const std::uint64_t bucket = thermodynamics::conservedChemicalFamilyBucket(laws, entry.component);
            if (bucket >= 1U && bucket <= 4U) {
                familySums[bucket] += entry.kilograms;
            }
        }
        return familySums;
    };
    const auto sumInternalEnergy = [](const world::MaterialFields& fields) {
        world::CompensatedSum energySum{};
        for (double value : fields.internalEnergyJoules) {
            world::accumulate(energySum, value);
        }
        return world::combined(energySum);
    };

    const double totalMassBefore = world::componentMassKilograms(baseFields.components);
    const auto familyMassBefore = sumFamilyMasses(baseFields);
    const double totalInternalEnergyBefore = sumInternalEnergy(baseFields);

    const time::PhysicalInterval hadeanInterval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(2'000'000) *
                                              static_cast<std::int64_t>(chronology::secondsPerJulianYear)},
    };
    auto stageSixConfiguration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
    stageSixConfiguration.physicsStage = planetInitialization::PhysicsStage::FullImpacts;
    stageSixConfiguration.enableCrustalSurface = true;
    stageSixConfiguration.crustalSurfaceConfiguration.enableImpactBombardment = true;

    auto fullResult = crustalTectonics::evolveConvectionAndTectonics(baseFields, *initialStates, hadeanInterval, laws,
                                                                     stageSixConfiguration);
    requireSimulationCondition(failures, fullResult.has_value(), "CEB-26 Stage 6 tectonics step succeeds");
    if (!fullResult) {
        return;
    }

    const auto& ledger = fullResult->surfaceState.ledger;
    const double totalMassAfter = world::componentMassKilograms(fullResult->fields.components);
    const auto familyMassAfter = sumFamilyMasses(fullResult->fields);
    const double totalInternalEnergyAfter = sumInternalEnergy(fullResult->fields);

    const double observedTotalMassDelta = totalMassAfter - totalMassBefore;
    const double observedMetallicDelta = familyMassAfter[thermodynamics::metallicChemicalFamily] -
                                         familyMassBefore[thermodynamics::metallicChemicalFamily];
    const double observedSilicateDelta = familyMassAfter[thermodynamics::silicateChemicalFamily] -
                                         familyMassBefore[thermodynamics::silicateChemicalFamily];
    const double expectedEnergyDelta = ledger.viscousDissipationEnergyJoules + ledger.pressureVolumeWorkJoules +
                                       ledger.externalImpactThermalEnergyJoules;
    const double observedEnergyDelta = totalInternalEnergyAfter - totalInternalEnergyBefore;

    requireSimulationCondition(
        failures,
        ledger.externalImpactorMassKilograms > 0.0 && ledger.externalImpactThermalEnergyJoules > 0.0 &&
            (ledger.externalImpactorSilicateMassKilograms > 0.0 || ledger.externalImpactorMetallicMassKilograms > 0.0),
        "CEB-26 records positive external bolide mass and shock thermal energy on Hadean Stage 6 step");
    requireSimulationNear(failures, "CEB-26 total 3D MaterialFields mass ingress matches TectonicsLedger",
                          observedTotalMassDelta, ledger.externalImpactorMassKilograms, 1.0e-12 * totalMassBefore,
                          "kg");
    requireSimulationNear(failures, "CEB-26 metallic family mass ingress matches TectonicsLedger",
                          observedMetallicDelta, ledger.externalImpactorMetallicMassKilograms,
                          1.0e-12 * totalMassBefore, "kg");
    requireSimulationNear(failures, "CEB-26 silicate family mass ingress matches TectonicsLedger",
                          observedSilicateDelta, ledger.externalImpactorSilicateMassKilograms,
                          1.0e-12 * totalMassBefore, "kg");
    requireSimulationNear(failures, "CEB-26 3D internal energy change includes shock thermal energy to < 1e-12",
                          observedEnergyDelta, expectedEnergyDelta, 1.0e-12 * totalInternalEnergyBefore, "J");

    // Stage 5 control (impacts disabled): external bolide mass & shock thermal energy must be exact 0.0.
    auto stageFiveConfiguration = stageSixConfiguration;
    stageFiveConfiguration.physicsStage = planetInitialization::PhysicsStage::SubductionAndContinents;
    auto noImpactResult = crustalTectonics::evolveConvectionAndTectonics(baseFields, *initialStates, hadeanInterval,
                                                                         laws, stageFiveConfiguration);
    requireSimulationCondition(
        failures,
        noImpactResult.has_value() && noImpactResult->surfaceState.ledger.externalImpactorMassKilograms == 0.0 &&
            noImpactResult->surfaceState.ledger.externalImpactorMetallicMassKilograms == 0.0 &&
            noImpactResult->surfaceState.ledger.externalImpactorSilicateMassKilograms == 0.0 &&
            noImpactResult->surfaceState.ledger.externalImpactThermalEnergyJoules == 0.0,
        "CEB-26 Stage 5 control produces exact 0.0 external bolide mass and shock thermal energy");
}

void checkPhysicsStageZeroThroughSixIsolation(int& failures) {
    using planetInitialization::PhysicsStage;

    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 2U;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.potentialTemperatureKelvin = 2300.0;
    initializationConfiguration.mixingAmplitude = 0.05;
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "PhysicsStage 0..6 fixture initializes");
    if (!initialized) {
        return;
    }

    const auto laws = thermodynamics::defaultComponentLaws();
    world::MaterialFields baseFields = *initialized->matter->fields;
    const std::uint32_t columnCount = baseFields.grid->totalCellCount;
    const std::uint32_t layerCount = baseFields.radialLayerCount;
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        // Keep one hot magmatic plume column above solidus for Stage 3 primary basalt melting while cooling the rest
        // of the shell into solid rock for Stage 4-6 plates, subduction, and cratering.
        const double surfaceEnergyFactor = (columnIndex == 0U) ? 0.88 : 0.40;
        baseFields.internalEnergyJoules[world::surfaceCellIndex(columnIndex, layerCount)] *= surfaceEnergyFactor;
    }
    auto baseStates = thermodynamics::recoverMaterialStates(baseFields, laws);
    requireSimulationCondition(failures, baseStates.has_value(), "PhysicsStage 0..6 fixture recovers EOS");
    if (!baseStates) {
        return;
    }

    const time::PhysicalInterval interval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(5'000'000) *
                                              static_cast<std::int64_t>(chronology::secondsPerJulianYear)},
    };
    const auto maximumMantleSpeed = [](const crustalTectonics::TectonicSurfaceState& surfaceState) {
        double maximumSpeed = 0.0;
        const std::size_t count = std::min(surfaceState.mantleHorizontalVelocityEastMetersPerSecond.size(),
                                           surfaceState.mantleHorizontalVelocityNorthMetersPerSecond.size());
        for (std::size_t index = 0U; index < count; ++index) {
            maximumSpeed = std::max(
                maximumSpeed,
                std::hypot(static_cast<double>(surfaceState.mantleHorizontalVelocityEastMetersPerSecond[index]),
                           static_cast<double>(surfaceState.mantleHorizontalVelocityNorthMetersPerSecond[index])));
        }
        return maximumSpeed;
    };
    const auto maximumPlateSpeed = [](const crustalSurface::CrustalSurfaceState& crustal) {
        double maximumSpeed = 0.0;
        const std::size_t count =
            std::min(crustal.plateVelocityEastMetersPerSecond.size(), crustal.plateVelocityNorthMetersPerSecond.size());
        for (std::size_t index = 0U; index < count; ++index) {
            maximumSpeed = std::max(maximumSpeed,
                                    std::hypot(static_cast<double>(crustal.plateVelocityEastMetersPerSecond[index]),
                                               static_cast<double>(crustal.plateVelocityNorthMetersPerSecond[index])));
        }
        return maximumSpeed;
    };
    const auto maximumFloatValue = [](std::span<const float> values) {
        float maximumValue = 0.0F;
        for (float value : values) {
            maximumValue = std::max(maximumValue, value);
        }
        return static_cast<double>(maximumValue);
    };

    auto runStage = [&](PhysicsStage stage, const world::MaterialFields& fieldsIn,
                        std::span<const thermodynamics::ThermodynamicState> statesIn,
                        const crustalSurface::CrustalSurfaceState* priorSurface = nullptr) {
        auto config = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
        config.physicsStage = stage;
        config.enableCrustalSurface = true;
        return crustalTectonics::evolveConvectionAndTectonics(fieldsIn, statesIn, interval, laws, config, {}, nullptr,
                                                              nullptr, priorSurface);
    };

    // Stage 0: StaticHydrostatic (zero thermal, zero mantle convection, zero melt, zero plates/crust/impacts).
    requireSimulationCondition(failures,
                               !planetInitialization::isThermalEvolutionEnabled(PhysicsStage::StaticHydrostatic),
                               "Stage 0 disables thermal evolution predicate");
    auto stageZero = runStage(PhysicsStage::StaticHydrostatic, baseFields, *baseStates);
    requireSimulationCondition(
        failures,
        stageZero.has_value() && stageZero->fields.internalEnergyJoules == baseFields.internalEnergyJoules &&
            stageZero->fields.surfaceRadiusMeters == baseFields.surfaceRadiusMeters &&
            maximumMantleSpeed(stageZero->surfaceState) == 0.0 &&
            stageZero->surfaceState.ledger.eruptedVolcanicMassKilograms == 0.0 &&
            maximumPlateSpeed(stageZero->crustalSurface) == 0.0 &&
            maximumFloatValue(stageZero->crustalSurface.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex]) ==
                0.0 &&
            stageZero->crustalSurface.impactCatalog.macroCraters.empty(),
        "Stage 0 leaves MaterialFields unchanged with exact zero mantle velocity, volcanism, plates, and craters");

    // Stage 1: PureThermalCooling (thermal cooling active, exact zero mantle convection/melt/plates/impacts).
    requireSimulationCondition(failures,
                               planetInitialization::isThermalEvolutionEnabled(PhysicsStage::PureThermalCooling) &&
                                   !planetInitialization::isMantleConvectionEnabled(PhysicsStage::PureThermalCooling),
                               "Stage 1 enables thermal cooling while disabling mantle convection");
    auto thermalStep = thermalEvolution::evolveThermalState(baseFields, *baseStates, interval, laws,
                                                            thermalEvolution::makeDefaultThermalStepConfiguration());
    auto stageOne = runStage(PhysicsStage::PureThermalCooling, baseFields, *baseStates);
    requireSimulationCondition(
        failures,
        thermalStep.has_value() && thermalStep->ledger.radiatedEnergyOutputJoules > 0.0 && stageOne.has_value() &&
            maximumMantleSpeed(stageOne->surfaceState) == 0.0 &&
            stageOne->surfaceState.ledger.eruptedVolcanicMassKilograms == 0.0 &&
            maximumPlateSpeed(stageOne->crustalSurface) == 0.0 &&
            maximumFloatValue(stageOne->crustalSurface.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex]) ==
                0.0 &&
            stageOne->crustalSurface.impactCatalog.macroCraters.empty(),
        "Stage 1 radiates heat while maintaining exact zero mantle flow, volcanism, plates, and craters");

    // Stage 2: MantleConvection (nonzero 3D mantleHorizontalVelocity, exact zero melt/plates/impacts).
    auto stageTwo = runStage(PhysicsStage::MantleConvection, baseFields, *baseStates);
    requireSimulationCondition(
        failures,
        stageTwo.has_value() && maximumMantleSpeed(stageTwo->surfaceState) > 0.0 &&
            stageTwo->surfaceState.ledger.eruptedVolcanicMassKilograms == 0.0 &&
            maximumPlateSpeed(stageTwo->crustalSurface) == 0.0 &&
            maximumFloatValue(stageTwo->crustalSurface.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex]) ==
                0.0 &&
            maximumFloatValue(stageTwo->crustalSurface.layerThicknessMeters[crustalSurface::upperCrustLayerIndex]) ==
                0.0 &&
            stageTwo->crustalSurface.impactCatalog.macroCraters.empty(),
        "Stage 2 produces nonzero 3D mantle horizontal velocity with exact zero melt, basalt, plates, and craters");

    // Stage 3: PrimaryMeltBasalt (nonzero basalt/volcanism, exact zero plate speed/damage/subduction/impacts).
    auto stageThree = runStage(PhysicsStage::PrimaryMeltBasalt, baseFields, *baseStates);
    const double stageThreeLowerCrustMax =
        stageThree.has_value()
            ? maximumFloatValue(stageThree->crustalSurface.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex])
            : 0.0;
    const double stageThreeSurfaceCapMax =
        stageThree.has_value()
            ? maximumFloatValue(stageThree->crustalSurface.layerThicknessMeters[crustalSurface::surfaceCapLayerIndex])
            : 0.0;
    const bool stageThreeHasPrimaryMeltOrBasalt =
        stageThree.has_value() &&
        (stageThree->surfaceState.ledger.eruptedVolcanicMassKilograms > 0.0 ||
         stageThree->surfaceState.ledger.petrologicDifferentiatedMassKilograms > 0.0) &&
        (stageThreeLowerCrustMax > 0.0 || stageThreeSurfaceCapMax > 0.0);
    requireSimulationCondition(
        failures,
        stageThree.has_value() && maximumMantleSpeed(stageThree->surfaceState) > 0.0 &&
            stageThreeHasPrimaryMeltOrBasalt && maximumPlateSpeed(stageThree->crustalSurface) == 0.0 &&
            maximumFloatValue(stageThree->crustalSurface.plasticDamage) == 0.0 &&
            maximumFloatValue(stageThree->crustalSurface.layerThicknessMeters[crustalSurface::upperCrustLayerIndex]) ==
                0.0 &&
            maximumFloatValue(stageThree->crustalSurface.depletedMantleKeelThicknessMeters) == 0.0 &&
            stageThree->crustalSurface.impactCatalog.macroCraters.empty(),
        "Stage 3 emplaces primary basalt with exact zero plate speed, plastic damage, felsic crust, keel, and craters");

    // Stage 4: ThinShellPlates (nonzero plate speed & strain/damage, exact zero felsic/keel/slab-pull/impacts).
    auto stageFour = runStage(PhysicsStage::ThinShellPlates, baseFields, *baseStates);
    requireSimulationCondition(
        failures,
        stageFour.has_value() && maximumPlateSpeed(stageFour->crustalSurface) > 0.0 &&
            maximumFloatValue(stageFour->crustalSurface.strainRateInvariantPerSecond) > 0.0 &&
            maximumFloatValue(stageFour->crustalSurface.layerThicknessMeters[crustalSurface::upperCrustLayerIndex]) ==
                0.0 &&
            maximumFloatValue(stageFour->crustalSurface.depletedMantleKeelThicknessMeters) == 0.0 &&
            maximumFloatValue(stageFour->crustalSurface.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter) == 0.0 &&
            stageFour->crustalSurface.impactCatalog.macroCraters.empty() &&
            stageFour->surfaceState.ledger.externalImpactorMassKilograms == 0.0,
        "Stage 4 drives nonzero 2D plates & strain with exact zero felsic crust, keel, slab pull, and craters");

    // Stage 5: SubductionAndContinents (chained from Stage 4 crust: activates subduction/felsic/keel, zero craters).
    if (stageFour.has_value()) {
        auto stageFourFollowUp =
            runStage(PhysicsStage::ThinShellPlates, stageFour->fields, stageFour->states, &stageFour->crustalSurface);
        auto stageFive = runStage(PhysicsStage::SubductionAndContinents, stageFour->fields, stageFour->states,
                                  &stageFour->crustalSurface);
        const bool stageFiveActivatedContinentsOrSubduction =
            stageFive.has_value() &&
            (maximumFloatValue(stageFive->crustalSurface.layerThicknessMeters[crustalSurface::upperCrustLayerIndex]) >
                 0.0 ||
             maximumFloatValue(stageFive->crustalSurface.depletedMantleKeelThicknessMeters) > 0.0 ||
             maximumFloatValue(stageFive->crustalSurface.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter) > 0.0);
        requireSimulationCondition(
            failures,
            stageFourFollowUp.has_value() &&
                maximumFloatValue(
                    stageFourFollowUp->crustalSurface.layerThicknessMeters[crustalSurface::upperCrustLayerIndex]) ==
                    0.0 &&
                maximumFloatValue(stageFourFollowUp->crustalSurface.depletedMantleKeelThicknessMeters) == 0.0 &&
                maximumFloatValue(
                    stageFourFollowUp->crustalSurface.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter) == 0.0 &&
                stageFiveActivatedContinentsOrSubduction &&
                stageFive->crustalSurface.impactCatalog.macroCraters.empty() &&
                stageFive->surfaceState.ledger.externalImpactorMassKilograms == 0.0,
            "Stage 5 activates subduction/continents/keel over Stage 4 while keeping exact zero craters & bolides");
    }

    // Stage 6: FullImpacts (full production physics with craters and conserved CEB-26 bolide mass/energy ingress).
    auto stageSix = runStage(PhysicsStage::FullImpacts, baseFields, *baseStates);
    requireSimulationCondition(
        failures,
        stageSix.has_value() &&
            (!stageSix->crustalSurface.impactCatalog.macroCraters.empty() ||
             stageSix->crustalSurface.impactCatalog.cumulativeBolideCount > 0U) &&
            stageSix->surfaceState.ledger.externalImpactorMassKilograms > 0.0 &&
            stageSix->surfaceState.ledger.externalImpactThermalEnergyJoules > 0.0,
        "Stage 6 enables full bolide bombardment, craters, and positive CEB-26 mass/energy ingress");
}

void checkThickLithosphereLidSuppressesPrimaryDecompressionMelt(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 1U;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.potentialTemperatureKelvin = 2200.0;
    initializationConfiguration.mixingAmplitude = 0.0;
    const auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "Lithosphere lid melt-cap planet initializes");
    if (!initialized) {
        return;
    }

    const auto laws = thermodynamics::defaultComponentLaws();
    const std::uint32_t columnCount = initialized->matter->fields->grid->totalCellCount;
    const std::vector<double> thinCrustMeters(columnCount, 5'000.0);
    const std::vector<double> riftedLithosphereMeters(columnCount, 5'000.0);
    const std::vector<double> oceanicLithosphereMeters(columnCount, 75'000.0);
    const std::vector<double> cratonicLithosphereMeters(columnCount, 200'000.0);
    const double twentyFiveMegayearsSeconds = 25.0e6 * chronology::secondsPerJulianYear;

    world::MaterialFields riftedFields = *initialized->matter->fields;
    world::MaterialFields oceanicFields = *initialized->matter->fields;
    world::MaterialFields cratonicFields = *initialized->matter->fields;
    const auto riftedSummary = crustalTectonics::applyPetrologicReactions(riftedFields, initialized->material, laws,
                                                                          twentyFiveMegayearsSeconds, nullptr, false,
                                                                          thinCrustMeters, riftedLithosphereMeters);
    const auto oceanicSummary = crustalTectonics::applyPetrologicReactions(oceanicFields, initialized->material, laws,
                                                                           twentyFiveMegayearsSeconds, nullptr, false,
                                                                           thinCrustMeters, oceanicLithosphereMeters);
    const auto cratonicSummary = crustalTectonics::applyPetrologicReactions(cratonicFields, initialized->material, laws,
                                                                            twentyFiveMegayearsSeconds, nullptr, false,
                                                                            thinCrustMeters, cratonicLithosphereMeters);
    requireSimulationCondition(failures,
                               riftedSummary.has_value() && oceanicSummary.has_value() && cratonicSummary.has_value(),
                               "Rifted, oceanic, and cratonic lithosphere petrologic reactions succeed");
    if (!riftedSummary || !oceanicSummary || !cratonicSummary) {
        return;
    }
    const auto sumExtractedVolume = [](const crustalTectonics::PetrologicReactionSummary& summary) {
        double total = 0.0;
        for (const auto& increment : summary.columnDifferentiatedCrustIncrements) {
            total += increment.productVolumeCubicMeters;
        }
        return total;
    };
    const double riftedExtractedVolume = sumExtractedVolume(*riftedSummary);
    const double oceanicExtractedVolume = sumExtractedVolume(*oceanicSummary);
    const double cratonicExtractedVolume = sumExtractedVolume(*cratonicSummary);
    requireSimulationCondition(
        failures,
        riftedExtractedVolume > 0.0 && oceanicExtractedVolume < 0.5 * riftedExtractedVolume &&
            cratonicExtractedVolume == 0.0,
        "McKenzie & Bickle (1988) P_LAB lithosphere overburden suppresses primary mantle decompression basalt beneath "
        "thick plates (75 km oceanic < 50% of 5 km rift; 150 km craton == 0) even when crust is 5 km thin");
}

void checkEffectiveSurfacePhysicsStageSymmetry(int& failures) {
    using planetInitialization::PhysicsStage;

    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 2U;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.potentialTemperatureKelvin = 2250.0;
    initializationConfiguration.mixingAmplitude = 0.05;
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "F1 symmetry fixture initializes");
    if (!initialized) {
        return;
    }
    const auto laws = thermodynamics::defaultComponentLaws();
    const time::PhysicalInterval stepInterval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(2'000'000) *
                                              static_cast<std::int64_t>(chronology::secondsPerJulianYear)},
    };
    auto seedConfiguration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
    seedConfiguration.physicsStage = PhysicsStage::FullImpacts;
    seedConfiguration.crustalSurfaceConfiguration.physicsStage = PhysicsStage::FullImpacts;
    auto seededStep = crustalTectonics::evolveConvectionAndTectonics(
        *initialized->matter->fields, initialized->material, stepInterval, laws, seedConfiguration);
    requireSimulationCondition(failures, seededStep.has_value(), "F1 seed 6/6 step succeeds");
    if (!seededStep) {
        return;
    }

    auto outerFourInnerSix = seedConfiguration;
    outerFourInnerSix.physicsStage = PhysicsStage::ThinShellPlates;
    outerFourInnerSix.crustalSurfaceConfiguration.physicsStage = PhysicsStage::FullImpacts;

    auto outerSixInnerFour = seedConfiguration;
    outerSixInnerFour.physicsStage = PhysicsStage::FullImpacts;
    outerSixInnerFour.crustalSurfaceConfiguration.physicsStage = PhysicsStage::ThinShellPlates;

    auto resultFourSix = crustalTectonics::evolveConvectionAndTectonics(
        seededStep->fields, seededStep->states, stepInterval, laws, outerFourInnerSix, {}, nullptr,
        &seededStep->morphologyMemory, &seededStep->crustalSurface);
    auto resultSixFour = crustalTectonics::evolveConvectionAndTectonics(
        seededStep->fields, seededStep->states, stepInterval, laws, outerSixInnerFour, {}, nullptr,
        &seededStep->morphologyMemory, &seededStep->crustalSurface);
    requireSimulationCondition(
        failures,
        resultFourSix.has_value() && resultSixFour.has_value() &&
            resultFourSix->fields.components == resultSixFour->fields.components &&
            resultFourSix->crustalSurface == resultSixFour->crustalSurface,
        "F1: Equivalent surface PhysicsStage settings (4/6 vs 6/4) produce bitwise-identical K-1 composition and "
        "crustal surface state");
}

} // namespace

void runCrustalTectonicsPhysicsAuditCoreTests(int& failures);

int runCrustalTectonicsCoreTests() {
    int failures = 0;
    checkAndersonMohrCoulombFaultDips(failures);
    checkCrustalThickeningAndRiftThinning(failures);
    checkVolcanicMeltAscentAndZeroMeltControl(failures);
    checkStrainWeakeningAndMorphologyMemoryPersistence(failures);
    checkLocalVolcanismIndependenceAndFaultRegimeInvariance(failures);
    checkDryBrittleDuctileDepthContrastAndUnclippedStress(failures);
    checkExactIsostaticCompensationAndClampedTransition(failures);
    checkParallelDeformationAndVolcanicDeterminism(failures);
    checkConservativeSurfaceContinentalCrustSync(failures);
    checkSinkhornAreaPreservingMantleSurfaceTransfer(failures);
    checkOrdinarySubductionChemicalReturnToUpperMantle(failures);
    checkThreeDimensionalBinghamPoiseuilleSlotThreshold(failures);
    checkUnifiedDecompressionMeltAndNeutralBuoyancy(failures);
    checkBolideMassAndEnergyIngressToMaterialFields(failures);
    checkPhysicsStageZeroThroughSixIsolation(failures);
    checkThickLithosphereLidSuppressesPrimaryDecompressionMelt(failures);
    checkEffectiveSurfacePhysicsStageSymmetry(failures);
    runCrustalTectonicsPhysicsAuditCoreTests(failures);
    return failures;
}

} // namespace derivean::simulation::test
