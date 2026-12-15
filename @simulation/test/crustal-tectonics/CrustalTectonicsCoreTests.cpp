#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-tectonics/fn/ApplyCrustalDeformation.hpp"
#include "crustal-tectonics/fn/ApplyVolcanicAscent.hpp"
#include "crustal-tectonics/fn/ClassifyAndersonFault.hpp"
#include "crustal-tectonics/fn/EvaluateLithosphericStress.hpp"
#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"
#include "crustal-tectonics/fn/UpdateMorphologyMemory.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/RecoverMaterialStates.hpp"

#include <cmath>
#include <cstdio>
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
    initializationConfiguration.subdivisionLevel = 2U; // 162 columns x 4 layers
    initializationConfiguration.radialLayerCount = 4U;
    initializationConfiguration.mixingAmplitude = 0.0;
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "Crustal thickening fixture initializes");
    if (!initialized) {
        return;
    }

    // Cool surface crust to solid (~300 K) so brittle lithospheric mechanics apply.
    world::MaterialFields fields = *initialized->matter->fields;
    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t layerCount = fields.radialLayerCount;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(column, layerCount);
        fields.internalEnergyJoules[surfaceCell] *= 0.25;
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
    riftStress.unconstrainedViscousStressPascals.assign(columnCount, 5.0e8);
    riftStress.surfaceFluidMobilityFactors.assign(columnCount, 0.0);
    riftStress.surfaceCohesionPascals.assign(columnCount, 20.0e6);
    riftStress.columns[0].faultRegime = crustalTectonics::FaultRegime::normal;
    riftStress.columns[0].horizontalDivergencePerSecond = 2.0e-15;
    riftStress.columns[0].yieldStressPascals = 2.0e8;

    std::vector<double> zeroRadial(columnCount, 0.0);
    auto configuration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
    const double oneMillionYears = 1.0e6 * chronology::secondsPerJulianYear;

    auto coldEruption = crustalTectonics::applyVolcanicAscent(coldFields, *coldStates, laws, zeroRadial, riftStress,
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
    auto hotEruption = crustalTectonics::applyVolcanicAscent(fields, *hotStates, laws, zeroRadial, riftStress,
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
        auto subEruption = crustalTectonics::applyVolcanicAscent(subdividedFields, *hotStates, laws, zeroRadial,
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
        const double eruptedSurfaceTemperature =
            (*postEruptionStates)[world::surfaceCellIndex(0U, layerCount)].temperatureKelvin;
        requireSimulationCondition(failures, eruptedSurfaceTemperature > 1400.0,
                                   "Volcanic eruption heats rift surface cell above solidus (> 1400 K)");
        if (currentTest.verbose) {
            std::printf("[crustalTectonics] rift volcano T_surf=%.1f K | 1x1Myr=%.3e kg | 10x100kyr=%.3e kg\n",
                        eruptedSurfaceTemperature, hotEruption->eruptedVolcanicMassKilograms, subdividedEruptedMass);
        }
    }
}

void checkStrainWeakeningAndMorphologyMemoryPersistence(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 23U;
    initializationConfiguration.subdivisionLevel = 2U;
    initializationConfiguration.radialLayerCount = 4U;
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
        fields.internalEnergyJoules[world::surfaceCellIndex(column, layerCount)] *= 0.25;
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

    // Verify volcanic vent locking, cumulative volume persistence, and exponential conductive cooling when dormant.
    crustalTectonics::ColumnMorphologyState ventState{};
    const core::Vector3Double lockedDirection{0.0, 1.0, 0.0};
    const core::Vector3Double alternateDirection{1.0, 0.0, 0.0};
    const double oneMegayearSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    crustalTectonics::updateVolcanicColumnMorphology(ventState, lockedDirection, 1.0e11, 280.0, 0.0, 2.5e13, 1650.0,
                                                     oneMegayearSeconds);
    crustalTectonics::updateVolcanicColumnMorphology(ventState, alternateDirection, 1.0e11, 280.0, 0.0, 1.5e13, 1600.0,
                                                     oneMegayearSeconds);
    requireSimulationCondition(failures,
                               ventState.volcanicVentDirectionUnit == lockedDirection &&
                                   std::abs(ventState.cumulativeVolcanicVolumeCubicMeters - 4.0e13) < 1.0e4 &&
                                   ventState.volcanicVentTemperatureKelvin >= 1599.0,
                               "Volcanic vent locks world direction on first eruption and accumulates volume");
    crustalTectonics::updateVolcanicColumnMorphology(ventState, alternateDirection, 1.0e11, 280.0, 0.0, 0.0, 0.0,
                                                     oneMegayearSeconds);
    requireSimulationCondition(failures,
                               ventState.volcanicVentDirectionUnit == lockedDirection &&
                                   std::abs(ventState.cumulativeVolcanicVolumeCubicMeters - 4.0e13) < 1.0e4 &&
                                   ventState.volcanicVentTemperatureKelvin < 300.0,
                               "Dormant volcano cools physically toward ambient while retaining full edifice volume");
}

} // namespace

int runCrustalTectonicsCoreTests() {
    int failures = 0;
    checkAndersonMohrCoulombFaultDips(failures);
    checkCrustalThickeningAndRiftThinning(failures);
    checkVolcanicMeltAscentAndZeroMeltControl(failures);
    checkStrainWeakeningAndMorphologyMemoryPersistence(failures);
    return failures;
}

} // namespace derivean::simulation::test
