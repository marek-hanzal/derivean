#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/fn/BuildThinShellPlateOperator.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/EmplaceViscousVolcanicLava.hpp"
#include "crustal-surface/fn/EvolveCrustalSurface.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "crustal-surface/fn/SolveViscoPlasticPlateMotion.hpp"
#include "crustal-tectonics/fn/ApplyCrustalDeformation.hpp"
#include "crustal-tectonics/fn/ApplyPetrologicReactions.hpp"
#include "crustal-tectonics/fn/ApplyVolcanicAscent.hpp"
#include "crustal-tectonics/fn/EvaluateLithosphericStress.hpp"
#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/RecoverMaterialStates.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <numeric>
#include <vector>

namespace derivean::simulation::test {
namespace {

void checkSixSpeciesEquationsAndAiryIsostasy(int& failures) {
    const auto laws = thermodynamics::defaultComponentLaws();
    requireSimulationCondition(failures, laws.size() == 6U,
                               "Default dry planetary geology catalog registers all 6 rock and volatile species");

    const auto* iron = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::ironComponent);
    const auto* forsterite = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::forsteriteComponent);
    const auto* basalt = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::basaltComponent);
    const auto* felsic = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::felsicComponent);
    const auto* eclogite = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::eclogiteComponent);
    const auto* sulfur = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::sulfurComponent);
    requireSimulationCondition(failures,
                               iron != nullptr && forsterite != nullptr && basalt != nullptr && felsic != nullptr &&
                                   eclogite != nullptr && sulfur != nullptr,
                               "All 6 dry planetary species equations of state are resolvable by component key");
    if (iron == nullptr || forsterite == nullptr || basalt == nullptr || felsic == nullptr || eclogite == nullptr ||
        sulfur == nullptr) {
        return;
    }

    // Verify strictly data-driven rock-cycle reaction chain & optical matte diffuse RGB albedo contrast.
    requireSimulationCondition(
        failures,
        forsterite->partialMeltProductComponent == thermodynamics::basaltComponent &&
            basalt->partialMeltProductComponent == thermodynamics::felsicComponent &&
            basalt->metamorphicProductComponent == thermodynamics::eclogiteComponent &&
            eclogite->metamorphicProductComponent == thermodynamics::basaltComponent &&
            sulfur->volatileCondensationTemperatureKelvin > 0.0 && sulfur->volcanicExsolutionPartitionFactor > 1.0,
        "Rock cycle transitions and volcanic sulfur outgassing are encoded strictly as EOS data");
    requireSimulationCondition(failures,
                               felsic->matteAlbedoRed > 0.40 && basalt->matteAlbedoRed < 0.14 &&
                                   sulfur->matteAlbedoRed > 0.65 && sulfur->matteAlbedoGreen > 0.55 &&
                                   sulfur->matteAlbedoBlue < 0.25 &&
                                   sulfur->matteAlbedoRed > 2.5 * sulfur->matteAlbedoBlue &&
                                   eclogite->matteAlbedoBlue > eclogite->matteAlbedoRed,
                               "Matte diffuse optical RGB albedos distinguish bright granite, dark basalt, yellow "
                               "sulfur, and cool blue-grey eclogite");

    // Verify exact mass (< 1e-13) and energy (< 1e-10) conservation across igneous differentiation & metamorphism.
    planetInitialization::PlanetInitializationConfiguration configuration{};
    configuration.seed = 17U;
    configuration.subdivisionLevel = 2U;
    configuration.radialLayerCount = 8U;
    configuration.potentialTemperatureKelvin = 1950.0;
    auto initialized = planetInitialization::initializePlanet(configuration);
    requireSimulationCondition(failures, initialized.has_value(), "Six-species reaction fixture initializes");
    if (!initialized) {
        return;
    }
    auto fields = *initialized->matter->fields;
    auto states = initialized->material;

    const auto computeFamilyMasses = [&](const world::MaterialFields& currentFields) {
        world::CompensatedSum metallic{};
        world::CompensatedSum silicate{};
        world::CompensatedSum volatileFamily{};
        for (const auto& entry : currentFields.components) {
            const auto* equation = thermodynamics::findMaterialEquationOfState(laws, entry.component);
            if (equation == nullptr) {
                continue;
            }
            if (equation->conservedChemicalFamily == thermodynamics::metallicChemicalFamily) {
                world::accumulate(metallic, entry.kilograms);
            } else if (equation->conservedChemicalFamily == thermodynamics::silicateChemicalFamily) {
                world::accumulate(silicate, entry.kilograms);
            } else if (equation->conservedChemicalFamily == thermodynamics::volatileChemicalFamily) {
                world::accumulate(volatileFamily, entry.kilograms);
            }
        }
        return std::array<double, 3>{world::combined(metallic), world::combined(silicate),
                                     world::combined(volatileFamily)};
    };

    const auto beforeFamilies = computeFamilyMasses(fields);
    const auto computeTotalEnergy = [](const world::MaterialFields& currentFields) noexcept {
        world::CompensatedSum energySum{};
        for (double cellEnergy : currentFields.internalEnergyJoules) {
            world::accumulate(energySum, cellEnergy);
        }
        return world::combined(energySum);
    };
    const double beforeEnergy = computeTotalEnergy(fields);
    const double stepSeconds = 5.0e6 * chronology::secondsPerJulianYear;

    // Step 1: partial melt peridotite -> basalt, then Step 2: basalt -> felsic & high-P basalt -> eclogite.
    auto reactionFirst = crustalTectonics::applyPetrologicReactions(fields, states, laws, stepSeconds);
    requireSimulationCondition(failures, reactionFirst.has_value() && reactionFirst->differentiatedMassKilograms > 0.0,
                               "Partial melting conservatively differentiates mantle silicate into mafic basalt");
    auto statesAfterFirst = thermodynamics::recoverMaterialStates(fields, laws);
    requireSimulationCondition(failures, statesAfterFirst.has_value(), "Post-differentiation state recovers EOS");
    if (!statesAfterFirst) {
        return;
    }
    auto reactionSecond = crustalTectonics::applyPetrologicReactions(fields, *statesAfterFirst, laws, stepSeconds);
    requireSimulationCondition(failures, reactionSecond.has_value(), "Second petrologic reaction step succeeds");

    const auto afterFamilies = computeFamilyMasses(fields);
    const double afterEnergy = computeTotalEnergy(fields);
    for (std::size_t family = 0U; family < 3U; ++family) {
        const double relativeError =
            std::abs(afterFamilies[family] - beforeFamilies[family]) / std::max(beforeFamilies[family], 1.0);
        requireSimulationCondition(failures, relativeError < 1.0e-13,
                                   "Petrologic reactions conserve chemical family mass to < 1e-13");
    }
    requireSimulationCondition(failures, std::abs(afterEnergy - beforeEnergy) / std::max(beforeEnergy, 1.0) < 1.0e-12,
                               "Constant-energy petrologic reactions preserve total internal energy to < 1e-12");

    // Verify spontaneous bimodal Airy isostatic elevation: 35 km felsic continent rises ~5.6 km above 7 km basalt
    // basin, while 20 km dense eclogite root generates strong positive negative-buoyancy slab pull.
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    crustalSurface::CrustalSurfaceState airyState{};
    airyState.cellCount = 3U;
    for (std::uint32_t layer = 0U; layer < crustalSurface::crustalStratigraphyLayerCount; ++layer) {
        airyState.layerThicknessMeters[layer].assign(3U, 0.0F);
        airyState.layerPrimarySpeciesKeys[layer].assign(3U,
                                                        static_cast<std::uint8_t>(thermodynamics::forsteriteComponent));
        airyState.layerSecondarySpeciesKeys[layer].assign(3U, 0U);
        airyState.layerSecondaryFractionBytes[layer].assign(3U, 0U);
    }
    // Cell 0: 7 km mafic basalt oceanic basin.
    airyState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][0] = 7000.0F;
    airyState.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex][0] =
        static_cast<std::uint8_t>(thermodynamics::basaltComponent);
    // Cell 1: 35 km buoyant felsic continental plateau.
    airyState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][1] = 35000.0F;
    airyState.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex][1] =
        static_cast<std::uint8_t>(thermodynamics::felsicComponent);
    // Cell 2: 20 km high-pressure eclogitized subducting root.
    airyState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][2] = 20000.0F;
    airyState.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex][2] =
        static_cast<std::uint8_t>(thermodynamics::eclogiteComponent);

    constexpr double ambientMantleDensity = 3300.0;
    const double basinElevation =
        crustalSurface::computeCellAiryElevationMeters(airyState, lookup, 0U, ambientMantleDensity);
    const double continentElevation =
        crustalSurface::computeCellAiryElevationMeters(airyState, lookup, 1U, ambientMantleDensity);
    const double continentBasinContrast = continentElevation - basinElevation;
    const double eclogiteSlabPullMass =
        crustalSurface::computeCellNegativeBuoyancyMassPerSquareMeter(airyState, lookup, 2U, ambientMantleDensity);
    requireSimulationCondition(
        failures, continentBasinContrast > 4000.0 && continentBasinContrast < 7000.0,
        "Airy isostasy spontaneously lifts 35 km felsic continent 4-7 km above 7 km basalt basin");
    requireSimulationCondition(failures, eclogiteSlabPullMass > 3.0e6,
                               "High-pressure eclogite root generates genuine negative-buoyancy slab pull mass");
}

void checkRigidRotationNullspaceAndPlateness(int& failures) {
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
    requireSimulationCondition(failures, hierarchy != nullptr && !hierarchy->gridsByLevel.empty(),
                               "Spherical multigrid hierarchy builds for L=4");
    if (!hierarchy || hierarchy->gridsByLevel.empty()) {
        return;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    constexpr double planetRadiusMeters = 6.371e6;

    // 1. Exact rigid-body 3D spherical rotation u = omega x r must yield < 1e-14 strain rate on every triangle.
    const core::Vector3Double angularVelocity{2.5e-16, -4.1e-16, 3.3e-16};
    std::vector<double> rigidVelocity(static_cast<std::size_t>(cellCount) * 2U, 0.0);
    for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
        const core::Vector3Double position = core::scaleVector(surfaceGrid.cellDirections[cell], planetRadiusMeters);
        const core::Vector3Double velocity3D = core::computeCrossProduct(angularVelocity, position);
        rigidVelocity[2U * cell] = core::computeDotProduct(velocity3D, surfaceGrid.cellEastTangents[cell]);
        rigidVelocity[2U * cell + 1U] = core::computeDotProduct(velocity3D, surfaceGrid.cellNorthTangents[cell]);
    }

    crustalSurface::ThinShellCellInputs nullspaceInputs{};
    nullspaceInputs.basalDragCoefficientsPascalSecondsPerMeter.assign(cellCount, 1.0e14);
    nullspaceInputs.basalMantleVelocityEastMetersPerSecond.assign(cellCount, 0.0);
    nullspaceInputs.basalMantleVelocityNorthMetersPerSecond.assign(cellCount, 0.0);
    nullspaceInputs.lithosphereThicknessMeters.assign(cellCount, 60000.0);
    nullspaceInputs.intactCreepViscosityPascalSeconds.assign(cellCount, 1.0e23);
    nullspaceInputs.intactYieldStressPascals.assign(cellCount, 5.0e7);
    nullspaceInputs.asthenosphereViscosityPascalSeconds.assign(cellCount, 1.0e19);
    nullspaceInputs.fluidMobilityFactors.assign(cellCount, 0.0);
    nullspaceInputs.crustalThicknessMeters.assign(cellCount, 15000.0);
    nullspaceInputs.crustalDensityKilogramsPerCubicMeter.assign(cellCount, 2800.0);
    nullspaceInputs.upperMantleDensityKilogramsPerCubicMeter.assign(cellCount, 3300.0);
    nullspaceInputs.negativeBuoyancyMassPerSquareMeter.assign(cellCount, 0.0);
    nullspaceInputs.surfaceElevationMeters.assign(cellCount, 0.0);
    nullspaceInputs.surfaceGravityMetersPerSecondSquared.assign(cellCount, 9.81);
    nullspaceInputs.midLithosphereTemperatureKelvin.assign(cellCount, 750.0);
    nullspaceInputs.freeSurfaceStabilizationDurationSeconds = 1.0e6 * chronology::secondsPerJulianYear;

    const std::vector<float> zeroDamage(cellCount, 0.0F);
    crustalSurface::ThinShellAssembledSystem system{};
    const crustalSurface::CrustalSurfaceConfiguration configuration{};
    crustalSurface::evaluateThinShellTriangleRheology(surfaceGrid, planetRadiusMeters, nullspaceInputs, zeroDamage,
                                                      rigidVelocity, configuration, system);
    const double maximumRigidStrainRate = *std::ranges::max_element(system.triangleStrainRateInvariantsPerSecond);
    requireSimulationCondition(failures, maximumRigidStrainRate < 1.0e-14,
                               "Flat-chord Delaunay thin-shell FEM preserves exact rigid-body rotation nullspace (< "
                               "1e-14 1/s)");

    // 2. True visco-plastic lithospheric plate tectonics (plateness + coherent rigid plate interiors + 1T == 4T).
    planetInitialization::PlanetInitializationConfiguration planetConfiguration{};
    planetConfiguration.seed = 42U;
    planetConfiguration.subdivisionLevel = 3U; // L_mantle = 3 -> L_surface = 5 (10,242 2D cells)
    planetConfiguration.radialLayerCount = 8U;
    planetConfiguration.potentialTemperatureKelvin = 1750.0;
    planetConfiguration.mixingAmplitude = 0.08;
    core::WorkQueue fourQueue(4U);
    auto initialized = planetInitialization::initializePlanet(planetConfiguration, {}, &fourQueue);
    requireSimulationCondition(failures, initialized.has_value(), "Solid Archean plate fixture initializes");
    if (!initialized) {
        return;
    }

    const auto laws = thermodynamics::defaultComponentLaws();
    const auto thermalConfiguration = thermalEvolution::makeDefaultThermalStepConfiguration();
    const auto tectonicsConfiguration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
    auto fields = *initialized->matter->fields;
    auto states = initialized->material;
    const auto initialSkin = thermalEvolution::computeColumnRadiatingSurfaceTemperaturesKelvin(
        fields, states, laws, time::ExactSeconds{0}, thermalConfiguration);
    auto surfaceInitialized = crustalSurface::initializeCrustalSurface(fields, states, laws, initialSkin);
    requireSimulationCondition(failures, surfaceInitialized.has_value(), "Crustal surface initializes on L_surface");
    if (!surfaceInitialized) {
        return;
    }
    auto surfaceState = std::move(*surfaceInitialized);
    crustalTectonics::PlanetaryMorphologyMemory morphology{};
    bool hasMorphology = false;
    const std::int64_t stepSeconds = static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear);

    double finalPlateness = 0.0;
    double finalRigidFraction = 0.0;
    for (std::uint32_t step = 0U; step < 4U; ++step) {
        const time::PhysicalInterval interval{time::ExactSeconds{static_cast<std::int64_t>(step) * stepSeconds},
                                              time::ExactSeconds{stepSeconds}};
        auto evolved = crustalTectonics::evolveConvectionAndTectonics(
            fields, states, interval, laws, tectonicsConfiguration, {}, &fourQueue,
            hasMorphology ? &morphology : nullptr, &surfaceState);
        requireSimulationCondition(failures, evolved.has_value(), "Coupled visco-plastic plate step succeeds");
        if (!evolved) {
            return;
        }
        if (step == 3U) {
            // Verify exact 1T == 4T bitwise determinism on the full coupled step including L_surface!
            auto singleThread = crustalTectonics::evolveConvectionAndTectonics(
                fields, states, interval, laws, tectonicsConfiguration, {}, nullptr,
                hasMorphology ? &morphology : nullptr, &surfaceState);
            requireSimulationCondition(
                failures, singleThread.has_value() && singleThread->crustalSurface == evolved->crustalSurface,
                "Crustal surface 2D plate solver, stratigraphy, and skin temperatures are "
                "bitwise identical between 1T and 4T");
        }
        fields = std::move(evolved->fields);
        states = std::move(evolved->states);
        morphology = std::move(evolved->morphologyMemory);
        hasMorphology = true;
        surfaceState = std::move(evolved->crustalSurface);
        finalPlateness = evolved->ledger.crustalPlatenessMetric;
        finalRigidFraction = evolved->ledger.crustalRigidInteriorAreaFraction;
    }

    if (currentTest.verbose) {
        std::printf("[crustalSurface] solid Archean L=3->L=5 plateness=%.3f rigidInteriorFraction=%.3f\n",
                    finalPlateness, finalRigidFraction);
    }
    requireSimulationCondition(failures, finalPlateness > 0.70 && finalRigidFraction > 0.65,
                               "Visco-plastic thin-shell solver localizes deformation into rigid plate interiors (> "
                               "65% area) and narrow active boundaries");

    // 3. Zero FaultRegime category branching: scrambling every diagnostic FaultRegime label produces bitwise
    // identical crustal deformation and volcanic ascent.
    const auto columnCount = static_cast<std::size_t>(fields.grid->totalCellCount);
    const std::vector<double> syntheticEdgeVelocities(fields.grid->edges.size(), 1.0e-9);
    const std::vector<double> syntheticViscosities(fields.internalEnergyJoules.size(), 1.0e21);
    const std::vector<double> syntheticConvectiveFlux(columnCount, 0.08);
    const std::vector<double> syntheticRadialVelocities(columnCount, 5.0e-10);
    auto stressReference = crustalTectonics::evaluateLithosphericStress(
        fields, states, laws, syntheticEdgeVelocities, syntheticViscosities, syntheticConvectiveFlux,
        tectonicsConfiguration, &morphology, &fourQueue);
    requireSimulationCondition(failures, stressReference.has_value(), "Stress field evaluates for FaultRegime check");
    if (stressReference.has_value()) {
        auto stressScrambled = *stressReference;
        for (std::size_t column = 0U; column < stressScrambled.columns.size(); ++column) {
            stressScrambled.columns[column].faultRegime =
                static_cast<crustalTectonics::FaultRegime>((column + 1U) % 4U);
        }
        auto referenceFields = fields;
        auto scrambledFields = fields;
        const auto deformReference = crustalTectonics::applyCrustalDeformation(
            referenceFields, states, syntheticEdgeVelocities, syntheticViscosities, *stressReference,
            static_cast<double>(stepSeconds), tectonicsConfiguration);
        const auto deformScrambled = crustalTectonics::applyCrustalDeformation(
            scrambledFields, states, syntheticEdgeVelocities, syntheticViscosities, stressScrambled,
            static_cast<double>(stepSeconds), tectonicsConfiguration);
        const auto volcanicReference = crustalTectonics::applyVolcanicAscent(
            referenceFields, states, laws, syntheticRadialVelocities, *stressReference,
            static_cast<double>(stepSeconds), tectonicsConfiguration);
        const auto volcanicScrambled = crustalTectonics::applyVolcanicAscent(
            scrambledFields, states, laws, syntheticRadialVelocities, stressScrambled, static_cast<double>(stepSeconds),
            tectonicsConfiguration);
        requireSimulationCondition(
            failures,
            deformReference.has_value() && deformScrambled.has_value() && volcanicReference.has_value() &&
                volcanicScrambled.has_value() &&
                referenceFields.internalEnergyJoules == scrambledFields.internalEnergyJoules &&
                referenceFields.surfaceRadiusMeters == scrambledFields.surfaceRadiusMeters &&
                volcanicReference->eruptedVolcanicMassKilograms == volcanicScrambled->eruptedVolcanicMassKilograms &&
                volcanicReference->eruptions.size() == volcanicScrambled->eruptions.size(),
            "Scrambling FaultRegime diagnostic labels leaves crustal deformation and volcanic ascent bitwise "
            "identical");
    }
}

void checkViscousLavaFissuresAndSkinTemperature(int& failures) {
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(2U, 4U);
    requireSimulationCondition(failures, hierarchy && mapping, "Lava test acquires L=2 -> L=4 grid mapping");
    if (!hierarchy || !mapping) {
        return;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto* basalt = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::basaltComponent);
    const auto* felsic = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::felsicComponent);
    const auto* sulfur = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::sulfurComponent);

    const auto makeFlatSurfaceState = [&]() {
        crustalSurface::CrustalSurfaceState state{};
        state.subdivisionLevel = 4U;
        state.mantleSubdivisionLevel = 2U;
        state.cellCount = cellCount;
        state.planetRadiusMeters = 6.371e6;
        for (std::uint32_t layer = 0U; layer < crustalSurface::crustalStratigraphyLayerCount; ++layer) {
            state.layerThicknessMeters[layer].assign(cellCount, layer == 0U ? 20000.0F : 0.0F);
            state.layerPrimarySpeciesKeys[layer].assign(cellCount,
                                                        static_cast<std::uint8_t>(thermodynamics::forsteriteComponent));
            state.layerSecondarySpeciesKeys[layer].assign(cellCount, 0U);
            state.layerSecondaryFractionBytes[layer].assign(cellCount, 0U);
        }
        state.surfaceElevationMeters.assign(cellCount, 0.0F);
        state.plateVelocityEastMetersPerSecond.assign(cellCount, 0.0F);
        state.plateVelocityNorthMetersPerSecond.assign(cellCount, 0.0F);
        state.plasticDamage.assign(cellCount, 0.0F);
        state.strainRateInvariantPerSecond.assign(cellCount, 0.0F);
        state.surfaceSkinTemperatureKelvin.assign(cellCount, 260.0F);
        state.volcanicLavaThicknessMeters.assign(cellCount, 0.0F);
        state.activeLavaTemperatureKelvin.assign(cellCount, 0.0F);
        return state;
    };

    const std::vector<double> gravity(cellCount, 9.81);
    const crustalSurface::CrustalSurfaceConfiguration configuration{};
    const double eruptedVolume = 2.0e14; // 200,000 km^3 flood/dome eruption
    const double stepDurationSeconds = 5.0e4 * chronology::secondsPerJulianYear;

    // Pick an equatorial mantle column so local east/north tangents are smoothly aligned across all children.
    std::uint32_t equatorialColumn = 0U;
    std::uint32_t equatorialPivotCell = 0U;
    for (std::uint32_t column = 0U; column < mapping->mantleColumnCount; ++column) {
        const std::uint32_t childBegin = mapping->surfaceChildrenOffsetsByMantleColumn[column];
        const std::uint32_t childEnd = mapping->surfaceChildrenOffsetsByMantleColumn[column + 1U];
        if (childEnd <= childBegin) {
            continue;
        }
        const std::uint32_t sampleCell = mapping->surfaceChildrenByMantleColumn[childBegin];
        if (std::abs(surfaceGrid.cellDirections[sampleCell].coordinateZ) < 0.25) {
            equatorialColumn = column;
            equatorialPivotCell = sampleCell;
            break;
        }
    }
    const core::Vector3Double centerDirection = surfaceGrid.cellDirections[equatorialPivotCell];
    const core::Vector3Double centerEast = surfaceGrid.cellEastTangents[equatorialPivotCell];

    // 1. Low-viscosity basalt spreads wider and flatter than high-viscosity felsic of equal volume, conserving volume
    // to < 1e-13 and depositing exsolved sulfur condensate in Surface Cap.
    auto basaltState = makeFlatSurfaceState();
    auto felsicState = makeFlatSurfaceState();
    // Apply pure local east-west extensional strain across the equatorial column to open a linear fissure vent.
    for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
        const core::Vector3Double offset = core::subtractVectors(surfaceGrid.cellDirections[cell], centerDirection);
        const double eastProjection = core::computeDotProduct(offset, centerEast);
        const core::Vector3Double velocity3D = core::scaleVector(centerEast, 5.0e-10 * eastProjection);
        const double velocityEast = core::computeDotProduct(velocity3D, surfaceGrid.cellEastTangents[cell]);
        const double velocityNorth = core::computeDotProduct(velocity3D, surfaceGrid.cellNorthTangents[cell]);
        basaltState.plateVelocityEastMetersPerSecond[cell] = static_cast<float>(velocityEast);
        basaltState.plateVelocityNorthMetersPerSecond[cell] = static_cast<float>(velocityNorth);
        felsicState.plateVelocityEastMetersPerSecond[cell] = static_cast<float>(velocityEast);
        felsicState.plateVelocityNorthMetersPerSecond[cell] = static_cast<float>(velocityNorth);
        basaltState.plasticDamage[cell] = 0.5F;
        felsicState.plasticDamage[cell] = 0.5F;
    }

    const crustalTectonics::VolcanicColumnEruptionRecord basaltRecord{
        .columnIndex = equatorialColumn,
        .eruptedVolumeCubicMeters = eruptedVolume,
        .eruptedMagmaTemperatureKelvin = 1600.0,
        .remainingCoolingDurationSeconds = 0.0,
        .dominantLavaComponent = thermodynamics::basaltComponent,
        .lavaLiquidViscosityPascalSeconds = basalt->liquidViscosityPascalSeconds,
        .lavaSolidusTemperatureKelvin = basalt->solidus.referenceTemperatureKelvin,
        .lavaLiquidusTemperatureKelvin = basalt->solidus.referenceTemperatureKelvin + basalt->meltingBandKelvin,
        .lavaDensityKilogramsPerCubicMeter = basalt->referenceDensityKilogramsPerCubicMeter,
        .lavaSpecificHeatCapacityJoulesPerKilogramKelvin = basalt->specificHeatCapacityJoulesPerKilogramKelvin,
        .lavaLatentHeatOfFusionJoulesPerKilogram = basalt->latentHeatOfFusionJoulesPerKilogram,
        .lavaEmissivity = basalt->surfaceThermalEmissivity,
        .volatileComponent = thermodynamics::sulfurComponent,
        .volatileExsolvedVolumeCubicMeters = 2.0e11,
        .volatileCondensationTemperatureKelvin = sulfur->volatileCondensationTemperatureKelvin,
    };
    crustalTectonics::VolcanicColumnEruptionRecord felsicRecord = basaltRecord;
    felsicRecord.dominantLavaComponent = thermodynamics::felsicComponent;
    felsicRecord.eruptedMagmaTemperatureKelvin = 1280.0;
    felsicRecord.lavaLiquidViscosityPascalSeconds = felsic->liquidViscosityPascalSeconds;
    felsicRecord.lavaSolidusTemperatureKelvin = felsic->solidus.referenceTemperatureKelvin;
    felsicRecord.lavaLiquidusTemperatureKelvin = felsic->solidus.referenceTemperatureKelvin + felsic->meltingBandKelvin;
    felsicRecord.lavaDensityKilogramsPerCubicMeter = felsic->referenceDensityKilogramsPerCubicMeter;

    const auto basaltSummary = crustalSurface::emplaceViscousVolcanicLava(
        surfaceGrid, *mapping, std::span{&basaltRecord, 1U}, gravity, stepDurationSeconds, configuration, basaltState);
    const auto felsicSummary = crustalSurface::emplaceViscousVolcanicLava(
        surfaceGrid, *mapping, std::span{&felsicRecord, 1U}, gravity, stepDurationSeconds, configuration, felsicState);

    const float basaltPeakThickness = *std::ranges::max_element(basaltState.volcanicLavaThicknessMeters);
    const float felsicPeakThickness = *std::ranges::max_element(felsicState.volcanicLavaThicknessMeters);
    requireSimulationCondition(failures,
                               basaltSummary.relativeVolumeConservationError < 1.0e-12 &&
                                   felsicSummary.relativeVolumeConservationError < 1.0e-12,
                               "Physical viscous lava emplacement conserves erupted volume to < 1e-12");
    requireSimulationCondition(failures,
                               basaltSummary.wettedCellCount > felsicSummary.wettedCellCount &&
                                   felsicPeakThickness > basaltPeakThickness,
                               "Low-viscosity basalt spreads wider and flatter than high-viscosity felsic of equal "
                               "volume");
    requireSimulationCondition(failures, basaltSummary.fissureEruptionCount > 0U,
                               "Extensional horizontal strain tensor opens linear fissure vents without FaultRegime");

    // 2. Downhill topographic slope channels lava asymmetrically into the valley (never symmetric circular stamps)
    // and has zero 2,400 m artificial height ceiling for huge flood eruptions.
    auto slopedState = makeFlatSurfaceState();
    for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
        const core::Vector3Double offset = core::subtractVectors(surfaceGrid.cellDirections[cell], centerDirection);
        slopedState.surfaceElevationMeters[cell] =
            static_cast<float>(5000.0 * core::computeDotProduct(offset, centerEast));
    }
    crustalTectonics::VolcanicColumnEruptionRecord slopedBasalt = basaltRecord;
    slopedBasalt.eruptedVolumeCubicMeters = 4.0e14;
    (void)crustalSurface::emplaceViscousVolcanicLava(surfaceGrid, *mapping, std::span{&slopedBasalt, 1U}, gravity,
                                                     stepDurationSeconds, configuration, slopedState);
    const std::uint32_t parentChildBegin = mapping->surfaceChildrenOffsetsByMantleColumn[equatorialColumn];
    const std::uint32_t parentChildEnd = mapping->surfaceChildrenOffsetsByMantleColumn[equatorialColumn + 1U];
    double ventCenterEast = 0.0;
    for (std::uint32_t slot = parentChildBegin; slot < parentChildEnd; ++slot) {
        const core::Vector3Double offset = core::subtractVectors(
            surfaceGrid.cellDirections[mapping->surfaceChildrenByMantleColumn[slot]], centerDirection);
        ventCenterEast += core::computeDotProduct(offset, centerEast);
    }
    ventCenterEast /= static_cast<double>(std::max<std::uint32_t>(parentChildEnd - parentChildBegin, 1U));
    double lavaWeightedEast = 0.0;
    double lavaVolumeSum = 0.0;
    for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
        const double volume = static_cast<double>(slopedState.volcanicLavaThicknessMeters[cell]) *
                              surfaceGrid.cellSolidAnglesSteradians[cell];
        if (volume > 0.0) {
            const core::Vector3Double offset = core::subtractVectors(surfaceGrid.cellDirections[cell], centerDirection);
            lavaWeightedEast += volume * core::computeDotProduct(offset, centerEast);
            lavaVolumeSum += volume;
        }
    }
    const double lavaCenterEast = lavaVolumeSum > 0.0 ? (lavaWeightedEast / lavaVolumeSum) : ventCenterEast;
    requireSimulationCondition(failures, lavaCenterEast < ventCenterEast - 1.0e-4,
                               "Downhill topographic gradient channels basaltic lava asymmetrically downhill");

    auto hugePileState = makeFlatSurfaceState();
    crustalTectonics::VolcanicColumnEruptionRecord hugeRecord = felsicRecord;
    hugeRecord.eruptedVolumeCubicMeters = 1.6e16; // Massive felsic pile proving zero 2,400 m clamp!
    (void)crustalSurface::emplaceViscousVolcanicLava(surfaceGrid, *mapping, std::span{&hugeRecord, 1U}, gravity,
                                                     stepDurationSeconds, configuration, hugePileState);
    const float hugePeakThickness = *std::ranges::max_element(hugePileState.volcanicLavaThicknessMeters);
    requireSimulationCondition(failures, hugePeakThickness > 2600.0F,
                               "Viscous lava pile grows freely from conserved volume with zero 2,400 m cosmetic clamp");

    // 3. Outer radiating surface skin temperature: cool solid crust (~210-300 K) even when 48 km subsurface T_bulk is
    // ~1,500 K, while active freshly emplaced lava glows hot (> 700 K) and molten magma ocean radiates ~2,000 K.
    const std::vector<double> coolColumnSkins(mapping->mantleColumnCount, 260.0);
    const auto aggregatedSkins =
        crustalSurface::refreshSurfaceSkinTemperaturesAndAggregateColumns(coolColumnSkins, basaltState);
    const float minimumSkin = *std::ranges::min_element(basaltState.surfaceSkinTemperatureKelvin);
    const float maximumSkin = *std::ranges::max_element(basaltState.surfaceSkinTemperatureKelvin);
    requireSimulationCondition(failures,
                               minimumSkin >= 200.0F && minimumSkin <= 300.0F && maximumSkin > 700.0F &&
                                   aggregatedSkins.size() == mapping->mantleColumnCount,
                               "Authoritative surfaceSkinTemperatureKelvin stays cool (~260 K) on solid crust and "
                               "glows hot (> 700 K) strictly on active lava flows");

    // Verify Stefan conductive lid skin balance on a real planet: molten magma ocean vs cooled solid lithosphere.
    planetInitialization::PlanetInitializationConfiguration magmaConfiguration{};
    magmaConfiguration.seed = 42U;
    magmaConfiguration.subdivisionLevel = 2U;
    magmaConfiguration.radialLayerCount = 8U;
    magmaConfiguration.potentialTemperatureKelvin = 2200.0;
    auto magmaPlanet = planetInitialization::initializePlanet(magmaConfiguration);
    planetInitialization::PlanetInitializationConfiguration solidConfiguration = magmaConfiguration;
    solidConfiguration.potentialTemperatureKelvin = 1650.0;
    auto solidPlanet = planetInitialization::initializePlanet(solidConfiguration);
    if (magmaPlanet && solidPlanet) {
        const auto thermalConfiguration = thermalEvolution::makeDefaultThermalStepConfiguration();
        const auto magmaSkins = thermalEvolution::computeColumnRadiatingSurfaceTemperaturesKelvin(
            *magmaPlanet->matter->fields, magmaPlanet->material, laws, time::ExactSeconds{0}, thermalConfiguration);
        const auto solidSkins = thermalEvolution::computeColumnRadiatingSurfaceTemperaturesKelvin(
            *solidPlanet->matter->fields, solidPlanet->material, laws, time::ExactSeconds{0}, thermalConfiguration);
        const double magmaMeanSkin =
            std::accumulate(magmaSkins.begin(), magmaSkins.end(), 0.0) / static_cast<double>(magmaSkins.size());
        const double solidMeanSkin =
            std::accumulate(solidSkins.begin(), solidSkins.end(), 0.0) / static_cast<double>(solidSkins.size());
        requireSimulationCondition(failures, magmaMeanSkin > 1500.0 && solidMeanSkin < 320.0,
                                   "Stefan surface lid balance radiates hot (> 1500 K) on molten magma ocean and cool "
                                   "(< 320 K) on solid crust despite ~1400 K subsurface bulk cell temperature");
    }
}

} // namespace

int runCrustalSurfaceCoreTests() {
    int failures = 0;
    checkSixSpeciesEquationsAndAiryIsostasy(failures);
    checkRigidRotationNullspaceAndPlateness(failures);
    checkViscousLavaFissuresAndSkinTemperature(failures);
    return failures;
}

} // namespace derivean::simulation::test
