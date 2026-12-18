#include "SimulationTestSupport.hpp"
#include "crustal-surface/CratonicKeelContractTests.hpp"
#include "crustal-surface/DamageProjectionAndChannelSweepTests.hpp"
#include "crustal-surface/FluxCorrectedAdvectionContractTests.hpp"
#include "crustal-surface/GiantImpactPlateCrackingTests.hpp"
#include "crustal-surface/RealPlanetTectonicPlatesTests.hpp"
#include "crustal-surface/RheologyAndSolverContractTests.hpp"
#include "crustal-surface/SubductionAndSlabPullContractTests.hpp"
#include "crustal-surface/TectonicRegimesAndStabilityTests.hpp"
#include "crustal-surface/TvdStratigraphyAdvectionTests.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/fn/BuildThinShellPlateOperator.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/EvolveCrustalSurface.hpp"
#include "crustal-surface/fn/EvolveSurfaceFluidTransport.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "crustal-surface/fn/SolveViscoPlasticPlateMotion.hpp"
#include "crustal-tectonics/fn/ApplyBuoyantMeltAscent.hpp"
#include "crustal-tectonics/fn/ApplyCrustalDeformation.hpp"
#include "crustal-tectonics/fn/ApplyPetrologicReactions.hpp"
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
    requireSimulationCondition(failures, laws.size() == 7U,
                               "Default planetary geology catalog registers all 7 rock, volatile, and hydrous species");

    const auto* iron = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::ironComponent);
    const auto* forsterite = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::forsteriteComponent);
    const auto* basalt = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::basaltComponent);
    const auto* felsic = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::felsicComponent);
    const auto* eclogite = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::eclogiteComponent);
    const auto* sulfur = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::sulfurComponent);
    const auto* water = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::waterComponent);
    requireSimulationCondition(failures,
                               iron != nullptr && forsterite != nullptr && basalt != nullptr && felsic != nullptr &&
                                   eclogite != nullptr && sulfur != nullptr && water != nullptr &&
                                   water->conservedChemicalFamily == thermodynamics::hydrousChemicalFamily,
                               "All 7 planetary species equations of state are resolvable by component key with "
                               "independent hydrousChemicalFamily");
    if (iron == nullptr || forsterite == nullptr || basalt == nullptr || felsic == nullptr || eclogite == nullptr ||
        sulfur == nullptr || water == nullptr) {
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
        world::CompensatedSum hydrousFamily{};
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
            } else if (equation->conservedChemicalFamily == thermodynamics::hydrousChemicalFamily) {
                world::accumulate(hydrousFamily, entry.kilograms);
            }
        }
        return std::array<double, 4>{world::combined(metallic), world::combined(silicate),
                                     world::combined(volatileFamily), world::combined(hydrousFamily)};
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
    for (std::size_t family = 0U; family < 4U; ++family) {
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
    // With Krok 3 sharpened 0.15 R (~955 km) mantle plumes and series arithmetic LAB viscosity, Archean spin-up
    // organizes into 5-8 narrower plates with clear visco-plastic strain localization (plateness > 0.45, rigid > 25%).
    requireSimulationCondition(failures, finalPlateness > 0.45 && finalRigidFraction > 0.25,
                               "Visco-plastic thin-shell solver localizes deformation into rigid plate interiors (> "
                               "25% area) and narrow active boundaries");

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
        const auto volcanicReference = crustalTectonics::applyBuoyantMeltAscent(
            referenceFields, states, laws, syntheticRadialVelocities, *stressReference,
            static_cast<double>(stepSeconds), tectonicsConfiguration);
        const auto volcanicScrambled = crustalTectonics::applyBuoyantMeltAscent(
            scrambledFields, states, laws, syntheticRadialVelocities, stressScrambled, static_cast<double>(stepSeconds),
            tectonicsConfiguration);
        requireSimulationCondition(
            failures,
            deformReference.has_value() && deformScrambled.has_value() && volcanicReference.has_value() &&
                volcanicScrambled.has_value() &&
                referenceFields.internalEnergyJoules == scrambledFields.internalEnergyJoules &&
                referenceFields.surfaceRadiusMeters == scrambledFields.surfaceRadiusMeters &&
                volcanicReference->eruptedVolcanicMassKilograms == volcanicScrambled->eruptedVolcanicMassKilograms &&
                volcanicReference->surfaceFluidSources.size() == volcanicScrambled->surfaceFluidSources.size(),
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
        state.emplacedSurfaceFluidThicknessMeters.assign(cellCount, 0.0F);
        state.surfaceFluidHeatFluxWattsPerSquareMeter.assign(cellCount, 0.0F);
        return state;
    };

    const std::vector<double> gravity(cellCount, 9.81);
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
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
    // to < 1e-12, concentrating smoothly on damaged/strained cells without binary fissure stencils, and tracking
    // condensed volatile sulfur separately.
    auto basaltState = makeFlatSurfaceState();
    auto felsicState = makeFlatSurfaceState();
    const std::uint32_t parentChildBegin = mapping->surfaceChildrenOffsetsByMantleColumn[equatorialColumn];
    const std::uint32_t parentChildEnd = mapping->surfaceChildrenOffsetsByMantleColumn[equatorialColumn + 1U];
    const std::uint32_t damagedChildCell = mapping->surfaceChildrenByMantleColumn[parentChildBegin];
    basaltState.plasticDamage[damagedChildCell] = 0.9F;
    basaltState.strainRateInvariantPerSecond[damagedChildCell] = 1.0e-14F;
    felsicState.plasticDamage[damagedChildCell] = 0.9F;
    felsicState.strainRateInvariantPerSecond[damagedChildCell] = 1.0e-14F;

    const crustalSurface::SurfaceFluidSourceRecord basaltRecord{
        .mantleColumnIndex = equatorialColumn,
        .emergingFluidVolumeCubicMeters = eruptedVolume,
        .netRadialVolumeDeltaCubicMeters = 0.0,
        .basalReturnFraction = 0.0,
        .sourceFluidTemperatureKelvin = 1600.0,
        .remainingCoolingDurationSeconds = std::nullopt,
        .dominantFluidComponent = thermodynamics::basaltComponent,
        .liquidViscosityPascalSeconds = basalt->liquidViscosityPascalSeconds,
        .solidusTemperatureKelvin = basalt->solidus.referenceTemperatureKelvin,
        .liquidusTemperatureKelvin = basalt->solidus.referenceTemperatureKelvin + basalt->meltingBandKelvin,
        .fluidDensityKilogramsPerCubicMeter = basalt->referenceDensityKilogramsPerCubicMeter,
        .specificHeatCapacityJoulesPerKilogramKelvin = basalt->specificHeatCapacityJoulesPerKilogramKelvin,
        .latentHeatOfFusionJoulesPerKilogram = basalt->latentHeatOfFusionJoulesPerKilogram,
        .thermalEmissivity = basalt->surfaceThermalEmissivity,
        .condensableVolatileComponent = thermodynamics::sulfurComponent,
        .exsolvedVolatileVolumeCubicMeters = 2.0e11,
        .volatileCondensationTemperatureKelvin = sulfur->volatileCondensationTemperatureKelvin,
    };
    crustalSurface::SurfaceFluidSourceRecord felsicRecord = basaltRecord;
    felsicRecord.dominantFluidComponent = thermodynamics::felsicComponent;
    felsicRecord.sourceFluidTemperatureKelvin = 1280.0;
    felsicRecord.liquidViscosityPascalSeconds = felsic->liquidViscosityPascalSeconds;
    felsicRecord.solidusTemperatureKelvin = felsic->solidus.referenceTemperatureKelvin;
    felsicRecord.liquidusTemperatureKelvin = felsic->solidus.referenceTemperatureKelvin + felsic->meltingBandKelvin;
    felsicRecord.fluidDensityKilogramsPerCubicMeter = felsic->referenceDensityKilogramsPerCubicMeter;

    const auto basaltSummary =
        crustalSurface::evolveSurfaceFluidTransport(surfaceGrid, *mapping, lookup, std::span{&basaltRecord, 1U},
                                                    gravity, stepDurationSeconds, configuration, basaltState);
    const auto felsicSummary =
        crustalSurface::evolveSurfaceFluidTransport(surfaceGrid, *mapping, lookup, std::span{&felsicRecord, 1U},
                                                    gravity, stepDurationSeconds, configuration, felsicState);

    const float basaltPeakThickness = *std::ranges::max_element(basaltState.emplacedSurfaceFluidThicknessMeters);
    const float felsicPeakThickness = *std::ranges::max_element(felsicState.emplacedSurfaceFluidThicknessMeters);
    std::uint32_t basaltSubstantialCells = 0U;
    std::uint32_t felsicSubstantialCells = 0U;
    for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
        if (basaltState.emplacedSurfaceFluidThicknessMeters[cell] > 1.0F) {
            ++basaltSubstantialCells;
        }
        if (felsicState.emplacedSurfaceFluidThicknessMeters[cell] > 1.0F) {
            ++felsicSubstantialCells;
        }
    }
    requireSimulationCondition(failures,
                               basaltSummary.relativeVolumeConservationError < 1.0e-12 &&
                                   felsicSummary.relativeVolumeConservationError < 1.0e-12,
                               "Material-agnostic surface fluid transport conserves volume to < 1e-12");
    requireSimulationCondition(
        failures, basaltSubstantialCells > felsicSubstantialCells && felsicPeakThickness > basaltPeakThickness,
        "Low-viscosity basalt spreads wider and flatter than high-viscosity felsic of equal "
        "volume");
    requireSimulationCondition(failures, basaltSummary.totalCondensedVolatileVolumeCubicMeters > 0.0,
                               "Exsolved volatile phase condenses conservatively and is tracked separately");

    // 1b. Material-agnostic aqueous fluid check (H2O properties with sharp solidus == liquidus = 273.15 K):
    // proves zero lava-only hardcoding or division-by-zero when liquidus == solidus.
    auto aqueousState = makeFlatSurfaceState();
    aqueousState.surfaceSkinTemperatureKelvin.assign(cellCount, 285.0F);
    const crustalSurface::SurfaceFluidSourceRecord aqueousRecord{
        .mantleColumnIndex = equatorialColumn,
        .emergingFluidVolumeCubicMeters = 1.0e13,
        .sourceFluidTemperatureKelvin = 290.0,
        .dominantFluidComponent = thermodynamics::basaltComponent,
        .liquidViscosityPascalSeconds = 1.0e-3,
        .solidusTemperatureKelvin = 273.15,
        .liquidusTemperatureKelvin = 273.15,
        .fluidDensityKilogramsPerCubicMeter = 1000.0,
        .specificHeatCapacityJoulesPerKilogramKelvin = 4184.0,
        .latentHeatOfFusionJoulesPerKilogram = 3.34e5,
        .thermalEmissivity = 0.96,
    };
    const auto aqueousSummary = crustalSurface::evolveSurfaceFluidTransport(
        surfaceGrid, *mapping, lookup, std::span{&aqueousRecord, 1U}, gravity, 86400.0, configuration, aqueousState);
    requireSimulationCondition(
        failures, aqueousSummary.relativeVolumeConservationError < 1.0e-12 && aqueousSummary.wettedCellCount > 1U,
        "Same generic surface fluid transport solver conserves low-viscosity sharp-solidus "
        "aqueous fluid without species checks");

    // 2. Downhill topographic slope channels mobile fluid asymmetrically into the valley
    // and has zero 2,400 m artificial height ceiling for huge flood emplacements.
    auto slopedState = makeFlatSurfaceState();
    for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
        const core::Vector3Double offset = core::subtractVectors(surfaceGrid.cellDirections[cell], centerDirection);
        slopedState.surfaceElevationMeters[cell] =
            static_cast<float>(5000.0 * core::computeDotProduct(offset, centerEast));
    }
    crustalSurface::SurfaceFluidSourceRecord slopedBasalt = basaltRecord;
    slopedBasalt.emergingFluidVolumeCubicMeters = 4.0e14;
    (void)crustalSurface::evolveSurfaceFluidTransport(surfaceGrid, *mapping, lookup, std::span{&slopedBasalt, 1U},
                                                      gravity, stepDurationSeconds, configuration, slopedState);
    double ventCenterEast = 0.0;
    for (std::uint32_t slot = parentChildBegin; slot < parentChildEnd; ++slot) {
        const core::Vector3Double offset = core::subtractVectors(
            surfaceGrid.cellDirections[mapping->surfaceChildrenByMantleColumn[slot]], centerDirection);
        ventCenterEast += core::computeDotProduct(offset, centerEast);
    }
    ventCenterEast /= static_cast<double>(std::max<std::uint32_t>(parentChildEnd - parentChildBegin, 1U));
    double fluidWeightedEast = 0.0;
    double fluidVolumeSum = 0.0;
    for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
        double totalThicknessMeters = static_cast<double>(slopedState.emplacedSurfaceFluidThicknessMeters[cell]);
        const auto& pendingCells = slopedState.pendingMobileSurfaceFluid.cells;
        const auto pendingIterator =
            std::ranges::lower_bound(pendingCells, cell, {}, &crustalSurface::PendingMobileSurfaceFluidCell::cellIndex);
        if (pendingIterator != pendingCells.end() && pendingIterator->cellIndex == cell) {
            totalThicknessMeters += pendingIterator->thicknessMeters;
        }
        const double volume = totalThicknessMeters * surfaceGrid.cellSolidAnglesSteradians[cell];
        if (volume > 0.0) {
            const core::Vector3Double offset = core::subtractVectors(surfaceGrid.cellDirections[cell], centerDirection);
            fluidWeightedEast += volume * core::computeDotProduct(offset, centerEast);
            fluidVolumeSum += volume;
        }
    }
    const double fluidCenterEast = fluidVolumeSum > 0.0 ? (fluidWeightedEast / fluidVolumeSum) : ventCenterEast;
    requireSimulationCondition(failures, fluidCenterEast < ventCenterEast - 1.0e-4,
                               "Downhill topographic gradient channels mobile fluid asymmetrically downhill");

    auto hugePileState = makeFlatSurfaceState();
    hugePileState.plasticDamage[damagedChildCell] = 1.0F;
    crustalSurface::SurfaceFluidSourceRecord hugeRecord = felsicRecord;
    hugeRecord.liquidViscosityPascalSeconds = 1.0e10;
    hugeRecord.emergingFluidVolumeCubicMeters = 5.0e15;
    for (int pulse = 0; pulse < 4; ++pulse) {
        (void)crustalSurface::evolveSurfaceFluidTransport(surfaceGrid, *mapping, lookup, std::span{&hugeRecord, 1U},
                                                          gravity, stepDurationSeconds, configuration, hugePileState);
    }
    const float hugePeakThickness = *std::ranges::max_element(hugePileState.emplacedSurfaceFluidThicknessMeters);
    requireSimulationCondition(failures, hugePeakThickness > 2600.0F,
                               "Viscous surface fluid pile grows freely from conserved volume with zero 2,400 m clamp");

    // 3. Audit P1 #1 thermal flux law:
    // (a) A 32-liter (0.032 m^3) dust film produces zero hot-cell jump (delta T < 1e-4 K).
    // (b) Flipping 1 ULP on emerging volume changes skin temperature by < 1e-6 K and volatile condensation
    // continuously. (c) Short-timescale active high-flux emplacement glows hot (> 700 K), while a 1 Myr spread averages
    // cleanly.
    const std::vector<double> coolColumnSkins(mapping->mantleColumnCount, 260.0);
    auto dustFilmState = makeFlatSurfaceState();
    crustalSurface::SurfaceFluidSourceRecord dustRecord = basaltRecord;
    dustRecord.emergingFluidVolumeCubicMeters = 0.032;
    dustRecord.exsolvedVolatileVolumeCubicMeters = 0.0;
    (void)crustalSurface::evolveSurfaceFluidTransport(surfaceGrid, *mapping, lookup, std::span{&dustRecord, 1U},
                                                      gravity, 1.0e6 * chronology::secondsPerJulianYear, configuration,
                                                      dustFilmState);
    (void)crustalSurface::refreshSurfaceSkinTemperaturesAndAggregateColumns(coolColumnSkins, dustFilmState);
    const float dustMaximumSkin = *std::ranges::max_element(dustFilmState.surfaceSkinTemperatureKelvin);
    requireSimulationCondition(failures, dustMaximumSkin < 260.01F,
                               "P1 #1: 32-liter film produces zero overheating (max skin < 260.01 K)");

    auto baselineUlpState = makeFlatSurfaceState();
    auto perturbedUlpState = makeFlatSurfaceState();
    crustalSurface::SurfaceFluidSourceRecord ulpBaseRecord = basaltRecord;
    ulpBaseRecord.emergingFluidVolumeCubicMeters = 1.0e12;
    ulpBaseRecord.exsolvedVolatileVolumeCubicMeters = 1.0e9;
    crustalSurface::SurfaceFluidSourceRecord ulpPerturbedRecord = ulpBaseRecord;
    ulpPerturbedRecord.emergingFluidVolumeCubicMeters =
        std::nextafter(ulpBaseRecord.emergingFluidVolumeCubicMeters, 2.0e12);
    const auto ulpBaseSummary = crustalSurface::evolveSurfaceFluidTransport(
        surfaceGrid, *mapping, lookup, std::span{&ulpBaseRecord, 1U}, gravity, 1.0e6 * chronology::secondsPerJulianYear,
        configuration, baselineUlpState);
    const auto ulpPerturbedSummary = crustalSurface::evolveSurfaceFluidTransport(
        surfaceGrid, *mapping, lookup, std::span{&ulpPerturbedRecord, 1U}, gravity,
        1.0e6 * chronology::secondsPerJulianYear, configuration, perturbedUlpState);
    (void)crustalSurface::refreshSurfaceSkinTemperaturesAndAggregateColumns(coolColumnSkins, baselineUlpState);
    (void)crustalSurface::refreshSurfaceSkinTemperaturesAndAggregateColumns(coolColumnSkins, perturbedUlpState);
    double maximumUlpSkinDeltaKelvin = 0.0;
    for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
        maximumUlpSkinDeltaKelvin =
            std::max(maximumUlpSkinDeltaKelvin,
                     std::abs(static_cast<double>(perturbedUlpState.surfaceSkinTemperatureKelvin[cell]) -
                              static_cast<double>(baselineUlpState.surfaceSkinTemperatureKelvin[cell])));
    }
    const double ulpVolatileDelta = std::abs(ulpPerturbedSummary.totalCondensedVolatileVolumeCubicMeters -
                                             ulpBaseSummary.totalCondensedVolatileVolumeCubicMeters);
    requireSimulationCondition(
        failures, maximumUlpSkinDeltaKelvin < 1.0e-5 && ulpVolatileDelta == 0.0,
        "P1 #1: 1-ULP volume perturbation causes zero hot-cell activation and zero volatile jump");

    auto rapidEruptionState = makeFlatSurfaceState();
    rapidEruptionState.plasticDamage[damagedChildCell] = 1.0F;
    crustalSurface::SurfaceFluidSourceRecord rapidRecord = basaltRecord;
    rapidRecord.emergingFluidVolumeCubicMeters = 2.0e14;
    (void)crustalSurface::evolveSurfaceFluidTransport(surfaceGrid, *mapping, lookup, std::span{&rapidRecord, 1U},
                                                      gravity, 30.0 * 86400.0, configuration, rapidEruptionState);
    const auto aggregatedSkins =
        crustalSurface::refreshSurfaceSkinTemperaturesAndAggregateColumns(coolColumnSkins, rapidEruptionState);
    const float minimumSkin = *std::ranges::min_element(rapidEruptionState.surfaceSkinTemperatureKelvin);
    const float maximumSkin = *std::ranges::max_element(rapidEruptionState.surfaceSkinTemperatureKelvin);
    requireSimulationCondition(
        failures,
        minimumSkin >= 200.0F && minimumSkin <= 300.0F && maximumSkin > 700.0F &&
            aggregatedSkins.size() == mapping->mantleColumnCount,
        "Authoritative surfaceSkinTemperatureKelvin stays cool (~260 K) on solid crust and "
        "glows hot (> 700 K) strictly where physical radiative flux exceeds blackbody threshold");

    // Verify Stefan conductive lid skin balance on a real planet: molten magma ocean vs cooled solid lithosphere.
    planetInitialization::PlanetInitializationConfiguration magmaConfiguration{};
    magmaConfiguration.seed = 42U;
    magmaConfiguration.subdivisionLevel = 2U;
    magmaConfiguration.radialLayerCount = 8U;
    magmaConfiguration.potentialTemperatureKelvin = 2400.0;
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
        requireSimulationCondition(failures, magmaMeanSkin > 1400.0 && magmaMeanSkin < 1900.0 && solidMeanSkin < 320.0,
                                   "Stefan surface lid balance radiates incandescently (~1,580 K) on 2,400 K "
                                   "molten magma ocean and cool (< 320 K) on solid crust");
    }

    // Verify 1T == 8T bitwise determinism on multi-species dense + sparse surface fluid transport.
    {
        std::vector<crustalSurface::SurfaceFluidSourceRecord> denseMultiSpeciesSources;
        denseMultiSpeciesSources.reserve(mapping->mantleColumnCount);
        for (std::uint32_t mantleColumn = 0U; mantleColumn < mapping->mantleColumnCount; ++mantleColumn) {
            if ((mantleColumn % 3U) == 2U) {
                continue;
            }
            crustalSurface::SurfaceFluidSourceRecord mixedRecord = basaltRecord;
            mixedRecord.mantleColumnIndex = mantleColumn;
            mixedRecord.emergingFluidVolumeCubicMeters = 2.0e14;
            mixedRecord.sourceFluidTemperatureKelvin = (mantleColumn % 2U) == 0U ? 1600.0 : 1540.0;
            mixedRecord.remainingCoolingDurationSeconds = 1200.0;
            mixedRecord.refractorySpeciesCount = 2U;
            mixedRecord.refractorySpecies[0] = {static_cast<std::uint8_t>(thermodynamics::basaltComponent), 0.65};
            mixedRecord.refractorySpecies[1] = {static_cast<std::uint8_t>(thermodynamics::felsicComponent), 0.35};
            if ((mantleColumn % 2U) == 1U) {
                mixedRecord.liquidViscosityPascalSeconds = 350.0;
            }
            denseMultiSpeciesSources.push_back(mixedRecord);
        }

        core::WorkQueue eightThreadQueue(8U);
        auto denseStateSingle = makeFlatSurfaceState();
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            denseStateSingle.surfaceElevationMeters[cell] =
                static_cast<float>(1200.0 * surfaceGrid.cellDirections[cell].coordinateZ);
        }
        auto denseStateEight = denseStateSingle;
        const auto denseSummarySingle = crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, denseMultiSpeciesSources, gravity, 1.0e6 * chronology::secondsPerJulianYear,
            configuration, denseStateSingle, false, nullptr);
        const auto denseSummaryEight = crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, denseMultiSpeciesSources, gravity, 1.0e6 * chronology::secondsPerJulianYear,
            configuration, denseStateEight, false, &eightThreadQueue);

        auto sparseStateSingle = makeFlatSurfaceState();
        auto sparseStateEight = sparseStateSingle;
        const auto sparseSummarySingle = crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, std::span{&basaltRecord, 1U}, gravity,
            1.0e6 * chronology::secondsPerJulianYear, configuration, sparseStateSingle, false, nullptr);
        const auto sparseSummaryEight = crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, std::span{&basaltRecord, 1U}, gravity,
            1.0e6 * chronology::secondsPerJulianYear, configuration, sparseStateEight, false, &eightThreadQueue);

        requireSimulationCondition(
            failures,
            denseStateSingle == denseStateEight &&
                denseSummarySingle.totalEmplacedFluidVolumeCubicMeters ==
                    denseSummaryEight.totalEmplacedFluidVolumeCubicMeters &&
                denseSummarySingle.emplacedVolumeBySpeciesCubicMeters ==
                    denseSummaryEight.emplacedVolumeBySpeciesCubicMeters &&
                denseSummarySingle.relativeVolumeConservationError < 1.0e-12 && sparseStateSingle == sparseStateEight &&
                sparseSummarySingle.totalEmplacedFluidVolumeCubicMeters ==
                    sparseSummaryEight.totalEmplacedFluidVolumeCubicMeters &&
                sparseSummarySingle.relativeVolumeConservationError < 1.0e-12,
            "Parallel surface fluid transport is 1T == 8T bitwise identical across both dense and sparse regimes "
            "with < 1e-12 volume conservation");
    }
}

} // namespace

void runCrustalSurfacePhysicsAuditTests(int& failures);

int runCrustalSurfaceCoreTests() {
    int failures = 0;
    checkSixSpeciesEquationsAndAiryIsostasy(failures);
    checkRigidRotationNullspaceAndPlateness(failures);
    checkViscousLavaFissuresAndSkinTemperature(failures);
    checkGiantImpactCracksRigidPlateAndMoltenOceanAccounting(failures);
    checkRealPlanetLongWavelengthPlatesAndRelief(failures);
    checkSingleCellSpikeMonotonicityAndColdMountainRetention(failures);
    checkExtremeLowerCrustalSpikeChannelFlowStress(failures);
    checkAllFourTectonicBoundaryRegimesAndConservation(failures);
    checkOceanicThermalLidSpinodalStability(failures);
    checkTvdStratigraphyAdvectionSharpnessAndConservation(failures);
    checkZalesakFluxCorrectedAdvectionContracts(failures);
    checkRheologyAndSolverContracts(failures);
    checkSubductionAndSlabPullContracts(failures);
    checkCratonicKeelPhysicsAndAstraExperimentThree(failures);
    checkDamageProjectionAndChannelFlowSubstepSweep(failures);
    runCrustalSurfacePhysicsAuditTests(failures);
    return failures;
}

} // namespace derivean::simulation::test
