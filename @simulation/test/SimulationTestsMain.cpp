#include "material/constant/ThermodynamicConstants.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "PhaseEquilibriumAndDagTests.hpp"

namespace derivean::simulation::test {
int runPlanetaryAstronomyAndCoriolisTests();
int runInteriorThermalEngineTests();
} // namespace derivean::simulation::test
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/RadiativeTransfer.hpp"
#include "math/fn/DeterministicHash.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/AdvancePlanetContinuum.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <set>
#include <utility>

namespace {

int failureCount = 0;

void requireCondition(bool condition, const char* description) {
    if (!condition) {
        std::fprintf(stderr, "[FAIL] %s\n", description);
        ++failureCount;
    } else {
        std::printf("[PASS] %s\n", description);
    }
}

void testVoronoiSphereGeometryOrthogonalityAndLocator() {
    using namespace derivean::simulation;
    constexpr double planetRadiusMeters = 6371000.0;
    const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(440.0, planetRadiusMeters, 12U);

    const double analyticalSphereArea = 4.0 * std::numbers::pi * planetRadiusMeters * planetRadiusMeters;
    const double relativeAreaError =
        std::abs(grid.totalSurfaceAreaSquareMeters - analyticalSphereArea) / analyticalSphereArea;
    requireCondition(relativeAreaError < 1.0e-12, "SCVT total surface area equals 4*pi*R^2 within 1e-12");

    // Euler characteristic on S^2: V - E + F = 2, with exactly 12 pentagons and V - 12 hexagons.
    const std::int64_t eulerCharacteristic =
        static_cast<std::int64_t>(grid.totalCellCount) -
        static_cast<std::int64_t>(grid.edges.size()) +
        static_cast<std::int64_t>(grid.triangles.size());
    requireCondition(eulerCharacteristic == 2, "SCVT dual triangulation satisfies Euler characteristic V - E + F = 2");

    std::uint32_t pentagonCount = 0U;
    std::uint32_t hexagonCount = 0U;
    bool allOutwardWinding = true;
    for (std::uint32_t cellIndex = 0; cellIndex < grid.totalCellCount; ++cellIndex) {
        const std::uint8_t vertexCount = grid.cellPolygonVertexCounts[cellIndex];
        if (vertexCount == 5U) ++pentagonCount;
        else if (vertexCount == 6U) ++hexagonCount;

        const auto& corners = grid.cellPolygonCornerDirections[cellIndex];
        for (std::uint8_t cornerSlot = 0; cornerSlot < vertexCount; ++cornerSlot) {
            const std::uint8_t nextCornerSlot = static_cast<std::uint8_t>((cornerSlot + 1U) % vertexCount);
            const math::Vector3Double edgeFirst = math::subtractVectors(corners[cornerSlot], grid.cellDirections[cellIndex]);
            const math::Vector3Double edgeSecond = math::subtractVectors(corners[nextCornerSlot], grid.cellDirections[cellIndex]);
            const math::Vector3Double normal = math::computeCrossProduct(edgeFirst, edgeSecond);
            if (math::computeDotProduct(normal, grid.cellDirections[cellIndex]) <= 0.0) {
                allOutwardWinding = false;
            }
        }
    }
    requireCondition(
        pentagonCount == 12U && hexagonCount == grid.totalCellCount - 12U,
        "SCVT consists of exactly 12 pentagons and (totalCellCount - 12) hexagons"
    );
    requireCondition(allOutwardWinding, "All SCVT Voronoi polygons have strictly outward CCW winding");

    // Verify true SCVT centroidality (Du, Gunzburger & Ju 2003): Lloyd relaxation strictly reduces
    // generator-to-area-centroid offset well below unrelaxed geodesic icosahedral subdivision.
    const sphere::VoronoiSphereGrid unrelaxedGrid = sphere::buildVoronoiSphereGrid(440.0, planetRadiusMeters, 0U);
    requireCondition(
        grid.maximumCentroidOffsetFraction < unrelaxedGrid.maximumCentroidOffsetFraction * 0.5 &&
        grid.maximumCentroidOffsetFraction < 0.02 &&
        grid.maximumToMinimumAreaRatio < 1.6,
        "Lloyd relaxation reduces SCVT generator-to-centroid error by > 2x (< 2% of spacing)"
    );

    // Exact Voronoi-Delaunay orthogonality: every Voronoi edge chord must be perpendicular to the
    // Delaunay generator chord (v_j - v_i) to IEEE-754 machine precision.
    double maximumOrthogonalityDot = 0.0;
    std::set<std::pair<std::uint32_t, std::uint32_t>> uniqueEdges;
    bool allEdgesUnique = true;
    for (const sphere::VoronoiSphereEdge& edge : grid.edges) {
        const auto key = std::make_pair(
            std::min(edge.firstCellIndex, edge.secondCellIndex),
            std::max(edge.firstCellIndex, edge.secondCellIndex)
        );
        if (!uniqueEdges.insert(key).second) {
            allEdgesUnique = false;
        }
        const math::Vector3Double delaunayChord = math::normalizeVector(
            math::subtractVectors(grid.cellDirections[edge.secondCellIndex], grid.cellDirections[edge.firstCellIndex])
        );
        const math::Vector3Double voronoiChord = math::normalizeVector(
            math::subtractVectors(edge.voronoiEndDirection, edge.voronoiStartDirection)
        );
        maximumOrthogonalityDot = std::max(
            maximumOrthogonalityDot,
            std::abs(math::computeDotProduct(delaunayChord, voronoiChord))
        );
    }
    requireCondition(allEdgesUnique, "All SCVT undirected Voronoi edges are unique");
    requireCondition(
        maximumOrthogonalityDot < 1.0e-13,
        "Every Voronoi edge is orthogonal to its dual Delaunay chord within 1e-13"
    );

    // Verify hierarchical + Delaunay walk locator matches brute-force nearest Voronoi cell across 256 seeded directions.
    bool locatorExact = true;
    for (std::uint64_t sampleIndex = 0; sampleIndex < 256ULL; ++sampleIndex) {
        const math::Vector3Double probeDirection = math::normalizeVector(math::Vector3Double{
            math::sampleDeterministicSignedUnit(777ULL, sampleIndex * 3ULL + 1ULL),
            math::sampleDeterministicSignedUnit(777ULL, sampleIndex * 3ULL + 2ULL),
            math::sampleDeterministicSignedUnit(777ULL, sampleIndex * 3ULL + 3ULL),
        });
        const sphere::DelaunayBarycentricLocation location =
            sphere::locateDelaunayBarycentric(grid, probeDirection);

        const double weightSum =
            location.barycentricWeights[0] + location.barycentricWeights[1] + location.barycentricWeights[2];
        if (std::abs(weightSum - 1.0) > 1.0e-12) {
            locatorExact = false;
        }

        std::uint32_t bruteForceNearest = 0U;
        double bestDot = -2.0;
        for (std::uint32_t cellIndex = 0; cellIndex < grid.totalCellCount; ++cellIndex) {
            const double dotValue = math::computeDotProduct(probeDirection, grid.cellDirections[cellIndex]);
            if (dotValue > bestDot) {
                bestDot = dotValue;
                bruteForceNearest = cellIndex;
            }
        }
        if (location.nearestCellIndex != bruteForceNearest) {
            locatorExact = false;
        }
    }
    requireCondition(locatorExact, "Delaunay hierarchical + walk locator matches exact brute-force nearest Voronoi cell");
}

void testMagmaOceanConservationAndStability() {
    using namespace derivean::simulation;
    planet::PlanetConfiguration configuration{};
    configuration.targetCellSpacingKilometers = 440.0;
    configuration.lloydRelaxationIterations = 10U;
    configuration.randomSeed = 1337ULL;
    configuration.enableRadiativeCoolingToSpace = false; // Slice 0 adiabatic limit check
    configuration.interiorConfiguration.enableInteriorGeothermalHeat = false;

    const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
        configuration.targetCellSpacingKilometers,
        configuration.planetRadiusMeters,
        configuration.lloydRelaxationIterations
    );
    planet::PlanetState state = planet::initializePlanetState(grid, configuration);
    const planet::PlanetDiagnostics initialDiagnostics =
        planet::computePlanetDiagnostics(grid, configuration, state);

    for (int stepIndex = 0; stepIndex < 120; ++stepIndex) {
        planet::advancePlanetContinuum(grid, configuration, state, 120.0);
    }

    const planet::PlanetDiagnostics finalDiagnostics =
        planet::computePlanetDiagnostics(grid, configuration, state);

    requireCondition(
        std::abs(finalDiagnostics.relativeMassDrift) < 1.0e-13,
        "Global magma mass is conserved to < 1e-13 across 120 steps on SCVT"
    );
    requireCondition(
        std::abs(finalDiagnostics.relativeThermalEnergyDrift) < 1.0e-13,
        "Global thermal energy is conserved to < 1e-13 with zero external cooling on SCVT"
    );
    requireCondition(
        finalDiagnostics.totalMechanicalEnergyJoules <= initialDiagnostics.totalMechanicalEnergyJoules * (1.0 + 1.0e-12),
        "Total mechanical energy does not spuriously grow under viscous and numerical dissipation"
    );
    requireCondition(
        finalDiagnostics.minimumTemperatureKelvin >= initialDiagnostics.minimumTemperatureKelvin - 1.0e-9 &&
        finalDiagnostics.maximumTemperatureKelvin <= initialDiagnostics.maximumTemperatureKelvin + 1.0e-9,
        "Upwind enthalpy transport satisfies discrete temperature maximum principle"
    );
    requireCondition(
        finalDiagnostics.maximumFlowSpeedMetersPerSecond > 0.01 &&
        std::isfinite(finalDiagnostics.maximumFlowSpeedMetersPerSecond),
        "Magma ocean sustains finite gravity-driven flow"
    );
}

void testWellBalancedRestState() {
    using namespace derivean::simulation;
    planet::PlanetConfiguration configuration{};
    configuration.targetCellSpacingKilometers = 880.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.interiorConfiguration.enableInteriorGeothermalHeat = false; // Pure static-bedrock Audusse C-property

    const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
        configuration.targetCellSpacingKilometers,
        configuration.planetRadiusMeters,
        8U
    );
    planet::PlanetState state = planet::initializePlanetState(grid, configuration);

    // Test both flat rest state AND variable mountainous bedrock (b + h == constant -> Audusse et al. 2004 well-balanced).
    for (std::uint32_t cellIndex = 0; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double bedrockMeters = 450.0 * grid.cellDirections[cellIndex].coordinateY;
        state.bedrockElevationMeters[cellIndex] = bedrockMeters;
        state.fluidDepthMeters[cellIndex] = configuration.referenceFluidDepthMeters - bedrockMeters;
        state.depthTemperatureProduct[cellIndex] =
            state.fluidDepthMeters[cellIndex] * state.temperatureKelvin[cellIndex];
    }

    for (int stepIndex = 0; stepIndex < 20; ++stepIndex) {
        planet::advancePlanetContinuum(grid, configuration, state, 60.0);
    }

    const planet::PlanetDiagnostics diagnostics =
        planet::computePlanetDiagnostics(grid, configuration, state);
    requireCondition(
        diagnostics.maximumFlowSpeedMetersPerSecond < 1.0e-12,
        "Continuum at rest over mountainous bedrock (b + h = const) remains stationary (Audusse 2004 well-balanced)"
    );
}

void testMaterialViscosityAndBlackbody() {
    using namespace derivean::simulation;
    const auto moltenPeridotite = material::makeMoltenMaterial(material::MaterialIdentifier::Peridotite);
    const double viscosityCool = material::computeDynamicViscosityPascalSeconds(moltenPeridotite, 1600.0);
    const double viscosityHot = material::computeDynamicViscosityPascalSeconds(moltenPeridotite, 2400.0);
    requireCondition(
        viscosityCool > viscosityHot * 100.0 && viscosityHot > 0.0,
        "Giordano-Russell-Dingwell VFT viscosity increases strongly as molten silicate cools"
    );

    const double waterViscosity = material::computeDynamicViscosityPascalSeconds(material::MaterialIdentifier::Water, 293.15);
    const double sandFrictionTangent = material::computeCoulombFrictionTangent(material::MaterialIdentifier::Sand);
    requireCondition(
        waterViscosity > 0.0008 && waterViscosity < 0.0012 && sandFrictionTangent > 0.60 && sandFrictionTangent < 0.70,
        "Material catalog provides realistic Water Newtonian viscosity (~1e-3 Pa*s) and Sand Coulomb friction (~tan 33 deg)"
    );

    const material::LinearRgbColor colorCool = material::computeBlackbodyLinearRgb(1600.0);
    const material::LinearRgbColor colorHot = material::computeBlackbodyLinearRgb(2500.0);
    requireCondition(
        colorHot.redChannel > colorCool.redChannel && colorHot.greenChannel > colorCool.greenChannel,
        "Planck blackbody emission intensity increases monotonically with temperature"
    );
}

void testMaterialAgnosticWaterOceanAndGranularCoulomb() {
    using namespace derivean::simulation;
    // Same continuum solver running a liquid Water ocean (290 K, Newtonian 1e-3 Pa*s) with zero solver changes.
    planet::PlanetConfiguration waterConfiguration{};
    waterConfiguration.targetCellSpacingKilometers = 880.0;
    waterConfiguration.primaryFluidMaterial = material::MaterialIdentifier::Water;
    waterConfiguration.enableRadiativeCoolingToSpace = false;
    waterConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
    waterConfiguration.referenceFluidDepthMeters = 3500.0;
    waterConfiguration.initialMeanTemperatureKelvin = 290.0;
    waterConfiguration.initialTemperatureAnomalyKelvin = 12.0;
    waterConfiguration.minimumTemperatureKelvin = 273.15;
    waterConfiguration.maximumTemperatureKelvin = 320.0;
    waterConfiguration.initialWaveAmplitudeMeters = 25.0;

    const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
        waterConfiguration.targetCellSpacingKilometers,
        waterConfiguration.planetRadiusMeters,
        8U
    );
    planet::PlanetState waterState = planet::initializePlanetState(grid, waterConfiguration);
    for (int stepIndex = 0; stepIndex < 40; ++stepIndex) {
        planet::advancePlanetContinuum(grid, waterConfiguration, waterState, 60.0);
    }
    const planet::PlanetDiagnostics waterDiagnostics =
        planet::computePlanetDiagnostics(grid, waterConfiguration, waterState);
    requireCondition(
        std::abs(waterDiagnostics.relativeMassDrift) < 1.0e-13 &&
            std::abs(waterDiagnostics.relativeThermalEnergyDrift) < 1.0e-13 &&
            waterDiagnostics.maximumFlowSpeedMetersPerSecond > 0.01 &&
            waterDiagnostics.minimumTemperatureKelvin >= 273.15 &&
            waterDiagnostics.maximumTemperatureKelvin <= 320.0,
        "Same continuum solver runs a conservative liquid Water ocean (< 1e-13 drift) strictly from MaterialCatalog"
    );

    // Same continuum solver running Granular Sand: Coulomb friction arrests mild slopes compared to Water.
    planet::PlanetConfiguration sandConfiguration = waterConfiguration;
    sandConfiguration.primaryFluidMaterial = material::MaterialIdentifier::Sand;
    sandConfiguration.referenceFluidDepthMeters = 100.0;
    sandConfiguration.initialWaveAmplitudeMeters = 15.0;
    planet::PlanetState sandState = planet::initializePlanetState(grid, sandConfiguration);
    for (int stepIndex = 0; stepIndex < 15; ++stepIndex) {
        planet::advancePlanetContinuum(grid, sandConfiguration, sandState, 60.0);
    }
    const planet::PlanetDiagnostics sandDiagnostics =
        planet::computePlanetDiagnostics(grid, sandConfiguration, sandState);
    requireCondition(
        std::abs(sandDiagnostics.relativeMassDrift) < 1.0e-13 &&
            sandDiagnostics.maximumFlowSpeedMetersPerSecond < waterDiagnostics.maximumFlowSpeedMetersPerSecond * 0.05,
        "Same continuum solver arrests mild Granular Sand slopes via Savage-Hutter Coulomb friction"
    );
}

void testDeterminism() {
    using namespace derivean::simulation;
    planet::PlanetConfiguration configuration{};
    configuration.targetCellSpacingKilometers = 880.0;
    configuration.randomSeed = 99ULL;

    const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
        configuration.targetCellSpacingKilometers,
        configuration.planetRadiusMeters,
        8U
    );
    planet::PlanetState firstState = planet::initializePlanetState(grid, configuration);
    planet::PlanetState secondState = planet::initializePlanetState(grid, configuration);

    for (int stepIndex = 0; stepIndex < 15; ++stepIndex) {
        planet::advancePlanetContinuum(grid, configuration, firstState, 60.0);
        planet::advancePlanetContinuum(grid, configuration, secondState, 60.0);
    }

    const bool identical =
        firstState.fluidDepthMeters == secondState.fluidDepthMeters &&
        firstState.temperatureKelvin == secondState.temperatureKelvin &&
        firstState.momentumComponentX == secondState.momentumComponentX;
    requireCondition(identical, "Simulation is bit-identical across repeated runs with identical seed");
}

void testSubstepBudgetHonorsCflStability() {
    using namespace derivean::simulation;
    planet::PlanetConfiguration configuration{};
    configuration.targetCellSpacingKilometers = 440.0;
    configuration.randomSeed = 42ULL;

    const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
        configuration.targetCellSpacingKilometers,
        configuration.planetRadiusMeters,
        8U
    );

    // 1) Ordinary call completes within budget and matches requested duration.
    planet::PlanetState ordinaryState = planet::initializePlanetState(grid, configuration);
    const planet::PlanetStepMetrics ordinaryMetrics =
        planet::advancePlanetContinuum(grid, configuration, ordinaryState, 60.0, 64U);
    requireCondition(
        !ordinaryMetrics.substepBudgetExhausted &&
            std::abs(ordinaryMetrics.executedDeltaSeconds - 60.0) < 1.0e-12 &&
            ordinaryMetrics.remainingDeltaSeconds == 0.0 &&
            std::abs(ordinaryState.elapsedTimeSeconds - 60.0) < 1.0e-12 &&
            ordinaryMetrics.maximumCourantNumber <= configuration.maximumCourantNumber + 1.0e-12,
        "Ordinary planet step completes cleanly within CFL bound and matches elapsed clock"
    );

    // 2) Huge 48-hour call exhausting the 64-substep budget stays strictly below CFL, finite, conservative, and honest.
    constexpr double fortyEightHoursSeconds = 172800.0;
    planet::PlanetState boundedState = planet::initializePlanetState(grid, configuration);
    const planet::PlanetStepMetrics boundedMetrics =
        planet::advancePlanetContinuum(grid, configuration, boundedState, fortyEightHoursSeconds, 64U);
    const planet::PlanetDiagnostics boundedDiagnostics =
        planet::computePlanetDiagnostics(grid, configuration, boundedState);

    bool allFinite = true;
    for (std::uint32_t cellIndex = 0; cellIndex < grid.totalCellCount; ++cellIndex) {
        if (!std::isfinite(boundedState.fluidDepthMeters[cellIndex]) ||
            !std::isfinite(boundedState.temperatureKelvin[cellIndex])) {
            allFinite = false;
            break;
        }
    }

    requireCondition(
        boundedMetrics.substepBudgetExhausted &&
            boundedMetrics.executedSubstepCount == 64U &&
            boundedMetrics.maximumCourantNumber <= configuration.maximumCourantNumber + 1.0e-12 &&
            std::abs(boundedState.elapsedTimeSeconds - boundedMetrics.executedDeltaSeconds) < 1.0e-9 &&
            std::abs((boundedMetrics.executedDeltaSeconds + boundedMetrics.remainingDeltaSeconds) - fortyEightHoursSeconds) < 1.0e-9 &&
            boundedMetrics.executedDeltaSeconds < fortyEightHoursSeconds &&
            allFinite &&
            std::abs(boundedDiagnostics.relativeMassDrift) < 1.0e-13 &&
            std::abs(boundedDiagnostics.relativeEnergyBudgetDrift) < 1.0e-13,
        "Budget-exhausted 48h planet step honors CFL <= 0.42, stays finite/conserved, and reports exact executed & remaining time"
    );

    // 3) Carrying the remainder across repeated bounded calls reaches exact 48 hours conservatively.
    double carriedRemainingSeconds = boundedMetrics.remainingDeltaSeconds;
    std::uint32_t continuationCalls = 0U;
    while (carriedRemainingSeconds > 0.0 && continuationCalls < 64U) {
        const planet::PlanetStepMetrics continuationMetrics =
            planet::advancePlanetContinuum(grid, configuration, boundedState, carriedRemainingSeconds, 64U);
        carriedRemainingSeconds = continuationMetrics.remainingDeltaSeconds;
        continuationCalls += 1U;
    }
    const planet::PlanetDiagnostics completedDiagnostics =
        planet::computePlanetDiagnostics(grid, configuration, boundedState);
    requireCondition(
        carriedRemainingSeconds == 0.0 &&
            std::abs(boundedState.elapsedTimeSeconds - fortyEightHoursSeconds) < 1.0e-6 &&
            std::abs(completedDiagnostics.relativeMassDrift) < 1.0e-13 &&
            std::abs(completedDiagnostics.relativeEnergyBudgetDrift) < 1.0e-13,
        "Carrying substep budget remainder covers full 48h with exact clock and < 1e-13 energy budget conservation"
    );
}

void testSlice1StefanBoltzmannRadiativeCoolingAndEnergyAccounting() {
    using namespace derivean::simulation;
    // 1. Exact Stefan-Boltzmann outgoing flux check at 2250 K.
    const double flux2250 = material::computeRadiativeHeatFluxWattsPerSquareMeter(
        0.96, 2250.0, material::cosmicMicrowaveBackgroundTemperatureKelvin
    );
    const double expectedFlux2250 =
        0.96 * material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
        (std::pow(2250.0, 4.0) - std::pow(material::cosmicMicrowaveBackgroundTemperatureKelvin, 4.0));
    requireCondition(
        std::abs(flux2250 - expectedFlux2250) / expectedFlux2250 < 1.0e-14,
        "Slice 1: Stefan-Boltzmann radiative flux matches sigma * epsilon * (T^4 - T_space^4) to 1e-14"
    );

    // 2. Unconditional stability of implicit cooling step even on 1 m depth over 1e8 s (~3.17 years).
    const double extremeCooledTemperature = material::advanceTemperatureRadiativeCooling(
        2250.0, 0.96, 2900.0 * 1200.0, 1.0, material::cosmicMicrowaveBackgroundTemperatureKelvin, 1.0e8
    );
    requireCondition(
        std::isfinite(extremeCooledTemperature) &&
            extremeCooledTemperature >= material::cosmicMicrowaveBackgroundTemperatureKelvin &&
            extremeCooledTemperature < 250.0,
        "Slice 1: Implicit Stefan-Boltzmann update is unconditionally stable for 1e8 s on 1 m column"
    );

    // 3. Global SCVT radiative cooling + deep-time year jump conserves E_thermal + E_radiated == E_0 to < 1e-13
    //    and hot peaks cool faster than cool troughs due to T^4 nonlinearity.
    planet::PlanetConfiguration configuration{};
    configuration.targetCellSpacingKilometers = 440.0;
    configuration.enableRadiativeCoolingToSpace = true;
    configuration.randomSeed = 42ULL;

    const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
        configuration.targetCellSpacingKilometers,
        configuration.planetRadiusMeters,
        8U
    );
    planet::PlanetState state = planet::initializePlanetState(grid, configuration);
    const planet::PlanetDiagnostics initialDiagnostics =
        planet::computePlanetDiagnostics(grid, configuration, state);
    const double initialTemperatureSpan =
        initialDiagnostics.maximumTemperatureKelvin - initialDiagnostics.minimumTemperatureKelvin;

    for (int stepIndex = 0; stepIndex < 30; ++stepIndex) {
        planet::advancePlanetContinuum(grid, configuration, state, 600.0);
    }
    const planet::PlanetDiagnostics afterLiveCooling =
        planet::computePlanetDiagnostics(grid, configuration, state);

    // Now perform a 100-day deep-time radiative jump.
    planet::advancePlanetRadiativeJump(grid, configuration, state, 100.0 * 86400.0);
    const planet::PlanetDiagnostics after100DayJump =
        planet::computePlanetDiagnostics(grid, configuration, state);
    const double finalTemperatureSpan =
        after100DayJump.maximumTemperatureKelvin - after100DayJump.minimumTemperatureKelvin;

    requireCondition(
        afterLiveCooling.totalRadiatedEnergyJoules > 0.0 &&
            afterLiveCooling.meanTemperatureKelvin < initialDiagnostics.meanTemperatureKelvin &&
            std::abs(afterLiveCooling.relativeMassDrift) < 1.0e-13 &&
            std::abs(afterLiveCooling.relativeEnergyBudgetDrift) < 1.0e-13,
        "Slice 1: Live radiative cooling decreases mean temperature while conserving E_thermal + E_radiated to < 1e-13"
    );
    requireCondition(
        after100DayJump.meanTemperatureKelvin < afterLiveCooling.meanTemperatureKelvin - 300.0 &&
            finalTemperatureSpan < initialTemperatureSpan &&
            std::abs(after100DayJump.relativeEnergyBudgetDrift) < 1.0e-13,
        "Slice 1: 100-day deep-time radiative jump cools planet >300 K, narrows T^4 contrast, and conserves energy to < 1e-13"
    );
}

} // namespace

int main() {
    testVoronoiSphereGeometryOrthogonalityAndLocator();
    testMagmaOceanConservationAndStability();
    testWellBalancedRestState();
    testMaterialViscosityAndBlackbody();
    testMaterialAgnosticWaterOceanAndGranularCoulomb();
    testDeterminism();
    testSubstepBudgetHonorsCflStability();
    testSlice1StefanBoltzmannRadiativeCoolingAndEnergyAccounting();
    failureCount += derivean::simulation::test::runPhaseEquilibriumAndPassDagTests();
    failureCount += derivean::simulation::test::runPlanetaryAstronomyAndCoriolisTests();
    failureCount += derivean::simulation::test::runInteriorThermalEngineTests();

    if (failureCount > 0) {
        std::fprintf(stderr, "Simulation tests FAILED with %d failure(s).\n", failureCount);
        return 1;
    }
    std::printf("All simulation tests PASSED.\n");
    return 0;
}
