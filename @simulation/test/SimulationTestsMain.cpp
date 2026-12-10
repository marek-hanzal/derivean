// Shared pure CPU test runner and established regression cases (893 lines). Focused fixtures live in separate test files.
#include "CoolingSettlingSphereTests.hpp"
#include "CoupledSettlingTests.hpp"
#include "MixtureCoolingTests.hpp"
#include "MixtureRadialCoolingTests.hpp"
#include "PhaseEquilibriumAndDagTests.hpp"
#include "RadialCoolingTests.hpp"
#include "RadialSegregationTests.hpp"
#include "RadiativeCoolingTests.hpp"
#include "SettlingInterfaceCoolingTests.hpp"
#include "SphereSurfaceTopologyTests.hpp"
#include "interior/mantle/fn/MantleThermalProperties.hpp"
#include "interior/radiogenic/fn/ComputeRadiogenicHeating.hpp"
#include "interior/geothermal/fn/ComputeGeothermalProperties.hpp"
#include "interior/lithosphere/fn/ComputeLithosphereProperties.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "interior/type/PlanetInteriorConfiguration.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/DeterministicHash.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/diagnostics/type/CellMechanicalEnergy.hpp"
#include "planet/diagnostics/fn/ComputeCellMechanicalEnergy.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "planet/inspection/fn/SamplePlanetCell.hpp"
#include "math/type/Vector3Double.hpp"
#include "planet/type/PlanetCellSample.hpp"
#include "planet/type/PlanetDiagnostics.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "geography/type/GeographicCoordinatesDegrees.hpp"
#include "sphere/type/DelaunayBarycentricLocation.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <set>
#include <string_view>
#include <utility>

namespace derivean::simulation::test {
int runAxialCompressionTests();
int runSimpleShearTests();
int runElastoplasticShearTests();
int runInclinedShearReleaseTests();
int runGranularSlopeTests();
int runGranularPileTests();
int runGranularSurfaceTests();
int runGranularSurfaceBedTests();
int runThermalColumnPairTests();
int runThermalBuoyancyTests();
int runThermalCirculationTests();
int runPostImpactInitialStateTests();
int runPostImpactCoolingTests();
int runPostImpactConvectionTests();
int runPostImpactSurfacePatchTests();
int runPostImpactPlanetCoolingTests();
int runPostImpactConvectiveFaceTests();
int runPostImpactDeepCoolingTests();
int runPostImpactMeltTransferTests();
int runPostImpactCoveredMeltFlowTests();
int runPostImpactMeltCoolingTests();
int runCoolingScheduleTests();
int runCoupledShearTests();
int runPostImpactLidNeighborTests();
int runCoupledBrittleSectionTests();
int runThermoelasticStripTests();
int runBrittleBondTests();
int runPlaneCouetteFlowTests();
int runPlanePoiseuilleFlowTests();
int runViscousMomentumExchangeTests();
int runParallelBondLoadingTests();
int runLiveCoolingLidTests();
int runConnectedLiquidColumnTests();
int runFreeSurfaceChannelTests();
int runCoolingChannelTests();
int runLayeredCoolingChannelTests();
int runFloatingElasticStripTests();
int runHydroelasticChannelTests();
int runEdgeCrackBendingTests();
int runTensileEdgeCrackTests();
int runFloatingCrackGrowthTests();
int runFloatingCrackTransferTests();
int runThermalFractureOnsetTests();
int runThermalFractureReleaseTests();
int runThermalLoadTransferTests();
int runUnilateralStripContactTests();
int runCrackBridgeTensionTests();
int runCrackBridgeRuptureTests();
int runCrackTipBridgeTransferTests();
int runCrackNeighborOpeningTests();
int runCrackFillCoolingTests();
int runCrackFeedTests();
int runDampedOscillatorTests();
int runPlanetaryAstronomyAndCoriolisTests();
int runLunarAstronomyTests();
int runSolarCoronaTests();
int runPlanetContinuousSampleTests();
int runSynchronousTidalSpinTests();
} // namespace derivean::simulation::test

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
    const sphere::VoronoiSphereGrid cachedGrid = sphere::buildVoronoiSphereGrid(440.0, planetRadiusMeters, 12U);
    requireCondition(
        grid.totalCellCount == cachedGrid.totalCellCount &&
            grid.cellDirections.size() == cachedGrid.cellDirections.size() &&
            grid.cellAreasSquareMeters == cachedGrid.cellAreasSquareMeters,
        "SCVT memoization cache returns bit-identical grid for identical parameters"
    );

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

    // Verify true SCVT centroidality (Du, Gunzburger & Ju 2003).
    const sphere::VoronoiSphereGrid unrelaxedGrid = sphere::buildVoronoiSphereGrid(440.0, planetRadiusMeters, 0U);
    requireCondition(
        grid.maximumCentroidOffsetFraction < unrelaxedGrid.maximumCentroidOffsetFraction * 0.5 &&
            grid.maximumCentroidOffsetFraction < 0.02 &&
            grid.maximumToMinimumAreaRatio < 1.6,
        "Lloyd relaxation reduces SCVT generator-to-centroid error by > 2x (< 2% of spacing)"
    );

    // Exact Voronoi-Delaunay orthogonality.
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

void testGeographicLongitudeConventionAndRoundTrip() {
    using namespace derivean::simulation;

    // 1. Cardinal directions and +/-90 deg East-positive convention matching ENU (east = cross(+Y, up)):
    //    +X is 0 deg, -Z is +90 deg East, +Z is -90 deg (90 deg West), -X is +/-180 deg.
    const math::Vector3Double primeMeridianDirection = sphere::computeDirectionFromGeographicDegrees(0.0, 0.0);
    const math::Vector3Double eastNinetyDirection = sphere::computeDirectionFromGeographicDegrees(0.0, 90.0);
    const math::Vector3Double westNinetyDirection = sphere::computeDirectionFromGeographicDegrees(0.0, -90.0);
    const math::Vector3Double positiveAntimeridianDirection = sphere::computeDirectionFromGeographicDegrees(0.0, 180.0);
    const math::Vector3Double negativeAntimeridianDirection = sphere::computeDirectionFromGeographicDegrees(0.0, -180.0);
    const math::Vector3Double northPoleDirection = sphere::computeDirectionFromGeographicDegrees(90.0, 0.0);
    const math::Vector3Double southPoleDirection = sphere::computeDirectionFromGeographicDegrees(-90.0, 0.0);

    const sphere::GeographicCoordinatesDegrees primeMeridianCoordinates =
        sphere::computeGeographicCoordinatesDegrees(math::Vector3Double{1.0, 0.0, 0.0});
    const sphere::GeographicCoordinatesDegrees eastNinetyCoordinates =
        sphere::computeGeographicCoordinatesDegrees(math::Vector3Double{0.0, 0.0, -1.0});
    const sphere::GeographicCoordinatesDegrees westNinetyCoordinates =
        sphere::computeGeographicCoordinatesDegrees(math::Vector3Double{0.0, 0.0, 1.0});
    const sphere::GeographicCoordinatesDegrees exactAntimeridianPositiveZero =
        sphere::computeGeographicCoordinatesDegrees(math::Vector3Double{-1.0, 0.0, 0.0});
    const sphere::GeographicCoordinatesDegrees exactAntimeridianNegativeZero =
        sphere::computeGeographicCoordinatesDegrees(math::Vector3Double{-1.0, 0.0, -0.0});

    const bool cardinalDirectionsValid =
        std::abs(primeMeridianDirection.coordinateX - 1.0) < 1.0e-14 &&
        std::abs(primeMeridianDirection.coordinateY) < 1.0e-14 &&
        std::abs(primeMeridianDirection.coordinateZ) < 1.0e-14 &&
        !std::signbit(primeMeridianDirection.coordinateZ) &&
        std::abs(eastNinetyDirection.coordinateX) < 1.0e-14 &&
        std::abs(eastNinetyDirection.coordinateY) < 1.0e-14 &&
        std::abs(eastNinetyDirection.coordinateZ + 1.0) < 1.0e-14 &&
        std::abs(westNinetyDirection.coordinateX) < 1.0e-14 &&
        std::abs(westNinetyDirection.coordinateY) < 1.0e-14 &&
        std::abs(westNinetyDirection.coordinateZ - 1.0) < 1.0e-14 &&
        std::abs(positiveAntimeridianDirection.coordinateX + 1.0) < 1.0e-14 &&
        std::abs(negativeAntimeridianDirection.coordinateX + 1.0) < 1.0e-14 &&
        std::abs(northPoleDirection.coordinateY - 1.0) < 1.0e-14 &&
        std::abs(southPoleDirection.coordinateY + 1.0) < 1.0e-14 &&
        std::abs(primeMeridianCoordinates.longitudeDegrees) < 1.0e-14 &&
        !std::signbit(primeMeridianCoordinates.longitudeDegrees) &&
        std::abs(eastNinetyCoordinates.longitudeDegrees - 90.0) < 1.0e-12 &&
        std::abs(westNinetyCoordinates.longitudeDegrees + 90.0) < 1.0e-12 &&
        std::abs(exactAntimeridianPositiveZero.longitudeDegrees - 180.0) < 1.0e-12 &&
        std::abs(exactAntimeridianNegativeZero.longitudeDegrees - 180.0) < 1.0e-12;
    requireCondition(
        cardinalDirectionsValid,
        "#138: Geographic conversion uses East-positive longitude (-Z is +90E, +Z is -90W, -X is +/-180, no -0.0)"
    );

    // 2. Antimeridian / dateline crossing (+/-180 deg wrapping and continuity).
    const math::Vector3Double eastAcrossDatelineDirection = sphere::computeDirectionFromGeographicDegrees(15.0, 180.5);
    const math::Vector3Double westEquivalentDirection = sphere::computeDirectionFromGeographicDegrees(15.0, -179.5);
    const math::Vector3Double westAcrossDatelineDirection = sphere::computeDirectionFromGeographicDegrees(-25.0, -180.5);
    const math::Vector3Double eastEquivalentDirection = sphere::computeDirectionFromGeographicDegrees(-25.0, 179.5);
    const sphere::GeographicCoordinatesDegrees eastAcrossDatelineCoordinates =
        sphere::computeGeographicCoordinatesDegrees(eastAcrossDatelineDirection);
    const sphere::GeographicCoordinatesDegrees westAcrossDatelineCoordinates =
        sphere::computeGeographicCoordinatesDegrees(westAcrossDatelineDirection);

    const bool antimeridianCrossingValid =
        math::computeDotProduct(eastAcrossDatelineDirection, westEquivalentDirection) > 1.0 - 1.0e-14 &&
        math::computeDotProduct(westAcrossDatelineDirection, eastEquivalentDirection) > 1.0 - 1.0e-14 &&
        std::abs(eastAcrossDatelineCoordinates.latitudeDegrees - 15.0) < 1.0e-12 &&
        std::abs(eastAcrossDatelineCoordinates.longitudeDegrees + 179.5) < 1.0e-12 &&
        std::abs(westAcrossDatelineCoordinates.latitudeDegrees + 25.0) < 1.0e-12 &&
        std::abs(westAcrossDatelineCoordinates.longitudeDegrees - 179.5) < 1.0e-12;
    requireCondition(
        antimeridianCrossingValid,
        "#138: Antimeridian/dateline crossing wraps +180.5 -> -179.5 and -180.5 -> +179.5 continuously"
    );

    // 3. Round-trip and agreement with local ENU east tangent (cross(+Y, up) increases longitude).
    constexpr double testLatitudesDegrees[] = {-75.0, -45.0, -14.0, 0.0, 14.0, 45.0, 75.0};
    constexpr double testLongitudesDegrees[] = {-179.9, -150.0, -90.0, -22.0, -0.1, 0.0, 0.1, 22.0, 90.0, 150.0, 179.9};
    const math::Vector3Double northPoleAxis{0.0, 1.0, 0.0};
    bool roundTripAndEastTangentValid = true;
    for (const double latitudeDegrees : testLatitudesDegrees) {
        for (const double longitudeDegrees : testLongitudesDegrees) {
            const math::Vector3Double direction =
                sphere::computeDirectionFromGeographicDegrees(latitudeDegrees, longitudeDegrees);
            const double lengthError = std::abs(math::computeVectorLength(direction) - 1.0);
            const sphere::GeographicCoordinatesDegrees recovered =
                sphere::computeGeographicCoordinatesDegrees(direction);
            const math::Vector3Double reconstructed =
                sphere::computeDirectionFromGeographicDegrees(recovered.latitudeDegrees, recovered.longitudeDegrees);
            const math::Vector3Double eastwardStepDirection =
                sphere::computeDirectionFromGeographicDegrees(latitudeDegrees, longitudeDegrees + 1.0e-4);
            const math::Vector3Double finiteDifferenceEast =
                math::normalizeVector(math::subtractVectors(eastwardStepDirection, direction));
            const math::Vector3Double localEastTangent =
                math::normalizeVector(math::computeCrossProduct(northPoleAxis, direction));

            if (lengthError > 1.0e-14 ||
                std::abs(recovered.latitudeDegrees - latitudeDegrees) > 1.0e-11 ||
                std::abs(recovered.longitudeDegrees - longitudeDegrees) > 1.0e-11 ||
                math::computeDotProduct(direction, reconstructed) < 1.0 - 1.0e-14 ||
                math::computeDotProduct(finiteDifferenceEast, localEastTangent) < 0.999999) {
                roundTripAndEastTangentValid = false;
            }
        }
    }
    requireCondition(
        roundTripAndEastTangentValid,
        "#138: Geographic <-> unit-vector round-trip (<1e-11 deg) and local ENU east tangent agreement hold across S^2"
    );

    // 4. Planet cell inspector samples match East-positive coordinates at +/-90 deg and across dateline.
    planet::PlanetConfiguration configuration{};
    configuration.targetCellSpacingKilometers = 440.0;
    configuration.lloydRelaxationIterations = 8U;
    const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
        configuration.targetCellSpacingKilometers, configuration.planetRadiusMeters, configuration.lloydRelaxationIterations
    );
    const planet::PlanetState initialState = planet::initializePlanetState(grid, configuration);
    const planet::PlanetCellSample eastSample =
        planet::samplePlanetAtDirection(grid, configuration, initialState, eastNinetyDirection);
    const planet::PlanetCellSample westSample =
        planet::samplePlanetAtDirection(grid, configuration, initialState, westNinetyDirection);
    const planet::PlanetCellSample datelinePositiveSample =
        planet::samplePlanetAtDirection(grid, configuration, initialState, positiveAntimeridianDirection);
    const planet::PlanetCellSample datelineNegativeSample =
        planet::samplePlanetAtDirection(grid, configuration, initialState, negativeAntimeridianDirection);
    requireCondition(
        eastSample.longitudeDegrees > 85.0 && eastSample.longitudeDegrees < 95.0 &&
            westSample.longitudeDegrees < -85.0 && westSample.longitudeDegrees > -95.0 &&
            datelinePositiveSample.cellIndex == datelineNegativeSample.cellIndex &&
            std::abs(datelinePositiveSample.longitudeDegrees) > 175.0,
        "#138: Planet cell inspector reports +90E / -90W with matching sign and identical cell at +/-180 deg"
    );
}

void testMaterialPropertiesBlackbodyAndStefanBoltzmann() {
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

    const auto waterViscosityAt = [](double temperatureKelvin) {
        return material::computeDynamicViscosityPascalSeconds(material::MaterialIdentifier::Water, temperatureKelvin);
    };
    // Pátek et al. (2009), Table 8 published verification values in Pa s.
    requireCondition(
        std::abs(waterViscosityAt(260.0) - 3058.36075e-6) < 1.0e-11 &&
            std::abs(waterViscosityAt(298.15) - 889.996774e-6) < 1.0e-11 &&
            std::abs(waterViscosityAt(375.0) - 276.207245e-6) < 1.0e-11 &&
            waterViscosityAt(200.0) == waterViscosityAt(253.15) &&
            waterViscosityAt(600.0) == waterViscosityAt(383.15),
        "#146: Liquid-water viscosity matches IAPWS reference values and holds the interval endpoints"
    );

    const material::LinearRgbColor colorCool = material::computeBlackbodyLinearRgb(1600.0);
    const material::LinearRgbColor colorHot = material::computeBlackbodyLinearRgb(2500.0);
    requireCondition(
        colorHot.redChannel > colorCool.redChannel && colorHot.greenChannel > colorCool.greenChannel,
        "Planck blackbody emission intensity increases monotonically with temperature"
    );

    const double flux2250 = material::computeRadiativeHeatFluxWattsPerSquareMeter(
        0.96, 2250.0, material::cosmicMicrowaveBackgroundTemperatureKelvin
    );
    const double expectedFlux2250 =
        0.96 * material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
        (std::pow(2250.0, 4.0) - std::pow(material::cosmicMicrowaveBackgroundTemperatureKelvin, 4.0));
    requireCondition(
        std::abs(flux2250 - expectedFlux2250) / expectedFlux2250 < 1.0e-14,
        "Stefan-Boltzmann radiative flux matches sigma * epsilon * (T^4 - T_space^4) to 1e-14"
    );

    const double waterAlbedo = material::computeSurfaceSolarAlbedo(material::getMaterialProperties(material::MaterialIdentifier::Water));
    const double iceAlbedo = material::computeSurfaceSolarAlbedo(material::getMaterialProperties(material::MaterialIdentifier::Ice));
    requireCondition(
        iceAlbedo > waterAlbedo + 0.3 && waterAlbedo > 0.0 && iceAlbedo <= 0.95,
        "Broadband solar albedo distinguishes high-albedo Ice from darker liquid Water"
    );

    // Issue #118: Water, Ice, and Snow fusion enthalpy consistency (333.5 kJ/kg, Feistel 2003 / IAPWS),
    // zero silent cross-group inheritance of silicate 400 kJ/kg or VFT constants, and reproducible
    // Giordano, Russell & Dingwell (2008) Table 1 VFT monotonicity across Peridotite < Basalt < Granite.
    const auto waterProperties = material::getMaterialProperties(material::MaterialIdentifier::Water);
    const auto iceProperties = material::getMaterialProperties(material::MaterialIdentifier::Ice);
    const auto snowProperties = material::getMaterialProperties(material::MaterialIdentifier::Snow);
    const auto airProperties = material::getMaterialProperties(material::MaterialIdentifier::Air);
    const auto timberProperties = material::getMaterialProperties(material::MaterialIdentifier::Timber);
    const auto coalProperties = material::getMaterialProperties(material::MaterialIdentifier::Coal);
    const auto mossProperties = material::getMaterialProperties(material::MaterialIdentifier::Moss);
    const auto rockSaltProperties = material::getMaterialProperties(material::MaterialIdentifier::RockSalt);
    const auto limestoneProperties = material::getMaterialProperties(material::MaterialIdentifier::Limestone);

    const bool waterIceSnowFusionConsistent =
        std::abs(waterProperties.latentHeatFusionJoulesPerKilogram - 333550.0) <= 100.0 &&
        iceProperties.latentHeatFusionJoulesPerKilogram == waterProperties.latentHeatFusionJoulesPerKilogram &&
        snowProperties.latentHeatFusionJoulesPerKilogram == waterProperties.latentHeatFusionJoulesPerKilogram &&
        iceProperties.latentHeatFusionJoulesPerKilogram < 350000.0 &&
        std::abs(waterProperties.thermalEmissivity - 0.96) < 1.0e-9 &&
        std::abs(iceProperties.thermalEmissivity - 0.97) < 1.0e-9 &&
        std::abs(snowProperties.thermalEmissivity - 0.985) < 1.0e-9;
    requireCondition(
        waterIceSnowFusionConsistent,
        "#118: Water, Ice, and Snow share consistent 333.5 kJ/kg fusion enthalpy (Feistel 2003) and cryosphere emissivities"
    );

    const bool nonSilicatesHaveNoSilicateInheritance =
        airProperties.latentHeatFusionJoulesPerKilogram == 0.0 &&
        airProperties.solidusTemperatureKelvin == 0.0 &&
        airProperties.vogelFulcherConstantB == 0.0 &&
        iceProperties.vogelFulcherConstantB == 0.0 &&
        iceProperties.surfaceTensionNewtonsPerMeter == 0.0 &&
        snowProperties.vogelFulcherConstantB == 0.0 &&
        timberProperties.latentHeatFusionJoulesPerKilogram == 0.0 &&
        timberProperties.vogelFulcherConstantB == 0.0 &&
        coalProperties.latentHeatFusionJoulesPerKilogram == 0.0 &&
        coalProperties.vogelFulcherConstantB == 0.0 &&
        mossProperties.latentHeatFusionJoulesPerKilogram == 0.0 &&
        mossProperties.vogelFulcherConstantB == 0.0 &&
        rockSaltProperties.vogelFulcherConstantB == 0.0 &&
        limestoneProperties.vogelFulcherConstantB == 0.0;
    requireCondition(
        nonSilicatesHaveNoSilicateInheritance,
        "#118: Non-silicate materials never silently inherit silicate fusion enthalpy, surface tension, or VFT parameters"
    );

    bool allCatalogEmissivitiesAndAlbedosValid = true;
    const std::size_t baseMaterialCount = static_cast<std::size_t>(material::MaterialIdentifier::BaseMaterialCount);
    for (std::size_t materialSlot = 0U; materialSlot < baseMaterialCount; ++materialSlot) {
        const auto identifier = static_cast<material::MaterialIdentifier>(materialSlot);
        const auto entryProperties = material::getMaterialProperties(identifier);
        const double entryAlbedo = material::computeSurfaceSolarAlbedo(entryProperties);
        if (identifier == material::MaterialIdentifier::Air) {
            if (entryProperties.thermalEmissivity != 0.0) {
                allCatalogEmissivitiesAndAlbedosValid = false;
            }
        } else if (entryProperties.thermalEmissivity < 0.80 || entryProperties.thermalEmissivity > 0.99 ||
                   entryAlbedo < 0.0 || entryAlbedo > 0.95) {
            allCatalogEmissivitiesAndAlbedosValid = false;
        }
    }
    requireCondition(
        allCatalogEmissivitiesAndAlbedosValid,
        "#118: Every base material catalog entry has physically bounded thermal emissivity and solar albedo"
    );

    const auto moltenBasalt = material::makeMoltenMaterial(material::MaterialIdentifier::Basalt);
    const auto moltenAndesite = material::makeMoltenMaterial(material::MaterialIdentifier::Andesite);
    const auto moltenGranite = material::makeMoltenMaterial(material::MaterialIdentifier::Granite);
    const auto moltenRhyolite = material::makeMoltenMaterial(material::MaterialIdentifier::Rhyolite);
    const double viscosityPeridotite1600 = material::computeDynamicViscosityPascalSeconds(moltenPeridotite, 1600.0);
    const double viscosityBasalt1600 = material::computeDynamicViscosityPascalSeconds(moltenBasalt, 1600.0);
    const double viscosityAndesite1600 = material::computeDynamicViscosityPascalSeconds(moltenAndesite, 1600.0);
    const double viscosityGranite1600 = material::computeDynamicViscosityPascalSeconds(moltenGranite, 1600.0);
    const double viscosityRhyolite1600 = material::computeDynamicViscosityPascalSeconds(moltenRhyolite, 1600.0);
    const auto graniteProperties = material::getMaterialProperties(material::MaterialIdentifier::Granite);
    const auto basaltProperties = material::getMaterialProperties(material::MaterialIdentifier::Basalt);
    const auto peridotiteProperties = material::getMaterialProperties(material::MaterialIdentifier::Peridotite);
    requireCondition(
        viscosityPeridotite1600 > 0.5 &&
            viscosityPeridotite1600 < viscosityBasalt1600 &&
            viscosityBasalt1600 < viscosityAndesite1600 &&
            viscosityAndesite1600 < viscosityGranite1600 &&
            viscosityGranite1600 < viscosityRhyolite1600 &&
            peridotiteProperties.vogelFulcherConstantA == -4.55 &&
            basaltProperties.vogelFulcherConstantA == -4.55 &&
            graniteProperties.vogelFulcherConstantA == -4.55 &&
            peridotiteProperties.vogelFulcherConstantB < basaltProperties.vogelFulcherConstantB &&
            basaltProperties.vogelFulcherConstantB < graniteProperties.vogelFulcherConstantB &&
            peridotiteProperties.vogelFulcherConstantC > basaltProperties.vogelFulcherConstantC &&
            basaltProperties.vogelFulcherConstantC > graniteProperties.vogelFulcherConstantC,
        "#118: Giordano et al. (2008) Table 1 VFT melts are strictly monotonic Peridotite < Basalt < Andesite < Granite < Rhyolite"
    );

    const bool thermodynamicParentConsistent =
        material::resolveThermodynamicMaterialIdentifier(material::MaterialIdentifier::Water) ==
            material::MaterialIdentifier::Water &&
        material::resolveThermodynamicMaterialIdentifier(material::MaterialIdentifier::Ice) ==
            material::MaterialIdentifier::Water &&
        material::resolveThermodynamicMaterialIdentifier(material::MaterialIdentifier::Basalt) == moltenBasalt &&
        material::resolveThermodynamicMaterialIdentifier(moltenBasalt) == moltenBasalt &&
        std::abs(
            material::computeSpecificEnthalpyEquivalentKelvin(280.0, material::MaterialIdentifier::Water) -
            material::computeSpecificEnthalpyEquivalentKelvin(280.0, material::MaterialIdentifier::Ice)
        ) < 1.0e-12;
    requireCondition(
        thermodynamicParentConsistent,
        "#118: Water and Ice resolve to identical thermodynamic parent and enthalpy scale across phase transitions"
    );
}

void testInteriorPropertiesAndInitialPlanetState() {
    using namespace derivean::simulation;
    constexpr double kSecondsPerYear = 365.25 * 86400.0;
    const interior::PlanetInteriorConfiguration interiorConfig{};

    // 4-isotope radiogenic power (~105 TW at Year 0 -> ~20.9 TW at 4.568 Gyr) and exact semigroup integral.
    const double powerYear0 = interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(interiorConfig, 0.0);
    const double powerPresent = interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(
        interiorConfig, interiorConfig.radiogenicReferenceAgeSeconds
    );
    const double earthSurfaceArea = 4.0 * std::numbers::pi * 6371000.0 * 6371000.0;
    const double bseMass =
        earthSurfaceArea *
        interiorConfig.mantleReferenceDensityKilogramsPerCubicMeter *
        interiorConfig.mantleEffectiveThermalThicknessMeters;
    const double powerYear0Terawatts = (powerYear0 * bseMass) * 1.0e-12;
    const double powerPresentTerawatts = (powerPresent * bseMass) * 1.0e-12;
    const double energyFirst100Myr =
        interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(interiorConfig, 0.0, 100.0e6 * kSecondsPerYear);
    const double energySecond100Myr =
        interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
            interiorConfig, 100.0e6 * kSecondsPerYear, 100.0e6 * kSecondsPerYear
        );
    const double energyFull200Myr =
        interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(interiorConfig, 0.0, 200.0e6 * kSecondsPerYear);
    const double radiogenicSemigroupError =
        std::abs((energyFirst100Myr + energySecond100Myr) - energyFull200Myr) / energyFull200Myr;
    requireCondition(
        powerYear0Terawatts > 90.0 && powerYear0Terawatts < 130.0 &&
            powerPresentTerawatts > 18.0 && powerPresentTerawatts < 24.0 &&
            radiogenicSemigroupError < 1.0e-14,
        "4-isotope BSE radiogenic power (~105 TW -> ~20.9 TW) and closed-form integral are semigroup-exact (< 1e-14)"
    );

    // 2-layer heat capacity partition conserves mass-weighted mean T_m0 identically & g=0 zeros Rayleigh prefactor.
    const double upperFraction = interior::computeActiveUpperMantleHeatCapacityFraction(interiorConfig);
    const double upperRefTemp = interior::computeUpperMantleInitialReferenceTemperatureKelvin(interiorConfig);
    const double lowerRefTemp = interior::computeLowerMantleInitialReferenceTemperatureKelvin(interiorConfig);
    const double combinedMeanTemp = upperFraction * upperRefTemp + (1.0 - upperFraction) * lowerRefTemp;
    const double zeroGravityRayleigh = interior::computeMantleRayleighPrefactorPerKelvin(interiorConfig, 0.0);
    const double earthGravityRayleigh = interior::computeMantleRayleighPrefactorPerKelvin(interiorConfig, 9.81);
    requireCondition(
        std::abs(combinedMeanTemp - interiorConfig.initialMantlePotentialTemperatureKelvin) < 1.0e-12 &&
            zeroGravityRayleigh == 0.0 && earthGravityRayleigh > 0.0,
        "2-layer mantle initial temperatures preserve T_m0 identically and Rayleigh prefactor vanishes at g = 0"
    );

    // Harmonic crustal density, asthenosphere viscosity bounds, and lithology classification.
    const double densityUltramafic = interior::computeCrustBulkDensityKilogramsPerCubicMeter(interiorConfig, 0.0);
    const double densityBasalt = interior::computeCrustBulkDensityKilogramsPerCubicMeter(interiorConfig, 0.5);
    const double densityGranite = interior::computeCrustBulkDensityKilogramsPerCubicMeter(interiorConfig, 1.0);
    const double viscosityHot = interior::computeAsthenosphereLog10ViscosityPascalSeconds(interiorConfig, 2250.0);
    const double viscosityCold = interior::computeAsthenosphereLog10ViscosityPascalSeconds(interiorConfig, 1500.0);
    const auto moltenPeridotite = material::makeMoltenMaterial(material::MaterialIdentifier::Peridotite);
    requireCondition(
        std::abs(densityUltramafic - 3300.0) < 1.0e-9 &&
            densityBasalt > 2900.0 && densityBasalt < 3000.0 &&
            std::abs(densityGranite - 2680.0) < 1.0e-9 &&
            viscosityHot >= 18.0 && viscosityHot < viscosityCold && viscosityCold <= 25.0 &&
            interior::resolveDifferentiatedCrustLithology(moltenPeridotite, 100.0, 0.1) == material::MaterialIdentifier::Peridotite &&
            interior::resolveDifferentiatedCrustLithology(moltenPeridotite, 500.0, 0.5) == material::MaterialIdentifier::Basalt &&
            interior::resolveDifferentiatedCrustLithology(moltenPeridotite, 2500.0, 0.8) == material::MaterialIdentifier::Granite &&
            interior::resolveDifferentiatedCrustLithology(material::MaterialIdentifier::Water, 5000.0, 0.9) == material::MaterialIdentifier::Water,
        "Harmonic crust density (3300 -> 2958 -> 2680), viscosity bounds [18, 25], and Peridotite->Basalt->Granite lithology hold"
    );

    // Deterministic planet initialization, zero-blob initial mantle invariant, and initial diagnostics.
    planet::PlanetConfiguration configuration{};
    configuration.targetCellSpacingKilometers = 440.0;
    configuration.lloydRelaxationIterations = 8U;
    configuration.randomSeed = 99ULL;
    const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
        configuration.targetCellSpacingKilometers, configuration.planetRadiusMeters, configuration.lloydRelaxationIterations
    );
    const planet::PlanetState firstState = planet::initializePlanetState(grid, configuration);
    const planet::PlanetState secondState = planet::initializePlanetState(grid, configuration);
    const planet::PlanetDiagnostics diagnostics = planet::computePlanetDiagnostics(grid, configuration, firstState);
    requireCondition(
        firstState.fluidDepthMeters == secondState.fluidDepthMeters &&
            firstState.temperatureKelvin == secondState.temperatureKelvin &&
            firstState.mantleTemperatureDeltaKelvin == secondState.mantleTemperatureDeltaKelvin &&
            firstState.broadUpperMantleDeltaKelvin == secondState.broadUpperMantleDeltaKelvin &&
            std::abs(diagnostics.meanWholeMantleTemperatureKelvin -
                     configuration.interiorConfiguration.initialMantlePotentialTemperatureKelvin) < 1.0e-10 &&
            std::abs(diagnostics.relativeMassDrift) < 1.0e-14 &&
            std::abs(diagnostics.relativeEnergyBudgetDrift) < 1.0e-14,
        "initializePlanetState is bit-deterministic, conserves initial mean T_m0, and starts with zero mass/energy drift"
    );

    // Issue #121: mechanical energy contract (KE + APE relative to resting free-surface datum z_ref
    // over variable bathymetry with wetting/drying).
    planet::PlanetConfiguration flatConfiguration = configuration;
    flatConfiguration.initialWaveAmplitudeMeters = 0.0;
    flatConfiguration.initialTemperatureAnomalyKelvin = 0.0;
    planet::PlanetState flatState = planet::initializePlanetState(grid, flatConfiguration);
    const planet::PlanetDiagnostics flatDiagnostics =
        planet::computePlanetDiagnostics(grid, flatConfiguration, flatState);

    planet::PlanetState lakeAtRestState = flatState;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double bedrockMeters = ((cellIndex % 2U) == 0U) ? 125.0 : -187.5;
        lakeAtRestState.bedrockElevationMeters[cellIndex] = bedrockMeters;
        lakeAtRestState.fluidDepthMeters[cellIndex] = flatConfiguration.referenceFluidDepthMeters - bedrockMeters;
    }
    const planet::PlanetDiagnostics lakeAtRestDiagnostics =
        planet::computePlanetDiagnostics(grid, flatConfiguration, lakeAtRestState);

    // Shoreline equilibrium: submerged basin at rest (b < z_ref, h = z_ref - b), exact shoreline (b = z_ref, h = 0),
    // and dry uplands (b = 3000 m > z_ref = 2000 m, h = 0) must all contribute exact 0 J.
    planet::PlanetState shorelineEquilibriumState = flatState;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        double bedrockMeters = 0.0;
        if ((cellIndex % 2U) == 0U) {
            bedrockMeters = 3000.0;
        } else if ((cellIndex % 5U) == 0U) {
            bedrockMeters = flatConfiguration.referenceFluidDepthMeters;
        } else {
            bedrockMeters = ((cellIndex % 3U) == 0U) ? 187.5 : -125.0;
        }
        shorelineEquilibriumState.bedrockElevationMeters[cellIndex] = bedrockMeters;
        shorelineEquilibriumState.fluidDepthMeters[cellIndex] =
            std::max(flatConfiguration.referenceFluidDepthMeters - bedrockMeters, 0.0);
    }
    const planet::PlanetDiagnostics shorelineEquilibriumDiagnostics =
        planet::computePlanetDiagnostics(grid, flatConfiguration, shorelineEquilibriumState);

    const double referenceDensity = material::getMaterialProperties(flatState.primaryFluidMaterial)
                                        .referenceDensityKilogramsPerCubicMeter;
    const double surfaceGravity = flatConfiguration.surfaceGravityMetersPerSecondSquared;
    const double referenceDatumMeters = flatConfiguration.referenceFluidDepthMeters;
    const double cellAreaSquareMeters = 1.0e10;
    const double submergedDepthMeters = 1800.0;
    const double submergedBedrockMeters = 250.0;
    const double velocityComponentX = 3.0;
    const double velocityComponentY = -4.0;
    const planet::CellMechanicalEnergy submergedCellEnergy = planet::computeCellMechanicalEnergy(
        cellAreaSquareMeters,
        referenceDensity,
        surfaceGravity,
        referenceDatumMeters,
        submergedDepthMeters,
        submergedBedrockMeters,
        submergedDepthMeters * velocityComponentX,
        submergedDepthMeters * velocityComponentY,
        0.0
    );
    const double expectedKineticEnergyJoules =
        0.5 * referenceDensity * cellAreaSquareMeters * submergedDepthMeters *
        (velocityComponentX * velocityComponentX + velocityComponentY * velocityComponentY);
    const double expectedSurfaceAnomalyMeters =
        (submergedBedrockMeters + submergedDepthMeters) - referenceDatumMeters;
    const double expectedSubmergedPotentialEnergyJoules =
        0.5 * referenceDensity * surfaceGravity * cellAreaSquareMeters *
        expectedSurfaceAnomalyMeters * expectedSurfaceAnomalyMeters;

    const planet::CellMechanicalEnergy dryUplandEnergy = planet::computeCellMechanicalEnergy(
        cellAreaSquareMeters,
        referenceDensity,
        surfaceGravity,
        referenceDatumMeters,
        0.0,
        3000.0,
        0.0,
        0.0,
        0.0
    );

    const double uplandBedrockMeters = 3000.0;
    const double uplandFluidDepthMeters = 50.0;
    const planet::CellMechanicalEnergy perchedUplandEnergy = planet::computeCellMechanicalEnergy(
        cellAreaSquareMeters,
        referenceDensity,
        surfaceGravity,
        referenceDatumMeters,
        uplandFluidDepthMeters,
        uplandBedrockMeters,
        0.0,
        0.0,
        0.0
    );
    const double expectedPerchedUplandPotentialEnergyJoules =
        referenceDensity * surfaceGravity * cellAreaSquareMeters *
        ((uplandBedrockMeters - referenceDatumMeters) * uplandFluidDepthMeters +
         0.5 * uplandFluidDepthMeters * uplandFluidDepthMeters);

    // Continuity and C1 smoothness across the shoreline (b = z_ref), using an exact binary step.
    const double shorelineStepMeters = 1.0 / 1024.0;
    const double shorelineDepthMeters = 50.0;
    const planet::CellMechanicalEnergy shorelineAtDatumEnergy = planet::computeCellMechanicalEnergy(
        cellAreaSquareMeters, referenceDensity, surfaceGravity, referenceDatumMeters,
        shorelineDepthMeters, referenceDatumMeters, 0.0, 0.0, 0.0
    );
    const planet::CellMechanicalEnergy shorelineJustSubmergedEnergy = planet::computeCellMechanicalEnergy(
        cellAreaSquareMeters, referenceDensity, surfaceGravity, referenceDatumMeters,
        shorelineDepthMeters, referenceDatumMeters - shorelineStepMeters, 0.0, 0.0, 0.0
    );
    const planet::CellMechanicalEnergy shorelineJustUplandEnergy = planet::computeCellMechanicalEnergy(
        cellAreaSquareMeters, referenceDensity, surfaceGravity, referenceDatumMeters,
        shorelineDepthMeters, referenceDatumMeters + shorelineStepMeters, 0.0, 0.0, 0.0
    );
    const double expectedShorelinePotentialEnergyJoules =
        0.5 * referenceDensity * surfaceGravity * cellAreaSquareMeters *
        shorelineDepthMeters * shorelineDepthMeters;
    const double leftBedrockDerivative =
        (shorelineAtDatumEnergy.availablePotentialEnergyJoules -
         shorelineJustSubmergedEnergy.availablePotentialEnergyJoules) / shorelineStepMeters;
    const double rightBedrockDerivative =
        (shorelineJustUplandEnergy.availablePotentialEnergyJoules -
         shorelineAtDatumEnergy.availablePotentialEnergyJoules) / shorelineStepMeters;
    const double expectedBedrockDerivative =
        referenceDensity * surfaceGravity * cellAreaSquareMeters * shorelineDepthMeters;

    // Mass-preserving energy equivalence with shallow-water total potential energy E_sw = rho * g * A * (b * h + 0.5 * h^2)
    // when transferring fluid from a submerged basin cell (b = 0) onto a dry upland cell (b = 3000 m).
    const double transferredDepthMeters = 25.0;
    const auto computeShallowWaterPotentialEnergy = [&](double bedrockMeters, double depthMeters) {
        return referenceDensity * surfaceGravity * cellAreaSquareMeters *
               (bedrockMeters * depthMeters + 0.5 * depthMeters * depthMeters);
    };
    const double initialShallowWaterPotentialJoules =
        computeShallowWaterPotentialEnergy(0.0, referenceDatumMeters) +
        computeShallowWaterPotentialEnergy(uplandBedrockMeters, 0.0);
    const double finalShallowWaterPotentialJoules =
        computeShallowWaterPotentialEnergy(0.0, referenceDatumMeters - transferredDepthMeters) +
        computeShallowWaterPotentialEnergy(uplandBedrockMeters, transferredDepthMeters);
    const double finalAvailablePotentialJoules =
        planet::computeCellMechanicalEnergy(
            cellAreaSquareMeters, referenceDensity, surfaceGravity, referenceDatumMeters,
            referenceDatumMeters - transferredDepthMeters, 0.0, 0.0, 0.0, 0.0
        ).availablePotentialEnergyJoules +
        planet::computeCellMechanicalEnergy(
            cellAreaSquareMeters, referenceDensity, surfaceGravity, referenceDatumMeters,
            transferredDepthMeters, uplandBedrockMeters, 0.0, 0.0, 0.0
        ).availablePotentialEnergyJoules;
    const double shallowWaterEnergyDeltaJoules =
        finalShallowWaterPotentialJoules - initialShallowWaterPotentialJoules;

    const bool cellFormulaExact =
        std::abs(submergedCellEnergy.kineticEnergyJoules - expectedKineticEnergyJoules) /
            expectedKineticEnergyJoules < 1.0e-14 &&
        std::abs(submergedCellEnergy.availablePotentialEnergyJoules - expectedSubmergedPotentialEnergyJoules) /
            expectedSubmergedPotentialEnergyJoules < 1.0e-14 &&
        dryUplandEnergy.kineticEnergyJoules == 0.0 &&
        dryUplandEnergy.availablePotentialEnergyJoules == 0.0 &&
        std::abs(perchedUplandEnergy.availablePotentialEnergyJoules - expectedPerchedUplandPotentialEnergyJoules) /
            expectedPerchedUplandPotentialEnergyJoules < 1.0e-14 &&
        std::abs(shorelineAtDatumEnergy.availablePotentialEnergyJoules - expectedShorelinePotentialEnergyJoules) /
            expectedShorelinePotentialEnergyJoules < 1.0e-14 &&
        std::abs(leftBedrockDerivative - expectedBedrockDerivative) / expectedBedrockDerivative < 1.0e-4 &&
        std::abs(rightBedrockDerivative - expectedBedrockDerivative) / expectedBedrockDerivative < 1.0e-9 &&
        std::abs(finalAvailablePotentialJoules - shallowWaterEnergyDeltaJoules) /
            shallowWaterEnergyDeltaJoules < 1.0e-13;
    requireCondition(
        flatDiagnostics.totalMechanicalEnergyJoules == 0.0 &&
            lakeAtRestDiagnostics.totalMechanicalEnergyJoules == 0.0 &&
            shorelineEquilibriumDiagnostics.totalMechanicalEnergyJoules == 0.0,
        "Mechanical energy (KE + APE ref z_ref) vanishes identically for flat, lake-at-rest, and shoreline equilibria"
    );
    requireCondition(
        cellFormulaExact,
        "Variable-bathymetry APE matches analytical submerged, dry upland, perched upland, C1 shoreline, and mass-preserving E_sw equivalence"
    );
}

} // namespace

int main(int argumentCount, char* arguments[]) {
    if (argumentCount == 2 && std::string_view{arguments[1]} == "--deep-cooling") {
        return derivean::simulation::test::runPostImpactDeepCoolingTests();
    }
    if (argumentCount != 1) {
        std::puts("Usage: simulation-tests [--deep-cooling]");
        return 2;
    }
    testVoronoiSphereGeometryOrthogonalityAndLocator();
    failureCount += derivean::simulation::test::runSphereSurfaceTopologyTests();
    testGeographicLongitudeConventionAndRoundTrip();
    testMaterialPropertiesBlackbodyAndStefanBoltzmann();
    failureCount += derivean::simulation::test::runRadiativeCoolingTests();
    failureCount += derivean::simulation::test::runRadialCoolingTests();
    failureCount += derivean::simulation::test::runRadialSegregationTests();
    failureCount += derivean::simulation::test::runMixtureCoolingTests();
    failureCount += derivean::simulation::test::runCoupledSettlingTests();
    failureCount += derivean::simulation::test::runMixtureRadialCoolingTests();
    failureCount += derivean::simulation::test::runSettlingInterfaceCoolingTests();
    failureCount += derivean::simulation::test::runCoolingSettlingSphereTests();
    failureCount += derivean::simulation::test::runAxialCompressionTests();
    failureCount += derivean::simulation::test::runSimpleShearTests();
    failureCount += derivean::simulation::test::runElastoplasticShearTests();
    failureCount += derivean::simulation::test::runInclinedShearReleaseTests();
    failureCount += derivean::simulation::test::runGranularSlopeTests();
    failureCount += derivean::simulation::test::runGranularPileTests();
    failureCount += derivean::simulation::test::runGranularSurfaceTests();
    failureCount += derivean::simulation::test::runGranularSurfaceBedTests();
    failureCount += derivean::simulation::test::runThermalColumnPairTests();
    failureCount += derivean::simulation::test::runThermalBuoyancyTests();
    failureCount += derivean::simulation::test::runThermalCirculationTests();
    failureCount += derivean::simulation::test::runPostImpactInitialStateTests();
    failureCount += derivean::simulation::test::runPostImpactCoolingTests();
    failureCount += derivean::simulation::test::runPostImpactConvectionTests();
    failureCount += derivean::simulation::test::runPostImpactSurfacePatchTests();
    failureCount += derivean::simulation::test::runPostImpactPlanetCoolingTests();
    failureCount += derivean::simulation::test::runPostImpactConvectiveFaceTests();
    failureCount += derivean::simulation::test::runPostImpactMeltTransferTests();
    failureCount += derivean::simulation::test::runPostImpactCoveredMeltFlowTests();
    failureCount += derivean::simulation::test::runPostImpactMeltCoolingTests();
    failureCount += derivean::simulation::test::runCoolingScheduleTests();
    failureCount += derivean::simulation::test::runCoupledShearTests();
    failureCount += derivean::simulation::test::runPostImpactLidNeighborTests();
    failureCount += derivean::simulation::test::runCoupledBrittleSectionTests();
    failureCount += derivean::simulation::test::runThermoelasticStripTests();
    failureCount += derivean::simulation::test::runBrittleBondTests();
    failureCount += derivean::simulation::test::runPlaneCouetteFlowTests();
    failureCount += derivean::simulation::test::runPlanePoiseuilleFlowTests();
    failureCount += derivean::simulation::test::runViscousMomentumExchangeTests();
    failureCount += derivean::simulation::test::runParallelBondLoadingTests();
    failureCount += derivean::simulation::test::runLiveCoolingLidTests();
    failureCount += derivean::simulation::test::runConnectedLiquidColumnTests();
    failureCount += derivean::simulation::test::runFreeSurfaceChannelTests();
    failureCount += derivean::simulation::test::runCoolingChannelTests();
    failureCount += derivean::simulation::test::runLayeredCoolingChannelTests();
    failureCount += derivean::simulation::test::runFloatingElasticStripTests();
    failureCount += derivean::simulation::test::runHydroelasticChannelTests();
    failureCount += derivean::simulation::test::runEdgeCrackBendingTests();
    failureCount += derivean::simulation::test::runTensileEdgeCrackTests();
    failureCount += derivean::simulation::test::runFloatingCrackGrowthTests();
    failureCount += derivean::simulation::test::runFloatingCrackTransferTests();
    failureCount += derivean::simulation::test::runThermalFractureOnsetTests();
    failureCount += derivean::simulation::test::runThermalFractureReleaseTests();
    failureCount += derivean::simulation::test::runThermalLoadTransferTests();
    failureCount += derivean::simulation::test::runUnilateralStripContactTests();
    failureCount += derivean::simulation::test::runCrackBridgeTensionTests();
    failureCount += derivean::simulation::test::runCrackBridgeRuptureTests();
    failureCount += derivean::simulation::test::runCrackTipBridgeTransferTests();
    failureCount += derivean::simulation::test::runCrackNeighborOpeningTests();
    failureCount += derivean::simulation::test::runCrackFillCoolingTests();
    failureCount += derivean::simulation::test::runCrackFeedTests();
    failureCount += derivean::simulation::test::runDampedOscillatorTests();
    testInteriorPropertiesAndInitialPlanetState();
    failureCount += derivean::simulation::test::runPlanetContinuousSampleTests();
    failureCount += derivean::simulation::test::runPhaseEquilibriumAndPassDagTests();
    failureCount += derivean::simulation::test::runPlanetaryAstronomyAndCoriolisTests();
    failureCount += derivean::simulation::test::runLunarAstronomyTests();
    failureCount += derivean::simulation::test::runSolarCoronaTests();
    failureCount += derivean::simulation::test::runSynchronousTidalSpinTests();

    if (failureCount > 0) {
        std::fprintf(stderr, "Simulation tests FAILED with %d failure(s).\n", failureCount);
        return 1;
    }
    std::printf("All simulation tests PASSED.\n");
    return 0;
}
