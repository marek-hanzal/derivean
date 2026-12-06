#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "math/fn/DeterministicHash.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/AdvancePlanetMagmaOcean.hpp"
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

    const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
        configuration.targetCellSpacingKilometers,
        configuration.planetRadiusMeters,
        configuration.lloydRelaxationIterations
    );
    planet::PlanetState state = planet::initializePlanetState(grid, configuration);
    const planet::PlanetDiagnostics initialDiagnostics =
        planet::computePlanetDiagnostics(grid, configuration, state);

    for (int stepIndex = 0; stepIndex < 120; ++stepIndex) {
        planet::advancePlanetMagmaOcean(grid, configuration, state, 120.0);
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

    const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
        configuration.targetCellSpacingKilometers,
        configuration.planetRadiusMeters,
        8U
    );
    planet::PlanetState state = planet::initializePlanetState(grid, configuration);

    for (int stepIndex = 0; stepIndex < 20; ++stepIndex) {
        planet::advancePlanetMagmaOcean(grid, configuration, state, 60.0);
    }

    const planet::PlanetDiagnostics diagnostics =
        planet::computePlanetDiagnostics(grid, configuration, state);
    requireCondition(
        diagnostics.maximumFlowSpeedMetersPerSecond < 1.0e-12,
        "Uniform magma ocean at rest remains identically stationary (well-balanced property)"
    );
}

void testMaterialViscosityAndBlackbody() {
    using namespace derivean::simulation;
    const double viscosityCool = material::computeSilicateMeltViscosityPascalSeconds(1600.0);
    const double viscosityHot = material::computeSilicateMeltViscosityPascalSeconds(2400.0);
    requireCondition(
        viscosityCool > viscosityHot * 100.0 && viscosityHot > 0.0,
        "Giordano-Russell-Dingwell viscosity increases strongly as melt cools"
    );

    const material::LinearRgbColor colorCool = material::computeBlackbodyLinearRgb(1600.0);
    const material::LinearRgbColor colorHot = material::computeBlackbodyLinearRgb(2500.0);
    requireCondition(
        colorHot.redChannel > colorCool.redChannel && colorHot.greenChannel > colorCool.greenChannel,
        "Planck blackbody emission intensity increases monotonically with temperature"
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
        planet::advancePlanetMagmaOcean(grid, configuration, firstState, 60.0);
        planet::advancePlanetMagmaOcean(grid, configuration, secondState, 60.0);
    }

    const bool identical =
        firstState.magmaDepthMeters == secondState.magmaDepthMeters &&
        firstState.temperatureKelvin == secondState.temperatureKelvin &&
        firstState.momentumComponentX == secondState.momentumComponentX;
    requireCondition(identical, "Simulation is bit-identical across repeated runs with identical seed");
}

} // namespace

int main() {
    testVoronoiSphereGeometryOrthogonalityAndLocator();
    testMagmaOceanConservationAndStability();
    testWellBalancedRestState();
    testMaterialViscosityAndBlackbody();
    testDeterminism();

    if (failureCount > 0) {
        std::fprintf(stderr, "Simulation tests FAILED with %d failure(s).\n", failureCount);
        return 1;
    }
    std::printf("All simulation tests PASSED.\n");
    return 0;
}
