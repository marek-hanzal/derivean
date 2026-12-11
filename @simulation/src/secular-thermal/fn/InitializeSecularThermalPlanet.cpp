#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "crust-evolution/fn/AdvanceCrustEvolution.hpp"
#include "math/fn/DeterministicHash.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planetary-isostasy/fn/AdvancePlanetaryIsostasy.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ComputeAnnualInsolationWeights.hpp"
#include "secular-thermal/fn/EvaluateCoreEnthalpy.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/SummarizeSecularThermalPlanet.hpp"
#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "tectonic-plates/fn/AdvanceTectonicPlates.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::simulation::secularThermal {

namespace {

[[nodiscard]] math::Vector3Double sampleDeterministicUnitDirection(std::uint64_t seed, std::uint64_t salt) noexcept {
    const math::Vector3Double raw{
        math::sampleDeterministicSignedUnit(seed, salt * 3ULL + 1ULL),
        math::sampleDeterministicSignedUnit(seed, salt * 3ULL + 2ULL),
        math::sampleDeterministicSignedUnit(seed, salt * 3ULL + 3ULL),
    };
    const double length = math::computeVectorLength(raw);
    return length > 1.0e-9 ? math::scaleVector(raw, 1.0 / length) : math::Vector3Double{1.0, 0.0, 0.0};
}

[[nodiscard]] double solveRadiativeEquilibriumSurfaceTemperatureKelvin(
    double mantlePotentialTemperatureKelvin, double mantleMeltFraction, double absorbedSolarFluxWattsPerSquareMeter,
    double surfaceGravityMetersPerSecondSquared) noexcept {
    double lowTemperature = minimumPhysicalTemperatureKelvin;
    double highTemperature = std::max(mantlePotentialTemperatureKelvin, 4500.0);
    for (int iteration = 0; iteration < 48; ++iteration) {
        const double midpoint = 0.5 * (lowTemperature + highTemperature);
        const double incomingFlux =
            absorbedSolarFluxWattsPerSquareMeter +
            computeMantleGeothermalHeatFluxWattsPerSquareMeter(
                mantlePotentialTemperatureKelvin, midpoint, mantleMeltFraction, surfaceGravityMetersPerSecondSquared);
        const double outgoingFlux = computeSurfaceOutgoingLongwaveFluxWattsPerSquareMeter(midpoint, mantleMeltFraction);
        if (outgoingFlux < incomingFlux) {
            lowTemperature = midpoint;
        } else {
            highTemperature = midpoint;
        }
        if (highTemperature - lowTemperature <= 1.0e-10) {
            break;
        }
    }
    return 0.5 * (lowTemperature + highTemperature);
}

// Deterministic post-Theia zero-mean thermal anomaly field (dipole + low harmonics + degree-4..6 Legendre seeds).
[[nodiscard]] std::vector<double> buildZeroMeanPostImpactAnomaliesKelvin(const sphere::VoronoiSphereGrid& mesh,
                                                                         std::uint64_t impactSeed) {
    const std::size_t cellCount = mesh.totalCellCount;
    const math::Vector3Double impactAxis = sampleDeterministicUnitDirection(impactSeed, 11ULL);
    const math::Vector3Double secondHarmonicAxisA = sampleDeterministicUnitDirection(impactSeed, 23ULL);
    const math::Vector3Double secondHarmonicAxisB = sampleDeterministicUnitDirection(impactSeed, 37ULL);
    const math::Vector3Double thirdHarmonicAxis = sampleDeterministicUnitDirection(impactSeed, 53ULL);
    const math::Vector3Double fourthHarmonicAxisA = sampleDeterministicUnitDirection(impactSeed, 71ULL);
    const math::Vector3Double fourthHarmonicAxisB = sampleDeterministicUnitDirection(impactSeed, 89ULL);
    const math::Vector3Double fifthHarmonicAxis = sampleDeterministicUnitDirection(impactSeed, 107ULL);
    const math::Vector3Double sixthHarmonicAxis = sampleDeterministicUnitDirection(impactSeed, 131ULL);

    std::vector<double> anomalies(cellCount, 0.0);
    double anomalyAreaSum = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = mesh.cellDirections[cellIndex];
        const double dipole = math::computeDotProduct(direction, impactAxis);
        const double quadrupoleA = math::computeDotProduct(direction, secondHarmonicAxisA);
        const double quadrupoleB = math::computeDotProduct(direction, secondHarmonicAxisB);
        const double octupole = math::computeDotProduct(direction, thirdHarmonicAxis);
        const double fourthDotA = math::computeDotProduct(direction, fourthHarmonicAxisA);
        const double fourthDotB = math::computeDotProduct(direction, fourthHarmonicAxisB);
        const double fifthDot = math::computeDotProduct(direction, fifthHarmonicAxis);
        const double sixthDot = math::computeDotProduct(direction, sixthHarmonicAxis);

        const double fourthSquaredA = fourthDotA * fourthDotA;
        const double fourthLegendreA = 0.125 * (35.0 * fourthSquaredA * fourthSquaredA - 30.0 * fourthSquaredA + 3.0);
        const double fourthSquaredB = fourthDotB * fourthDotB;
        const double fourthLegendreB = 0.125 * (35.0 * fourthSquaredB * fourthSquaredB - 30.0 * fourthSquaredB + 3.0);
        const double fifthSquared = fifthDot * fifthDot;
        const double fifthLegendre =
            0.125 * fifthDot * (63.0 * fifthSquared * fifthSquared - 70.0 * fifthSquared + 15.0);
        const double sixthSquared = sixthDot * sixthDot;
        const double sixthLegendre = 0.0625 * (231.0 * sixthSquared * sixthSquared * sixthSquared -
                                               315.0 * sixthSquared * sixthSquared + 105.0 * sixthSquared - 5.0);

        const double anomaly =
            initialPostImpactDipoleAmplitudeKelvin * dipole +
            initialPostImpactHarmonicAmplitudeKelvin * (quadrupoleA * quadrupoleB) +
            0.6 * initialPostImpactHarmonicAmplitudeKelvin * (octupole * octupole * octupole - 0.6 * octupole) +
            initialPostImpactConvectionSeedAmplitudeKelvin *
                (0.55 * fourthLegendreA - 0.45 * fourthLegendreB + 0.50 * fifthLegendre + 0.40 * sixthLegendre);
        anomalies[cellIndex] = anomaly;
        anomalyAreaSum += anomaly * mesh.cellAreasSquareMeters[cellIndex];
    }

    const double meanAnomaly = anomalyAreaSum / mesh.totalSurfaceAreaSquareMeters;
    for (double& anomaly : anomalies) {
        anomaly -= meanAnomaly;
    }
    return anomalies;
}

} // namespace

SecularThermalPlanetState initializeSecularThermalPlanet(const SecularThermalConfiguration& configuration,
                                                         std::shared_ptr<const sphere::VoronoiSphereGrid> grid) {
    SecularThermalPlanetState state{};
    state.configuration = configuration;
    if (!std::isfinite(configuration.planetRadiusMeters) ||
        configuration.planetRadiusMeters < minimumSupportedPlanetRadiusMeters ||
        !std::isfinite(configuration.surfaceGravityMetersPerSecondSquared) ||
        configuration.surfaceGravityMetersPerSecondSquared < 0.0) {
        state.lastAdvanceSucceeded = false;
        return state;
    }
    if (grid == nullptr) {
        grid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(configuration.subdivisionLevel,
                                                                         configuration.planetRadiusMeters);
    }
    if (grid == nullptr || !std::isfinite(grid->planetRadiusMeters) ||
        grid->planetRadiusMeters < minimumSupportedPlanetRadiusMeters ||
        std::abs(grid->planetRadiusMeters - configuration.planetRadiusMeters) >
            1.0e-6 * configuration.planetRadiusMeters) {
        state.lastAdvanceSucceeded = false;
        return state;
    }

    state.grid = std::move(grid);
    state.elapsedSeconds = 0.0;
    const auto& mesh = *state.grid;
    const std::size_t cellCount = mesh.totalCellCount;
    if (cellCount == 0U || mesh.totalSurfaceAreaSquareMeters <= 0.0) {
        state.lastAdvanceSucceeded = false;
        return state;
    }

    const auto orbitConfiguration = astronomy::makePostImpactOrbitConfiguration();
    state.cellInsolationWeightFactors = computeAnnualInsolationWeights(mesh, orbitConfiguration.axialObliquityRadians);
    const std::vector<double> zeroMeanAnomalies =
        buildZeroMeanPostImpactAnomaliesKelvin(mesh, configuration.impactSeed);

    const double initialSolarConstant =
        astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 0.0).solarConstantWattsPerSquareMeter;
    const double mantleColumnMass = mantleTotalMassKilograms / mesh.totalSurfaceAreaSquareMeters;
    const double upperMantleColumnMass = upperMantleMassFraction * mantleColumnMass;
    const double lowerMantleColumnMass = lowerMantleMassFraction * mantleColumnMass;
    const double actualCoreToSurfaceAreaRatio = computeCoreToSurfaceAreaRatio(mesh.totalSurfaceAreaSquareMeters);

    state.core.coreMantleBoundaryTemperatureKelvin = initialCoreMantleBoundaryTemperatureKelvin;
    state.core.innerCoreRadiusMeters = computeInnerCoreRadiusMeters(state.core.coreMantleBoundaryTemperatureKelvin);
    state.core.innerCoreMassKilograms = computeInnerCoreMassKilograms(state.core.coreMantleBoundaryTemperatureKelvin);
    state.core.coreEnthalpyJoules = computeCoreEnthalpyJoules(state.core.coreMantleBoundaryTemperatureKelvin);

    state.cells.resize(cellCount);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double mantleTemperature =
            std::max(minimumPhysicalTemperatureKelvin,
                     initialPostImpactMeanMantleTemperatureKelvin + zeroMeanAnomalies[cellIndex]);
        const double meltFraction = computeMantleMeltFraction(mantleTemperature);
        const double absorbedSolarFlux =
            (1.0 - bareSilicateBondAlbedo) * initialSolarConstant * state.cellInsolationWeightFactors[cellIndex];
        const double surfaceTemperature = solveRadiativeEquilibriumSurfaceTemperatureKelvin(
            mantleTemperature, meltFraction, absorbedSolarFlux, configuration.surfaceGravityMetersPerSecondSquared);
        const double geothermalFlux = computeMantleGeothermalHeatFluxWattsPerSquareMeter(
            mantleTemperature, surfaceTemperature, meltFraction, configuration.surfaceGravityMetersPerSecondSquared);
        const double outgoingFlux =
            computeSurfaceOutgoingLongwaveFluxWattsPerSquareMeter(surfaceTemperature, meltFraction);
        const double coreHeatFlux =
            configuration.enableCoreHeatFlux
                ? computeCoreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter(
                      state.core.coreMantleBoundaryTemperatureKelvin, mantleTemperature, meltFraction,
                      actualCoreToSurfaceAreaRatio, nullptr, configuration.surfaceGravityMetersPerSecondSquared)
                : 0.0;
        const double upperEnthalpy =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(mantleTemperature, upperMantleColumnMass);
        const double lowerEnthalpy =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(mantleTemperature, lowerMantleColumnMass);

        state.cells[cellIndex] = SecularThermalCellState{
            .mantlePotentialTemperatureKelvin = mantleTemperature,
            .lowerMantlePotentialTemperatureKelvin = mantleTemperature,
            .upperMantleColumnMassKilogramsPerSquareMeter = upperMantleColumnMass,
            .upperMantleRadiogenicMassPerSquareMeter = upperMantleColumnMass,
            .lowerMantleRadiogenicMassPerSquareMeter = lowerMantleColumnMass,
            .mantleColumnEnthalpyJoulesPerSquareMeter = upperEnthalpy + lowerEnthalpy,
            .upperMantleColumnEnthalpyJoulesPerSquareMeter = upperEnthalpy,
            .lowerMantleColumnEnthalpyJoulesPerSquareMeter = lowerEnthalpy,
            .surfaceTemperatureKelvin = surfaceTemperature,
            .mantleMeltFraction = meltFraction,
            .geothermalHeatFluxWattsPerSquareMeter = geothermalFlux,
            .mantleToCrustHeatFluxWattsPerSquareMeter = geothermalFlux,
            .coreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter = coreHeatFlux,
            .absorbedSolarFluxWattsPerSquareMeter = absorbedSolarFlux,
            .outgoingLongwaveFluxWattsPerSquareMeter = outgoingFlux,
            .thermalLithosphereThicknessMeters =
                computeThermalLithosphereThicknessMeters(mantleTemperature, surfaceTemperature, geothermalFlux,
                                                         configuration.surfaceGravityMetersPerSecondSquared),
            .mantleDynamicViscosityPascalSeconds = computeMantleDynamicViscosityPascalSeconds(mantleTemperature),
        };
    }

    MantleConvectionWorkspace workspace{};
    if (!solveMantleConvectionVelocityField(state, workspace)) {
        state.cells.clear();
        state.lastAdvanceSucceeded = false;
        return state;
    }
    state.tectonicPlates = tectonicPlates::initializeTectonicPlatePlanetState(*state.grid);
    state.crust = crustEvolution::initializeCrustPlanetState(*state.grid, mantleTotalMassKilograms);
    state.isostasy = planetaryIsostasy::initializePlanetaryIsostasyState(*state.grid);
    summarizeSecularThermalPlanet(state, true);
    state.lastAdvanceSucceeded = true;
    return state;
}

} // namespace derivean::simulation::secularThermal
