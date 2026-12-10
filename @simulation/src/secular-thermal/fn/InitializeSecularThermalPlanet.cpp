// 255 lines. Cohesive Year-0 post-Theia secular planet initialization: Berger (1978) obliquity
// insolation quadrature, zero-mean Legendre harmonic thermal anomalies, and radiative equilibrium skin.
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "math/fn/DeterministicHash.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateCoreEnthalpy.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/SummarizeSecularThermalPlanet.hpp"
#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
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
    double mantlePotentialTemperatureKelvin,
    double mantleMeltFraction,
    double absorbedSolarFluxWattsPerSquareMeter
) noexcept {
    double lowTemperature = minimumPhysicalTemperatureKelvin;
    double highTemperature = std::max(mantlePotentialTemperatureKelvin, 4500.0);
    for (int iteration = 0; iteration < 48; ++iteration) {
        const double midpoint = 0.5 * (lowTemperature + highTemperature);
        const double incomingFlux = absorbedSolarFluxWattsPerSquareMeter +
            computeMantleGeothermalHeatFluxWattsPerSquareMeter(
                mantlePotentialTemperatureKelvin, midpoint, mantleMeltFraction);
        const double outgoingFlux = computeSurfaceOutgoingLongwaveFluxWattsPerSquareMeter(
            midpoint, mantleMeltFraction);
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

} // namespace

SecularThermalPlanetState initializeSecularThermalPlanet(
    const SecularThermalConfiguration& configuration,
    std::shared_ptr<const sphere::VoronoiSphereGrid> grid
) {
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
        grid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
            configuration.subdivisionLevel,
            configuration.planetRadiusMeters
        );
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
        return state;
    }
    state.cells.resize(cellCount);
    state.cellInsolationWeightFactors.resize(cellCount, 0.25);

    const auto orbitConfiguration = astronomy::makePostImpactOrbitConfiguration();

    // Exact annual-mean obliquity insolation distribution (Berger 1978) evaluated from
    // orbitConfiguration.axialObliquityRadians and normalized so area-weighted mean equals 1 / 4.
    const double sineObliquity = std::sin(orbitConfiguration.axialObliquityRadians);
    constexpr int orbitalQuadratureSamples = 32;
    double weightedInsolationSum = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = mesh.cellDirections[cellIndex];
        const double sineLatitude = std::clamp(direction.coordinateY, -1.0, 1.0);
        const double cosineLatitude = std::sqrt(std::max(0.0, 1.0 - sineLatitude * sineLatitude));
        double annualMeanCosineZenith = 0.0;
        for (int sampleIndex = 0; sampleIndex < orbitalQuadratureSamples; ++sampleIndex) {
            const double orbitalLongitude =
                (2.0 * std::numbers::pi * (static_cast<double>(sampleIndex) + 0.5)) /
                static_cast<double>(orbitalQuadratureSamples);
            const double sineDeclination = sineObliquity * std::sin(orbitalLongitude);
            const double cosineDeclination = std::sqrt(std::max(0.0, 1.0 - sineDeclination * sineDeclination));
            const double tangentProduct = cosineLatitude > 1.0e-12 && cosineDeclination > 1.0e-12
                ? -(sineLatitude * sineDeclination) / (cosineLatitude * cosineDeclination)
                : (sineLatitude * sineDeclination >= 0.0 ? -1.0 : 1.0);
            const double sunsetHourAngle = std::acos(std::clamp(tangentProduct, -1.0, 1.0));
            const double dailyMean =
                (sunsetHourAngle * sineLatitude * sineDeclination +
                 cosineLatitude * cosineDeclination * std::sin(sunsetHourAngle)) / std::numbers::pi;
            annualMeanCosineZenith += std::max(0.0, dailyMean);
        }
        annualMeanCosineZenith /= static_cast<double>(orbitalQuadratureSamples);
        state.cellInsolationWeightFactors[cellIndex] = annualMeanCosineZenith;
        weightedInsolationSum += annualMeanCosineZenith * mesh.cellAreasSquareMeters[cellIndex];
    }
    const double insolationNormalization =
        weightedInsolationSum > 0.0 ? (0.25 * mesh.totalSurfaceAreaSquareMeters / weightedInsolationSum) : 0.25;
    for (double& weight : state.cellInsolationWeightFactors) {
        weight *= insolationNormalization;
    }

    const double initialSolarConstant =
        astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 0.0).solarConstantWattsPerSquareMeter;
    const double mantleColumnMass = mantleTotalMassKilograms / mesh.totalSurfaceAreaSquareMeters;
    const double upperMantleColumnMass = upperMantleMassFraction * mantleColumnMass;
    const double lowerMantleColumnMass = lowerMantleMassFraction * mantleColumnMass;
    const double actualCoreToSurfaceAreaRatio = computeCoreToSurfaceAreaRatio(mesh.totalSurfaceAreaSquareMeters);

    // Deterministic post-Theia hemispheric dipole + low-degree harmonics + smooth grid-independent
    // degree-4..6 Legendre convective seeds (zero-mean on S^2, identical physical pattern on L=4 and L=5).
    const math::Vector3Double impactAxis = sampleDeterministicUnitDirection(configuration.impactSeed, 11ULL);
    const math::Vector3Double secondHarmonicAxisA = sampleDeterministicUnitDirection(configuration.impactSeed, 23ULL);
    const math::Vector3Double secondHarmonicAxisB = sampleDeterministicUnitDirection(configuration.impactSeed, 37ULL);
    const math::Vector3Double thirdHarmonicAxis = sampleDeterministicUnitDirection(configuration.impactSeed, 53ULL);
    const math::Vector3Double fourthHarmonicAxisA = sampleDeterministicUnitDirection(configuration.impactSeed, 71ULL);
    const math::Vector3Double fourthHarmonicAxisB = sampleDeterministicUnitDirection(configuration.impactSeed, 89ULL);
    const math::Vector3Double fifthHarmonicAxis = sampleDeterministicUnitDirection(configuration.impactSeed, 107ULL);
    const math::Vector3Double sixthHarmonicAxis = sampleDeterministicUnitDirection(configuration.impactSeed, 131ULL);

    std::vector<double> rawAnomalies(cellCount, 0.0);
    double anomalyAreaSum = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = mesh.cellDirections[cellIndex];
        const double dipole = math::computeDotProduct(direction, impactAxis);
        const double quadrupoleA = math::computeDotProduct(direction, secondHarmonicAxisA);
        const double quadrupoleB = math::computeDotProduct(direction, secondHarmonicAxisB);
        const double octupole = math::computeDotProduct(direction, thirdHarmonicAxis);
        const double fourthAxisDotA = math::computeDotProduct(direction, fourthHarmonicAxisA);
        const double fourthAxisDotB = math::computeDotProduct(direction, fourthHarmonicAxisB);
        const double fifthAxisDot = math::computeDotProduct(direction, fifthHarmonicAxis);
        const double sixthAxisDot = math::computeDotProduct(direction, sixthHarmonicAxis);

        const double fourthDotSquaredA = fourthAxisDotA * fourthAxisDotA;
        const double fourthLegendreA =
            0.125 * (35.0 * fourthDotSquaredA * fourthDotSquaredA - 30.0 * fourthDotSquaredA + 3.0);
        const double fourthDotSquaredB = fourthAxisDotB * fourthAxisDotB;
        const double fourthLegendreB =
            0.125 * (35.0 * fourthDotSquaredB * fourthDotSquaredB - 30.0 * fourthDotSquaredB + 3.0);
        const double fifthDotSquared = fifthAxisDot * fifthAxisDot;
        const double fifthLegendre =
            0.125 * fifthAxisDot * (63.0 * fifthDotSquared * fifthDotSquared - 70.0 * fifthDotSquared + 15.0);
        const double sixthDotSquared = sixthAxisDot * sixthAxisDot;
        const double sixthLegendre =
            0.0625 * (231.0 * sixthDotSquared * sixthDotSquared * sixthDotSquared -
                      315.0 * sixthDotSquared * sixthDotSquared + 105.0 * sixthDotSquared - 5.0);

        const double anomaly =
            initialPostImpactDipoleAmplitudeKelvin * dipole +
            initialPostImpactHarmonicAmplitudeKelvin * (quadrupoleA * quadrupoleB) +
            0.6 * initialPostImpactHarmonicAmplitudeKelvin * (octupole * octupole * octupole - 0.6 * octupole) +
            initialPostImpactConvectionSeedAmplitudeKelvin *
                (0.55 * fourthLegendreA - 0.45 * fourthLegendreB + 0.50 * fifthLegendre + 0.40 * sixthLegendre);
        rawAnomalies[cellIndex] = anomaly;
        anomalyAreaSum += anomaly * mesh.cellAreasSquareMeters[cellIndex];
    }
    const double meanAnomaly = anomalyAreaSum / mesh.totalSurfaceAreaSquareMeters;

    state.core.coreMantleBoundaryTemperatureKelvin = initialCoreMantleBoundaryTemperatureKelvin;
    state.core.innerCoreRadiusMeters = computeInnerCoreRadiusMeters(state.core.coreMantleBoundaryTemperatureKelvin);
    state.core.innerCoreMassKilograms = computeInnerCoreMassKilograms(state.core.coreMantleBoundaryTemperatureKelvin);
    state.core.coreEnthalpyJoules = computeCoreEnthalpyJoules(state.core.coreMantleBoundaryTemperatureKelvin);

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double mantleTemperature = std::max(
            minimumPhysicalTemperatureKelvin,
            initialPostImpactMeanMantleTemperatureKelvin + (rawAnomalies[cellIndex] - meanAnomaly)
        );
        const double meltFraction = computeMantleMeltFraction(mantleTemperature);
        const double absorbedSolarFlux =
            (1.0 - bareSilicateBondAlbedo) * initialSolarConstant * state.cellInsolationWeightFactors[cellIndex];
        const double surfaceTemperature = solveRadiativeEquilibriumSurfaceTemperatureKelvin(
            mantleTemperature, meltFraction, absorbedSolarFlux);
        const double geothermalFlux = computeMantleGeothermalHeatFluxWattsPerSquareMeter(
            mantleTemperature, surfaceTemperature, meltFraction);
        const double outgoingFlux = computeSurfaceOutgoingLongwaveFluxWattsPerSquareMeter(
            surfaceTemperature, meltFraction);
        const double coreHeatFlux = configuration.enableCoreHeatFlux
            ? computeCoreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter(
                  state.core.coreMantleBoundaryTemperatureKelvin,
                  mantleTemperature,
                  meltFraction,
                  actualCoreToSurfaceAreaRatio)
            : 0.0;
        const double upperEnthalpy =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(mantleTemperature, upperMantleColumnMass);
        const double lowerEnthalpy =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(mantleTemperature, lowerMantleColumnMass);

        state.cells[cellIndex] = SecularThermalCellState{
            .mantlePotentialTemperatureKelvin = mantleTemperature,
            .lowerMantlePotentialTemperatureKelvin = mantleTemperature,
            .mantleColumnEnthalpyJoulesPerSquareMeter = upperEnthalpy + lowerEnthalpy,
            .upperMantleColumnEnthalpyJoulesPerSquareMeter = upperEnthalpy,
            .lowerMantleColumnEnthalpyJoulesPerSquareMeter = lowerEnthalpy,
            .surfaceTemperatureKelvin = surfaceTemperature,
            .mantleMeltFraction = meltFraction,
            .geothermalHeatFluxWattsPerSquareMeter = geothermalFlux,
            .coreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter = coreHeatFlux,
            .absorbedSolarFluxWattsPerSquareMeter = absorbedSolarFlux,
            .outgoingLongwaveFluxWattsPerSquareMeter = outgoingFlux,
            .thermalLithosphereThicknessMeters =
                computeThermalLithosphereThicknessMeters(mantleTemperature, surfaceTemperature, geothermalFlux),
            .mantleDynamicViscosityPascalSeconds = computeMantleDynamicViscosityPascalSeconds(mantleTemperature),
        };
    }

    MantleConvectionWorkspace workspace{};
    if (!solveMantleConvectionVelocityField(state, workspace)) {
        state.cells.clear();
        state.lastAdvanceSucceeded = false;
        return state;
    }
    summarizeSecularThermalPlanet(state, true);
    state.lastAdvanceSucceeded = true;
    return state;
}

} // namespace derivean::simulation::secularThermal
