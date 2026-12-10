#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "math/fn/DeterministicHash.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateCoreEnthalpy.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/SummarizeSecularThermalPlanet.hpp"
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
    if (grid == nullptr) {
        grid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
            configuration.subdivisionLevel,
            configuration.planetRadiusMeters
        );
    }

    SecularThermalPlanetState state{};
    state.configuration = configuration;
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
    const double actualCoreToSurfaceAreaRatio = computeCoreToSurfaceAreaRatio(mesh.totalSurfaceAreaSquareMeters);

    // Deterministic post-Theia hemispheric dipole + low-degree spherical harmonics (zero-mean on S^2).
    const math::Vector3Double impactAxis = sampleDeterministicUnitDirection(configuration.impactSeed, 11ULL);
    const math::Vector3Double secondHarmonicAxisA = sampleDeterministicUnitDirection(configuration.impactSeed, 23ULL);
    const math::Vector3Double secondHarmonicAxisB = sampleDeterministicUnitDirection(configuration.impactSeed, 37ULL);
    const math::Vector3Double thirdHarmonicAxis = sampleDeterministicUnitDirection(configuration.impactSeed, 53ULL);

    std::vector<double> rawAnomalies(cellCount, 0.0);
    double anomalyAreaSum = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = mesh.cellDirections[cellIndex];
        const double dipole = math::computeDotProduct(direction, impactAxis);
        const double quadrupoleA = math::computeDotProduct(direction, secondHarmonicAxisA);
        const double quadrupoleB = math::computeDotProduct(direction, secondHarmonicAxisB);
        const double octupole = math::computeDotProduct(direction, thirdHarmonicAxis);
        const double anomaly =
            initialPostImpactDipoleAmplitudeKelvin * dipole +
            initialPostImpactHarmonicAmplitudeKelvin * (quadrupoleA * quadrupoleB) +
            0.6 * initialPostImpactHarmonicAmplitudeKelvin * (octupole * octupole * octupole - 0.6 * octupole);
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

        state.cells[cellIndex] = SecularThermalCellState{
            .mantlePotentialTemperatureKelvin = mantleTemperature,
            .mantleColumnEnthalpyJoulesPerSquareMeter =
                computeMantleColumnEnthalpyJoulesPerSquareMeter(mantleTemperature, mantleColumnMass),
            .surfaceTemperatureKelvin = surfaceTemperature,
            .mantleMeltFraction = meltFraction,
            .geothermalHeatFluxWattsPerSquareMeter = geothermalFlux,
            .coreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter = coreHeatFlux,
            .absorbedSolarFluxWattsPerSquareMeter = absorbedSolarFlux,
            .outgoingLongwaveFluxWattsPerSquareMeter = outgoingFlux,
            .thermalLithosphereThicknessMeters =
                computeThermalLithosphereThicknessMeters(mantleTemperature, surfaceTemperature, geothermalFlux),
        };
    }

    summarizeSecularThermalPlanet(state, true);
    return state;
}

} // namespace derivean::simulation::secularThermal
