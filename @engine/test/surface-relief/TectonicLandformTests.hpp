#pragma once

#include "surface-relief/fn/EvaluateTectonicMountainRelief.hpp"
#include "vector/fn/SphericalGeometry.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
#include <utility>

namespace derivean::engine::test {

[[nodiscard]] inline bool runTectonicLandformTests() {
    using surfaceExplorer::evaluateTectonicMountainRelief;
    using surfaceExplorer::interpolateNematicStrikeDirection;
    using surfaceExplorer::interpolateSignInvariantScarpPolarity;
    using surfaceExplorer::populateTectonicQueryDeformationFields;
    using surfaceExplorer::SurfaceProcessReliefFields;
    using surfaceExplorer::TectonicLandformQuery;
    using surfaceExplorer::TectonicLandformSample;

    constexpr double earthRadiusMeters = 6'371'000.0;
    constexpr std::uint64_t testSeed = 42'1337ULL;

    const auto makeDirection = [](double latitudeRadians, double longitudeRadians) noexcept -> glm::dvec3 {
        const double cosineLatitude = std::cos(latitudeRadians);
        return glm::normalize(glm::dvec3{cosineLatitude * std::cos(longitudeRadians), std::sin(latitudeRadians),
                                         cosineLatitude * std::sin(longitudeRadians)});
    };

    const auto makeAlpineOrogenQuery = [&]() noexcept -> TectonicLandformQuery {
        TectonicLandformQuery query{};
        query.unitDirection = makeDirection(0.48, 0.73);
        query.planetRadiusMeters = earthRadiusMeters;
        query.planetSeed = testSeed;
        query.macroElevationMeters = 3'157.0;
        query.elevationAboveWaterMeters = 3'157.0;
        query.surfaceTemperatureKelvin = 266.0;
        query.liquidMassFraction = 0.0;
        query.processSample.felsicSilicateFraction = 0.85f;
        query.processSample.brittleDamage = 0.45f;
        query.processSample.maximumIncidentEdgeDamage = 0.50f;
        query.processSample.signedConvergencePerSecond = 6.0e-16f;
        query.processSample.macroSlopeMagnitude = 0.025f;
        query.processSample.equilibriumGlacierFraction = 0.45f;
        query.crustalThicknessMeters = 40'000.0;
        query.deviatoricShearRatePerSecond = 3.0e-16;
        query.principalStrikeEast = 0.80;
        query.principalStrikeNorth = 0.60;
        query.scarpPolarityCrossStrike = 0.72;
        query.topographicGradientEast = -0.015;
        query.topographicGradientNorth = 0.020;
        return query;
    };

    const auto makeRiftQuery = [&]() noexcept -> TectonicLandformQuery {
        TectonicLandformQuery query{};
        query.unitDirection = makeDirection(-0.32, 1.42);
        query.planetRadiusMeters = earthRadiusMeters;
        query.planetSeed = testSeed;
        query.macroElevationMeters = 420.0;
        query.elevationAboveWaterMeters = 420.0;
        query.surfaceTemperatureKelvin = 294.0;
        query.liquidMassFraction = 0.0;
        query.processSample.felsicSilicateFraction = 0.60f;
        query.processSample.brittleDamage = 0.68f;
        query.processSample.maximumIncidentEdgeDamage = 0.72f;
        query.processSample.signedConvergencePerSecond = -1.6e-15f;
        query.crustalThicknessMeters = 22'000.0;
        query.deviatoricShearRatePerSecond = 2.0e-16;
        query.principalStrikeEast = -0.45;
        query.principalStrikeNorth = 0.8930285549745876;
        query.scarpPolarityCrossStrike = -0.65;
        return query;
    };

    const auto makeFaultQuery = [&]() noexcept -> TectonicLandformQuery {
        TectonicLandformQuery query{};
        query.unitDirection = makeDirection(0.21, -0.84);
        query.planetRadiusMeters = earthRadiusMeters;
        query.planetSeed = testSeed;
        query.macroElevationMeters = 680.0;
        query.elevationAboveWaterMeters = 680.0;
        query.surfaceTemperatureKelvin = 290.0;
        query.liquidMassFraction = 0.0;
        query.processSample.felsicSilicateFraction = 0.70f;
        query.processSample.brittleDamage = 0.88f;
        query.processSample.maximumIncidentEdgeDamage = 0.92f;
        query.processSample.signedConvergencePerSecond = 0.0f;
        query.crustalThicknessMeters = 28'000.0;
        query.deviatoricShearRatePerSecond = 1.8e-15;
        query.principalStrikeEast = 0.92;
        query.principalStrikeNorth = -0.39191835884530846;
        query.scarpPolarityCrossStrike = 0.80;
        return query;
    };

    const auto makeShieldQuery = [&]() noexcept -> TectonicLandformQuery {
        TectonicLandformQuery query{};
        query.unitDirection = makeDirection(-0.55, -1.95);
        query.planetRadiusMeters = earthRadiusMeters;
        query.planetSeed = testSeed;
        query.macroElevationMeters = 280.0;
        query.elevationAboveWaterMeters = 280.0;
        query.surfaceTemperatureKelvin = 286.0;
        query.liquidMassFraction = 0.0;
        query.processSample.felsicSilicateFraction = 0.75f;
        query.crustalThicknessMeters = 32'000.0;
        return query;
    };

    // 1. Analytical vs central finite-difference gradient parity (< 3% error across mountain, rift, fault, and shield).
    const std::array<std::pair<const char*, TectonicLandformQuery>, 4U> gradientCases{{
        {"alpineOrogen", makeAlpineOrogenQuery()},
        {"extensionalRift", makeRiftQuery()},
        {"activeFaultScarp", makeFaultQuery()},
        {"continentalShield", makeShieldQuery()},
    }};
    for (const auto& [label, baseQuery] : gradientCases) {
        double maximumRelativeError = 0.0;
        for (int sampleIndex = 0; sampleIndex < 16; ++sampleIndex) {
            TectonicLandformQuery probe = baseQuery;
            const double angle = 0.39269908169872414 * static_cast<double>(sampleIndex);
            core::Vector3Double eastCore{};
            core::Vector3Double northCore{};
            core::computeLocalEastNorthTangents(
                core::Vector3Double{probe.unitDirection.x, probe.unitDirection.y, probe.unitDirection.z}, eastCore,
                northCore);
            const glm::dvec3 eastAxis{eastCore.coordinateX, eastCore.coordinateY, eastCore.coordinateZ};
            const glm::dvec3 northAxis{northCore.coordinateX, northCore.coordinateY, northCore.coordinateZ};
            const double offsetMeters = 180.0 * static_cast<double>(sampleIndex + 1);
            probe.unitDirection = glm::normalize(probe.unitDirection + ((offsetMeters * std::cos(angle)) * eastAxis +
                                                                        (offsetMeters * std::sin(angle)) * northAxis) /
                                                                           probe.planetRadiusMeters);

            const TectonicLandformSample centerSample = evaluateTectonicMountainRelief(probe);
            core::computeLocalEastNorthTangents(
                core::Vector3Double{probe.unitDirection.x, probe.unitDirection.y, probe.unitDirection.z}, eastCore,
                northCore);
            const glm::dvec3 probeEast{eastCore.coordinateX, eastCore.coordinateY, eastCore.coordinateZ};
            const glm::dvec3 probeNorth{northCore.coordinateX, northCore.coordinateY, northCore.coordinateZ};

            constexpr double stepMeters = 0.5;
            const double angularStep = stepMeters / probe.planetRadiusMeters;
            TectonicLandformQuery eastPlus = probe;
            TectonicLandformQuery eastMinus = probe;
            TectonicLandformQuery northPlus = probe;
            TectonicLandformQuery northMinus = probe;
            eastPlus.unitDirection = glm::normalize(probe.unitDirection + angularStep * probeEast);
            eastMinus.unitDirection = glm::normalize(probe.unitDirection - angularStep * probeEast);
            northPlus.unitDirection = glm::normalize(probe.unitDirection + angularStep * probeNorth);
            northMinus.unitDirection = glm::normalize(probe.unitDirection - angularStep * probeNorth);

            const glm::dvec2 centralDifferenceGradient{
                (evaluateTectonicMountainRelief(eastPlus).elevationDeltaMeters -
                 evaluateTectonicMountainRelief(eastMinus).elevationDeltaMeters) /
                    (2.0 * stepMeters),
                (evaluateTectonicMountainRelief(northPlus).elevationDeltaMeters -
                 evaluateTectonicMountainRelief(northMinus).elevationDeltaMeters) /
                    (2.0 * stepMeters),
            };
            const double denominator = std::max(glm::length(centralDifferenceGradient), 1.0e-3);
            const double relativeError =
                glm::length(centerSample.analyticalGradientEastNorth - centralDifferenceGradient) / denominator;
            maximumRelativeError = std::max(maximumRelativeError, relativeError);
        }
        if (!(maximumRelativeError < 0.03)) {
            std::fprintf(stderr,
                         "[FAIL] TectonicLandformTests: %s analytical vs finite-difference gradient error=%.4f\n",
                         label, maximumRelativeError);
            return false;
        }
    }

    // 2. Physical causality + zero-mean check across 1,024 samples on alpine, rift, fault, and shield plateaus.
    struct PlateauStatistics {
        double meanElevationMeters = 0.0;
        double standardDeviationMeters = 0.0;
        double maximumSlopeDegrees = 0.0;
        float maximumBedrockBoost = 0.0f;
        float maximumTalusHint = 0.0f;
        float maximumBrecciaWeight = 0.0f;
        double crossStrikeRootMeanSquareGradient = 0.0;
        double alongStrikeRootMeanSquareGradient = 0.0;
    };

    const auto measurePlateau = [](const TectonicLandformQuery& baseQuery, double spacingMeters) noexcept {
        core::Vector3Double eastCore{};
        core::Vector3Double northCore{};
        core::computeLocalEastNorthTangents(
            core::Vector3Double{baseQuery.unitDirection.x, baseQuery.unitDirection.y, baseQuery.unitDirection.z},
            eastCore, northCore);
        const glm::dvec3 eastAxis{eastCore.coordinateX, eastCore.coordinateY, eastCore.coordinateZ};
        const glm::dvec3 northAxis{northCore.coordinateX, northCore.coordinateY, northCore.coordinateZ};
        const glm::dvec2 strikeUnit =
            glm::normalize(glm::dvec2{baseQuery.principalStrikeEast, baseQuery.principalStrikeNorth});
        const glm::dvec2 crossUnit{strikeUnit.y, -strikeUnit.x};

        constexpr int gridSide = 32;
        constexpr int totalSamples = gridSide * gridSide;
        double sumElevation = 0.0;
        double sumSquaredElevation = 0.0;
        double sumSquaredCross = 0.0;
        double sumSquaredAlong = 0.0;
        PlateauStatistics statistics{};
        for (int rowIndex = 0; rowIndex < gridSide; ++rowIndex) {
            for (int columnIndex = 0; columnIndex < gridSide; ++columnIndex) {
                TectonicLandformQuery query = baseQuery;
                const double eastOffset = (static_cast<double>(columnIndex) - 15.5) * spacingMeters;
                const double northOffset = (static_cast<double>(rowIndex) - 15.5) * spacingMeters;
                query.unitDirection =
                    glm::normalize(baseQuery.unitDirection +
                                   (eastOffset * eastAxis + northOffset * northAxis) / baseQuery.planetRadiusMeters);
                const TectonicLandformSample evaluated = evaluateTectonicMountainRelief(query);
                sumElevation += evaluated.elevationDeltaMeters;
                sumSquaredElevation += evaluated.elevationDeltaMeters * evaluated.elevationDeltaMeters;
                const double slopeDegrees =
                    std::atan(glm::length(evaluated.analyticalGradientEastNorth)) * (180.0 / std::numbers::pi);
                statistics.maximumSlopeDegrees = std::max(statistics.maximumSlopeDegrees, slopeDegrees);
                statistics.maximumBedrockBoost =
                    std::max(statistics.maximumBedrockBoost, evaluated.exposedBedrockBoost);
                statistics.maximumTalusHint = std::max(statistics.maximumTalusHint, evaluated.talusScreeHint);
                statistics.maximumBrecciaWeight =
                    std::max(statistics.maximumBrecciaWeight, evaluated.fractureBrecciaWeight);
                const double crossGradient = glm::dot(evaluated.analyticalGradientEastNorth, crossUnit);
                const double alongGradient = glm::dot(evaluated.analyticalGradientEastNorth, strikeUnit);
                sumSquaredCross += crossGradient * crossGradient;
                sumSquaredAlong += alongGradient * alongGradient;
            }
        }
        statistics.meanElevationMeters = sumElevation / static_cast<double>(totalSamples);
        statistics.standardDeviationMeters =
            std::sqrt(std::max(0.0, (sumSquaredElevation / static_cast<double>(totalSamples)) -
                                        statistics.meanElevationMeters * statistics.meanElevationMeters));
        statistics.crossStrikeRootMeanSquareGradient = std::sqrt(sumSquaredCross / static_cast<double>(totalSamples));
        statistics.alongStrikeRootMeanSquareGradient = std::sqrt(sumSquaredAlong / static_cast<double>(totalSamples));
        return statistics;
    };

    const TectonicLandformQuery alpineBase = makeAlpineOrogenQuery();
    TectonicLandformQuery unglaciatedAlpine = alpineBase;
    unglaciatedAlpine.processSample.equilibriumGlacierFraction = 0.0f;
    const PlateauStatistics alpineStatistics = measurePlateau(alpineBase, 6'500.0);
    const PlateauStatistics unglaciatedStatistics = measurePlateau(unglaciatedAlpine, 6'500.0);
    const PlateauStatistics riftStatistics = measurePlateau(makeRiftQuery(), 4'500.0);
    const PlateauStatistics faultStatistics = measurePlateau(makeFaultQuery(), 6'500.0);
    const PlateauStatistics shieldStatistics = measurePlateau(makeShieldQuery(), 4'500.0);

    if (!(alpineStatistics.standardDeviationMeters > 80.0) || !(alpineStatistics.maximumSlopeDegrees > 22.0) ||
        !(alpineStatistics.maximumBedrockBoost > 0.5f) || !(alpineStatistics.maximumTalusHint > 0.25f) ||
        !(std::abs(alpineStatistics.meanElevationMeters) < 0.15 * alpineStatistics.standardDeviationMeters) ||
        !(std::abs(unglaciatedStatistics.meanElevationMeters) < 0.15 * unglaciatedStatistics.standardDeviationMeters) ||
        !(std::abs(riftStatistics.meanElevationMeters) < 0.15 * riftStatistics.standardDeviationMeters) ||
        !(std::abs(faultStatistics.meanElevationMeters) < 0.15 * faultStatistics.standardDeviationMeters) ||
        !(std::abs(shieldStatistics.meanElevationMeters) < 0.15 * shieldStatistics.standardDeviationMeters) ||
        !(faultStatistics.maximumBrecciaWeight > 0.5f) ||
        !(riftStatistics.crossStrikeRootMeanSquareGradient > riftStatistics.alongStrikeRootMeanSquareGradient)) {
        std::fprintf(stderr,
                     "[FAIL] TectonicLandformTests: plateau causality/zero-mean check failed "
                     "(alpine mean=%.2f standardDeviation=%.2f slope=%.1f unglaciatedMean=%.2f riftMean=%.2f "
                     "riftAnisotropy=%.2f faultMean=%.2f breccia=%.2f shieldMean=%.2f standardDeviation=%.2f)\n",
                     alpineStatistics.meanElevationMeters, alpineStatistics.standardDeviationMeters,
                     alpineStatistics.maximumSlopeDegrees, unglaciatedStatistics.meanElevationMeters,
                     riftStatistics.meanElevationMeters,
                     riftStatistics.crossStrikeRootMeanSquareGradient /
                         std::max(riftStatistics.alongStrikeRootMeanSquareGradient, 1.0e-9),
                     faultStatistics.meanElevationMeters, static_cast<double>(faultStatistics.maximumBrecciaWeight),
                     shieldStatistics.meanElevationMeters, shieldStatistics.standardDeviationMeters);
        return false;
    }

    // 3. Exact 0.0 m guards on molten magma oceans, deep abyssal oceans, and smooth shallow-shelf attenuation.
    TectonicLandformQuery moltenQuery = alpineBase;
    moltenQuery.surfaceTemperatureKelvin = 1'800.0;
    moltenQuery.liquidMassFraction = 0.80;
    const TectonicLandformSample moltenSample = evaluateTectonicMountainRelief(moltenQuery);
    TectonicLandformQuery abyssalQuery = alpineBase;
    abyssalQuery.elevationAboveWaterMeters = -2'000.0;
    const TectonicLandformSample abyssalSample = evaluateTectonicMountainRelief(abyssalQuery);
    TectonicLandformQuery seamountQuery = alpineBase;
    seamountQuery.elevationAboveWaterMeters = -220.0;
    const PlateauStatistics seamountStatistics = measurePlateau(seamountQuery, 3'500.0);
    if (moltenSample.elevationDeltaMeters != 0.0 || moltenSample.analyticalGradientEastNorth != glm::dvec2{0.0, 0.0} ||
        moltenSample.exposedBedrockBoost != 0.0f || abyssalSample.elevationDeltaMeters != 0.0 ||
        abyssalSample.analyticalGradientEastNorth != glm::dvec2{0.0, 0.0} ||
        !(seamountStatistics.standardDeviationMeters > 1.0) ||
        !(seamountStatistics.standardDeviationMeters < 0.35 * alpineStatistics.standardDeviationMeters)) {
        std::fprintf(stderr, "[FAIL] TectonicLandformTests: molten, abyssal, or seamount envelope check failed\n");
        return false;
    }

    // 4. Nematic strike continuity and evaluator 180-degree sign invariance across flipped ridge-crest vertices.
    const std::array<glm::dvec2, 3U> consistentCorners{
        glm::dvec2{0.80, 0.60},
        glm::dvec2{0.78, 0.6257795138864806},
        glm::dvec2{0.82, 0.5723635208501674},
    };
    const std::array<glm::dvec2, 3U> flippedCorners{consistentCorners[0U], -consistentCorners[1U],
                                                    consistentCorners[2U]};
    const std::array<double, 3U> consistentPolarities{0.70, 0.65, 0.75};
    const std::array<double, 3U> flippedPolarities{0.70, -0.65, 0.75};
    const std::array<double, 3U> weights{0.30, 0.45, 0.25};
    const glm::dvec2 strikeConsistent = interpolateNematicStrikeDirection(consistentCorners, weights);
    const glm::dvec2 strikeFlipped = interpolateNematicStrikeDirection(flippedCorners, weights);
    const double polarityConsistent =
        interpolateSignInvariantScarpPolarity(consistentCorners, consistentPolarities, weights, strikeConsistent);
    const double polarityFlipped =
        interpolateSignInvariantScarpPolarity(flippedCorners, flippedPolarities, weights, strikeFlipped);
    TectonicLandformQuery flippedAlpine = alpineBase;
    flippedAlpine.principalStrikeEast = -alpineBase.principalStrikeEast;
    flippedAlpine.principalStrikeNorth = -alpineBase.principalStrikeNorth;
    flippedAlpine.scarpPolarityCrossStrike = -alpineBase.scarpPolarityCrossStrike;
    const TectonicLandformSample directAlpineSample = evaluateTectonicMountainRelief(alpineBase);
    const TectonicLandformSample flippedAlpineSample = evaluateTectonicMountainRelief(flippedAlpine);
    SurfaceProcessReliefFields syntheticFields{};
    syntheticFields.deformation.crustalThicknessMeters = {36'000.0f, 40'000.0f, 42'000.0f};
    syntheticFields.deformation.deviatoricShearRatePerSecond = {2.0e-16f, 4.0e-16f, 3.0e-16f};
    syntheticFields.deformation.principalStrikeEast = {0.80f, -0.78f, 0.82f};
    syntheticFields.deformation.principalStrikeNorth = {0.60f, -0.6257795f, 0.5723635f};
    syntheticFields.deformation.scarpPolarityCrossStrike = {0.70f, -0.65f, 0.75f};
    syntheticFields.deformation.topographicGradientEast = {-0.01f, -0.02f, -0.015f};
    syntheticFields.deformation.topographicGradientNorth = {0.015f, 0.025f, 0.020f};
    TectonicLandformQuery populatedQuery = alpineBase;
    populateTectonicQueryDeformationFields(syntheticFields, {0U, 1U, 2U}, weights, populatedQuery);
    if (std::abs(std::abs(glm::dot(strikeConsistent, strikeFlipped)) - 1.0) > 1.0e-12 ||
        std::abs(polarityConsistent - polarityFlipped) > 1.0e-12 ||
        std::abs(directAlpineSample.elevationDeltaMeters - flippedAlpineSample.elevationDeltaMeters) > 1.0e-12 ||
        glm::length(directAlpineSample.analyticalGradientEastNorth - flippedAlpineSample.analyticalGradientEastNorth) >
            1.0e-12 ||
        std::abs(populatedQuery.crustalThicknessMeters - 39'300.0) > 1.0e-3 ||
        std::abs(populatedQuery.scarpPolarityCrossStrike - polarityConsistent) > 1.0e-5) {
        std::fprintf(stderr, "[FAIL] TectonicLandformTests: 180-degree nematic strike invariance failed\n");
        return false;
    }

    // 5. Speed benchmark over 100,000 active samples (< 250 ns/sample) and 100,000 molten early-outs (< 15 ns).
    core::Vector3Double alpineEastCore{};
    core::Vector3Double alpineNorthCore{};
    core::computeLocalEastNorthTangents(
        core::Vector3Double{alpineBase.unitDirection.x, alpineBase.unitDirection.y, alpineBase.unitDirection.z},
        alpineEastCore, alpineNorthCore);
    const glm::dvec3 alpineEast{alpineEastCore.coordinateX, alpineEastCore.coordinateY, alpineEastCore.coordinateZ};
    constexpr int benchmarkCount = 100'000;
    const auto measureNanoseconds = [&](const TectonicLandformQuery& baseQuery,
                                        bool varyTemperature) noexcept -> double {
        double accumulator = 0.0;
        TectonicLandformQuery probe = baseQuery;
        const auto start = std::chrono::steady_clock::now();
        for (int index = 0; index < benchmarkCount; ++index) {
            if (varyTemperature) {
                probe.surfaceTemperatureKelvin = 1'800.0 + static_cast<double>(index & 15);
            } else {
                const double step = static_cast<double>(index) * 1.0e-6;
                probe.unitDirection = alpineBase.unitDirection + step * alpineEast;
            }
            accumulator += evaluateTectonicMountainRelief(probe).elevationDeltaMeters;
        }
        const double elapsedNanoseconds =
            std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - start).count();
        volatile double sink = accumulator;
        static_cast<void>(sink);
        return elapsedNanoseconds / static_cast<double>(benchmarkCount);
    };
    TectonicLandformQuery pureOrogenBenchmark = alpineBase;
    pureOrogenBenchmark.processSample.brittleDamage = 0.10f;
    pureOrogenBenchmark.processSample.maximumIncidentEdgeDamage = 0.10f;
    pureOrogenBenchmark.deviatoricShearRatePerSecond = 0.0;
    const double activeNanosecondsPerSample = measureNanoseconds(alpineBase, false);
    const double pureOrogenNanosecondsPerSample = measureNanoseconds(pureOrogenBenchmark, false);
    const double shieldNanosecondsPerSample = measureNanoseconds(makeShieldQuery(), false);
    const double earlyOutNanosecondsPerSample = measureNanoseconds(moltenQuery, true);

    std::printf("[tectonic-landform-tests] alpine mean=%.2f m standardDeviation=%.2f m slope=%.2f deg bedrock=%.3f "
                "riftAnisotropy=%.2fx faultedAlpine=%.1f ns pureAlpine=%.1f ns shield=%.1f ns earlyOut=%.1f ns\n",
                alpineStatistics.meanElevationMeters, alpineStatistics.standardDeviationMeters,
                alpineStatistics.maximumSlopeDegrees, static_cast<double>(alpineStatistics.maximumBedrockBoost),
                riftStatistics.crossStrikeRootMeanSquareGradient /
                    std::max(riftStatistics.alongStrikeRootMeanSquareGradient, 1.0e-9),
                activeNanosecondsPerSample, pureOrogenNanosecondsPerSample, shieldNanosecondsPerSample,
                earlyOutNanosecondsPerSample);
    if (!(activeNanosecondsPerSample < 250.0) || !(earlyOutNanosecondsPerSample < 15.0)) {
        std::fprintf(stderr, "[FAIL] TectonicLandformTests: speed budget exceeded (active=%.1f ns earlyOut=%.1f ns)\n",
                     activeNanosecondsPerSample, earlyOutNanosecondsPerSample);
        return false;
    }
    return true;
}

} // namespace derivean::engine::test
