#include "planet/atmosphere/fn/AtmosphereTracerContract.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::planet {

namespace {

// Symmetric 8-point Gauss-Legendre nodes and weights on [-1, 1] (Abramowitz & Stegun 1964 Table 25.4).
constexpr std::array<double, 4> kGaussLegendrePositiveNodes = {
    0.18343464249564981, 0.52553240991632899, 0.79666647741362673, 0.96028985649753629,
};
constexpr std::array<double, 4> kGaussLegendrePositiveWeights = {
    0.36268378337836199, 0.31370664587788738, 0.22238103445337437, 0.10122853629037618,
};

double evaluateAttenuatedTransmittanceAtNormalizedTime(
    double lowerInitialOpticalDepth,
    double lowerDecayRatio,
    double upperInitialOpticalDepth,
    double upperDecayRatio,
    double maximumOpticalDepth,
    double normalizedTime
) noexcept {
    const double lowerExponent = lowerDecayRatio * normalizedTime;
    const double upperExponent = upperDecayRatio * normalizedTime;
    const double lowerOpticalDepth =
        (lowerInitialOpticalDepth > 0.0 && lowerExponent < 80.0)
            ? (lowerInitialOpticalDepth * std::exp(-lowerExponent))
            : 0.0;
    const double upperOpticalDepth =
        (upperInitialOpticalDepth > 0.0 && upperExponent < 80.0)
            ? (upperInitialOpticalDepth * std::exp(-upperExponent))
            : 0.0;
    return computeBeerLambertSolarTransmittance(lowerOpticalDepth + upperOpticalDepth, maximumOpticalDepth);
}

void insertInteriorPanelKnot(std::array<double, 6>& knots, std::size_t& knotCount, double candidateKnot) noexcept {
    if (candidateKnot > 1.0e-9 && candidateKnot < 1.0 - 1.0e-9 && knotCount < knots.size()) {
        knots[knotCount++] = candidateKnot;
    }
}

} // namespace

double computeAtmosphereTracerOpticalDepth(
    const PlanetAtmosphereConfiguration& configuration,
    double lowerLayerSuspendedTracerMassKilogramsPerSquareMeter,
    double upperLayerSuspendedTracerMassKilogramsPerSquareMeter
) noexcept {
    const double lowerExtinction = std::max(
        configuration.lowerLayerTracerShortwaveExtinctionCrossSectionSquareMetersPerKilogram, 0.0
    );
    const double upperExtinction = std::max(
        configuration.upperLayerTracerShortwaveExtinctionCrossSectionSquareMetersPerKilogram, 0.0
    );
    const double lowerMass = std::max(lowerLayerSuspendedTracerMassKilogramsPerSquareMeter, 0.0);
    const double upperMass = std::max(upperLayerSuspendedTracerMassKilogramsPerSquareMeter, 0.0);
    return lowerExtinction * lowerMass + upperExtinction * upperMass;
}

double computeBeerLambertSolarTransmittance(
    double opticalDepth,
    double maximumOpticalDepth
) noexcept {
    if (opticalDepth <= 0.0) {
        return 1.0;
    }
    const double ceiling = std::max(maximumOpticalDepth, 0.0);
    const double clampedOpticalDepth = (ceiling > 0.0) ? std::min(opticalDepth, ceiling) : opticalDepth;
    return std::exp(-clampedOpticalDepth);
}

double computeTimeAveragedBeerLambertSolarTransmittance(
    const PlanetAtmosphereConfiguration& configuration,
    double initialLowerLayerSuspendedTracerMassKilogramsPerSquareMeter,
    double initialUpperLayerSuspendedTracerMassKilogramsPerSquareMeter,
    double intervalDurationSeconds
) noexcept {
    const double lowerExtinction = std::max(
        configuration.lowerLayerTracerShortwaveExtinctionCrossSectionSquareMetersPerKilogram, 0.0
    );
    const double upperExtinction = std::max(
        configuration.upperLayerTracerShortwaveExtinctionCrossSectionSquareMetersPerKilogram, 0.0
    );
    const double lowerInitialOpticalDepth =
        lowerExtinction * std::max(initialLowerLayerSuspendedTracerMassKilogramsPerSquareMeter, 0.0);
    const double upperInitialOpticalDepth =
        upperExtinction * std::max(initialUpperLayerSuspendedTracerMassKilogramsPerSquareMeter, 0.0);
    const double totalInitialOpticalDepth = lowerInitialOpticalDepth + upperInitialOpticalDepth;
    if (totalInitialOpticalDepth <= 0.0) {
        return 1.0;
    }

    const double maximumOpticalDepth = std::max(configuration.maximumTracerOpticalDepth, 0.0);
    if (intervalDurationSeconds <= 0.0) {
        return computeBeerLambertSolarTransmittance(totalInitialOpticalDepth, maximumOpticalDepth);
    }

    const double lowerTimescale = configuration.lowerLayerTracerSedimentationTimescaleSeconds;
    const double upperTimescale = configuration.upperLayerTracerRemovalTimescaleSeconds;
    const double lowerDecayRatio =
        (lowerInitialOpticalDepth > 0.0 && lowerTimescale > 0.0) ? (intervalDurationSeconds / lowerTimescale) : 0.0;
    const double upperDecayRatio =
        (upperInitialOpticalDepth > 0.0 && upperTimescale > 0.0) ? (intervalDurationSeconds / upperTimescale) : 0.0;
    if (lowerDecayRatio <= 0.0 && upperDecayRatio <= 0.0) {
        return computeBeerLambertSolarTransmittance(totalInitialOpticalDepth, maximumOpticalDepth);
    }

    std::array<double, 6> knots{};
    knots[0] = 0.0;
    knots[1] = 1.0;
    std::size_t knotCount = 2U;

    auto addComponentDecayKnots = [&](double initialOpticalDepth, double decayRatio) {
        if (initialOpticalDepth <= 0.0 || decayRatio <= 4.0) {
            return;
        }
        const double transitionLog = (initialOpticalDepth > 1.0) ? std::log(initialOpticalDepth) : 0.0;
        if (initialOpticalDepth > 4.0) {
            insertInteriorPanelKnot(knots, knotCount, transitionLog / decayRatio);
        }
        insertInteriorPanelKnot(knots, knotCount, (transitionLog + 8.0) / decayRatio);
    };
    addComponentDecayKnots(lowerInitialOpticalDepth, lowerDecayRatio);
    addComponentDecayKnots(upperInitialOpticalDepth, upperDecayRatio);
    std::sort(knots.begin(), knots.begin() + static_cast<std::ptrdiff_t>(knotCount));

    double integratedTransmittance = 0.0;
    for (std::size_t panelIndex = 0U; panelIndex + 1U < knotCount; ++panelIndex) {
        const double panelStart = knots[panelIndex];
        const double panelEnd = knots[panelIndex + 1U];
        const double panelWidth = panelEnd - panelStart;
        if (panelWidth <= 1.0e-12) {
            continue;
        }
        const double panelMidpoint = 0.5 * (panelStart + panelEnd);
        const double panelHalfWidth = 0.5 * panelWidth;
        double panelIntegral = 0.0;
        for (std::size_t nodeIndex = 0U; nodeIndex < kGaussLegendrePositiveNodes.size(); ++nodeIndex) {
            const double offset = panelHalfWidth * kGaussLegendrePositiveNodes[nodeIndex];
            const double sampleMinus = evaluateAttenuatedTransmittanceAtNormalizedTime(
                lowerInitialOpticalDepth, lowerDecayRatio, upperInitialOpticalDepth, upperDecayRatio,
                maximumOpticalDepth, panelMidpoint - offset
            );
            const double samplePlus = evaluateAttenuatedTransmittanceAtNormalizedTime(
                lowerInitialOpticalDepth, lowerDecayRatio, upperInitialOpticalDepth, upperDecayRatio,
                maximumOpticalDepth, panelMidpoint + offset
            );
            panelIntegral += kGaussLegendrePositiveWeights[nodeIndex] * (sampleMinus + samplePlus);
        }
        integratedTransmittance += panelHalfWidth * panelIntegral;
    }

    return std::clamp(integratedTransmittance, 0.0, 1.0);
}

double computeRelativeAtmosphereTracerBudgetDrift(
    double currentTotalTracerQuantity, double initialTotalTracerQuantity, double cumulativeSourceTracerQuantity
) noexcept {
    const double expectedTotal = initialTotalTracerQuantity + cumulativeSourceTracerQuantity;
    return (currentTotalTracerQuantity - expectedTotal) / std::max(std::abs(expectedTotal), 1.0);
}

void resetPlanetAtmosphereTracerStateVectors(PlanetState& state, std::uint32_t totalCellCount) noexcept {
    state.initialTotalAtmosphereTracerMassKilograms = 0.0;
    state.initialTotalAtmosphereTracerEnthalpyJoules = 0.0;
    state.atmosphereLowerLayerSuspendedTracerMassKilogramsPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmosphereLowerLayerSuspendedTracerEnthalpyJoulesPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmosphereUpperLayerSuspendedTracerMassKilogramsPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmosphereUpperLayerSuspendedTracerEnthalpyJoulesPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmosphereLowerLayerDepositedTracerMassKilogramsPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmosphereLowerLayerDepositedTracerEnthalpyJoulesPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmosphereUpperLayerRemovedTracerMassKilogramsPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmosphereUpperLayerRemovedTracerEnthalpyJoulesPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmospherePendingLowerLayerTracerSourceMassKilogramsPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmospherePendingLowerLayerTracerSourceEnthalpyJoulesPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmospherePendingUpperLayerTracerSourceMassKilogramsPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmospherePendingUpperLayerTracerSourceEnthalpyJoulesPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmosphereCumulativeLowerLayerTracerSourceMassKilogramsPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmosphereCumulativeUpperLayerTracerSourceMassKilogramsPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmosphereCumulativeLowerLayerTracerSourceEnthalpyJoulesPerSquareMeter.assign(totalCellCount, 0.0);
    state.atmosphereCumulativeUpperLayerTracerSourceEnthalpyJoulesPerSquareMeter.assign(totalCellCount, 0.0);
}

void initializeUniformAtmosphereTracerMixingRatio(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    double lowerLayerMixingRatio,
    double upperLayerMixingRatio,
    double specificEnthalpyJoulesPerKilogram,
    PlanetState& state
) noexcept {
    const std::uint32_t totalCellCount = grid.totalCellCount;
    resetPlanetAtmosphereTracerStateVectors(state, totalCellCount);
    if (!configuration.physicsToggles.enablePlanetaryAtmosphere) {
        return;
    }

    const double clampedLowerRatio = std::max(lowerLayerMixingRatio, 0.0);
    const double clampedUpperRatio = std::max(upperLayerMixingRatio, 0.0);
    const double clampedSpecificEnthalpy = std::max(specificEnthalpyJoulesPerKilogram, 0.0);
    double totalInitialMassKilograms = 0.0;
    double totalInitialEnthalpyJoules = 0.0;

    for (std::uint32_t cellIndex = 0U; cellIndex < totalCellCount; ++cellIndex) {
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const double lowerAirMass = (cellIndex < state.atmosphereLowerLayerMassKilogramsPerSquareMeter.size())
            ? std::max(state.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex], 0.0)
            : 0.0;
        const double upperAirMass = (cellIndex < state.atmosphereUpperLayerMassKilogramsPerSquareMeter.size())
            ? std::max(state.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex], 0.0)
            : 0.0;
        const double lowerTracerMass = (lowerAirMass > 0.0) ? (clampedLowerRatio * lowerAirMass) : 0.0;
        const double upperTracerMass = (upperAirMass > 0.0) ? (clampedUpperRatio * upperAirMass) : 0.0;
        const double lowerTracerEnthalpy = lowerTracerMass * clampedSpecificEnthalpy;
        const double upperTracerEnthalpy = upperTracerMass * clampedSpecificEnthalpy;

        state.atmosphereLowerLayerSuspendedTracerMassKilogramsPerSquareMeter[cellIndex] = lowerTracerMass;
        state.atmosphereLowerLayerSuspendedTracerEnthalpyJoulesPerSquareMeter[cellIndex] = lowerTracerEnthalpy;
        state.atmosphereUpperLayerSuspendedTracerMassKilogramsPerSquareMeter[cellIndex] = upperTracerMass;
        state.atmosphereUpperLayerSuspendedTracerEnthalpyJoulesPerSquareMeter[cellIndex] = upperTracerEnthalpy;

        totalInitialMassKilograms += cellArea * (lowerTracerMass + upperTracerMass);
        totalInitialEnthalpyJoules += cellArea * (lowerTracerEnthalpy + upperTracerEnthalpy);
    }

    state.initialTotalAtmosphereTracerMassKilograms = totalInitialMassKilograms;
    state.initialTotalAtmosphereTracerEnthalpyJoules = totalInitialEnthalpyJoules;
}

} // namespace derivean::simulation::planet
