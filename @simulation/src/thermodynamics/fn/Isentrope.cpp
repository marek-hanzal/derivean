#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include "thermodynamics/fn/MixtureComposition.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <numeric>
#include <vector>

namespace derivean::simulation::thermodynamics {
namespace {
constexpr double machineEpsilon = std::numeric_limits<double>::epsilon();

struct MeltingBand {
    double solidusKelvin;
    double liquidusKelvin;
    double latentEntropySlope;
};

double evaluateMixtureEntropy(std::span<const BoundComponent> items, std::span<const MeltingBand> bands,
                              double totalMassKilograms, double pressurePascals, double temperatureKelvin) {
    world::CompensatedSum entropy;
    for (std::size_t index = 0; index < items.size(); ++index) {
        const auto& item = items[index];
        const auto& band = bands[index];
        const double liquidFraction = liquidMassFraction(temperatureKelvin, band.solidusKelvin, band.liquidusKelvin);
        world::accumulate(entropy, item.massKilograms * specificEntropyJoulesPerKilogramKelvin(
                                                            *item.equation, pressurePascals, temperatureKelvin,
                                                            band.solidusKelvin, band.liquidusKelvin, liquidFraction));
    }
    return world::combined(entropy) / totalMassKilograms;
}

double solveTemperatureForEntropy(const BoundComposition& composition, double pressurePascals,
                                  double targetEntropyJoulesPerKilogramKelvin, double& minimumEntropy,
                                  double& maximumEntropy) {
    const auto items = activeComponents(composition);
    std::array<MeltingBand, inlineCompositionCapacity> inlineBands{};
    std::vector<MeltingBand> overflowBands;
    std::span<MeltingBand> bands;
    std::array<double, 2 * inlineCompositionCapacity + 2> inlinePoints{};
    std::vector<double> overflowPoints;
    std::span<double> points;

    const double minimumTemperature = 1.0;
    const double maximumTemperature = composition.maximumTemperatureKelvin;
    if (items.size() <= inlineCompositionCapacity) {
        bands = std::span{inlineBands.data(), items.size()};
        points = std::span{inlinePoints.data(), 2 * items.size() + 2};
    } else {
        overflowBands.resize(items.size());
        bands = overflowBands;
        overflowPoints.resize(2 * items.size() + 2);
        points = overflowPoints;
    }

    world::CompensatedSum heatCapacitySum;
    world::CompensatedSum referenceLogarithmSum;
    world::CompensatedSum fullLatentEntropySum;
    world::CompensatedSum pressureEntropySum;
    points[0] = minimumTemperature;
    points[1] = maximumTemperature;
    for (std::size_t index = 0; index < items.size(); ++index) {
        const auto& item = items[index];
        const auto& equation = *item.equation;
        const double solidusKelvin = solidusTemperatureKelvin(equation, pressurePascals);
        const double liquidusKelvin = liquidusTemperatureKelvin(equation, pressurePascals);
        const auto [referenceSolidusKelvin, referenceLiquidusKelvin] =
            solidusAndLiquidusTemperaturesKelvin(equation, 0.0);
        const double meanReferenceMeltingKelvin = 0.5 * (referenceSolidusKelvin + referenceLiquidusKelvin);
        const double latentEntropy = equation.latentHeatOfFusionJoulesPerKilogram / meanReferenceMeltingKelvin;
        bands[index] = {solidusKelvin, liquidusKelvin, latentEntropy / (liquidusKelvin - solidusKelvin)};
        points[2 * index + 2] = std::clamp(solidusKelvin, minimumTemperature, maximumTemperature);
        points[2 * index + 3] = std::clamp(liquidusKelvin, minimumTemperature, maximumTemperature);
        const double massCapacity = item.massKilograms * equation.specificHeatCapacityJoulesPerKilogramKelvin;
        world::accumulate(heatCapacitySum, massCapacity);
        world::accumulate(referenceLogarithmSum, massCapacity * std::log(equation.referenceTemperatureKelvin));
        world::accumulate(fullLatentEntropySum, item.massKilograms * latentEntropy);
        const double pressureEntropy =
            (equation.thermalExpansionCoefficientPerKelvin / equation.referenceDensityKilogramsPerCubicMeter) *
            thermalExpansionPressureIntegralPascals(equation, pressurePascals);
        world::accumulate(pressureEntropySum, item.massKilograms * pressureEntropy);
    }
    std::ranges::sort(points);

    const double totalMass = composition.totalMassKilograms;
    const double meanHeatCapacity = world::combined(heatCapacitySum) / totalMass;
    const double meanReferenceLogarithm = world::combined(referenceLogarithmSum) / totalMass;
    const double meanLatentEntropy = world::combined(fullLatentEntropySum) / totalMass;
    const double meanPressureEntropy = world::combined(pressureEntropySum) / totalMass;

    minimumEntropy = evaluateMixtureEntropy(items, bands, totalMass, pressurePascals, minimumTemperature);
    maximumEntropy = evaluateMixtureEntropy(items, bands, totalMass, pressurePascals, maximumTemperature);
    if (targetEntropyJoulesPerKilogramKelvin < minimumEntropy ||
        targetEntropyJoulesPerKilogramKelvin > maximumEntropy) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (targetEntropyJoulesPerKilogramKelvin == minimumEntropy) {
        return minimumTemperature;
    }
    if (targetEntropyJoulesPerKilogramKelvin == maximumEntropy) {
        return maximumTemperature;
    }

    double leftTemperature = points[0];
    double leftEntropy = minimumEntropy;
    for (std::size_t index = 1; index < points.size(); ++index) {
        const double rightTemperature = points[index];
        if (rightTemperature <= leftTemperature) {
            continue;
        }
        const double rightEntropy = evaluateMixtureEntropy(items, bands, totalMass, pressurePascals, rightTemperature);
        if (targetEntropyJoulesPerKilogramKelvin <= rightEntropy) {
            world::CompensatedSum linearEntropySlope;
            bool allSolid = true;
            bool allLiquid = true;
            for (std::size_t componentIndex = 0; componentIndex < items.size(); ++componentIndex) {
                const auto& band = bands[componentIndex];
                if (band.solidusKelvin < rightTemperature) {
                    allSolid = false;
                }
                if (band.liquidusKelvin > leftTemperature) {
                    allLiquid = false;
                }
                if (band.solidusKelvin <= leftTemperature && rightTemperature <= band.liquidusKelvin) {
                    world::accumulate(linearEntropySlope,
                                      items[componentIndex].massKilograms * band.latentEntropySlope);
                }
            }
            const double meltingSlope = world::combined(linearEntropySlope) / totalMass;
            if (meltingSlope == 0.0 && (allSolid || allLiquid)) {
                const double thermalPart =
                    targetEntropyJoulesPerKilogramKelvin + meanPressureEntropy - (allLiquid ? meanLatentEntropy : 0.0);
                double candidate = std::clamp(std::exp((thermalPart + meanReferenceLogarithm) / meanHeatCapacity),
                                              leftTemperature, rightTemperature);
                const double residual = evaluateMixtureEntropy(items, bands, totalMass, pressurePascals, candidate) -
                                        targetEntropyJoulesPerKilogramKelvin;
                candidate =
                    std::clamp(candidate - residual * candidate / meanHeatCapacity, leftTemperature, rightTemperature);
                return candidate;
            }

            double lower = leftTemperature;
            double upper = rightTemperature;
            double temperature = std::lerp(
                lower, upper, (targetEntropyJoulesPerKilogramKelvin - leftEntropy) / (rightEntropy - leftEntropy));
            const double entropyTolerance =
                4.0 * machineEpsilon * (std::abs(targetEntropyJoulesPerKilogramKelvin) + 1.0);
            for (unsigned iteration = 0; iteration < 64; ++iteration) {
                const double residual = evaluateMixtureEntropy(items, bands, totalMass, pressurePascals, temperature) -
                                        targetEntropyJoulesPerKilogramKelvin;
                if (std::abs(residual) <= entropyTolerance || upper - lower <= 2.0 * machineEpsilon * upper) {
                    return temperature;
                }
                if (residual < 0.0) {
                    lower = temperature;
                } else {
                    upper = temperature;
                }
                const double derivative = meanHeatCapacity / temperature + meltingSlope;
                const double newtonCandidate = temperature - residual / derivative;
                if (newtonCandidate > lower && newtonCandidate < upper) {
                    temperature = newtonCandidate;
                } else {
                    temperature = std::midpoint(lower, upper);
                }
            }
            return std::midpoint(lower, upper);
        }
        leftTemperature = rightTemperature;
        leftEntropy = rightEntropy;
    }
    return maximumTemperature;
}
} // namespace

std::expected<ThermodynamicState, ThermodynamicError> evaluateAtPressureAndEntropy(
    std::span<const world::ComponentMass> components, std::span<const ComponentLaw> laws, double pressurePascals,
    double specificEntropyJoulesPerKilogramKelvin) {
    using enum ThermodynamicFailure;
    if (!std::isfinite(pressurePascals) || pressurePascals < 0.0 ||
        !std::isfinite(specificEntropyJoulesPerKilogramKelvin)) {
        return std::unexpected(ThermodynamicError{
            invalidInput, "Require finite pressure >= 0 Pa and finite specific entropy in J/(kg K)"});
    }
    const auto composition = bindComposition(components, laws);
    if (!composition) {
        return std::unexpected(composition.error());
    }
    if (pressurePascals < composition->minimumPressurePascals ||
        pressurePascals > composition->maximumPressurePascals) {
        return std::unexpected(
            ThermodynamicError{unsupportedState,
                               std::format("{} Pa outside occupied range [{}, {}] Pa", pressurePascals,
                                           composition->minimumPressurePascals, composition->maximumPressurePascals),
                               pressureLimitingComponents(*composition, pressurePascals)});
    }
    double minimumEntropy = 0.0;
    double maximumEntropy = 0.0;
    const double temperatureKelvin = solveTemperatureForEntropy(
        *composition, pressurePascals, specificEntropyJoulesPerKilogramKelvin, minimumEntropy, maximumEntropy);
    if (!std::isfinite(temperatureKelvin)) {
        return std::unexpected(ThermodynamicError{
            unsupportedState,
            std::format("Specific entropy {} J/(kg K) outside [{}, {}] J/(kg K) at {} Pa",
                        specificEntropyJoulesPerKilogramKelvin, minimumEntropy, maximumEntropy, pressurePascals)});
    }
    return buildThermodynamicState(*composition, pressurePascals, temperatureKelvin, EvaluationPurpose::occupiedVolume);
}
} // namespace derivean::simulation::thermodynamics
