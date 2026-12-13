#include "equilibrium/fn/RegularSolution.hpp"

#include "chemistry/constant/StandardState.hpp"
#include "equilibrium/schema/SolutionSection.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::simulation::equilibrium::detail {
namespace {

using Pair = std::array<double, 2>;

double logistic(double value) {
    const double ratio = std::exp(-std::abs(value));
    return (value < 0. ? ratio : 1.) / (1. + ratio);
}

// At third mole fraction s, eliminate the other two by ideal mixing with
// shifted potentials. The remaining objective is binary mixing entropy
// plus s*z[2] + (1-s)*logsumexp(z[0:2]-s*interaction). Work in log odds
// to resolve trace components even when the dominant fraction rounds to 1.
SolutionSection section(const Triple& potentials, const Pair& interaction, double logOdds) {
    const double fraction = logistic(logOdds);
    const double remainder = logistic(-logOdds);
    const double first = potentials[0] - fraction * interaction[0];
    const double second = potentials[1] - fraction * interaction[1];
    const double normalization = std::max(first, second) + std::log1p(std::exp(-std::abs(first - second)));
    const double share = logistic(first - second);
    const double mean = std::lerp(interaction[1], interaction[0], share);
    const double difference = interaction[0] - interaction[1];
    const double variance = share * (1. - share) * difference * difference;
    return {logOdds,
            fraction,
            remainder,
            share,
            normalization,
            mean,
            potentials[2] - normalization - logOdds - remainder * mean,
            fraction * remainder * (2. * mean + remainder * variance) - 1.};
}

void consider(const Triple& potentials, const Pair& interaction, const SolutionSection& sample, SolutionMaximum& best) {
    const double fraction = sample.fraction;
    const double remainder = sample.remainder;
    const double share = sample.firstShare;
    const double second = logistic(potentials[1] - potentials[0] + fraction * (interaction[0] - interaction[1]));
    const double entropy =
        std::log1p(std::exp(-std::abs(sample.logOdds))) + std::abs(sample.logOdds) * std::min(fraction, remainder);
    const double score = fraction * potentials[2] + remainder * sample.normalization + entropy;
    if (std::abs(score - best.score) < 1.e-12 && std::abs(fraction - best.fractions[2]) > 1.e-10) {
        best.ambiguous = true;
        return;
    }
    if (score <= best.score) {
        return;
    }
    best.score = score;
    best.ambiguous = false;
    best.fractions = {remainder * share, remainder * second, fraction};
    // Implicit derivative of the stationarity condition plus the conditional
    // ideal response. The same Hessian is used in the volume/energy inversion.
    const double conditional = remainder * share * second;
    const double shift = conditional * (interaction[0] - interaction[1]);
    const Triple direction{-share - shift, -second + shift, 1.};
    const Triple pair{1., -1., 0.};
    const double response = -fraction * remainder / sample.curvature;
    for (std::size_t row = 0; row < 3; ++row) {
        for (std::size_t column = 0; column < 3; ++column) {
            best.derivative[row][column] =
                conditional * pair[row] * pair[column] + response * direction[row] * direction[column];
        }
    }
}

// Positive interaction energies can create two optima. The mean decreases
// with s (its derivative is minus the variance). Bound the curvature on
// each interval before accepting a stationary point as its unique maximum.
bool search(const Triple& potentials, const Pair& interaction, SolutionSection left, SolutionSection right,
            SolutionMaximum& best, int& remaining) {
    if (--remaining < 0) {
        return false;
    }
    const double peak = std::clamp(.5, left.fraction, right.fraction);
    const double share =
        std::clamp(.5, std::min(left.firstShare, right.firstShare), std::max(left.firstShare, right.firstShare));
    const double difference = interaction[0] - interaction[1];
    const double variance = share * (1. - share) * difference * difference;
    const double bound = 2. * left.meanInteraction + left.remainder * variance;
    if (peak * (1. - peak) * bound >= 1.) {
        // A strictly increasing gradient can only locate a minimum. Without
        // this lower bound an interval containing that root splits forever.
        const auto varianceFactor = [](double fraction) {
            return fraction * (1. - fraction);
        };
        const double minimumVariance =
            difference * difference * std::min(varianceFactor(left.firstShare), varianceFactor(right.firstShare));
        const double lower = 2. * right.meanInteraction + right.remainder * minimumVariance;
        if (std::min(left.fraction * left.remainder, right.fraction * right.remainder) * lower > 1.) {
            return true;
        }
        // d(gradient)/d(log odds) is >= -1 whenever the mean is nonnegative.
        // For either sign, bound changes by the largest possible absolute slope.
        const double change =
            (right.logOdds - left.logOdds) * std::max({1., 1. - .5 * right.meanInteraction, .25 * bound - 1.});
        if (std::abs(left.gradient) > change || std::abs(right.gradient) > change) {
            return true;
        }
        const double middle = std::midpoint(left.logOdds, right.logOdds);
        if (middle == left.logOdds || middle == right.logOdds) {
            return false;
        }
        const auto split = section(potentials, interaction, middle);
        return search(potentials, interaction, left, split, best, remaining) &&
               search(potentials, interaction, split, right, best, remaining);
    }
    if (left.gradient < 0. || right.gradient > 0.) {
        return true;
    }
    double position = std::midpoint(left.logOdds, right.logOdds);
    for (int step = 0; step < 80; ++step) {
        const auto sample = section(potentials, interaction, position);
        if (std::abs(sample.gradient) <= 1.e-14 || position == left.logOdds || position == right.logOdds) {
            consider(potentials, interaction, sample, best);
            return true;
        }
        (sample.gradient > 0. ? left : right) = sample;
        position -= sample.gradient / sample.curvature;
        if (!(position > left.logOdds && position < right.logOdds)) {
            position = std::midpoint(left.logOdds, right.logOdds);
        }
    }
    return false;
}

Triple partialExcess(const Triple& fractions, const Pair& coefficients) {
    const double weighted = fractions[0] * coefficients[0] + fractions[1] * coefficients[1];
    const double mean = fractions[2] * weighted;
    return {fractions[2] * coefficients[0] - mean, fractions[2] * coefficients[1] - mean, weighted - mean};
}

} // namespace

SolutionMaximum regularSolution(const TernaryInteraction& interaction, Evaluation& point,
                                const std::vector<std::size_t>& members) {
    const Triple potentials{point.fractions[members[0]], point.fractions[members[1]], point.fractions[members[2]]};
    Pair energy{}, scaled{};
    for (std::size_t index = 0; index < 2; ++index) {
        energy[index] = interaction.internalEnergyJoulesPerMole[index] +
                        point.pressurePascals * interaction.volumeCubicMetersPerMole[index] -
                        point.temperatureKelvin * interaction.entropyJoulesPerMoleKelvin[index];
        scaled[index] = energy[index] / (chemistry::gasConstantJoulesPerMoleKelvin * point.temperatureKelvin);
    }
    const double center = potentials[2] - std::max(potentials[0], potentials[1]);
    const double radius = 1. + 2. * std::max(std::abs(scaled[0]), std::abs(scaled[1]));
    SolutionMaximum best;
    int budget = 512;
    if (!std::isfinite(radius) ||
        !search(potentials, scaled, section(potentials, scaled, center - radius),
                section(potentials, scaled, center + radius), best, budget) ||
        !std::isfinite(best.score)) {
        return {};
    }
    const auto gibbs = partialExcess(best.fractions, energy);
    const auto volume = partialExcess(best.fractions, interaction.volumeCubicMetersPerMole);
    const auto internal = partialExcess(best.fractions, interaction.internalEnergyJoulesPerMole);
    for (std::size_t index = 0; index < 3; ++index) {
        const auto member = members[index];
        auto& state = point.partial[member];
        state.gibbsJoulesPerMole += gibbs[index];
        state.volumeCubicMetersPerMole += volume[index];
        state.internalEnergyJoulesPerMole += internal[index];
        point.fractions[member] = best.fractions[index];
    }
    return best;
}

} // namespace derivean::simulation::equilibrium::detail
