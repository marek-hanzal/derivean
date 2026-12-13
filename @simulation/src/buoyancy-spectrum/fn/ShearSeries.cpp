#include "buoyancy-spectrum/fn/ShearSeries.hpp"

#include "buoyancy-load/fn/LoadProjection.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::simulation::planet {
namespace {

using Weights = std::array<double, mantleLayers - 1>;
using Series = std::vector<Weights>;

bool validGeometry(const world::WorldGrid& grid) {
    const auto& radii = grid.sphericalRadiiMeters;
    if (!grid.panelWidth || grid.panelWidth > world::planetPanelWidth ||
        grid.totalCellCount != world::surfaceCellCount(grid.panelWidth) || radii.size() != mantleLayers + 2 ||
        radii[mantleLayers] != grid.planetRadiusMeters || radii.back() != grid.outerRadiusMeters) {
        return false;
    }
    double previous = 0.;
    for (double radius : radii) {
        if (!(radius > previous) || !std::isfinite(radius * radius * radius) || radius * radius * radius == 0.) {
            return false;
        }
        previous = radius;
    }
    return true;
}

bool logAmplitude(const world::WorldGrid& grid, double eigenvalue, Weights& values) {
    const auto& radii = grid.sphericalRadiiMeters;
    const double surface = grid.planetRadiusMeters;
    const double lid = surface - radii[mantleLayers - 1];
    const double waveNumber = std::sqrt(eigenvalue) / surface;
    for (unsigned layer = 0; layer < values.size(); ++layer) {
        const auto projection =
            loadProjection(lid, waveNumber, surface - radii[layer + 1], radii[layer + 1] - radii[layer], 1.);
        const double magnitudeMeters = -projection.surface / projection.freeDenominator;
        if (!(magnitudeMeters > 0.) || !std::isfinite(magnitudeMeters)) {
            return false;
        }
        values[layer] = 0.5 * std::log(magnitudeMeters);
    }
    return true;
}

void visitPolynomials(unsigned count, double coordinate, const auto& visit) {
    double previous = coordinate;
    double current = 1.;
    for (unsigned order = 0; order < count; ++order) {
        visit(order, current);
        const double next = 2. * coordinate * current - previous;
        previous = current;
        current = next;
    }
}

// Midpoint cosine quadrature for Hammond et al. (56–61). Include the
// half weight at order zero here. Positive cosine corresponds to low frequency.
Series cosineSeries(unsigned count, unsigned samples, const auto& sample) {
    Series coefficients(count);
    for (unsigned index = 0; index < samples; ++index) {
        const double coordinate = std::cos(std::numbers::pi * (index + 0.5) / samples);
        Weights values{};
        if (!sample(coordinate, values)) {
            return {};
        }
        visitPolynomials(count, coordinate, [&](unsigned order, double polynomial) {
            for (unsigned layer = 0; layer < values.size(); ++layer) {
                coefficients[order][layer] += polynomial * values[layer];
            }
        });
    }
    for (unsigned order = 0; order < count; ++order) {
        for (double& value : coefficients[order]) {
            value *= (order == 0 ? 1. : 2.) / samples;
        }
    }
    return coefficients;
}

// Pei & Lin (6–7). For log amplitude a(theta) = sum a_j cos(j theta),
// H(z) = exp(sum a_j z^j) gives |H(exp(i theta))|² = -G in meters.
// Differentiate the exponential to obtain the one-sided power series.
// Truncate H before autocorrelation so short waves cannot reverse sign.
Series negativePower(const Series& logarithm) {
    Series factor(logarithm.size());
    Series power(logarithm.size());
    for (unsigned layer = 0; layer < factor.front().size(); ++layer) {
        factor[0][layer] = std::exp(logarithm[0][layer]);
        for (unsigned order = 1; order < factor.size(); ++order) {
            double sum{};
            for (unsigned index = 1; index <= order; ++index) {
                sum += index * logarithm[index][layer] * factor[order - index][layer];
            }
            factor[order][layer] = sum / order;
        }
        for (unsigned lag = 0; lag < power.size(); ++lag) {
            double sum{};
            for (unsigned index = lag; index < factor.size(); ++index) {
                sum += factor[index][layer] * factor[index - lag][layer];
            }
            power[lag][layer] = -(lag == 0 ? 1. : 2.) * sum;
        }
    }
    return power;
}

} // namespace

Series shearSeries(const world::WorldGrid& grid, double bound) {
    if (!(bound > 0.) || !std::isfinite(bound) || !validGeometry(grid)) {
        return {};
    }
    // Preserve angular resolution in kR near the first spherical harmonic
    // as the spectral interval grows. Two quadrature samples per coefficient.
    const double terms = 1. + std::ceil(std::sqrt(bound));
    Weights endpoint{};
    if (2. * terms > std::numeric_limits<unsigned>::max() || !logAmplitude(grid, bound, endpoint)) {
        return {};
    }
    const auto count = static_cast<unsigned>(terms);
    // The sqrt(lambda) cusp is outside the mean-free approximation. Put
    // the first node for this degree at l(l+1) = 2 (Dunster 14.30.11–12),
    // at most halfway up the band. Oversample only for the logarithm.
    const double first = std::sin(std::numbers::pi / (4. * count));
    const double targetFraction = bound > 4. ? 2. / bound : 0.5;
    const double lowerFraction = (targetFraction - first * first) / (1. - first * first);
    const auto logarithm = cosineSeries(count, 2 * count, [&](double coordinate, Weights& values) {
        const double fraction = lowerFraction + (1. - lowerFraction) * (1. - coordinate) * 0.5;
        return logAmplitude(grid, bound * fraction, values);
    });
    if (logarithm.empty()) {
        return {};
    }
    const auto power = negativePower(logarithm);
    // Exact change of basis to the full operator interval by interpolating
    // this same polynomial at degree + 1 nodes. No second application of L.
    return cosineSeries(count, count, [&](double coordinate, Weights& values) {
        const double shifted = (coordinate + lowerFraction) / (1. - lowerFraction);
        visitPolynomials(count, shifted, [&](unsigned order, double polynomial) {
            for (unsigned layer = 0; layer < values.size(); ++layer) {
                values[layer] += polynomial * power[order][layer];
            }
        });
        return std::ranges::all_of(values, [](double value) {
            return std::isfinite(value);
        });
    });
}

} // namespace derivean::simulation::planet
