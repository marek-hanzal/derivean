#include "insolation-mean/fn/MeanSunlight.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-grid/fn/Panel.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <utility>

namespace derivean::simulation::insolation {
namespace {

// NIST DLMF Table 3.5.1. Both the spin and surface integrals use this rule.
constexpr std::array nodes{-0.9061798459386640, -0.5384693101056831, 0.0, 0.5384693101056831, 0.9061798459386640};
constexpr std::array weights{0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665,
                             0.2369268850561891};

// Nadeau & McGehee (2021), equations 1–2. Over an orbit the positive cosine averages to
// the length of the normal projected into the orbital plane divided by pi. Average that
// over spin, pairing opposite half turns. Angle = pi * t² / 2 clusters samples near
// alignment with the orbit normal at the polar circle, where the square root can vanish.
double meanProjection(double sineLatitude, double cosineObliquity, double sineObliquity) {
    static const auto spinSamples = [] {
        std::array<std::pair<double, double>, 2 * nodes.size()> samples{};
        for (std::size_t interval = 0; interval < 2; ++interval) {
            for (std::size_t node = 0; node < nodes.size(); ++node) {
                const double position = (2.0 * interval + 1.0 + nodes[node]) / 4.0;
                samples[interval * nodes.size() + node] = {std::cos(std::numbers::pi / 2.0 * position * position),
                                                           weights[node] * position / 4.0};
            }
        }
        return samples;
    }();
    const auto complement = [](double projection) {
        // Only roundoff can take a unit-vector component outside [-1, 1].
        return std::sqrt(std::max(0.0, 1.0 - projection * projection));
    };
    const double axial = sineLatitude * cosineObliquity;
    const double transverse = complement(sineLatitude) * sineObliquity;
    double sum = 0.0;
    for (const auto& [cosine, weight] : spinSamples) {
        const double offset = transverse * cosine;
        sum += weight * (complement(axial + offset) + complement(axial - offset));
    }
    return sum / std::numbers::pi;
}

// Integrate over the panel's tangent plane. Reflection in either panel axis preserves
// the mean, so even an odd grid's central strip needs only its nonnegative half.
template <typename Accumulate>
void integrateCoordinate(std::uint32_t index, std::uint32_t width, const Accumulate& accumulate) {
    const double upper = -world::tangentCoordinate(index, width);
    const double lower = std::max(0.0, -world::tangentCoordinate(index + 1, width));
    // Limit each integration span to 1/8 tangent unit even on coarse panels.
    const int intervals = static_cast<int>(std::ceil(8.0 * (upper - lower)));
    const double halfWidth = (upper - lower) / (2.0 * intervals);
    for (int interval = 0; interval < intervals; ++interval) {
        for (std::size_t node = 0; node < nodes.size(); ++node) {
            accumulate(lower + (2.0 * interval + 1.0 + nodes[node]) * halfWidth, weights[node] * halfWidth);
        }
    }
}

double cellProjection(std::uint32_t first, std::uint32_t second, std::uint32_t width, bool polarPanel,
                      double cosineObliquity, double sineObliquity) {
    double projection = 0.0;
    double area = 0.0;
    integrateCoordinate(first, width, [&](double across, double acrossWeight) {
        integrateCoordinate(second, width, [&](double up, double upWeight) {
            // Radial projection of (across, up, 1) has solid angle Jacobian 1 / length³.
            const double inverseLength = 1.0 / std::sqrt(1.0 + across * across + up * up);
            const double weight = acrossWeight * upWeight * inverseLength * inverseLength * inverseLength;
            const double sineLatitude = (polarPanel ? 1.0 : across) * inverseLength;
            projection += weight * meanProjection(sineLatitude, cosineObliquity, sineObliquity);
            area += weight;
        });
    });
    return projection / area;
}

void fillProjections(std::vector<double>& projections, std::uint32_t width, double obliquity) {
    const double cosineObliquity = std::cos(obliquity);
    const double sineObliquity = std::sin(obliquity);
    const auto half = (width + 1) / 2;
    std::vector<double> equatorial(half * half);
    std::vector<double> polar(half * half);
    for (std::uint32_t first = 0; first < half; ++first) {
        for (std::uint32_t second = 0; second < half; ++second) {
            equatorial[first * half + second] =
                cellProjection(first, second, width, false, cosineObliquity, sineObliquity);
            if (first <= second) {
                const double value = cellProjection(first, second, width, true, cosineObliquity, sineObliquity);
                polar[first * half + second] = polar[second * half + first] = value;
            }
        }
    }
    // The spin axis is world Y. The panel frame tells whether this is the across,
    // up or outward axis. Its sign drops out of the annual mean.
    for (std::uint32_t panel = 0; panel < world::centerBlock; ++panel) {
        const auto axes = world::frameAxes(panel);
        for (std::uint32_t row = 0; row < width; ++row) {
            const auto up = std::min(row, width - 1 - row);
            for (std::uint32_t column = 0; column < width; ++column) {
                const auto across = std::min(column, width - 1 - column);
                projections[world::surfaceIndex(width, panel, column, row)] =
                    std::abs(axes[2]) == 2   ? polar[across * half + up]
                    : std::abs(axes[0]) == 2 ? equatorial[across * half + up]
                                             : equatorial[up * half + across];
            }
        }
    }
}

} // namespace

std::optional<std::vector<double>> meanSunlightWattsPerSquareMeter(const world::WorldGrid& grid,
                                                                   const astronomy::PlanetaryOrbitConfiguration& orbit,
                                                                   time::SimulationClock clock, SpinProjection* reuse) {
    if (!time::isFiniteSimulationClock(clock) || time::compareSimulationClocks(clock, {}) < 0 ||
        !std::isfinite(grid.planetRadiusMeters) || grid.planetRadiusMeters <= 0.0 || grid.panelWidth == 0 ||
        grid.panelWidth > world::planetPanelWidth || grid.totalCellCount != world::surfaceCellCount(grid.panelWidth) ||
        grid.cellAreasSquareMeters.size() != grid.totalCellCount) {
        return std::nullopt;
    }
    if (!std::isfinite(orbit.initialEpochAgeSeconds) || orbit.initialEpochAgeSeconds < 0.0 ||
        !std::isfinite(orbit.solarMainSequenceAgeSeconds) || orbit.solarMainSequenceAgeSeconds <= 0.0) {
        return std::nullopt;
    }
    const auto planet = astronomy::evaluatePlanetaryAstronomy(orbit, clock);
    const double eccentricity = planet.solarOrbit.eccentricity;
    const double obliquity = planet.solarOrbit.axialObliquityRadians;
    if (!std::isfinite(planet.geologicalAgeSeconds) || !(eccentricity >= 0.0 && eccentricity < 1.0) ||
        !std::isfinite(obliquity) || !std::isfinite(planet.referenceSolarIrradianceWattsPerSquareMeter) ||
        planet.referenceSolarIrradianceWattsPerSquareMeter < 0.0) {
        return std::nullopt;
    }
    std::vector<double> flux;
    if (reuse && reuse->obliquityRadians == obliquity && reuse->fractions.size() == grid.totalCellCount) {
        flux = reuse->fractions;
    } else {
        flux.resize(grid.totalCellCount);
        fillProjections(flux, grid.panelWidth, obliquity);
        if (reuse) {
            reuse->obliquityRadians = obliquity;
            reuse->fractions = flux;
        }
    }
    double projectedArea = 0.0;
    for (std::size_t cell = 0; cell < flux.size(); ++cell) {
        const double area = grid.cellAreasSquareMeters[cell];
        if (!std::isfinite(area) || area <= 0.0) {
            return std::nullopt;
        }
        projectedArea += flux[cell] * area;
    }
    // Paillard (2026), §3.1. Kepler's area law cancels inverse-square dilution
    // in the true-longitude integral. At a = 1 AU only 1/sqrt(1-e²) remains.
    // Partition the intercepted disk power by projected areas, rejecting quadrature
    // or geometry errors above one part per million before normalization.
    const double diskArea = std::numbers::pi * grid.planetRadiusMeters * grid.planetRadiusMeters;
    const double ratio = diskArea / projectedArea;
    const double beam =
        planet.referenceSolarIrradianceWattsPerSquareMeter / std::sqrt(1.0 - eccentricity * eccentricity) * ratio;
    if (!std::isfinite(beam) || std::abs(ratio - 1.0) > 1.0e-6) {
        return std::nullopt;
    }
    for (double& value : flux) {
        value *= beam;
    }
    return flux;
}

} // namespace derivean::simulation::insolation
