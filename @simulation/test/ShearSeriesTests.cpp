#include "SimulationTestSupport.hpp"
#include "buoyancy-spectrum/fn/ShearSeries.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <span>

namespace derivean::simulation::test {
namespace {

using namespace planet;

// Independent integration of the reciprocal vertical velocity below the
// moving lid. Depth increases inward from the base. Unit density gives meters.
// Composite Simpson quadrature (Temme, DLMF 3.5.7–8), even subdivisions.
double referenceMeters(const world::WorldGrid& grid, unsigned layer, double wave, unsigned intervals) {
    const auto& radii = grid.sphericalRadiiMeters;
    const double lid = grid.planetRadiusMeters - radii[3];
    const double shallow = radii[3] - radii[layer + 1];
    const double step = (radii[layer + 1] - radii[layer]) / intervals;
    const double waveNumber = wave / grid.planetRadiusMeters;
    const double scaled = waveNumber * lid;
    const double ratio = scaled == 0. ? 1. : scaled / std::sinh(scaled);
    double integral{};
    for (unsigned index = 0; index <= intervals; ++index) {
        const double depth = shallow + index * step;
        const double weight = index == 0 || index == intervals ? 1. : (index % 2 == 0 ? 2. : 4.);
        integral += weight * depth * std::exp(-waveNumber * depth);
    }
    return -std::cosh(scaled) * ratio * ratio * step * integral / (3. * lid);
}

using Coefficients = std::span<const std::array<double, 3>>;

// Evaluate the defining trigonometric expression independently of the recurrence.
double evaluateMeters(Coefficients series, unsigned layer, double eigenvalue, double bound) {
    const double angle = std::acos(std::clamp(1. - 2. * eigenvalue / bound, -1., 1.));
    double sum{};
    for (unsigned order = 0; order < series.size(); ++order) {
        sum += series[order][layer] * std::cos(order * angle);
    }
    return sum;
}

void checkBand(int& failures, unsigned width, double bound) {
    const auto grid = world::buildWorldGrid(width, referenceRadiiMeters, planetReferenceRadiusMeters);
    const auto series = shearSeries(*grid, bound);
    requireSimulationCondition(failures, series.size() == 1 + std::ceil(std::sqrt(bound)),
                               "One constant coefficient plus the interval-dependent polynomial degree");
    if (series.empty()) {
        return;
    }
    for (unsigned layer = 0; layer < 3; ++layer) {
        const double scale = -referenceMeters(*grid, layer, 0., 2);
        double integrationChange{}, peakError{}, peakWave{}, relativeError{}, relativeWave{};
        const auto description = std::format("W={}, bound={}, layer {}", width, bound, layer);
        // At zero the polynomial is an extrapolation. Its contribution to
        // a separated constant must be finite even before removing the mean.
        const double constant = evaluateMeters(series, layer, 0., bound);
        bool negative = constant < 0. && constant >= -scale;
        constexpr unsigned samples = 256;
        for (unsigned index = 0; index <= samples; ++index) {
            const double fraction = static_cast<double>(index) / samples;
            const double wave = std::lerp(std::numbers::sqrt2, std::sqrt(bound), fraction * fraction);
            const double coarse = referenceMeters(*grid, layer, wave, 64);
            const double fine = referenceMeters(*grid, layer, wave, 128);
            const double actual = evaluateMeters(series, layer, wave * wave, bound);
            negative = negative && std::isfinite(actual) && actual < 0.;
            integrationChange = std::max(integrationChange, std::abs(coarse - fine));
            const double error = std::abs(actual - fine);
            if (error > peakError) {
                peakError = error;
                peakWave = wave;
            }
            if (wave <= 20. && error > relativeError * std::abs(fine)) {
                relativeError = error / std::abs(fine);
                relativeWave = wave;
            }
        }
        requireSimulationCondition(failures, negative, (description + " finite, negative through the band").c_str());
        // The reference refinement must cost less than 1/1000 of the 1% full-scale budget.
        // On long waves also bound the error relative to the attenuated response.
        requireSimulationNear(failures, (description + " depth refinement").c_str(), integrationChange, 0.,
                              1.e-5 * scale, "m");
        requireSimulationNear(failures, std::format("{}, peak at kR={}", description, peakWave).c_str(), peakError, 0.,
                              0.01 * scale, "m");
        requireSimulationNear(failures, std::format("{}, long wave peak at kR={}", description, relativeWave).c_str(),
                              relativeError, 0., 0.04, "relative");
    }
}

void checkMixedWaves(int& failures) {
    // A single wave number would leave the pressure ratio at 0.02,
    // the ratio of the acceleration amplitudes before depth attenuation.
    const auto grid = world::buildWorldGrid(42, referenceRadiiMeters, planetReferenceRadiusMeters);
    constexpr double bound = 10077.892017581655;
    const auto series = shearSeries(*grid, bound);
    constexpr double longWave = 3. * 4.;
    constexpr double shortWave = 24. * 25.;
    const double expected = referenceMeters(*grid, 1, std::sqrt(shortWave), 256);
    const double actual = evaluateMeters(series, 1, shortWave, bound);
    requireSimulationNear(failures, "layer 1, degree 3 plus 0.02 degree 24, short wave", actual, expected,
                          0.01 * std::abs(expected), "m");
    const double ratio = 0.02 * expected / referenceMeters(*grid, 1, std::sqrt(longWave), 256);
    requireSimulationNear(failures, "layer 1, pressure ratio for RMS amplitudes 0.02 and 1",
                          0.02 * actual / evaluateMeters(series, 1, longWave, bound), ratio, 0.02 * ratio, "relative");
}

void checkGeometry(int& failures) {
    auto radii = referenceRadiiMeters;
    for (double& radius : radii) {
        radius *= 0.5;
    }
    radii[2] *= 0.98;
    auto grid = *world::buildWorldGrid(7, radii, radii[4]);
    constexpr double bound = 250.;
    const auto series = shearSeries(grid, bound);
    const double expected = referenceMeters(grid, 1, 4., 128);
    requireSimulationNear(failures, "half radius, changed second-layer thickness, kR=4",
                          evaluateMeters(series, 1, 16., bound), expected, 0.01 * std::abs(expected), "m");
    for (double invalid : {0., -1., std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN(),
                           std::numeric_limits<double>::max()}) {
        requireSimulationCondition(failures, shearSeries(grid, invalid).empty(),
                                   std::format("Reject invalid spectral bound {}", invalid).c_str());
    }
    grid.planetRadiusMeters += 1.;
    requireSimulationCondition(failures, shearSeries(grid, bound).empty(),
                               "Reject surface away from the top of the lid");
    grid.planetRadiusMeters = radii[4];
    grid.sphericalRadiiMeters[2] = radii[1];
    requireSimulationCondition(failures, shearSeries(grid, bound).empty(), "Reject collapsed silicate layer");
    grid.sphericalRadiiMeters[2] = std::numeric_limits<double>::quiet_NaN();
    requireSimulationCondition(failures, shearSeries(grid, bound).empty(), "Reject nonfinite radius");
    grid.sphericalRadiiMeters.clear();
    requireSimulationCondition(failures, shearSeries(grid, bound).empty(), "Reject missing radial geometry");
}

} // namespace

int runShearSeriesTests() {
    int failures{};
    checkMixedWaves(failures);
    checkGeometry(failures);
    // Reference finite-volume row sum bounds, supplied as inputs so
    // these checks isolate the transfer function from spatial discretization.
    checkBand(failures, 1, 3.3247585438774325);
    checkBand(failures, 2, 14.206382505332725);
    checkBand(failures, 7, 246.01272716418217);
    checkBand(failures, 15, 1215.8183429450862);
    checkBand(failures, 31, 5431.2399057648772);
    checkBand(failures, 42, 10077.892017581655);
    return failures;
}

} // namespace derivean::simulation::test
