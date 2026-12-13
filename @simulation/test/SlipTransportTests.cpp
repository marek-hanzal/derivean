#include "SimulationTestSupport.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "isostatic-transfer/fn/IsostaticTransfer.hpp"
#include "mantle-transport/fn/BuildMantleNetwork.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "silicate-strength/constant/StrengthReference.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace derivean::simulation::test {
namespace {

using namespace planet;

constexpr unsigned width = 8;
constexpr unsigned count = world::surfaceCellCount(width);
constexpr double upperViscosityPascalSeconds = 1.e21;
constexpr double rounding = std::numeric_limits<double>::epsilon();

struct DecayModes {
    double fastSeconds;
    double slowSeconds;
    double fastThicknessPerHeight;
    double slowHeightPerBase;
};

// Bertin et al. (2020), free film (3a,b). Divide capillary stiffness by decay
// rate to get normal resistance in Pa s/m for common and opposite velocities.
// Eksinchol et al., Appendix A (2) adds 2 k eta only to the basal diagonal.
DecayModes decayModes(const MantleNetwork& network, double basalViscosity) {
    constexpr double waveNumber = width / planetReferenceRadiusMeters;
    constexpr double scaledDepth = width / 64.;
    const double scale = 2. * waveNumber * upperViscosityPascalSeconds;
    const double common = scale * (std::sinh(scaledDepth) - scaledDepth) / (std::cosh(scaledDepth) + 1.);
    const double opposite = scale * (std::sinh(scaledDepth) + scaledDepth) / (std::cosh(scaledDepth) - 1.);
    const double substrate = 2. * waveNumber * basalViscosity;
    const double diagonal = (common + opposite) / 2.;
    const double coupling = (common - opposite) / 2.;
    // Hemingway and Matsuyama (3), small relief at the two reference radii.
    const double surfaceWeight = network.densityKilogramsPerCubicMeter * network.gravityMetersPerSecondSquared;
    const double basalWeight = (network.basalDensityKilogramsPerCubicMeter - network.densityKilogramsPerCubicMeter) *
                               network.basalGravityMetersPerSecondSquared;

    // Solve resistance * mode = time * weight * mode. Both times exceed
    // the gravity time here. Recover the fast time from the product of roots.
    const double surface = diagonal / surfaceWeight;
    const double base = (diagonal + substrate) / basalWeight;
    const double separation = std::hypot(surface - base, 2. * coupling / std::sqrt(surfaceWeight * basalWeight));
    const double slow = (surface + base + separation) / 2.;
    const double fast = (common * opposite + diagonal * substrate) / (surfaceWeight * basalWeight * slow);
    return {fast, slow, (common - fast * surfaceWeight) / coupling, coupling / (slow * surfaceWeight - diagonal)};
}

MantleWorkspace request(const world::WorldGrid& grid, const MantleNetwork& network, const SilicateColumnState& columns,
                        double basalViscosity, double seconds) {
    MantleWorkspace workspace;
    workspace.plate.sections.resize(count);
    for (auto& section : workspace.plate.sections) {
        section.strength.shearModulusPascals = intactShearModulusPascals;
    }
    auto& responses = workspace.responses;
    responses.resize(3 * count, {network.basalDensityKilogramsPerCubicMeter, 0., basalViscosity});
    responses.resize(4 * count, {network.densityKilogramsPerCubicMeter, 0., upperViscosityPascalSeconds});
    if (!requestReliefTransfer(grid, network, columns, responses, seconds, workspace)) {
        throw std::runtime_error(std::format("Rejected slip request at {} Pa s for {} s", basalViscosity, seconds));
    }
    return workspace;
}

void checkField(int& failures, const std::string& inputs, const std::vector<double>& actual,
                const std::vector<double>& expected, double relativeTolerance) {
    if (actual.size() != expected.size() || actual.empty()) {
        throw std::runtime_error(inputs + " has an invalid field size");
    }
    std::size_t worst{};
    double peak{};
    for (std::size_t index = 0; index < actual.size(); ++index) {
        peak = std::max(peak, std::abs(expected[index]));
        const double error = std::abs(actual[index] - expected[index]);
        if (!std::isfinite(error) || error > std::abs(actual[worst] - expected[worst])) {
            worst = index;
        }
    }
    // A peak-relative tolerance also covers nodes of the harmonics.
    const auto label = std::format("{}, worst index {}, peak {} kg", inputs, worst, peak);
    requireSimulationNear(failures, label.c_str(), actual[worst], expected[worst], relativeTolerance * peak, "kg");
}

void checkMass(int& failures, const std::string& inputs, const MantleNetwork& network,
               const std::vector<double>& transfers, const std::vector<double>& expected) {
    std::vector<double> changes(count);
    double gross{};
    for (unsigned cell = 0; cell < count; ++cell) {
        for (auto wall : network.edgeBySide.at(cell)) {
            const double mass = transfers.at(wall);
            changes[cell] += network.edges.at(wall).first == cell ? -mass : mass;
            gross += std::abs(mass);
        }
    }
    // Four signed walls per cell and a sequential sum across the sphere.
    const double balance = std::accumulate(changes.begin(), changes.end(), 0.);
    requireSimulationNear(failures, (inputs + " balance").c_str(), balance, 0., (count + 4.) * rounding * gross, "kg");
    // At kD = 1/8 the subtraction sinh(kD)-kD can lose ten bits.
    // Also allow for accumulation across all rows at the grounded cell.
    checkField(failures, inputs + " cells", changes, expected, 8. * (1024. + count) * rounding);
}

void checkTransition(int& failures, const world::WorldGrid& grid, const MantleNetwork& network,
                     SilicateColumnState columns, double viscosity, double seconds, const MantleWorkspace& sliding) {
    // At zero body force and fixed viscosity the two contact areas add
    // linearly. Probe both sides of the game's 40% cut (Monteux et al., §3.1).
    auto substrate = columns.meltMassFraction.begin() + 2 * count;
    std::fill_n(substrate, count, 0.);
    const auto welded = request(grid, network, columns, viscosity, seconds);
    requireSimulationCondition(failures,
                               welded.surfaceKilograms != sliding.surfaceKilograms &&
                                   welded.basalKilograms != sliding.basalKilograms,
                               "Welded and sliding contacts have distinct requests in both stocks");
    constexpr std::array fractions{0., 0.2, 0.399999, 0.4, 0.400001, 1.};
    for (unsigned cell = 0; cell < count; ++cell) {
        substrate[cell] = fractions[cell % fractions.size()];
    }
    const auto mixed = request(grid, network, columns, viscosity, seconds);
    const auto check = [&](const char* stock, const auto& fixed, const auto& open, const auto& actual) {
        std::vector<double> expected;
        for (const auto& edge : network.edges) {
            const double fraction = std::min({substrate[edge.first], substrate[edge.second], 0.4}) / 0.4;
            const auto index = expected.size();
            expected.push_back(std::lerp(fixed.at(index), open.at(index), fraction));
        }
        // Only multiplication and addition order differ in the area split.
        const auto inputs = std::format("Mixed contact, {} Pa s, {} s, {} walls", viscosity, seconds, stock);
        checkField(failures, inputs, actual, expected, 32. * rounding);
    };
    check("upper", welded.surfaceKilograms, sliding.surfaceKilograms, mixed.surfaceKilograms);
    check("basal", welded.basalKilograms, sliding.basalKilograms, mixed.basalKilograms);
}

void checkDecay(int& failures, const world::WorldGrid& grid, const MantleNetwork& network, SilicateColumnState columns,
                double viscosity) {
    const auto modes = decayModes(network, viscosity);
    // Degree one excites the fast mode and degree four the slow mode.
    // Both use k = W/R. Remove the actual discrete area mean of each mode.
    std::vector<double> fast(count), slow(count);
    const auto& areas = grid.cellAreasSquareMeters;
    for (unsigned cell = 0; cell < count; ++cell) {
        const auto direction = grid.cellDirections[cell];
        const double square = direction.coordinateZ * direction.coordinateZ;
        fast[cell] = 8. * direction.coordinateX;
        slow[cell] = 35. * square * square - 30. * square + 3.;
        columns.heightMeters[cell] = fast[cell] + modes.slowHeightPerBase * slow[cell];
        columns.basalDisplacementsMeters[cell] = (1. - modes.fastThicknessPerHeight) * fast[cell] + slow[cell];
    }
    const auto mean = [&](const std::vector<double>& field) {
        return std::inner_product(field.begin(), field.end(), areas.begin(), 0.) /
               std::accumulate(areas.begin(), areas.end(), 0.);
    };
    const double fastMean = mean(fast);
    const double slowMean = mean(slow);
    for (double seconds : {0.1 * modes.fastSeconds, modes.fastSeconds, modes.slowSeconds}) {
        const auto workspace = request(grid, network, columns, viscosity, seconds);
        std::vector<double> upper(count), basal(count);
        for (unsigned cell = 0; cell < count; ++cell) {
            const double fastChange = (fast[cell] - fastMean) * std::expm1(-seconds / modes.fastSeconds);
            const double slowChange = (slow[cell] - slowMean) * std::expm1(-seconds / modes.slowSeconds);
            // Signed stock changes use h-b and b per unit reference surface area.
            upper[cell] = network.densityKilogramsPerCubicMeter * areas[cell] *
                          (modes.fastThicknessPerHeight * fastChange + (modes.slowHeightPerBase - 1.) * slowChange);
            basal[cell] = network.basalDensityKilogramsPerCubicMeter * areas[cell] *
                          ((1. - modes.fastThicknessPerHeight) * fastChange + slowChange);
        }
        const auto inputs = std::format("Full slip, substrate {} Pa s, {} s", viscosity, seconds);
        checkMass(failures, inputs + " upper", network, workspace.surfaceKilograms, upper);
        checkMass(failures, inputs + " basal", network, workspace.basalKilograms, basal);
        if (seconds == modes.fastSeconds) {
            checkTransition(failures, grid, network, columns, viscosity, seconds, workspace);
        }
    }
}

} // namespace

int runSlipTransportTests() {
    int failures{};
    const auto grid = world::buildWorldGrid(width, referenceRadiiMeters, planetReferenceRadiusMeters);
    const auto inventory = makeInitialInventory(grid, std::nullopt).value();
    const auto network = buildMantleNetwork(*grid, deriveHydrostaticProfile(inventory).value());
    if (!network) {
        throw std::runtime_error("Cannot build slip transport network");
    }
    SilicateColumnState columns;
    columns.meltMassFraction.resize(4 * count);
    std::fill_n(columns.meltMassFraction.begin() + 2 * count, count, 1.);
    columns.heightMeters.resize(count, 7.);
    columns.basalDisplacementsMeters.resize(count, -23.);
    const auto constant = request(*grid, *network, columns, 0.01, 1.e9);
    const std::vector<double> zero(network->edges.size());
    requireSimulationCondition(failures, constant.surfaceKilograms == zero && constant.basalKilograms == zero,
                               "Constant pressures at +7 m and -23 m give exactly zero on every wall");
    // Keep full slip while raising basal viscosity to expose the substrate drag.
    for (double viscosity : {0.01, 1.e20}) {
        checkDecay(failures, *grid, *network, columns, viscosity);
    }
    return failures;
}

} // namespace derivean::simulation::test
