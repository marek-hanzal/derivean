#include "convection/fn/MixMantle.hpp"

#include "convection/fn/Exchange.hpp"
#include "convection/fn/FaceTransport.hpp"
#include "convection/schema/ColumnWorkspace.hpp"
#include "interior/fn/ShellGeometry.hpp"
#include "magma/constant/InitialSilicate.hpp"
#include "magma/fn/RefreshMagmaOcean.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <thread>

namespace derivean::simulation::convection {
namespace {

bool loadColumn(ColumnWorkspace& work, const magma::MagmaOcean& ocean, const sphere::VoronoiSphereGrid& grid,
                std::size_t column) noexcept {
    for (std::size_t depth = 0; depth < ocean.layers.size(); ++depth) {
        const auto& layer = ocean.layers[depth];
        const auto& cell = layer.cells[column];
        if (cell.firstPortion != column || cell.portionCount != 1) {
            return false;
        }
        const auto& portion = layer.portions[column];
        const auto& momentum = portion.momentumKilogramMetersPerSecond;
        if (momentum.coordinateX != 0.0 || momentum.coordinateY != 0.0 || momentum.coordinateZ != 0.0) {
            return false;
        }
        const auto& shell = layer.shell;
        const double mass =
            interior::cellVolumeCubicMeters(shell, grid, column) * shell.referenceDensityKilogramsPerCubicMeter;
        const double inventory = std::accumulate(portion.elements.begin(), portion.elements.end(), 0.0);
        if (!(mass > 0.0 && std::abs(inventory / mass - 1.0) <= 1e-11 && std::isfinite(portion.enthalpyJoules))) {
            return false;
        }
        work.masses[depth] = mass;
        work.specificEnthalpies[depth] = portion.enthalpyJoules / mass;
        for (std::size_t element = 0; element < portion.elements.size(); ++element) {
            if (!(portion.elements[element] >= 0.0)) {
                return false;
            }
            work.massFractions[depth][element] = portion.elements[element] / mass;
        }
        if (depth < work.areas.size()) {
            work.areas[depth] = interior::radialFaceAreaSquareMeters(grid, column, shell.innerRadiusMeters);
        }
    }
    return true;
}

bool transfer(ColumnWorkspace& work, double seconds, std::span<const ExchangeFace> faces,
              double potentialReferenceKelvin) noexcept {
    for (auto& rate : work.transfers) {
        rate *= seconds;
        if (!std::isfinite(rate)) {
            return false;
        }
    }
    const auto blend = [](double& destination, double source, double fraction) {
        destination += (source - destination) * fraction;
    };
    // A neighbouring overturn can destabilize a previously neutral interface
    // inside this very step. Include newly unstable faces in the same solve.
    // Always restart from the input. Each face can join at most once.
    bool added;
    do {
        added = false;
        std::ranges::copy(work.specificEnthalpies, work.predictedEnthalpies.begin());
        exchange<double>(work.predictedEnthalpies, work.masses, work.transfers, work.fractions, blend);
        for (std::size_t face = 0; face < faces.size(); ++face) {
            if (work.transfers[face] > 0.0) {
                continue;
            }
            const double flow =
                exchangePerSquareMeterPerSecond(faces[face], potentialReferenceKelvin, work.predictedEnthalpies[face],
                                                work.predictedEnthalpies[face + 1]);
            const double amount = seconds * work.areas[face] * flow;
            if (!(amount >= 0.0 && std::isfinite(amount))) {
                return false;
            }
            if (amount > 0.0) {
                work.transfers[face] = amount;
                added = true;
            }
        }
    } while (added);
    work.specificEnthalpies.swap(work.predictedEnthalpies);
    exchange<chemistry::ElementMasses>(work.massFractions, work.masses, work.transfers, work.fractions,
                                       [&](auto& destination, const auto& source, double fraction) {
                                           for (std::size_t element = 0; element < destination.size(); ++element) {
                                               blend(destination[element], source[element], fraction);
                                           }
                                       });
    return true;
}

// Each volume has at most two exchanging faces. Bound both contributions
// to the material change, including tracers even at tiny thermal contrasts.
double normalizedRateBound(const ColumnWorkspace& work, std::size_t face) noexcept {
    const auto& upper = work.massFractions[face];
    const auto& lower = work.massFractions[face + 1];
    double difference = std::abs(work.specificEnthalpies[face + 1] - work.specificEnthalpies[face]) /
                        magma::liquidusEnthalpyJoulesPerKilogram;
    for (std::size_t element = 0; element < upper.size(); ++element) {
        difference = std::max(difference, std::abs(upper[element] - lower[element]));
    }
    return 2.0 * difference * work.transfers[face] / std::min(work.masses[face], work.masses[face + 1]);
}

bool mixColumn(magma::MagmaOcean& ocean, std::size_t column, ColumnWorkspace& work, std::span<const ExchangeFace> faces,
               double age, double duration) noexcept {
    double elapsed = 0.0;
    while (true) {
        double fastest = 0.0;
        for (std::size_t face = 0; face < faces.size(); ++face) {
            const double upper = work.specificEnthalpies[face];
            const double lower = work.specificEnthalpies[face + 1];
            const double flow =
                exchangePerSquareMeterPerSecond(faces[face], ocean.referencePotentialTemperatureKelvin, upper, lower);
            const double rate = work.areas[face] * flow;
            if (!(std::isfinite(rate) && rate >= 0.0)) {
                return false;
            }
            work.transfers[face] = rate;
            fastest = std::max(fastest, rate / std::min(work.masses[face], work.masses[face + 1]));
        }
        if (elapsed >= duration || fastest == 0.0) {
            break;
        }
        // Resolve the initial turnover and grow with the relaxation time.
        // The implicit mass balance remains positive even for stiff interfaces.
        const double seconds = std::min(duration - elapsed, (age + elapsed + 1.0 / fastest) / 8.0);
        if (!(elapsed + seconds > elapsed)) {
            return false;
        }
        if (!transfer(work, seconds, faces, ocean.referencePotentialTemperatureKelvin)) {
            return false;
        }
        elapsed += seconds;
    }
    for (std::size_t depth = 0; depth < ocean.layers.size(); ++depth) {
        auto& layer = ocean.layers[depth];
        auto& cell = layer.cells[column];
        if (depth < faces.size()) {
            if (work.transfers[depth] > 0.0) {
                work.maximumNormalizedRatePerSecond =
                    std::max(work.maximumNormalizedRatePerSecond, normalizedRateBound(work, depth));
            }
            cell.innerFaceExchangeKilogramsPerSecond = work.transfers[depth];
            cell.innerFaceConvectiveFluxWattsPerSquareMeter =
                work.transfers[depth] / work.areas[depth] *
                (work.specificEnthalpies[depth + 1] - work.specificEnthalpies[depth]);
        } else {
            cell.innerFaceExchangeKilogramsPerSecond = 0.0;
            cell.innerFaceConvectiveFluxWattsPerSquareMeter = 0.0;
        }
        auto& portion = layer.portions[column];
        if (elapsed > 0.0) {
            portion.enthalpyJoules = work.specificEnthalpies[depth] * work.masses[depth];
            for (std::size_t element = 0; element < portion.elements.size(); ++element) {
                portion.elements[element] = work.massFractions[depth][element] * work.masses[depth];
            }
        }
    }
    return true;
}

} // namespace

bool mixMantle(magma::MagmaOcean& ocean, const sphere::VoronoiSphereGrid& grid, double startAgeSeconds,
               double durationSeconds) {
    const auto count = grid.totalCellCount;
    const auto layers = ocean.layers.size();
    if (layers < 2 || !count || grid.cellAreasSquareMeters.size() != count ||
        !(startAgeSeconds >= 0.0 && durationSeconds >= 0.0 && std::isfinite(startAgeSeconds + durationSeconds))) {
        return false;
    }
    std::vector<ExchangeFace> faces;
    faces.reserve(layers - 1);
    for (std::size_t depth = 0; depth < layers; ++depth) {
        const auto& layer = ocean.layers[depth];
        if (layer.cells.size() != count || layer.portions.size() != count) {
            return false;
        }
        if (depth != 0) {
            const auto face = exchangeFace(ocean.layers[depth - 1].shell, layer.shell, grid.planetRadiusMeters,
                                           ocean.layers.back().shell.innerRadiusMeters);
            if (!face) {
                return false;
            }
            faces.push_back(*face);
        }
    }
    const auto workers = std::min(count, std::clamp(std::thread::hardware_concurrency(), 1U, 8U));
    std::vector<ColumnWorkspace> workspaces(workers);
    for (auto& work : workspaces) {
        work.masses.resize(layers);
        work.specificEnthalpies.resize(layers);
        work.predictedEnthalpies.resize(layers);
        work.massFractions.resize(layers);
        work.areas.resize(faces.size());
        work.transfers.resize(faces.size());
        work.fractions.resize(faces.size());
    }
    std::vector<unsigned> completed(workers);
    {
        std::vector<std::jthread> threads;
        threads.reserve(workers);
        for (unsigned worker = 0; worker < workers; ++worker) {
            threads.emplace_back([&, worker] {
                auto& work = workspaces[worker];
                for (std::size_t column = count * worker / workers; column < count * (worker + 1) / workers; ++column) {
                    if (!loadColumn(work, ocean, grid, column) ||
                        !mixColumn(ocean, column, work, faces, startAgeSeconds, durationSeconds)) {
                        return;
                    }
                }
                completed[worker] = 1;
            });
        }
    }
    ocean.maximumNormalizedMixingRatePerSecond =
        std::ranges::max_element(workspaces, {}, &ColumnWorkspace::maximumNormalizedRatePerSecond)
            ->maximumNormalizedRatePerSecond;
    return std::ranges::all_of(completed,
                               [](unsigned done) {
                                   return done == 1;
                               }) &&
           std::isfinite(ocean.maximumNormalizedMixingRatePerSecond) && magma::refreshMagmaOcean(ocean, grid);
}

} // namespace derivean::simulation::convection
