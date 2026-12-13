#include "isostatic-transfer/fn/IsostaticTransfer.hpp"

#include "free-surface/fn/SurfaceInputs.hpp"
#include "layered-relaxation/fn/LayeredResponse.hpp"
#include "layered-relaxation/fn/SlipResponse.hpp"
#include "mantle-circulation/fn/FaceNormalStencil.hpp"
#include "mantle-exchange/fn/MixColumn.hpp"
#include "relief-load/fn/OpeningLoads.hpp"
#include "silicate-strength/constant/StrengthReference.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::simulation::planet {
namespace {

// The same face-normal reconstruction as for closed circulation. Taking
// centre differences directly would drive spurious flow along panel seams.
bool normalDifference(const world::WorldGrid& grid, const MantleEdge& edge,
                      std::span<const std::array<double, 2>> columns, double& surfaceDropMeters,
                      double& basalDropPascals, double& widthToDistance) {
    const auto& corners = grid.cellPolygonCornerDirections[edge.first];
    const auto start = surfaceStartCorner[edge.firstSide];
    const auto chord = world::subtractVectors(corners[(start + 1) % 4], corners[start]);
    const auto normal = world::normalizeVector(world::computeCrossProduct(chord, corners[start]));
    const auto first = faceNormalStencil(grid, edge.first, edge.firstSide);
    const auto second = faceNormalStencil(grid, edge.second, edge.secondSide);
    const auto projection = [&](std::uint32_t cell) {
        return world::computeDotProduct(normal, grid.cellDirections[cell]);
    };
    const auto head = [&](std::uint32_t cell) {
        return columns[cell][0];
    };
    const double distance = sampleFaceNormal(second, projection) - sampleFaceNormal(first, projection);
    const double width = 2. * std::asin(0.5 * world::computeVectorLength(chord));
    if (!positiveFinite(distance) || !positiveFinite(width)) {
        return false;
    }
    surfaceDropMeters = sampleFaceNormal(first, head) - sampleFaceNormal(second, head);
    const auto load = [&](std::uint32_t cell) {
        return columns[cell][1];
    };
    basalDropPascals = sampleFaceNormal(first, load) - sampleFaceNormal(second, load);
    widthToDistance = width / distance;
    return true;
}

} // namespace

bool requestReliefTransfer(const world::WorldGrid& grid, const MantleNetwork& network,
                           const SilicateColumnState& columns, std::span<const MantleResponse> responses,
                           double seconds, MantleWorkspace& workspace) {
    const auto count = grid.totalCellCount;
    const auto edges = network.edges.size();
    const double density = network.densityKilogramsPerCubicMeter;
    auto& plate = workspace.plate;
    plate.exchange.resize(count);
    plate.mobility.resize(edges);
    plate.basalMobility.resize(edges);
    workspace.surfaceKilograms.resize(edges);
    workspace.basalKilograms.resize(edges);
    if (columns.basalDisplacementsMeters.size() != count ||
        (!plate.sections.empty() && plate.sections.size() != count) ||
        !validSurfaceInputs(grid, network.edges, columns.heightMeters, density, plate.exchange,
                            workspace.surfaceKilograms) ||
        !(seconds >= 0.) || !std::isfinite(seconds) || !positiveFinite(network.gravityMetersPerSecondSquared) ||
        !positiveFinite(network.basalGravityMetersPerSecondSquared) ||
        !positiveFinite(network.basalDensityKilogramsPerCubicMeter)) {
        return false;
    }
    const auto reference = referenceIsostasy(grid, network);
    if (!network.spectrum || !openingLoads(grid, reference, columns, responses, *network.spectrum, workspace)) {
        return false;
    }
    const double substrateDensity = reference.basalDensityKilogramsPerCubicMeter;
    const double gravity = reference.surfaceGravityMetersPerSecondSquared;
    const double surfaceWeight = density * gravity;
    const double basalWeight = (substrateDensity - density) * reference.basalGravityMetersPerSecondSquared;
    const double waveNumber = grid.panelWidth / grid.planetRadiusMeters;
    const double spacing = std::numbers::pi / (2. * waveNumber);
    const auto mode = layeredMode(waveNumber * (reference.surfaceRadiusMeters - reference.basalRadiusMeters));
    const double gravityTime = 1. / std::sqrt(gravity * waveNumber);
    for (std::size_t index = 0; index < edges; ++index) {
        if (!validSurfaceEdge(grid, network.edges, index)) {
            return false;
        }
        const auto& edge = network.edges[index];
        const auto sum = [&](unsigned layer) {
            const auto offset = layer * count;
            return responses[offset + edge.first].dynamicViscosityPascalSeconds +
                   responses[offset + edge.second].dynamicViscosityPascalSeconds;
        };
        const double connected = plate.sections.empty()
                                     ? 1.
                                     : std::min(plate.sections[edge.first].strength.shearModulusPascals,
                                                plate.sections[edge.second].strength.shearModulusPascals) /
                                           intactShearModulusPascals;
        const double sliding =
            std::min(plate.exchange[edge.first].slidingFraction, plate.exchange[edge.second].slidingFraction);
        // Negative zero is the additive identity for both signed zero transfers.
        double surface = -0., basal = -0., mobility{}, crossMobility{};
        const auto apply = [&](const LayeredResponse& response, std::span<const std::array<double, 2>> loads,
                               double area, double reaction) {
            double head{}, basalLoad{}, metric{};
            if (!normalDifference(grid, edge, loads, head, basalLoad, metric)) {
                return false;
            }
            const double surfaceLoad = surfaceWeight * head;
            const double upper = response.upperMetersPerPascalSecond;
            const double lower = response.basalMetersPerPascalSecond;
            const double common = response.commonMetersPerPascalSecond;
            surface += density * (area * metric) * (upper * surfaceLoad - lower * basalLoad) * seconds;
            basal +=
                substrateDensity * (area * metric) * (common * (surfaceLoad + basalLoad) + lower * basalLoad) * seconds;
            // A membrane pressure on the upper stock adds opposite tractions
            // to the cuts. Its local correction retains the wall wavelength.
            mobility += density * density * (reaction * metric) * (upper + lower);
            crossMobility -= density * substrateDensity * (reaction * metric) * lower;
            return true;
        };
        if (sliding < 1.) {
            const double local = 1. - sliding;
            const auto response =
                layeredResponse(mode, sum(mantleLayers - 1), sum(mantleLayers - 2), waveNumber, gravityTime,
                                surfaceWeight, basalWeight, seconds, (connected - sliding) / local);
            const double area = local * spacing * spacing;
            if (!response || !apply(*response, workspace.reliefLoads, area, area)) {
                return false;
            }
        }
        if (sliding > 0.) {
            const auto slip = slipResponse(mode, sum(mantleLayers - 1), sum(mantleLayers - 2), waveNumber, gravityTime,
                                           surfaceWeight, basalWeight, seconds);
            // Inverting the angular divergence returns the flux potential in
            // load units. The surface area factor is R² per steradian.
            if (!slip ||
                !apply(*slip, workspace.relief.potential, sliding * grid.planetRadiusMeters * grid.planetRadiusMeters,
                       0.5 * sliding * spacing * spacing)) {
                return false;
            }
        }
        if (!std::isfinite(surface) || !std::isfinite(basal) || !positiveFinite(mobility) ||
            !std::isfinite(crossMobility)) {
            return false;
        }
        workspace.surfaceKilograms[index] = surface;
        workspace.basalKilograms[index] = basal;
        plate.mobility[index] = mobility;
        plate.basalMobility[index] = crossMobility;
        plate.exchange[surface > 0. ? edge.first : edge.second].pressureOutflowKilograms += std::abs(surface);
        plate.exchange[surface > 0. ? edge.second : edge.first].pressureInflowKilograms += std::abs(surface);
    }
    return true;
}

} // namespace derivean::simulation::planet
